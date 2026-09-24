// physicell_bindings.cpp
//
// pybind11 wrapping of PhysiCell's /core classes.
//
// Design notes (read before extending):
//
// 1. PhysiCell is NOT built as a shared library by default -- it's compiled
//    directly into each sample project's executable via the Makefile.
//    To wrap it, you build the /core (and /BioFVM, which /core depends on)
//    .cpp files into a static or object library first, then link that into
//    a pybind11 extension module. See CMakeLists.txt alongside this file.
//
// 2. Cell inherits from BioFVM::Basic_Agent, which inherits from nothing
//    but holds a Microenvironment* pointer. You have two real options:
//      a) Wrap Basic_Agent + Microenvironment too (full fidelity, more work)
//      b) Expose Cell's own fields/methods only and treat the microenvironment
//         as an opaque handle Python never touches directly (recommended
//         starting point -- most ABM/rules work only touches Cell + Phenotype)
//    This file takes approach (b).
//
// 3. PhysiCell relies heavily on std::vector<double> for positions, forces,
//    and per-substrate arrays. pybind11/stl.h + pybind11/eigen.h (or just
//    stl.h) handles the vector<->list conversion automatically -- no custom
//    type casters needed for that.
//
// 4. Ownership: Cell objects are normally owned by PhysiCell's global
//    *all_cells vector and Cell_Container's mesh/voxel bookkeeping. Never
//    let Python delete a Cell directly (which py::class_ would try to do by
//    default when a Python-side handle's refcount drops to zero). Use
//    py::nodelete or a custom holder, and expose creation/deletion only
//    through PhysiCell's own create_cell()/delete_cell() functions so the
//    Cell_Container's internal indexing stays consistent.

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/numpy.h>       // needed here too: Cell::nearest_density_vector() returns py::array_t
#include <pybind11/functional.h>  // for wrapping function-pointer members (update_phenotype, etc.)
#include <unordered_map>
#include <iostream>

#include "../core/PhysiCell_cell.h"
#include "../core/PhysiCell_phenotype.h"
#include "../core/PhysiCell_custom.h"
#include "../core/PhysiCell_constants.h"
#include "../core/PhysiCell_cell_container.h"
#include "../core/PhysiCell_utilities.h"      // UniformRandom
#include "../core/PhysiCell_signal_behavior.h"  // setup_signal_behavior_dictionaries
#include "../core/PhysiCell_rules.h"            // setup_cell_rules
#include "../core/PhysiCell_standard_models.h"  // initialize_default_cell_definition, standard_update_cell_velocity
#include "../modules/PhysiCell_settings.h"   // load_PhysiCell_config_file, PhysiCell_settings
#include "../modules/PhysiCell_MultiCellDS.h"  // save_PhysiCell_to_MultiCellDS_v2
#include "../modules/PhysiCell_pathology.h"    // SVG_plot, create_plot_legend, built-in coloring functions
#include "../modules/PhysiCell_geometry.h"     // load_cells_from_pugixml, set_parameters_from_distributions
#include "../BioFVM/BioFVM_microenvironment.h"  // initialize_microenvironment, global microenvironment
#include <omp.h>

namespace py = pybind11;
using namespace PhysiCell;
using namespace BioFVM;

// declared in microenvironment_bindings.cpp
void add_microenvironment_bindings(py::module_ &m);
// declared in physimess_bindings.cpp
void add_physimess_bindings(py::module_ &m);

// ---------------------------------------------------------------
// Python-callable SVG coloring function -- lets save_svg()/save_svg_legend()
// use a Python-defined coloring scheme (e.g. a ported
// heterogeneity_coloring_function) instead of only PhysiCell's built-in
// by-name schemes below.
//
// SVG_plot's cell_coloring_function parameter (PhysiCell_pathology.h) is a
// raw C function pointer, std::vector<std::string> (*)(Cell*) -- the same
// shape as the Cell_Functions fields wrapped further down this file, so the
// same trampoline pattern applies and PhysiCell_pathology.cpp itself needs
// NO changes. (An earlier version of this comment assumed a std::function-
// based patch to that file would be required for this; it isn't -- a
// single registered callback is enough, since SVG_plot always applies one
// coloring scheme uniformly across the whole plot, never a per-cell or
// per-definition one the way update_phenotype etc. do.)
//
// Only one Python coloring function can be registered at a time (there's
// nowhere in SVG_plot's own API to pass per-call state through to the
// coloring function, so "current one, module-global" is the only shape
// that fits). g_svg_coloring_function is heap-allocated and deliberately
// never deleted, matching the g_update_phenotype_by_cell etc. maps above --
// see the comment there for why (a static destructor running after
// Py_Finalize() would crash trying to release a Python reference).
//
// SVG_plot itself runs single-threaded (no #pragma omp anywhere in
// PhysiCell_pathology.cpp -- writing to one std::ofstream can't safely be
// parallelized anyway), so unlike the phenotype hooks, this trampoline
// never runs from an OpenMP worker thread and never needs its own GIL
// acquire/release -- the calling Python thread already holds the GIL for
// the whole save_svg()/save_svg_legend() call.
static py::function *g_svg_coloring_function = nullptr;

static std::vector<std::string> python_svg_coloring_trampoline(Cell *pCell)
{
    try {
        py::object result = (*g_svg_coloring_function)(py::cast(pCell, py::return_value_policy::reference));
        std::vector<std::string> colors = result.cast<std::vector<std::string>>();
        if (colors.size() != 4)
            throw std::runtime_error("must return exactly 4 color strings "
                                      "[fill, outline, nucleus_fill, nucleus_outline], got " +
                                      std::to_string(colors.size()));
        return colors;
    } catch (std::exception &e) {
        // Covers both a raised Python exception (py::error_already_set,
        // itself a std::exception) and the malformed-return-value case
        // above uniformly. Falls back rather than propagating so one bad
        // frame doesn't abort an otherwise-long-running simulation loop.
        std::cerr << "[physicellpy] Python SVG coloring function raised an exception "
                     "(falling back to by_number for this cell): " << e.what() << std::endl;
        return paint_by_number_cell_coloring(pCell);
    }
}

// Looks up one of PhysiCell_pathology.h's built-in cell_coloring_function
// implementations by name, or the registered Python one for "custom" -- see
// the comment above save_svg() below for the built-in-vs-custom design.
static std::vector<std::string> (*resolve_cell_coloring_function(const std::string &name))(Cell*)
{
    if (name == "live_dead")         return false_cell_coloring_live_dead;
    if (name == "simple")            return simple_cell_coloring;
    if (name == "cytometry")         return false_cell_coloring_cytometry;
    if (name == "by_number")         return paint_by_number_cell_coloring;
    if (name == "ki67")              return false_cell_coloring_Ki67;
    if (name == "cycling_quiescent") return false_cell_coloring_cycling_quiescent;
    if (name == "hematoxylin_eosin") return hematoxylin_and_eosin_cell_coloring;
    if (name == "custom")
    {
        if (!g_svg_coloring_function)
            throw std::runtime_error("cell_coloring='custom' requested but no function is "
                "registered -- call set_svg_coloring_function(fn) first");
        return python_svg_coloring_trampoline;
    }
    throw std::runtime_error("unknown cell_coloring '" + name + "' -- choose one of: "
        "live_dead, simple, cytometry, by_number, ki67, cycling_quiescent, hematoxylin_eosin, custom");
}

// ---------------------------------------------------------------
// Python-callable phenotype hooks (update_phenotype, custom_cell_rule,
// contact_function) -- the "deliberately NOT wrapped" item the README used
// to flag, now wired up. Cell_Functions' fields (core/PhysiCell_phenotype.h)
// are raw C function pointers, e.g.
//   void (*update_phenotype)( Cell* pCell, Phenotype& phenotype, double dt );
// which can't directly hold a Python callable. Rather than patching
// PhysiCell's own headers to use std::function (this project's whole
// approach is to wrap PhysiCell unmodified, not fork it), each hook gets
// ONE fixed C++ trampoline matching the real signature, installed as the
// actual function pointer; the trampoline looks up a registered
// py::function in a side table keyed by the calling Cell* and invokes it.
//
// Two correctness requirements this depends on, both handled below:
//
// 1. GIL safety. update_phenotype/custom_cell_rule are called from inside
//    Cell_Container::update_all_cells' `#pragma omp parallel for` regions
//    (core/PhysiCell_cell_container.cpp) -- i.e. from multiple native
//    OpenMP worker threads at once, none of which start out holding
//    Python's GIL. Each trampoline acquires it (py::gil_scoped_acquire)
//    before touching any Python object, which also serializes Python-side
//    execution across threads -- an unavoidable cost of calling into
//    Python from a parallel region, not a bug. The other half of this: the
//    calling Python thread (running run_simulation_step()) must RELEASE
//    the GIL first, or the worker threads calling gil_scoped_acquire would
//    deadlock waiting for a GIL the main thread never gives up while it's
//    blocked inside the C++ call. See py::call_guard<py::gil_scoped_release>()
//    on run_simulation_step()'s binding below.
//
// 2. Reference semantics. pybind11's default cast policy for an lvalue
//    reference/value (not a pointer) is to COPY -- so naively passing
//    `phenotype` (a Phenotype&) into the Python call would hand the
//    callback a disconnected copy, silently discarding every mutation it
//    makes. Casting the ADDRESS with return_value_policy::reference
//    (`py::cast(&phenotype, py::return_value_policy::reference)`) instead
//    wraps the real object, so e.g. `phenotype.secretion.set_secretion_rate(...)`
//    from Python actually changes the cell's real phenotype -- verified
//    against how existing bindings already rely on def_readwrite's default
//    reference_internal semantics for nested members (Phenotype.volume,
//    etc.), which only works at all if the top-level object itself is a
//    live reference, not a copy.
//
// A Python exception escaping the trampoline into PhysiCell's C++ call
// site (inside an OpenMP parallel region) is undefined behavior -- OpenMP
// doesn't support propagating C++ exceptions across a parallel region
// boundary, so an uncaught one reliably calls std::terminate() and aborts
// the whole process. Every trampoline therefore catches py::error_already_set
// and logs it rather than letting it propagate.
//
// Registration works at two granularities, matching how Cell_Functions
// itself already behaves: CellDefinition.set_X(...) takes effect for every
// create_cell() call against that definition from then on (create_cell()
// below propagates the registered callback into the new Cell's own side
// table, mirroring how it already copies `cd.functions` structurally), and
// Cell.set_X(...) overrides it for that one cell instance.
// ---------------------------------------------------------------
// Heap-allocated and deliberately never deleted (bound to a reference, not
// a value) -- a plain `static` map here would be destroyed by a static
// destructor at process exit, and each destroyed py::function would decref
// its underlying PyObject. Static destructors run in an unspecified order
// relative to Py_Finalize() tearing down the interpreter; when they run
// after it, pybind11's own GIL-validity check aborts the process with
// "pybind11::handle::dec_ref() ... GIL is either not held or invalid" --
// confirmed directly: this was reproducible on every run once any script
// used a phenotype hook, and distinct from this project's other,
// still-unresolved crash-at-exit bug (that one reproduces with no
// phenotype hooks involved at all; this one didn't, before this fix).
// Leaking these few pointers is harmless -- the OS reclaims all process
// memory at exit regardless -- and sidesteps the shutdown-ordering problem
// entirely rather than trying to win a race against interpreter teardown.
static std::unordered_map<Cell*, py::function> &g_update_phenotype_by_cell =
    *new std::unordered_map<Cell*, py::function>();
static std::unordered_map<Cell_Definition*, py::function> &g_update_phenotype_by_definition =
    *new std::unordered_map<Cell_Definition*, py::function>();

static void python_update_phenotype_trampoline(Cell* pCell, Phenotype& phenotype, double dt)
{
    py::gil_scoped_acquire gil;
    auto it = g_update_phenotype_by_cell.find(pCell);
    if (it == g_update_phenotype_by_cell.end())
        return;
    try {
        it->second(py::cast(pCell, py::return_value_policy::reference),
                    py::cast(&phenotype, py::return_value_policy::reference),
                    dt);
    } catch (py::error_already_set &e) {
        std::cerr << "[physicellpy] Python update_phenotype callback on cell ID="
                   << pCell->ID << " raised an exception:\n" << e.what() << std::endl;
    }
}

// See the comment above g_update_phenotype_by_cell for why these are
// heap-allocated references rather than plain static maps.
static std::unordered_map<Cell*, py::function> &g_custom_cell_rule_by_cell =
    *new std::unordered_map<Cell*, py::function>();
static std::unordered_map<Cell_Definition*, py::function> &g_custom_cell_rule_by_definition =
    *new std::unordered_map<Cell_Definition*, py::function>();

static void python_custom_cell_rule_trampoline(Cell* pCell, Phenotype& phenotype, double dt)
{
    py::gil_scoped_acquire gil;
    auto it = g_custom_cell_rule_by_cell.find(pCell);
    if (it == g_custom_cell_rule_by_cell.end())
        return;
    try {
        it->second(py::cast(pCell, py::return_value_policy::reference),
                    py::cast(&phenotype, py::return_value_policy::reference),
                    dt);
    } catch (py::error_already_set &e) {
        std::cerr << "[physicellpy] Python custom_cell_rule callback on cell ID="
                   << pCell->ID << " raised an exception:\n" << e.what() << std::endl;
    }
}

// See the comment above g_update_phenotype_by_cell for why these are
// heap-allocated references rather than plain static maps.
static std::unordered_map<Cell*, py::function> &g_update_velocity_by_cell =
    *new std::unordered_map<Cell*, py::function>();
static std::unordered_map<Cell_Definition*, py::function> &g_update_velocity_by_definition =
    *new std::unordered_map<Cell_Definition*, py::function>();

static void python_update_velocity_trampoline(Cell* pCell, Phenotype& phenotype, double dt)
{
    py::gil_scoped_acquire gil;
    auto it = g_update_velocity_by_cell.find(pCell);
    if (it == g_update_velocity_by_cell.end())
        return;
    try {
        it->second(py::cast(pCell, py::return_value_policy::reference),
                    py::cast(&phenotype, py::return_value_policy::reference),
                    dt);
    } catch (py::error_already_set &e) {
        std::cerr << "[physicellpy] Python update_velocity callback on cell ID="
                   << pCell->ID << " raised an exception:\n" << e.what() << std::endl;
    }
}

// See the comment above g_update_phenotype_by_cell for why these are
// heap-allocated references rather than plain static maps.
static std::unordered_map<Cell*, py::function> &g_volume_update_function_by_cell =
    *new std::unordered_map<Cell*, py::function>();
static std::unordered_map<Cell_Definition*, py::function> &g_volume_update_function_by_definition =
    *new std::unordered_map<Cell_Definition*, py::function>();

static void python_volume_update_function_trampoline(Cell* pCell, Phenotype& phenotype, double dt)
{
    py::gil_scoped_acquire gil;
    auto it = g_volume_update_function_by_cell.find(pCell);
    if (it == g_volume_update_function_by_cell.end())
        return;
    try {
        it->second(py::cast(pCell, py::return_value_policy::reference),
                    py::cast(&phenotype, py::return_value_policy::reference),
                    dt);
    } catch (py::error_already_set &e) {
        std::cerr << "[physicellpy] Python volume_update_function callback on cell ID="
                   << pCell->ID << " raised an exception:\n" << e.what() << std::endl;
    }
}

// See the comment above g_update_phenotype_by_cell for why these are
// heap-allocated references rather than plain static maps.
static std::unordered_map<Cell*, py::function> &g_update_migration_bias_by_cell =
    *new std::unordered_map<Cell*, py::function>();
static std::unordered_map<Cell_Definition*, py::function> &g_update_migration_bias_by_definition =
    *new std::unordered_map<Cell_Definition*, py::function>();

static void python_update_migration_bias_trampoline(Cell* pCell, Phenotype& phenotype, double dt)
{
    py::gil_scoped_acquire gil;
    auto it = g_update_migration_bias_by_cell.find(pCell);
    if (it == g_update_migration_bias_by_cell.end())
        return;
    try {
        it->second(py::cast(pCell, py::return_value_policy::reference),
                    py::cast(&phenotype, py::return_value_policy::reference),
                    dt);
    } catch (py::error_already_set &e) {
        std::cerr << "[physicellpy] Python update_migration_bias callback on cell ID="
                   << pCell->ID << " raised an exception:\n" << e.what() << std::endl;
    }
}

// See the comment above g_update_phenotype_by_cell for why these are
// heap-allocated references rather than plain static maps.
static std::unordered_map<Cell*, py::function> &g_contact_function_by_cell =
    *new std::unordered_map<Cell*, py::function>();
static std::unordered_map<Cell_Definition*, py::function> &g_contact_function_by_definition =
    *new std::unordered_map<Cell_Definition*, py::function>();

static void python_contact_function_trampoline(Cell* pMe, Phenotype& phenoMe, Cell* pOther, Phenotype& phenoOther, double dt)
{
    py::gil_scoped_acquire gil;
    auto it = g_contact_function_by_cell.find(pMe);
    if (it == g_contact_function_by_cell.end())
        return;
    try {
        it->second(py::cast(pMe, py::return_value_policy::reference),
                    py::cast(&phenoMe, py::return_value_policy::reference),
                    py::cast(pOther, py::return_value_policy::reference),
                    py::cast(&phenoOther, py::return_value_policy::reference),
                    dt);
    } catch (py::error_already_set &e) {
        std::cerr << "[physicellpy] Python contact_function callback on cell ID="
                   << pMe->ID << " raised an exception:\n" << e.what() << std::endl;
    }
}

// cell_division_function has a different signature from the hooks above --
// void(Cell* pParent, Cell* pChild), no Phenotype&/dt -- called once at the
// end of Cell::divide() (core/PhysiCell_cell.cpp), after the child has
// already been fully created, positioned, and had its phenotype copied from
// the parent. Keyed by the PARENT cell's address (matching where
// Cell::divide() reads `this->functions.cell_division_function` from), same
// as the other per-cell hooks above.
static std::unordered_map<Cell*, py::function> &g_cell_division_function_by_cell =
    *new std::unordered_map<Cell*, py::function>();
static std::unordered_map<Cell_Definition*, py::function> &g_cell_division_function_by_definition =
    *new std::unordered_map<Cell_Definition*, py::function>();

static void python_cell_division_function_trampoline(Cell* pParent, Cell* pChild)
{
    py::gil_scoped_acquire gil;
    auto it = g_cell_division_function_by_cell.find(pParent);
    if (it == g_cell_division_function_by_cell.end())
        return;
    try {
        it->second(py::cast(pParent, py::return_value_policy::reference),
                    py::cast(pChild, py::return_value_policy::reference));
    } catch (py::error_already_set &e) {
        std::cerr << "[physicellpy] Python cell_division_function callback on cell ID="
                   << pParent->ID << " raised an exception:\n" << e.what() << std::endl;
    }
}

// Backfills Python phenotype hooks onto daughter cells created by division
// -- see the comment on the sync_cell_hooks() binding below for why this is
// needed at all. Factored out here (rather than left as a lambda body) so
// run_simulation_step() can also call it on every step: relying on Python
// code to remember a separate sync_cell_hooks() call proved to be a sharp
// edge in practice -- every hook-using test/example script in this repo
// initially forgot it, and the resulting bug is severe and silent (daughter
// cells silently stop getting update_phenotype/custom_cell_rule/
// contact_function calls at all, e.g. a standard-model O2-based hook goes
// from regulating the whole tumor to only the founder cells, letting later
// generations proliferate and avoid necrosis unchecked -- confirmed to
// roughly double a 5-day tumor's population and inflate its necrotic count
// ~10x in a real comparison against the equivalent C++ build). The scan is
// a plain O(cells) hashmap-lookup pass with no Python callbacks invoked, so
// it's safe and cheap to run unconditionally every step.
static void sync_cell_hooks_impl()
{
    for (Cell *pCell : *all_cells)
    {
        auto def_it = cell_definitions_by_type.find(pCell->type);
        if (def_it == cell_definitions_by_type.end())
            continue;
        Cell_Definition *pCD = def_it->second;

        if (pCell->functions.update_phenotype == python_update_phenotype_trampoline &&
            g_update_phenotype_by_cell.find(pCell) == g_update_phenotype_by_cell.end())
        {
            auto cb_it = g_update_phenotype_by_definition.find(pCD);
            if (cb_it != g_update_phenotype_by_definition.end())
                g_update_phenotype_by_cell[pCell] = cb_it->second;
        }
        if (pCell->functions.custom_cell_rule == python_custom_cell_rule_trampoline &&
            g_custom_cell_rule_by_cell.find(pCell) == g_custom_cell_rule_by_cell.end())
        {
            auto cb_it = g_custom_cell_rule_by_definition.find(pCD);
            if (cb_it != g_custom_cell_rule_by_definition.end())
                g_custom_cell_rule_by_cell[pCell] = cb_it->second;
        }
        if (pCell->functions.update_velocity == python_update_velocity_trampoline &&
            g_update_velocity_by_cell.find(pCell) == g_update_velocity_by_cell.end())
        {
            auto cb_it = g_update_velocity_by_definition.find(pCD);
            if (cb_it != g_update_velocity_by_definition.end())
                g_update_velocity_by_cell[pCell] = cb_it->second;
        }
        if (pCell->functions.volume_update_function == python_volume_update_function_trampoline &&
            g_volume_update_function_by_cell.find(pCell) == g_volume_update_function_by_cell.end())
        {
            auto cb_it = g_volume_update_function_by_definition.find(pCD);
            if (cb_it != g_volume_update_function_by_definition.end())
                g_volume_update_function_by_cell[pCell] = cb_it->second;
        }
        if (pCell->functions.update_migration_bias == python_update_migration_bias_trampoline &&
            g_update_migration_bias_by_cell.find(pCell) == g_update_migration_bias_by_cell.end())
        {
            auto cb_it = g_update_migration_bias_by_definition.find(pCD);
            if (cb_it != g_update_migration_bias_by_definition.end())
                g_update_migration_bias_by_cell[pCell] = cb_it->second;
        }
        if (pCell->functions.cell_division_function == python_cell_division_function_trampoline &&
            g_cell_division_function_by_cell.find(pCell) == g_cell_division_function_by_cell.end())
        {
            auto cb_it = g_cell_division_function_by_definition.find(pCD);
            if (cb_it != g_cell_division_function_by_definition.end())
                g_cell_division_function_by_cell[pCell] = cb_it->second;
        }
        if (pCell->functions.contact_function == python_contact_function_trampoline &&
            g_contact_function_by_cell.find(pCell) == g_contact_function_by_cell.end())
        {
            auto cb_it = g_contact_function_by_definition.find(pCD);
            if (cb_it != g_contact_function_by_definition.end())
                g_contact_function_by_cell[pCell] = cb_it->second;
        }
    }
}

PYBIND11_MODULE(physicellpy, m)
{
    m.doc() = "pybind11 bindings for PhysiCell, a physics-based multicellular "
              "simulator. Cell/CellDefinition/Phenotype and its sub-objects "
              "(Volume, Mechanics, Motility, Death, Secretion, CellInteractions, "
              "CellTransformations, CellIntegrity) implement the behavior "
              "grammar described in Johnson, Bergman, et al., 'Human "
              "interpretable grammar encodes multicellular systems biology "
              "models to democratize virtual cell laboratories' (Cell, Volume "
              "188) -- see doc/Cell_grammar_supp.pdf in the source repository "
              "for the full reference-parameter tables cited in these classes' "
              "docstrings. Start with initialize(), then create_cell()/"
              "setup_tissue() and run_simulation_step().";

    add_microenvironment_bindings(m);

    // ---------------------------------------------------------------
    // Custom_Cell_Data
    // Backed internally by parallel vectors of names/units/values so
    // the natural Python mapping is dict-like access by name.
    // ---------------------------------------------------------------
    py::class_<Custom_Cell_Data>(m, "CustomCellData")
        .def("__getitem__", [](Custom_Cell_Data &d, const std::string &name) {
            return d[name];   // Custom_Cell_Data already overloads operator[](string)
        }, "Value of the named custom variable -- the grammar's 'custom:X' signal "
           "(Cell_grammar_supp.pdf, List of signal terms)")
        .def("__setitem__", [](Custom_Cell_Data &d, const std::string &name, double v) {
            d[name] = v;
        }, "Set the named custom variable's value")
        .def("__contains__", [](Custom_Cell_Data &d, const std::string &name) {
            return d.find_variable_index(name) >= 0;
        }, "Whether a custom variable with this name is defined (supports Python's `in`)")
        .def("variables", [](Custom_Cell_Data &d) {
            std::vector<std::string> names;
            for (auto &var : d.variables) names.push_back(var.name);
            return names;
        }, "List the names of every custom variable defined on this cell/definition");

    // ---------------------------------------------------------------
    // Volume  (sub-object of Phenotype)
    // ---------------------------------------------------------------
    py::class_<Volume>(m, "Volume")
        .def_readwrite("total", &Volume::total,
             "Total cell volume (micron^3) -- the grammar's 'volume' signal "
             "(Cell_grammar_supp.pdf, List of signal terms)")
        .def_readwrite("nuclear", &Volume::nuclear, "Nuclear volume (micron^3)")
        .def_readwrite("cytoplasmic", &Volume::cytoplasmic, "Cytoplasmic volume (micron^3)")
        .def_readwrite("fluid_fraction", &Volume::fluid_fraction,
             "Fraction of total volume that is fluid (dimensionless, 0-1)")
        .def_readwrite("target_solid_cytoplasmic", &Volume::target_solid_cytoplasmic,
             "Target solid cytoplasmic volume (micron^3) the cell grows/shrinks toward")
        .def_readwrite("target_solid_nuclear", &Volume::target_solid_nuclear,
             "Target solid nuclear volume (micron^3) the cell grows/shrinks toward")
        .def_readwrite("cytoplasmic_biomass_change_rate", &Volume::cytoplasmic_biomass_change_rate,
             "Rate (1/min) the cytoplasmic solid volume relaxes toward its target")
        .def_readwrite("nuclear_biomass_change_rate", &Volume::nuclear_biomass_change_rate,
             "Rate (1/min) the nuclear solid volume relaxes toward its target")
        .def_readwrite("fluid_change_rate", &Volume::fluid_change_rate,
             "Rate (1/min) the fluid volume relaxes toward fluid_fraction * total -- "
             "independent of cytoplasmic_biomass_change_rate/nuclear_biomass_change_rate "
             "(those only govern the two SOLID components); a nonzero rate here alone is "
             "enough to keep growing total volume even with both of those zeroed.")
        .def("divide", &Volume::divide,
             "Halve every volume component -- called on both daughter cells at division")
        .def("multiply_by_ratio", &Volume::multiply_by_ratio,
             "Scale every volume component by a common factor");

    // ---------------------------------------------------------------
    // Geometry  (sub-object of Phenotype) -- cell radius etc., needed by
    // e.g. sample-project setup_tissue() logic that spaces cells by radius.
    // ---------------------------------------------------------------
    py::class_<Geometry>(m, "Geometry")
        .def_readwrite("radius", &Geometry::radius)
        .def_readwrite("nuclear_radius", &Geometry::nuclear_radius)
        .def_readwrite("surface_area", &Geometry::surface_area)
        .def_readwrite("polarity", &Geometry::polarity);

    // ---------------------------------------------------------------
    // Mechanics
    // ---------------------------------------------------------------
    py::class_<Mechanics>(m, "Mechanics")
        .def_readwrite("attachment_elastic_constant", &Mechanics::attachment_elastic_constant,
             "Spring constant (1/min) of the elastic pull between attached cells -- "
             "used by standard_elastic_contact_function()")
        .def_readwrite("cell_cell_adhesion_strength", &Mechanics::cell_cell_adhesion_strength,
             "Cell-cell adhesion coefficient alpha_i (micron/min) -- the grammar's "
             "'cell-cell adhesion' behavior; reference value 0.4 micron/min "
             "(Cell_grammar_supp.pdf, Cell-cell adhesion and repulsion terms)")
        .def_readwrite("cell_cell_repulsion_strength", &Mechanics::cell_cell_repulsion_strength,
             "Cell-cell repulsion coefficient beta_i (micron/min) -- the grammar's "
             "'cell-cell repulsion' behavior, resisting deformation/overlap; "
             "reference value 10 micron/min")
        .def_readwrite("relative_maximum_adhesion_distance", &Mechanics::relative_maximum_adhesion_distance,
             "Maximum adhesion interaction distance R_A,i / R_i, as a multiple of "
             "the cell's own radius -- the grammar's 'relative maximum adhesion "
             "distance' behavior; reference value 1.25 (sometimes increased to 1.5)")
        .def_readwrite("cell_BM_adhesion_strength", &Mechanics::cell_BM_adhesion_strength,
             "Cell-basement-membrane adhesion strength -- grammar symbol reserved "
             "for future reference models (Cell_grammar_supp.pdf, Other terms)")
        .def_readwrite("cell_BM_repulsion_strength", &Mechanics::cell_BM_repulsion_strength,
             "Cell-basement-membrane repulsion strength -- grammar symbol reserved "
             "for future reference models (Cell_grammar_supp.pdf, Other terms)");

    // ---------------------------------------------------------------
    // Motility
    // ---------------------------------------------------------------
    py::class_<Motility>(m, "Motility")
        .def_readwrite("is_motile", &Motility::is_motile,
             "Whether this cell moves at all (<motility><options><enabled> in the config)")
        .def_readwrite("persistence_time", &Motility::persistence_time,
             "Migration persistence time T_persist (min) -- mean time between "
             "re-randomizing the motility direction; reference value 5 min "
             "(Cell_grammar_supp.pdf, Migration terms)")
        .def_readwrite("migration_speed", &Motility::migration_speed,
             "Migration speed s (micron/min) -- the grammar's 'migration speed' "
             "behavior; reference value 1 micron/min")
        .def_readwrite("migration_bias", &Motility::migration_bias,
             "Migration bias b in [0,1] -- 0 is unbiased (Brownian) motion, 1 is "
             "fully directed along migration_bias_direction; reference value 0.5")
        .def_readwrite("migration_bias_direction", &Motility::migration_bias_direction,
             "Unit vector d_bias the cell's motility is biased toward (e.g. a "
             "chemotactic gradient direction)")
        .def_readwrite("chemotaxis_index", &Motility::chemotaxis_index,
             "Index of the substrate whose gradient standard chemotaxis follows "
             "(<motility><options><chemotaxis><substrate>)")
        .def_readwrite("chemotaxis_direction", &Motility::chemotaxis_direction,
             "+1 to move up the chemotaxis substrate's gradient, -1 to move down it");

    // ---------------------------------------------------------------
    // Death (very stripped-down -- Death actually holds a vector of
    // Death_Parameters keyed by model; expose the common queries only)
    //
    // NOTE: `dead` is a plain public bool with no getter/setter logic in
    // the real class, so it's fine to expose read/write directly. Worth
    // knowing, though: trigger_death() does more than flip this flag --
    // it also swaps in the death model's Cycle_Model and sets
    // current_death_model_index. Setting `.dead = False` on a cell that
    // was killed via trigger_death() undoes the flag but NOT that other
    // bookkeeping, so it won't cleanly "revive" a cell the way you might
    // expect. Safe for setting up initial state (e.g. before any death
    // model has fired); less safe for reversing an actual death event.
    // ---------------------------------------------------------------
    py::class_<Death>(m, "Death")
        .def("check_for_death", &Death::check_for_death,
             "Stochastically test every registered death model's rate (e.g. "
             "apoptosis d_A, necrosis d_N -- Cell_grammar_supp.pdf, Death terms) "
             "against dt and trigger one if it fires; returns True if this call "
             "triggered a death")
        .def("trigger_death", &Death::trigger_death,
             "Force this cell into the given death model index immediately "
             "(bypassing the stochastic rate check); see the note above on why "
             "this doesn't cleanly reverse")
        .def_readwrite("dead", &Death::dead,
             "Whether the cell is dead -- the grammar's 'dead' signal. Also see "
             "the 'apoptotic'/'necrotic' signals for which death model fired");

    // ---------------------------------------------------------------
    // Secretion -- per-substrate secretion/uptake/saturation/export rates.
    // Verified against core/PhysiCell_phenotype.h directly (grep the
    // actual class before trusting any field list, including this one --
    // it has changed shape across releases). The class already ships its
    // own name-based accessors (secretion_rate(name), uptake_rate(name),
    // etc.), so we bind those directly instead of re-deriving the lookup
    // via Microenvironment::find_density_index as an earlier draft did.
    // ---------------------------------------------------------------
    py::class_<Secretion>(m, "Secretion")
        .def_readwrite("secretion_rates", &Secretion::secretion_rates,
             "Per-substrate secretion rates S_i (1/min), indexed like the "
             "microenvironment's substrates -- the grammar's 'X secretion' "
             "behavior; 0 by default, 10 min^-1 recommended for secreting cells "
             "(Cell_grammar_supp.pdf, Secretion, uptake, and export terms)")
        .def_readwrite("uptake_rates", &Secretion::uptake_rates,
             "Per-substrate uptake (consumption) rates U_i (1/min) -- the "
             "grammar's 'X uptake' behavior; 0 by default")
        .def_readwrite("saturation_densities", &Secretion::saturation_densities,
             "Per-substrate secretion target densities rho*_i -- secretion slows "
             "as the local concentration approaches this value; the grammar's "
             "'X secretion target' behavior")
        .def_readwrite("net_export_rates", &Secretion::net_export_rates,
             "Per-substrate net export rates E_i (substrate/cell/min), for bulk "
             "export independent of the secretion/uptake reaction-diffusion form "
             "-- the grammar's 'X export' behavior; 0 by default")
        // Secretion::advance's real signature takes Basic_Agent* (Cell's
        // base class), not Cell* -- Basic_Agent isn't registered as a
        // pybind class of its own (see the Cell binding's own comment on
        // this), so pybind11 can't find a caster from a Python Cell to a
        // Basic_Agent argument if bound directly via &Secretion::advance.
        // A lambda taking Cell& sidesteps that: the &c -> Basic_Agent*
        // conversion happens in C++ (valid, since Cell publicly derives
        // from Basic_Agent), never crossing back through pybind's type
        // system.
        .def("advance", [](Secretion &s, Cell &c, Phenotype &phenotype, double dt) {
            s.advance(&c, phenotype, dt);
        }, py::arg("cell"), py::arg("phenotype"), py::arg("dt"),
           "Advance secretion/uptake for one cell by dt against its local voxel")
        .def("set_all_secretion_to_zero", &Secretion::set_all_secretion_to_zero,
             "Zero out secretion_rates for every substrate")
        .def("set_all_uptake_to_zero", &Secretion::set_all_uptake_to_zero,
             "Zero out uptake_rates for every substrate")
        .def("scale_all_secretion_by_factor", &Secretion::scale_all_secretion_by_factor,
             "Multiply every substrate's secretion_rate by a common factor")
        .def("scale_all_uptake_by_factor", &Secretion::scale_all_uptake_by_factor,
             "Multiply every substrate's uptake_rate by a common factor")
        // built-in name-based accessors -- these return double&, so
        // exposing get/set pairs is simpler than binding the reference directly
        .def("secretion_rate", [](Secretion &s, const std::string &name) { return s.secretion_rate(name); },
             "Secretion rate for the named substrate (1/min)")
        .def("set_secretion_rate", [](Secretion &s, const std::string &name, double v) { s.secretion_rate(name) = v; },
             "Set the secretion rate for the named substrate (1/min)")
        .def("uptake_rate", [](Secretion &s, const std::string &name) { return s.uptake_rate(name); },
             "Uptake (consumption) rate for the named substrate (1/min)")
        .def("set_uptake_rate", [](Secretion &s, const std::string &name, double v) { s.uptake_rate(name) = v; },
             "Set the uptake rate for the named substrate (1/min)")
        .def("saturation_density", [](Secretion &s, const std::string &name) { return s.saturation_density(name); },
             "Secretion target density for the named substrate")
        .def("net_export_rate", [](Secretion &s, const std::string &name) { return s.net_export_rate(name); },
             "Net export rate for the named substrate (substrate/cell/min)");

    // ---------------------------------------------------------------
    // Cell_Interactions -- phagocytosis, attack, fusion, immunogenicity.
    // NOTE: the old single `dead_phagocytosis_rate` field is GONE as of
    // the 1.14.x line -- it's split into apoptotic_phagocytosis_rate,
    // necrotic_phagocytosis_rate, and other_dead_phagocytosis_rate. Damage
    // also moved out of here entirely into the separate Cell_Integrity
    // class (see below). Both changes are exactly the kind of thing that
    // breaks a hardcoded binding across PhysiCell versions -- if this
    // fails to compile again, grep core/PhysiCell_phenotype.h before
    // guessing at field names.
    // ---------------------------------------------------------------
    py::class_<Cell_Interactions>(m, "CellInteractions")
        .def_readwrite("apoptotic_phagocytosis_rate", &Cell_Interactions::apoptotic_phagocytosis_rate,
             "Rate r_PA,i (1/min) of phagocytosing apoptotic cells in contact -- "
             "the grammar's 'phagocytose apoptotic cell' behavior; reference "
             "value 0.1 min^-1 (Cell_grammar_supp.pdf, Key cell-cell interaction terms)")
        .def_readwrite("necrotic_phagocytosis_rate", &Cell_Interactions::necrotic_phagocytosis_rate,
             "Rate r_PN,i (1/min) of phagocytosing necrotic cells in contact -- "
             "the grammar's 'phagocytose necrotic cell' behavior; reference "
             "value 0.017 min^-1")
        .def_readwrite("other_dead_phagocytosis_rate", &Cell_Interactions::other_dead_phagocytosis_rate,
             "Rate r_PO,i (1/min) of phagocytosing cells dead from any other "
             "model -- the grammar's 'phagocytose other dead cell' behavior; "
             "reference value 0.1 min^-1")
        .def_readwrite("live_phagocytosis_rates", &Cell_Interactions::live_phagocytosis_rates,
             "Per-type rates r_PL,ij (1/min) of phagocytosing live cells of type "
             "j -- the grammar's 'phagocytose X' behavior; 0 by default")
        .def_readwrite("attack_rates", &Cell_Interactions::attack_rates,
             "Per-type rates r_A,ij (1/min) of initiating a cytotoxic attack on "
             "live cells of type j -- the grammar's 'attack X' behavior; 0 by "
             "default, 0.1 min^-1 recommended for cytotoxic T cells")
        .def_readwrite("immunogenicities", &Cell_Interactions::immunogenicities,
             "Per-type immunogenicity g_A,ij of this cell to an attacking cell of "
             "type j -- the grammar's 'immunogenicity to X' behavior; 1 by default")
        .def_readwrite("attack_damage_rate", &Cell_Interactions::attack_damage_rate,
             "Damage inflicted per minute of attack, r_AD -- reference value "
             "1 min^-1 (dimensionless damage tracks total attack time 1:1)")
        .def_readwrite("total_damage_delivered", &Cell_Interactions::total_damage_delivered,
             "Cumulative damage this (attacking) cell has delivered -- the "
             "grammar's 'damage delivered' signal")
        .def_readwrite("attack_duration", &Cell_Interactions::attack_duration,
             "Mean attack duration T_attack (min) before the attack ends; "
             "reference value 15 min for cytotoxic T cells; 0 by default")
        .def_readwrite("fusion_rates", &Cell_Interactions::fusion_rates,
             "Per-type rates r_F,ij (1/min) of fusing with a contacted cell of "
             "type j -- the grammar's 'fuse to X' behavior; 0 by default, "
             "0.03 min^-1 recommended for epithelial fusion")
        .def_property_readonly("attack_target", [](Cell_Interactions &ci) { return ci.pAttackTarget; },
             py::return_value_policy::reference,
             "The Cell this cell is currently attacking, or None")
        // built-in name-based accessors
        .def("live_phagocytosis_rate", [](Cell_Interactions &ci, const std::string &t) { return ci.live_phagocytosis_rate(t); },
             "Rate of phagocytosing live cells of the named type (1/min)")
        .def("attack_rate", [](Cell_Interactions &ci, const std::string &t) { return ci.attack_rate(t); },
             "Rate of attacking live cells of the named type (1/min)")
        .def("set_attack_rate", [](Cell_Interactions &ci, const std::string &t, double v) { ci.attack_rate(t) = v; },
             "Set the rate of attacking live cells of the named type (1/min)")
        .def("fusion_rate", [](Cell_Interactions &ci, const std::string &t) { return ci.fusion_rate(t); },
             "Rate of fusing with contacted cells of the named type (1/min)")
        .def("immunogenicity", [](Cell_Interactions &ci, const std::string &t) { return ci.immunogenicity(t); },
             "This cell's immunogenicity to an attacking cell of the named type");

    // ---------------------------------------------------------------
    // Cell_Transformations -- spontaneous type-change rates.
    // ---------------------------------------------------------------
    py::class_<Cell_Transformations>(m, "CellTransformations")
        .def_readwrite("transformation_rates", &Cell_Transformations::transformation_rates,
             "Per-type spontaneous transformation rates r_T,ij (1/min) -- the "
             "grammar's 'transform to X' behavior (differentiation, "
             "transdifferentiation, mutation); 0 by default for every type "
             "(Cell_grammar_supp.pdf, Cell Transition or Transformation)")
        .def("transformation_rate", [](Cell_Transformations &ct, const std::string &t) { return ct.transformation_rate(t); },
             "Transformation rate to the named cell type (1/min)")
        .def("set_transformation_rate", [](Cell_Transformations &ct, const std::string &t, double v) { ct.transformation_rate(t) = v; },
             "Set the transformation rate to the named cell type (1/min)");

    // ---------------------------------------------------------------
    // Cell_Integrity -- damage tracking, split out from Cell_State/
    // Cell_Interactions as of the 1.14.x release line.
    // ---------------------------------------------------------------
    py::class_<Cell_Integrity>(m, "CellIntegrity")
        .def_readwrite("damage", &Cell_Integrity::damage,
             "Accumulated (dimensionless) non-effector-attack damage -- the "
             "grammar's 'damage' signal, tracking e.g. cytotoxic drug/toxin "
             "exposure independent of effector-attack damage "
             "(Cell_grammar_supp.pdf, Cell Integrity)")
        .def_readwrite("damage_rate", &Cell_Integrity::damage_rate,
             "Rate r_damage (1/min) damage accumulates -- the grammar's 'damage "
             "rate' behavior; 0 by default, 1 min^-1 recommended when modeling "
             "damage")
        .def_readwrite("damage_repair_rate", &Cell_Integrity::damage_repair_rate,
             "Exponential repair rate r_repair (1/min) damage decays at -- the "
             "grammar's 'damage repair rate' behavior; 0 by default, 0.012 "
             "min^-1 recommended for recovery from sublethal T cell attack");

    // ---------------------------------------------------------------
    // Phenotype -- the aggregate struct.
    // NOTE: Custom_Cell_Data is NOT a Phenotype member -- it lives
    // directly on Cell and on Cell_Definition instead (see grep below).
    // An earlier draft of this binding incorrectly assumed it was nested
    // in Phenotype; verified against the real header this time:
    //   grep -n "^class Phenotype" -A 30 core/PhysiCell_phenotype.h
    // ---------------------------------------------------------------
    py::class_<Phenotype>(m, "Phenotype")
        .def_readwrite("volume", &Phenotype::volume, "This cell's Volume sub-object")
        .def_readwrite("geometry", &Phenotype::geometry, "This cell's Geometry sub-object (radius, etc.)")
        .def_readwrite("mechanics", &Phenotype::mechanics,
             "This cell's Mechanics sub-object -- cell-cell adhesion/repulsion")
        .def_readwrite("motility", &Phenotype::motility,
             "This cell's Motility sub-object -- migration speed/bias/persistence")
        .def_readwrite("death", &Phenotype::death, "This cell's Death sub-object -- apoptosis/necrosis state")
        .def_readwrite("secretion", &Phenotype::secretion,
             "This cell's Secretion sub-object -- per-substrate secretion/uptake/export")
        .def_readwrite("cell_integrity", &Phenotype::cell_integrity,
             "This cell's CellIntegrity sub-object -- accumulated damage/repair")
        .def_readwrite("cell_interactions", &Phenotype::cell_interactions,
             "This cell's CellInteractions sub-object -- phagocytosis/attack/fusion")
        .def_readwrite("cell_transformations", &Phenotype::cell_transformations,
             "This cell's CellTransformations sub-object -- spontaneous type-change rates")
        .def_readwrite("flagged_for_division", &Phenotype::flagged_for_division,
             "Set True to mark this cell for division at the next mechanics update")
        .def_readwrite("flagged_for_removal", &Phenotype::flagged_for_removal,
             "Set True to mark this cell for removal at the next mechanics update");

    // ---------------------------------------------------------------
    // Cell_Parameters -- the O2-response thresholds used by PhysiCell's
    // standard O2-based model (update_cell_and_death_parameters_O2_based).
    // Every sample project that uses that standard model sets these in its
    // own create_cell_types() (e.g. heterogeneity's custom.cpp:
    // pCD->parameters.o2_proliferation_saturation = 38; pCD->parameters.o2_reference = 38;),
    // which is model-specific code this module never runs on your behalf
    // (see the comment above initialize()). Without setting these from
    // Python too, cells silently keep PhysiCell's generic defaults
    // (o2_proliferation_saturation = 160, o2_reference = 160 -- calibrated
    // for normoxic 21% O2 -- see Cell_Parameters::Cell_Parameters() in
    // PhysiCell_cell.cpp) instead of a project's actual reference O2 level,
    // which silently starves proliferation if the config's real O2 sits
    // well below 160 (confirmed: heterogeneity's cells run at ~38 initial
    // O2 and never divide fast enough to outpace background death without
    // this override, causing net population decline instead of growth).
    // pReference_live_phenotype is intentionally NOT exposed here -- it's
    // an internal cached pointer PhysiCell itself manages at cell-type
    // registration time, not something Python code should reassign.
    // ---------------------------------------------------------------
    py::class_<Cell_Parameters>(m, "CellParameters")
        .def_readwrite("o2_hypoxic_threshold", &Cell_Parameters::o2_hypoxic_threshold)
        .def_readwrite("o2_hypoxic_response", &Cell_Parameters::o2_hypoxic_response)
        .def_readwrite("o2_hypoxic_saturation", &Cell_Parameters::o2_hypoxic_saturation)
        .def_readwrite("o2_proliferation_saturation", &Cell_Parameters::o2_proliferation_saturation)
        .def_readwrite("o2_proliferation_threshold", &Cell_Parameters::o2_proliferation_threshold)
        .def_readwrite("o2_reference", &Cell_Parameters::o2_reference)
        .def_readwrite("o2_necrosis_threshold", &Cell_Parameters::o2_necrosis_threshold)
        .def_readwrite("o2_necrosis_max", &Cell_Parameters::o2_necrosis_max)
        .def_readwrite("max_necrosis_rate", &Cell_Parameters::max_necrosis_rate)
        .def_readwrite("necrosis_type", &Cell_Parameters::necrosis_type);

    // ---------------------------------------------------------------
    // Cell_Definition -- template used at cell creation time.
    //
    // In practice you almost never build one from a bare default
    // constructor: PhysiCell's own workflow is to copy the global
    // `cell_defaults` (populated from the XML config's mechanics/volume/
    // etc. before any user code runs) and modify the copy, then register
    // it under a new name. A freshly default-constructed Cell_Definition
    // has its own internal defaults but isn't tied to your config's
    // substrates the way cell_defaults is -- so cell_defaults is exposed
    // below as the recommended starting point.
    //
    // Held with py::nodelete, same reasoning as Cell: both constructors
    // do `cell_definitions_by_index.push_back(this)`, so every
    // Cell_Definition you construct from Python is already a raw pointer
    // living inside a global PhysiCell registry. If Python's refcounting
    // were allowed to delete it, that registry (and cell_definitions_by_name
    // after register_cell_definition() below) would hold a dangling
    // pointer -- a crash waiting to happen the next time anything looks
    // the type up by name or index.
    // ---------------------------------------------------------------
    py::class_<Cell_Definition, std::unique_ptr<Cell_Definition, py::nodelete>>(m, "CellDefinition")
        .def(py::init<>())
        .def(py::init<Cell_Definition&>())  // copy constructor: pc.CellDefinition(pc.cell_defaults)
        .def_readwrite("name", &Cell_Definition::name,
             "This cell type's name, e.g. 'macrophage' -- how it's referred to "
             "in rules/config files and by find_cell_definition()")
        .def_readwrite("type", &Cell_Definition::type,
             "This cell type's integer index (must be unique; see register_cell_definition())")
        .def_readwrite("phenotype", &Cell_Definition::phenotype,
             "The template Phenotype every new create_cell() call against this "
             "definition copies its starting values from")
        .def_readwrite("parameters", &Cell_Definition::parameters,
             "This cell type's CellParameters (O2-response thresholds for the "
             "standard O2-based phenotype model)")
        .def_readonly("custom_data", &Cell_Definition::custom_data,
             "This cell type's default CustomCellData -- copied onto every new "
             "cell created from this definition")
        // ---------------------------------------------------------------
        // Python-callable phenotype hooks -- see the trampoline comment
        // above PYBIND11_MODULE for the GIL/reference-semantics reasoning.
        // Setting these here affects every create_cell() call against this
        // definition from now on (create_cell() propagates the callback to
        // each new Cell), matching how a real Cell_Definition's raw
        // function pointers already get copied into every cell created
        // from it.
        // ---------------------------------------------------------------
        .def("set_update_phenotype", [](Cell_Definition &cd, py::function f) {
            g_update_phenotype_by_definition[&cd] = f;
            cd.functions.update_phenotype = python_update_phenotype_trampoline;
        }, "Register a Python callable update_phenotype(cell, phenotype, dt) hook, "
           "applied to every future create_cell() call against this definition.")
        .def("clear_update_phenotype", [](Cell_Definition &cd) {
            g_update_phenotype_by_definition.erase(&cd);
            cd.functions.update_phenotype = NULL;
        }, "Unregister the update_phenotype hook set by set_update_phenotype()")
        .def("set_custom_cell_rule", [](Cell_Definition &cd, py::function f) {
            g_custom_cell_rule_by_definition[&cd] = f;
            cd.functions.custom_cell_rule = python_custom_cell_rule_trampoline;
        }, "Register a Python callable custom_cell_rule(cell, phenotype, dt) hook, "
           "applied to every future create_cell() call against this definition.")
        .def("clear_custom_cell_rule", [](Cell_Definition &cd) {
            g_custom_cell_rule_by_definition.erase(&cd);
            cd.functions.custom_cell_rule = NULL;
        }, "Unregister the custom_cell_rule hook set by set_custom_cell_rule()")
        .def("set_update_velocity", [](Cell_Definition &cd, py::function f) {
            g_update_velocity_by_definition[&cd] = f;
            cd.functions.update_velocity = python_update_velocity_trampoline;
        }, "Register a Python callable update_velocity(cell, phenotype, dt) hook, replacing "
           "the standard adhesion/repulsion/motility velocity update, applied to every future "
           "create_cell() call against this definition.")
        .def("clear_update_velocity", [](Cell_Definition &cd) {
            g_update_velocity_by_definition.erase(&cd);
            cd.functions.update_velocity = NULL;
        }, "Unregister the update_velocity hook set by set_update_velocity()")
        .def("set_volume_update_function", [](Cell_Definition &cd, py::function f) {
            g_volume_update_function_by_definition[&cd] = f;
            cd.functions.volume_update_function = python_volume_update_function_trampoline;
        }, "Register a Python callable volume_update_function(cell, phenotype, dt) hook, "
           "replacing the standard volume-growth model, applied to every future "
           "create_cell() call against this definition.")
        .def("clear_volume_update_function", [](Cell_Definition &cd) {
            g_volume_update_function_by_definition.erase(&cd);
            cd.functions.volume_update_function = NULL;
        }, "Unregister the volume_update_function hook set by set_volume_update_function()")
        .def("set_update_migration_bias", [](Cell_Definition &cd, py::function f) {
            g_update_migration_bias_by_definition[&cd] = f;
            cd.functions.update_migration_bias = python_update_migration_bias_trampoline;
        }, "Register a Python callable update_migration_bias(cell, phenotype, dt) hook, "
           "applied to every future create_cell() call against this definition.")
        .def("clear_update_migration_bias", [](Cell_Definition &cd) {
            g_update_migration_bias_by_definition.erase(&cd);
            cd.functions.update_migration_bias = NULL;
        }, "Unregister the update_migration_bias hook set by set_update_migration_bias()")
        .def("set_cell_division_function", [](Cell_Definition &cd, py::function f) {
            g_cell_division_function_by_definition[&cd] = f;
            cd.functions.cell_division_function = python_cell_division_function_trampoline;
        }, "Register a Python callable cell_division_function(parent_cell, child_cell) hook, "
           "called once at the end of every division against every cell created from this "
           "definition (the child has already been fully created, positioned, and had its "
           "phenotype copied from the parent by the time this runs).")
        .def("clear_cell_division_function", [](Cell_Definition &cd) {
            g_cell_division_function_by_definition.erase(&cd);
            cd.functions.cell_division_function = NULL;
        }, "Unregister the cell_division_function hook set by set_cell_division_function()")
        .def("set_contact_function", [](Cell_Definition &cd, py::function f) {
            g_contact_function_by_definition[&cd] = f;
            cd.functions.contact_function = python_contact_function_trampoline;
        }, "Register a Python callable contact_function(cell, phenotype, other_cell, "
           "other_phenotype, dt) hook, called for each spring-attached neighbor. "
           "Applied to every future create_cell() call against this definition.")
        .def("clear_contact_function", [](Cell_Definition &cd) {
            g_contact_function_by_definition.erase(&cd);
            cd.functions.contact_function = NULL;
        }, "Unregister the contact_function hook set by set_contact_function()");

    // The global template every sample project actually starts from.
    // Exposed as a module-level attribute so Python can do:
    //   my_type = pc.CellDefinition(pc.cell_defaults)
    //   my_type.name = "tumor_cell"
    m.attr("cell_defaults") = py::cast(&cell_defaults, py::return_value_policy::reference);

    // ---------------------------------------------------------------
    // Cell_State -- attachments, neighbors, orientation, pressure.
    // Always accessed through Cell::state (bound below with
    // return_value_policy::reference_internal, pybind11's default for
    // def_readonly on a class-typed field), never constructed directly
    // from Python. The four std::vector<Cell*> fields return fresh
    // Python lists of Cell handles on each access (same zero-copy-of-
    // pointers, copy-of-container approach as all_cells()/
    // cells_in_my_container() above) -- mutate attachments via
    // attach_cells()/detach_cells(), not the list in place.
    // ---------------------------------------------------------------
    py::class_<Cell_State>(m, "CellState")
        .def_property_readonly("attached_cells",
            [](Cell_State &s) -> std::vector<Cell*>& { return s.attached_cells; },
            py::return_value_policy::reference,
            "Cells generically attached to this cell -- see attach_cells()/detach_cells()")
        .def_property_readonly("spring_attachments",
            [](Cell_State &s) -> std::vector<Cell*>& { return s.spring_attachments; },
            py::return_value_policy::reference,
            "Cells attached to this cell via spring links (attach_cells_as_spring())")
        .def_property_readonly("attacked_by",
            [](Cell_State &s) -> std::vector<Cell*>& { return s.attacked_by; },
            py::return_value_policy::reference,
            "Cells currently attacking this cell -- reverse of "
            "phenotype.cell_interactions' attack target")
        .def_property_readonly("neighbors",
            [](Cell_State &s) -> std::vector<Cell*>& { return s.neighbors; },
            py::return_value_policy::reference,
            "Cells currently within mechanical interaction range of this cell")
        .def_readwrite("orientation", &Cell_State::orientation,
             "Unit vector describing this cell/fibre's orientation (used by "
             "PhysiMeSS fibres; generally unused for ordinary cells)")
        .def_readwrite("simple_pressure", &Cell_State::simple_pressure,
             "Nondimensionalized mechanical pressure acting on the cell -- the "
             "grammar's 'pressure' signal (Cell_grammar_supp.pdf)")
        .def("number_of_attached_cells", &Cell_State::number_of_attached_cells,
             "Number of cells in attached_cells")
        .def_readwrite("number_of_nuclei", &Cell_State::number_of_nuclei,
             "Number of nuclei this agent currently has (>1 after cell fusion)")
        .def_readwrite("total_attack_time", &Cell_State::total_attack_time,
             "Cumulative time this cell has spent attacking another cell")
        .def_readwrite("contact_with_basement_membrane", &Cell_State::contact_with_basement_membrane,
             "Whether this cell is in contact with the basement membrane "
             "(not yet implemented upstream in PhysiCell)");

    // ---------------------------------------------------------------
    // Cell -- the big one.
    // Held with py::nodelete: Python must never own/destroy a Cell; it is
    // owned by the simulation's cell container. Expose position/velocity
    // as read/write via the underlying Basic_Agent accessors, and route
    // creation/removal through PhysiCell's own factory functions instead
    // of Cell's constructor/destructor.
    // ---------------------------------------------------------------
    py::class_<Cell, std::unique_ptr<Cell, py::nodelete>>(m, "Cell")
        .def_property_readonly("ID", [](Cell &c) { return c.ID; },
             "This cell's unique integer ID, assigned at creation")
        .def_property("position",
            [](Cell &c) { return c.position; },
            [](Cell &c, std::vector<double> pos) { c.assign_position(pos[0], pos[1], pos[2]); },
            "[x, y, z] position (micron). Setting this re-indexes the cell into "
            "the correct mechanics voxel, unlike writing c.position[i] in place.")
        .def_property("velocity",
            [](Cell &c) { return c.velocity; },
            [](Cell &c, std::vector<double> vel) { c.velocity = vel; },
            "Current [vx, vy, vz] velocity (micron/min). Normally set by the "
            "adhesion/repulsion/motility mechanics update each step; settable "
            "directly for a custom update_velocity() hook (see set_update_velocity) "
            "or before calling update_position(dt) to move the cell explicitly.")
        .def_readonly("state", &Cell::state,
             "This cell's CellState -- attachments, neighbors, orientation, pressure")
        .def_readwrite("phenotype", &Cell::phenotype, "This cell's live Phenotype")
        .def_readwrite("parameters", &Cell::parameters,
             "This cell's CellParameters (O2-response thresholds)")
        .def_readwrite("custom_data", &Cell::custom_data,
             "This cell's CustomCellData -- the grammar's 'custom:X' signals")
        .def_readwrite("type", &Cell::type, "This cell's integer type index")
        .def_readwrite("type_name", &Cell::type_name,
             "This cell's type name -- used by the 'contact with Y' family of signals")
        .def("is_out_of_domain", [](Cell &c) { return c.is_out_of_domain; },
             "Whether the cell has moved outside the simulation domain")
        .def_readwrite("is_movable", &Cell::is_movable,
             "Whether mechanics updates this cell's position/velocity at all. "
             "Set False to pin a cell in place (e.g. after ingestion/fusion); "
             "new cells inherit this from their CellDefinition at creation.")
        .def("flag_for_removal", &Cell::flag_for_removal,
             "Mark this cell for removal at the next mechanics update")
        .def("flag_for_division", &Cell::flag_for_division,
             "Mark this cell for division at the next mechanics update")
        .def("update_position", [](Cell &c, double dt) { c.update_position(dt); },
             "Integrate position forward by dt using the cell's current velocity")
        .def("set_total_volume", &Cell::set_total_volume,
             "Set phenotype.volume.total, splitting the new value proportionally "
             "across nuclear/cytoplasmic/fluid components")
        .def("remove_all_attached_cells", &Cell::remove_all_attached_cells,
             "Detach this cell from every cell currently attached to it")
        .def("cells_in_my_container", [](Cell &c) -> std::vector<Cell*>& { return c.cells_in_my_container(); },
             py::return_value_policy::reference,
             "List of cells sharing this cell's current mechanics voxel")
        // Cell inherits this from Basic_Agent (BioFVM_basic_agent.h) rather
        // than declaring its own override -- bindable directly via the
        // base-class member pointer since Cell publicly derives from it,
        // with no need to register Basic_Agent as a pybind class of its
        // own. Must be called after any change to a cell's volume or
        // secretion/uptake rates, per that header's own comment.
        .def("set_internal_uptake_constants", &Basic_Agent::set_internal_uptake_constants,
             "Recompute internal secretion/uptake constants from the cell's current "
             "volume and rates. Call this after changing phenotype.volume or "
             "phenotype.secretion's rates, with the same dt as your diffusion step.")
        .def("nearest_density_vector", [](Cell &c) -> py::array_t<double> {
            // Cell inherits Basic_Agent::nearest_density_vector(), which
            // returns the density_vector() of the voxel the cell currently
            // occupies -- same zero-copy technique as Microenvironment's
            // density_vector_view() above, just reached via the cell.
            std::vector<double> &vec = c.nearest_density_vector();
            py::capsule keep_alive(&c, [](void *) {});
            return py::array_t<double>({ (py::ssize_t) vec.size() }, { sizeof(double) },
                                        vec.data(), keep_alive);
        }, "Zero-copy view of the local substrate concentrations at this cell's voxel")
        .def("nearest_gradient", [](Cell &c, int substrate_index) {
            return std::vector<double>(c.nearest_gradient(substrate_index));
        }, py::arg("substrate_index"),
           "[gx, gy, gz] gradient of the given substrate at this cell's voxel (a copy). "
           "Requires <calculate_gradients> in the config.")
        .def("nearby_interacting_cells", [](Cell &c) {
            return c.nearby_interacting_cells();
        }, py::return_value_policy::reference,
           "Cells within interaction distance of this cell (PhysiCell's "
           "Cell::nearby_interacting_cells(), a superset-style query over the "
           "mechanics voxels -- not the same list as state.neighbors)")
        .def("__repr__", [](Cell &c) {
            return "<Cell ID=" + std::to_string(c.ID) + " type='" + c.type_name + "'>";
        })
        // ---------------------------------------------------------------
        // Per-cell overrides of the same Python-callable hooks CellDefinition
        // exposes above -- takes effect for just this one cell instance,
        // same as directly assigning a different raw function pointer onto
        // one Cell's .functions would in C++.
        // ---------------------------------------------------------------
        .def("set_update_phenotype", [](Cell &c, py::function f) {
            g_update_phenotype_by_cell[&c] = f;
            c.functions.update_phenotype = python_update_phenotype_trampoline;
        }, "Register a Python callable update_phenotype(cell, phenotype, dt) hook "
           "for this cell only.")
        .def("clear_update_phenotype", [](Cell &c) {
            g_update_phenotype_by_cell.erase(&c);
            c.functions.update_phenotype = NULL;
        }, "Unregister the per-cell update_phenotype hook set by set_update_phenotype()")
        .def("set_custom_cell_rule", [](Cell &c, py::function f) {
            g_custom_cell_rule_by_cell[&c] = f;
            c.functions.custom_cell_rule = python_custom_cell_rule_trampoline;
        }, "Register a Python callable custom_cell_rule(cell, phenotype, dt) hook "
           "for this cell only.")
        .def("clear_custom_cell_rule", [](Cell &c) {
            g_custom_cell_rule_by_cell.erase(&c);
            c.functions.custom_cell_rule = NULL;
        }, "Unregister the per-cell custom_cell_rule hook set by set_custom_cell_rule()")
        .def("set_update_velocity", [](Cell &c, py::function f) {
            g_update_velocity_by_cell[&c] = f;
            c.functions.update_velocity = python_update_velocity_trampoline;
        }, "Register a Python callable update_velocity(cell, phenotype, dt) hook, replacing "
           "the standard adhesion/repulsion/motility velocity update, for this cell only.")
        .def("clear_update_velocity", [](Cell &c) {
            g_update_velocity_by_cell.erase(&c);
            c.functions.update_velocity = NULL;
        }, "Unregister the per-cell update_velocity hook set by set_update_velocity()")
        .def("set_volume_update_function", [](Cell &c, py::function f) {
            g_volume_update_function_by_cell[&c] = f;
            c.functions.volume_update_function = python_volume_update_function_trampoline;
        }, "Register a Python callable volume_update_function(cell, phenotype, dt) hook, "
           "replacing the standard volume-growth model, for this cell only.")
        .def("clear_volume_update_function", [](Cell &c) {
            g_volume_update_function_by_cell.erase(&c);
            c.functions.volume_update_function = NULL;
        }, "Unregister the per-cell volume_update_function hook set by set_volume_update_function()")
        .def("set_update_migration_bias", [](Cell &c, py::function f) {
            g_update_migration_bias_by_cell[&c] = f;
            c.functions.update_migration_bias = python_update_migration_bias_trampoline;
        }, "Register a Python callable update_migration_bias(cell, phenotype, dt) hook "
           "for this cell only.")
        .def("clear_update_migration_bias", [](Cell &c) {
            g_update_migration_bias_by_cell.erase(&c);
            c.functions.update_migration_bias = NULL;
        }, "Unregister the per-cell update_migration_bias hook set by set_update_migration_bias()")
        .def("set_cell_division_function", [](Cell &c, py::function f) {
            g_cell_division_function_by_cell[&c] = f;
            c.functions.cell_division_function = python_cell_division_function_trampoline;
        }, "Register a Python callable cell_division_function(parent_cell, child_cell) hook, "
           "called once at the end of this cell's division (the child has already been "
           "fully created, positioned, and had its phenotype copied from the parent by the "
           "time this runs), for this cell only.")
        .def("clear_cell_division_function", [](Cell &c) {
            g_cell_division_function_by_cell.erase(&c);
            c.functions.cell_division_function = NULL;
        }, "Unregister the per-cell cell_division_function hook set by set_cell_division_function()")
        .def("set_contact_function", [](Cell &c, py::function f) {
            g_contact_function_by_cell[&c] = f;
            c.functions.contact_function = python_contact_function_trampoline;
        }, "Register a Python callable contact_function(cell, phenotype, other_cell, "
           "other_phenotype, dt) hook for this cell only.")
        .def("clear_contact_function", [](Cell &c) {
            g_contact_function_by_cell.erase(&c);
            c.functions.contact_function = NULL;
        }, "Unregister the per-cell contact_function hook set by set_contact_function()");

    // ---------------------------------------------------------------
    // Module-level free functions: creation/deletion/global registry.
    // These wrap the actual PhysiCell API functions rather than exposing
    // Cell's raw constructor, so Cell_Container bookkeeping stays correct.
    // ---------------------------------------------------------------
    // ---------------------------------------------------------------
    // initialize(config_path) -- runs PhysiCell's real startup sequence.
    //
    // This is assembled by reading sample_projects/template/main.cpp AND
    // custom_modules/custom.cpp's create_cell_types() directly rather than
    // guessing: a standard PhysiCell run does (in order)
    //   1. load_PhysiCell_config_file(path)     -- parses XML, populates
    //      PhysiCell_settings, calls setup_microenvironment_from_XML()
    //      internally (registers substrates/domain options), and reads
    //      <user_parameters> into the global `parameters` object
    //   2. omp_set_num_threads(...)             -- from the parsed config
    //   3. initialize_microenvironment()        -- BioFVM: actually
    //      builds the mesh/voxels from the options step 1 registered;
    //      NOT called automatically by step 1
    //   4. initialize_cell_definitions_from_pugixml()  -- populates
    //      cell_defaults and any named types from <cell_definitions>
    //   5. setup_signal_behavior_dictionaries() -- populates the
    //      signal_to_int/behavior_to_int lookup tables that
    //      get_single_signal(cell, "name")/find_signal_index(name) and
    //      friends depend on. NOT called by anything in core/ or modules/
    //      -- every sample project's own create_cell_types() calls it, and
    //      earlier versions of this binding didn't, so EVERY name-based
    //      signal lookup (e.g. the "necrotic" check in
    //      advance_bundled_phenotype_functions) silently failed and
    //      printed "having trouble finding X" / "Why would you ask for
    //      array[-1]?" -- harmless in that specific guarded call site, but
    //      still wrong, and worth fixing regardless.
    //   6. setup_cell_rules() -- parses <cell_rules> from the config
    //      (rules_enabled only ever gets set true inside this function --
    //      nowhere in core/modules sets it from XML directly), so without
    //      this call, a config's cell_rules.csv was being silently
    //      ignored: rules_enabled stayed false and apply_ruleset() never
    //      ran, even though enabled="true" in the config said it should.
    //   7. create_cell_container_for_microenvironment(...) -- required
    //      before create_cell() will behave correctly; without this the
    //      Cell_Container's spatial indexing doesn't exist yet
    //
    // Deliberately NOT included: create_cell_types()'s model-specific
    // parts (custom phenotype/rule function wiring) and a sample project's
    // own setup_tissue() (use pc.setup_tissue() for the generic case, or
    // place cells yourself for anything custom).
    // ---------------------------------------------------------------
    m.def("initialize", [](const std::string &config_path, double mechanics_voxel_size) {
        bool ok = load_PhysiCell_config_file(config_path);
        if (!ok)
            throw std::runtime_error("Failed to load PhysiCell config file: " + config_path);

        omp_set_num_threads(PhysiCell_settings.omp_num_threads);

        initialize_microenvironment();

        // initialize_default_cell_definition() is where cell_defaults.functions
        // .update_velocity, .volume_update_function, and .cycle_model actually
        // get assigned their standard implementations (standard_update_cell_velocity
        // etc., core/PhysiCell_standard_models.cpp) -- Cell_Definition's own
        // constructor leaves them NULL. Every sample project's create_cell_types()
        // calls this before initialize_cell_definitions_from_pugixml(), since new
        // cell definitions parsed from XML copy-construct from cell_defaults and
        // so inherit whatever it has at that point. Without this call (the state
        // of this binding until now), update_velocity stayed NULL for every cell
        // type in every config ever run through this module: the mechanics loop's
        // "if (pC->functions.update_velocity) { ... }" guard
        // (core/PhysiCell_cell_container.cpp) silently skipped it every step, so
        // velocities were never computed from adhesion/repulsion forces OR from
        // motility, and update_position() (which does run) had nothing but zero
        // velocity to integrate -- cells never moved, regardless of is_motile,
        // migration_speed, or chemotaxis settings. Confirmed directly: a motile
        // macrophage cell (is_motile=True, migration_speed=1.0) held perfectly
        // still at its initial position over thousands of steps before this fix.
        //
        // update_phenotype is explicitly reset to NULL right after, matching
        // every sample project's own create_cell_types() (which does the same
        // thing -- see custom_modules/custom.cpp in any sample project):
        // initialize_default_cell_definition() assigns it the generic O2-based
        // model (update_cell_and_death_parameters_O2_based), which this project
        // has never relied on and don't want to newly introduce as a silent
        // default -- configs here drive phenotype updates through
        // setup_cell_rules()'s apply_ruleset() instead (see the comment on that
        // call below), and turning on both at once was never something any
        // config running through this binding was designed to expect.
        initialize_default_cell_definition();
        cell_defaults.functions.update_phenotype = NULL;

        initialize_cell_definitions_from_pugixml();
        setup_signal_behavior_dictionaries();
        setup_cell_rules();

        create_cell_container_for_microenvironment(microenvironment, mechanics_voxel_size);
    }, py::arg("config_path"), py::arg("mechanics_voxel_size") = 30.0,
       "Load a PhysiCell_settings.xml config and run the standard startup "
       "sequence (microenvironment + default cell-function assignment + cell "
       "definitions + signal/behavior dictionaries + cell rules + cell "
       "container). Call this once before create_cell(). Does NOT place any "
       "initial cells -- call setup_tissue() for the generic case, or place "
       "cells yourself.");

    m.def("config_folder", []() { return PhysiCell_settings.folder; },
          "Output folder as set by the loaded config's <save><folder> option");

    // ---------------------------------------------------------------
    // setup_tissue() -- generic initial-cell-placement helper.
    //
    // Every PhysiCell sample project defines its own setup_tissue() in
    // custom_modules/custom.cpp -- never compiled into this module (see
    // the comment above initialize()) since it's normally model-specific.
    // This reimplements the part of that pattern which ISN'T
    // model-specific, verified against several sample projects'
    // setup_tissue() (e.g. tests/basic_cancer_immune_drug/custom_modules/
    // custom.cpp): place parameters.ints("number_of_cells") cells of
    // EVERY registered cell type at random positions across the domain
    // (skipped, not an error, if the config doesn't define that int
    // parameter), then load any CSV-specified cells
    // (load_cells_from_pugixml(), driven by <initial_conditions> in the
    // config) and apply <initial_parameter_distributions>
    // (set_parameters_from_distributions()). Unlike a sample project's
    // own setup_tissue(), this never references a cell type by name, so
    // it works against any config. If you need placement logic beyond
    // this (e.g. a specific initial geometry), write it in Python instead,
    // the same way tests/run_sim.py places cells manually.
    // ---------------------------------------------------------------
    m.def("setup_tissue", []() {
        double Xmin = microenvironment.mesh.bounding_box[0];
        double Ymin = microenvironment.mesh.bounding_box[1];
        double Zmin = microenvironment.mesh.bounding_box[2];
        double Xmax = microenvironment.mesh.bounding_box[3];
        double Ymax = microenvironment.mesh.bounding_box[4];
        double Zmax = microenvironment.mesh.bounding_box[5];

        if (default_microenvironment_options.simulate_2D)
        {
            Zmin = 0.0;
            Zmax = 0.0;
        }

        double Xrange = Xmax - Xmin;
        double Yrange = Ymax - Ymin;
        double Zrange = Zmax - Zmin;

        int n_per_type = 0;
        if (parameters.ints.find_index("number_of_cells") >= 0)
            n_per_type = parameters.ints("number_of_cells");

        for (size_t k = 0; k < cell_definitions_by_index.size(); k++)
        {
            Cell_Definition *pCD = cell_definitions_by_index[k];
            for (int n = 0; n < n_per_type; n++)
            {
                std::vector<double> position = {0.0, 0.0, 0.0};
                position[0] = Xmin + UniformRandom() * Xrange;
                position[1] = Ymin + UniformRandom() * Yrange;
                position[2] = Zmin + UniformRandom() * Zrange;

                Cell *pC = create_cell(*pCD);
                pC->assign_position(position);
            }
        }

        load_cells_from_pugixml();
        set_parameters_from_distributions();
    }, "Generic initial-tissue-placement helper: places parameters.ints('number_of_cells') "
       "cells of every registered cell type at random positions across the domain (skipped "
       "if that int parameter isn't defined in the config), then loads any CSV-specified "
       "cells and applies <initial_parameter_distributions> from the config. Unlike a sample "
       "project's own setup_tissue(), this doesn't reference any cell type by name.");

    // ---------------------------------------------------------------
    // run_simulation_step() -- advance the simulation by one diffusion_dt.
    //
    // This is the "biggest gotcha" the README warns about: PhysiCell's
    // actual time-stepping normally lives entirely in main.cpp's while
    // loop, never exposed to Python. This binding is that loop's body,
    // copied verbatim from sample_projects/template/main.cpp:
    //   microenvironment.simulate_diffusion_decay( diffusion_dt );
    //   cell_container->update_all_cells( PhysiCell_globals.current_time );
    //   PhysiCell_globals.current_time += diffusion_dt;
    // update_all_cells(t) (the 1-arg overload, PhysiCell_cell_container.cpp:114)
    // already pulls phenotype_dt/mechanics_dt/diffusion_dt from the same
    // globals main.cpp uses, so a Python for-loop calling this repeatedly
    // reproduces the real simulation, just without main.cpp's periodic
    // SVG/MultiCellDS saving.
    //
    // py::call_guard<py::gil_scoped_release>() releases the GIL for the
    // duration of this call -- REQUIRED, not just a performance nicety, if
    // any Python phenotype hook (set_update_phenotype() etc., see the
    // trampoline comment above PYBIND11_MODULE) is registered: those hooks
    // run from OpenMP worker threads inside update_all_cells() and each
    // acquire the GIL themselves. Without releasing it here first, every
    // worker thread would block forever waiting for a GIL this (Python)
    // calling thread never gives up while sitting in this C++ call --
    // a guaranteed deadlock. Harmless, and mildly beneficial, when no
    // Python hooks are registered.
    // ---------------------------------------------------------------
    m.def("run_simulation_step", []() {
        microenvironment.simulate_diffusion_decay(diffusion_dt);
        ((Cell_Container *)microenvironment.agent_container)->update_all_cells(PhysiCell_globals.current_time);
        {
            // Backfill Python hooks onto any cells division created this
            // step -- see sync_cell_hooks_impl()'s comment. No trampolines
            // run here (mechanics/phenotype updates for this step are
            // already done above), so re-acquiring is safe and won't
            // deadlock; it's required because copying py::function values
            // into the side-table maps touches Python refcounts, and this
            // whole function runs with the GIL released (call_guard below).
            py::gil_scoped_acquire gil;
            sync_cell_hooks_impl();
        }
        PhysiCell_globals.current_time += diffusion_dt;
    }, py::call_guard<py::gil_scoped_release>(),
       "Advance the simulation by one diffusion_dt: diffusion/decay, cell "
       "mechanics/phenotype update, backfill Python hooks onto any new daughter "
       "cells (see sync_cell_hooks()), then current_time += diffusion_dt. Call "
       "this from a Python loop to actually step the simulation forward.");

    m.def("sim_step_no_diffusion", []() {
        ((Cell_Container *)microenvironment.agent_container)->update_all_cells(PhysiCell_globals.current_time);
        {
            py::gil_scoped_acquire gil;
            sync_cell_hooks_impl();
        }
        PhysiCell_globals.current_time += diffusion_dt;
    }, py::call_guard<py::gil_scoped_release>(),
       "Same as run_simulation_step(), but skips microenvironment.simulate_diffusion_decay() "
       "-- cell mechanics/phenotype update, hook backfill, then current_time += diffusion_dt "
       "only. For simulations that don't use the microenvironment (no substrates to diffuse) "
       "or want to advance time/mechanics without paying for a diffusion solve.");

    m.def("current_time", []() { return PhysiCell_globals.current_time; },
          "Current simulation time (minutes), as advanced by run_simulation_step()");

    m.def("max_time", []() { return PhysiCell_settings.max_time; },
          "Simulation end time (minutes) from the loaded config's <max_time>");

    m.def("diffusion_dt", []() { return diffusion_dt; },
          "Diffusion time step (minutes) from the loaded config's <dt_diffusion>");

    m.def("set_diffusion_dt", [](double dt) { diffusion_dt = dt; },
          "Override the diffusion time step (minutes) set by the loaded config's "
          "<dt_diffusion>. Affects run_simulation_step()'s diffusion/decay and its "
          "current_time increment immediately, including calls already in flight "
          "in a running loop.");

    m.def("mechanics_dt", []() { return mechanics_dt; },
          "Mechanics time step (minutes) from the loaded config's <dt_mechanics> -- "
          "a distinct value from diffusion_dt(). Needed for pc.physimess_mechanics(dt), "
          "which expects the same dt PhysiCell's own main.cpp passes it "
          "(PhysiMeSS.cpp self-gates on this value, same pattern update_all_cells() "
          "uses internally for its own mechanics/phenotype timing).");

    m.def("set_mechanics_dt", [](double dt) { mechanics_dt = dt; },
          "Override the mechanics time step (minutes) set by the loaded config's "
          "<dt_mechanics>. Note: Cell::update_position()'s Adams-Bashforth "
          "coefficients are cached in a function-local static on first call and "
          "never recomputed afterward, so this only takes effect if set before "
          "the first update_position() call (direct or via run_simulation_step()) "
          "of the process -- changing it mid-run will not un-latch that cache.");

    m.def("phenotype_dt", []() { return phenotype_dt; },
          "Phenotype time step (minutes) from the loaded config's <dt_phenotype>");

    m.def("set_phenotype_dt", [](double dt) { phenotype_dt = dt; },
          "Override the phenotype time step (minutes) set by the loaded config's "
          "<dt_phenotype>. Affects update_all_cells()'s phenotype-update cadence "
          "on subsequent run_simulation_step() calls.");

    m.def("intracellular_dt", []() { return intracellular_dt; },
          "Intracellular time step (minutes) from the loaded config's <dt_intracellular>");

    m.def("set_intracellular_dt", [](double dt) { intracellular_dt = dt; },
          "Override the intracellular time step (minutes) set by the loaded config's "
          "<dt_intracellular>. Affects update_all_cells()'s intracellular-model update "
          "cadence (pre_update_intracellular/post_update_intracellular) on subsequent "
          "run_simulation_step() calls.");

    // ---------------------------------------------------------------
    // save_multicellds(filename_base) -- MultiCellDS v2 snapshot.
    //
    // save_PhysiCell_to_MultiCellDS_v2 writes an XML index plus MATLAB
    // .mat files for the mesh/microenvironment/cells (main.cpp's usual
    // call, e.g. filename_base = "<folder>/output00000001"). The MATLAB
    // flags it depends on (set_save_biofvm_mesh_as_matlab, etc., see
    // BioFVM_MultiCellDS.h) already default to true, matching the values
    // main.cpp sets explicitly, so no extra setup call is needed here.
    // ---------------------------------------------------------------
    m.def("save_multicellds", [](const std::string &filename_base) {
        save_PhysiCell_to_MultiCellDS_v2(filename_base, microenvironment, PhysiCell_globals.current_time);
    }, py::arg("filename_base"),
       "Write a MultiCellDS v2 snapshot (XML index + MATLAB .mat mesh/microenvironment/cell "
       "files) at the current simulation time. filename_base has no extension -- PhysiCell "
       "appends its own, e.g. pc.save_multicellds(pc.config_folder() + '/output00000001').");

    // ---------------------------------------------------------------
    // resume_from_multicellds(folder_path, xml_filename, ...) -- reload a
    // prior save_multicellds() snapshot: resets PhysiCell_globals.current_time,
    // reads back the microenvironment's MATLAB .mat file, and (if
    // create_cells=True) recreates every cell with its saved position,
    // phenotype, custom data, orientation/pressure/attack state, and
    // spring/attack attachments to other resumed cells. debug_print=True
    // echoes each field as it's parsed -- useful the first time you point
    // this at a new snapshot, noisy otherwise. Returns 0 on success, a
    // negative value if the XML/MATLAB files couldn't be parsed.
    // ---------------------------------------------------------------
    m.def("resume_from_multicellds", &resume_from_MultiCellDS,
       py::arg("folder_path"), py::arg("xml_filename"),
       py::arg("create_cells") = true, py::arg("debug_print") = false,
       "Resume a simulation from a MultiCellDS v2 snapshot written by save_multicellds() -- "
       "folder_path/xml_filename is the snapshot's XML index file, e.g. "
       "pc.resume_from_multicellds(pc.config_folder(), 'output00000001.xml'). "
       "Set create_cells=False to just validate/inspect the snapshot without recreating cells. "
       "Returns 0 on success.");

    // ---------------------------------------------------------------
    // SVG snapshots -- coloring scheme resolved by name, either one of
    // PhysiCell's own built-ins (PhysiCell_pathology.h) or a registered
    // Python function (see set_svg_coloring_function() below and the
    // trampoline comment above resolve_cell_coloring_function()).
    // ---------------------------------------------------------------
    // Default is "by_number" (color by cell type), not "live_dead" --
    // matches what most sample projects' own coloring functions do (usually
    // just paint_by_number_cell_coloring), and is far more useful
    // out-of-the-box for any multi-cell-type config: "live_dead" only
    // encodes death status, so every live cell of every type renders
    // identically, which looks broken for configs with several cell types
    // (verified: a 4-type, 621-cell config produced exactly 2 distinct
    // fill colors total under "live_dead", vs. 4 distinct colors matching
    // the 4 registered types under "by_number").
    m.def("save_svg", [](const std::string &filename, const std::string &cell_coloring, double z_slice) {
        SVG_plot(filename, microenvironment, z_slice, PhysiCell_globals.current_time,
                 resolve_cell_coloring_function(cell_coloring), paint_by_density_percentage);
    }, py::arg("filename"), py::arg("cell_coloring") = "by_number", py::arg("z_slice") = 0.0,
       "Write an SVG cross-section snapshot (cells over a substrate density colormap) at the "
       "current simulation time. cell_coloring picks one of PhysiCell's built-in schemes -- "
       "'by_number' (default, colors by cell type), 'live_dead', 'simple', 'cytometry', 'ki67', "
       "'cycling_quiescent', 'hematoxylin_eosin' -- or 'custom' to use whatever function was "
       "last passed to set_svg_coloring_function(). Set pc.svg_options.length_bar etc. "
       "beforehand to match main.cpp's PhysiCell_SVG_options.length_bar = 200 convention.");

    m.def("save_svg_legend", [](const std::string &filename, const std::string &cell_coloring) {
        create_plot_legend(filename, resolve_cell_coloring_function(cell_coloring));
    }, py::arg("filename"), py::arg("cell_coloring") = "by_number",
       "Write an SVG legend for the given cell_coloring scheme (see save_svg()), listing every "
       "registered cell type's color.");

    m.def("set_svg_coloring_function", [](py::function f) {
        g_svg_coloring_function = new py::function(f);
    }, py::arg("cell_coloring_function"),
       "Register a Python callable cell_coloring_function(cell) -> [fill, outline, nucleus_fill, "
       "nucleus_outline] (exactly 4 color strings, e.g. 'rgb(255,0,0)' or 'black') as a custom "
       "SVG coloring scheme -- the same 4-string convention PhysiCell's own built-in coloring "
       "functions return. Pass cell_coloring='custom' to save_svg()/save_svg_legend() to use it. "
       "Only one custom function can be registered at a time; calling this again replaces it. "
       "If the function raises, or returns something other than 4 strings, that cell falls back "
       "to 'by_number' coloring for that one call rather than aborting the snapshot.");

    m.def("clear_svg_coloring_function", []() {
        g_svg_coloring_function = nullptr;
    }, "Unregister the function set by set_svg_coloring_function(). cell_coloring='custom' "
       "will raise until a new one is registered.");

    // ---------------------------------------------------------------
    // svg_options -- PhysiCell_SVG_options, the same global struct
    // main.cpp mutates directly (PhysiCell_SVG_options.length_bar = 200)
    // before its first SVG_plot() call.
    // ---------------------------------------------------------------
    py::class_<PhysiCell_SVG_options_struct>(m, "SVGOptions")
        .def_readwrite("plot_nuclei", &PhysiCell_SVG_options_struct::plot_nuclei)
        .def_readwrite("length_bar", &PhysiCell_SVG_options_struct::length_bar)
        .def_readwrite("font_size", &PhysiCell_SVG_options_struct::font_size)
        .def_readwrite("font_color", &PhysiCell_SVG_options_struct::font_color)
        .def_readwrite("font", &PhysiCell_SVG_options_struct::font)
        .def_readwrite("simulation_time_units", &PhysiCell_SVG_options_struct::simulation_time_units)
        .def_readwrite("simulation_space_units", &PhysiCell_SVG_options_struct::simulation_space_units)
        .def_readwrite("label_time_units", &PhysiCell_SVG_options_struct::label_time_units);

    m.attr("svg_options") = py::cast(&PhysiCell_SVG_options, py::return_value_policy::reference);

    m.def("create_cell", [](Cell_Definition &def) -> Cell* {
        Cell *pNew = create_cell(def);
        // Propagate any Python phenotype hooks registered on the definition
        // (CellDefinition.set_update_phenotype() etc.) to this new cell's
        // own side table -- mirrors how create_cell() already structurally
        // copies cd.functions (the raw trampoline pointers) into the new
        // Cell. Without this, the trampolines (already correctly installed
        // via that struct copy) would find nothing keyed by this cell's
        // address and silently no-op.
        auto up_it = g_update_phenotype_by_definition.find(&def);
        if (up_it != g_update_phenotype_by_definition.end())
            g_update_phenotype_by_cell[pNew] = up_it->second;
        auto ccr_it = g_custom_cell_rule_by_definition.find(&def);
        if (ccr_it != g_custom_cell_rule_by_definition.end())
            g_custom_cell_rule_by_cell[pNew] = ccr_it->second;
        auto uv_it = g_update_velocity_by_definition.find(&def);
        if (uv_it != g_update_velocity_by_definition.end())
            g_update_velocity_by_cell[pNew] = uv_it->second;
        auto vuf_it = g_volume_update_function_by_definition.find(&def);
        if (vuf_it != g_volume_update_function_by_definition.end())
            g_volume_update_function_by_cell[pNew] = vuf_it->second;
        auto umb_it = g_update_migration_bias_by_definition.find(&def);
        if (umb_it != g_update_migration_bias_by_definition.end())
            g_update_migration_bias_by_cell[pNew] = umb_it->second;
        auto cdf_it = g_cell_division_function_by_definition.find(&def);
        if (cdf_it != g_cell_division_function_by_definition.end())
            g_cell_division_function_by_cell[pNew] = cdf_it->second;
        auto cf_it = g_contact_function_by_definition.find(&def);
        if (cf_it != g_contact_function_by_definition.end())
            g_contact_function_by_cell[pNew] = cf_it->second;
        return pNew;
    }, py::return_value_policy::reference,
       "Create a new cell from a Cell_Definition; ownership stays with PhysiCell");

    m.def("delete_cell", [](Cell *c) {
        // Clear any per-cell Python hook registrations before the address
        // is freed -- otherwise a later cell allocated at the same address
        // would silently inherit a stale callback meant for a different,
        // already-deleted cell.
        g_update_phenotype_by_cell.erase(c);
        g_custom_cell_rule_by_cell.erase(c);
        g_update_velocity_by_cell.erase(c);
        g_volume_update_function_by_cell.erase(c);
        g_update_migration_bias_by_cell.erase(c);
        g_cell_division_function_by_cell.erase(c);
        g_contact_function_by_cell.erase(c);
        delete_cell(c);
    }, "Mark a cell for deletion via PhysiCell's own bookkeeping");

    // ---------------------------------------------------------------
    // sync_cell_hooks() -- backfill Python phenotype hooks onto daughter
    // cells created by division.
    //
    // Division happens entirely inside PhysiCell's own C++
    // (Cell::copy_function_pointers(), called from the mechanics update
    // inside update_all_cells()'s parallel region) -- never through this
    // module's create_cell() binding. That function does correctly copy
    // the parent's raw `functions.update_phenotype` pointer (our
    // trampoline, if the parent had one) into the daughter cell, but this
    // module's side table mapping a specific Cell* to its Python callback
    // has no way to know that new address exists, since create_cell()'s
    // propagation logic (see above) never ran for it. The result without
    // this: the trampoline fires for the daughter cell (function pointer
    // is correct) but silently no-ops (side-table lookup misses).
    //
    // This scans all_cells() for exactly that mismatch -- trampoline
    // installed, no matching side-table entry -- and backfills it from the
    // cell's own Cell_Definition (via cell_definitions_by_type), the same
    // callback CellDefinition.set_update_phenotype() etc. registered.
    // Call periodically (e.g. once per run_simulation_step() call) in any
    // simulation where cells actually divide and you're relying on
    // per-definition (not per-cell) hook registration.
    // ---------------------------------------------------------------
    m.def("sync_cell_hooks", []() { sync_cell_hooks_impl(); },
       "Backfill Python phenotype hooks (registered via CellDefinition.set_update_phenotype() "
       "etc.) onto daughter cells created by division since the last call. run_simulation_step() "
       "already calls this automatically every step, so you normally don't need to call it "
       "yourself -- kept as a standalone function for callers advancing time some other way.");

    m.def("all_cells", []() -> std::vector<Cell*>& {
        return *all_cells;
    }, py::return_value_policy::reference,
       "Access the global list of all cells currently in the simulation");

    // ---------------------------------------------------------------
    // attach_cells()/detach_cells() -- generic (non-spring) attachments.
    // These just push/pop each other onto Cell_State::attached_cells.
    // attach_cells_as_spring()/detach_cells_as_spring() are the
    // spring-linked variants -- push/pop Cell_State::spring_attachments
    // instead (read from Python via cell.state.spring_attachments).
    // ---------------------------------------------------------------
    m.def("attach_cells", &PhysiCell::attach_cells, py::arg("cell_1"), py::arg("cell_2"),
       "Add each cell to the other's attached_cells list");
    m.def("detach_cells", &PhysiCell::detach_cells, py::arg("cell_1"), py::arg("cell_2"),
       "Remove each cell from the other's attached_cells list, if present");
    m.def("attach_cells_as_spring", &PhysiCell::attach_cells_as_spring, py::arg("cell_1"), py::arg("cell_2"),
       "Add each cell to the other's spring_attachments list");
    m.def("detach_cells_as_spring", &PhysiCell::detach_cells_as_spring, py::arg("cell_1"), py::arg("cell_2"),
       "Remove each cell from the other's spring_attachments list, if present");

    // ---------------------------------------------------------------
    // User_Parameters -- the global <user_parameters> block from the
    // loaded XML config (PhysiCell's `parameters` object). Exposed so a
    // Python setup_tissue()-equivalent can read config values the same
    // way a sample project's own C++ setup_tissue() does, e.g.
    // parameters.doubles("tumor_radius") -> pc.parameters.doubles("tumor_radius").
    // Parameters<T> is a C++ template; bind one instantiation per type
    // PhysiCell's XML parser actually produces (bool/int/double/string).
    // ---------------------------------------------------------------
    py::class_<Parameters<bool>>(m, "BoolParameters")
        .def("__call__", [](Parameters<bool> &p, const std::string &name) { return p(name); })
        .def("find_index", &Parameters<bool>::find_index);
    py::class_<Parameters<int>>(m, "IntParameters")
        .def("__call__", [](Parameters<int> &p, const std::string &name) { return p(name); })
        .def("find_index", &Parameters<int>::find_index);
    py::class_<Parameters<double>>(m, "DoubleParameters")
        .def("__call__", [](Parameters<double> &p, const std::string &name) { return p(name); })
        .def("find_index", &Parameters<double>::find_index);
    py::class_<Parameters<std::string>>(m, "StringParameters")
        .def("__call__", [](Parameters<std::string> &p, const std::string &name) { return p(name); })
        .def("find_index", &Parameters<std::string>::find_index);

    py::class_<User_Parameters>(m, "UserParameters")
        .def_readwrite("bools", &User_Parameters::bools)
        .def_readwrite("ints", &User_Parameters::ints)
        .def_readwrite("doubles", &User_Parameters::doubles)
        .def_readwrite("strings", &User_Parameters::strings);

    m.attr("parameters") = py::cast(&parameters, py::return_value_policy::reference);

    m.def("simulate_2D", []() { return default_microenvironment_options.simulate_2D; },
          "Whether the loaded config's domain is 2D (<use_2D> in <options>) -- "
          "the Z coordinate should be pinned to 0 when placing cells if so, "
          "matching every sample project's own setup_tissue().");

    m.def("load_cells_from_pugixml", []() { load_cells_from_pugixml(); },
          "Place any cells specified by <initial_conditions><cell_positions> in the "
          "loaded config (e.g. from a CSV file). setup_tissue() already calls this; "
          "call it directly only if you're writing your own setup_tissue() replacement "
          "in Python and still want config-driven cell placement layered on top.");

    // ---------------------------------------------------------------
    // Generic named signal/behavior accessors -- the same functions every
    // sample project's custom.cpp calls by name (get_single_signal(),
    // get_single_behavior(), set_single_behavior()), covering hundreds of
    // built-in names ("cycle entry", "dead", "migration speed", ...) plus
    // any "custom:<var>" name backed by a cell's custom_data. This is more
    // useful bound generically than adding bespoke Cycle/Death-rate
    // bindings for each behavior one at a time -- it's the actual
    // mechanism PhysiCell's own dictionary-driven rules/hooks use.
    // Requires setup_signal_behavior_dictionaries() (called by initialize())
    // to have run first, or every lookup returns -9e9 / silently no-ops.
    // ---------------------------------------------------------------
    m.def("get_single_signal", [](Cell *pCell, const std::string &name) {
        return get_single_signal(pCell, name);
    }, "Read a named signal's current value for this cell, e.g. "
       "get_single_signal(cell, 'custom:oncoprotein') or get_single_signal(cell, 'dead').");

    m.def("get_single_behavior", [](Cell *pCell, const std::string &name) {
        return get_single_behavior(pCell, name);
    }, "Read a named behavior's current parameter value for this cell, e.g. "
       "get_single_behavior(cell, 'cycle entry') (the phase-0-to-phase-1 transition rate).");

    m.def("set_single_behavior", [](Cell *pCell, const std::string &name, double value) {
        set_single_behavior(pCell, name, value);
    }, "Set a named behavior's parameter value for this cell, e.g. "
       "set_single_behavior(cell, 'cycle entry', rate) or "
       "set_single_behavior(cell, 'custom:oncoprotein', p) (writes cell.custom_data['oncoprotein']).");

    m.def("standard_elastic_contact_function",
          [](Cell *pC1, Phenotype &p1, Cell *pC2, Phenotype &p2, double dt) {
              standard_elastic_contact_function(pC1, p1, pC2, p2, dt);
          },
          py::arg("cell"), py::arg("phenotype"), py::arg("other_cell"),
          py::arg("other_phenotype"), py::arg("dt"),
          "PhysiCell's spring-like elastic pull toward an attached cell (adds "
          "attachment_elastic_constant * displacement to this cell's velocity). Call it "
          "from a set_contact_function() hook, which PhysiCell invokes once per entry "
          "in cell.state.attached_cells.");

    m.def("update_cell_and_death_parameters_O2_based",
          [](Cell *pCell, Phenotype &phenotype, double dt) {
              update_cell_and_death_parameters_O2_based(pCell, phenotype, dt);
          },
          "PhysiCell's standard O2-based update: sets necrosis/apoptosis rates and "
          "cycle-entry rate from the cell's local oxygen signal. Most sample projects' "
          "update_phenotype hooks call this first, then layer custom logic on top -- "
          "same pattern as tumor_cell_phenotype_with_oncoprotein() in the heterogeneity "
          "sample project.");

    // ---------------------------------------------------------------
    // Cell behavior rules (core/PhysiCell_rules.h) -- lets Python read and
    // edit a cell type's Hill-function rules (e.g. "oxygen decreases
    // apoptosis") at runtime, the same way a sample project's own C++ would
    // via add_rule()/set_hypothesis_parameters()/set_behavior_parameters().
    //
    // setup_cell_rules() (called by initialize()) already loads whatever
    // <cell_rules> your config points at; read_rules(path) is for loading
    // an *additional* or *different* CSV afterward without touching the
    // XML -- e.g. swapping in a hand-edited rules file mid-experiment.
    // Bound to parse_csv_rules_v3, the current rules-file format (matches
    // what setup_cell_rules()/export_rules() elsewhere in this module
    // already use -- see the "(v3 format)" log line at startup).
    //
    // Hypothesis_Rule/Hypothesis_Ruleset are held with py::nodelete: both
    // live inside PhysiCell's own global ruleset registry
    // (Hypothesis_Ruleset::rules, keyed by cell type in access_ruleset()'s
    // internal map) and are never owned by Python.
    // ---------------------------------------------------------------
    py::class_<Hypothesis_Rule, std::unique_ptr<Hypothesis_Rule, py::nodelete>>(m, "HypothesisRule")
        .def_readonly("cell_type", &Hypothesis_Rule::cell_type,
             "Name of the cell type this rule applies to")
        .def_readonly("behavior", &Hypothesis_Rule::behavior,
             "Name of the behavior this rule controls, e.g. 'cycle entry' or "
             "'apoptosis' (Cell_grammar_supp.pdf's behavior dictionary)")
        .def_readwrite("base_value", &Hypothesis_Rule::base_value,
             "This behavior's value when every signal this rule tracks is at its "
             "unstimulated (zero) level")
        .def_readwrite("min_value", &Hypothesis_Rule::min_value,
             "Lower bound the behavior saturates toward under a 'decreases' response")
        .def_readwrite("max_value", &Hypothesis_Rule::max_value,
             "Upper bound the behavior saturates toward under an 'increases' response")
        // Parallel arrays describing each signal this rule responds to --
        // signals[i]/responses[i]/half_maxes[i]/hill_powers[i]/
        // applies_to_dead_cells[i] all describe the i-th signal. Exposed
        // since there's no single-signal *read* accessor in PhysiCell
        // itself -- reading signals[find_signal(name)] etc. from Python is
        // the only way to see a rule's current values at all.
        //
        // READ-ONLY, and deliberately so, for a sharper reason than "the
        // C++ API doesn't offer a setter": pybind11/stl.h converts
        // std::vector<T> by value, so `rule.half_maxes` returns a fresh
        // Python list copied out of the C++ object, not a live view.
        // `rule.half_maxes[i] = x` therefore mutates that throwaway copy
        // and silently does *nothing* to the real rule -- confirmed
        // directly (looked unchanged after the assignment, no error of any
        // kind). Making this def_readwrite wouldn't fix that trap either:
        // item assignment never goes through the property setter at all,
        // readonly or not -- it would only add a second, inconsistent way
        // to *replace the whole vector* (`rule.half_maxes = [...]`) while
        // still silently no-op'ing on indexed writes. Editing values only
        // ever works through set_half_max()/set_hill_power()/
        // set_response() below, which call into the real C++ object.
        .def_readonly("signals", &Hypothesis_Rule::signals,
             "Names of every signal this rule responds to, e.g. 'oxygen' or "
             "'contact with zombie' (Cell_grammar_supp.pdf's signal dictionary); "
             "parallel to responses/half_maxes/hill_powers/applies_to_dead_cells")
        .def_readonly("responses", &Hypothesis_Rule::responses,
             "Per-signal response direction, 'increases' or 'decreases', "
             "parallel to signals")
        .def_readonly("half_maxes", &Hypothesis_Rule::half_maxes,
             "Per-signal Hill half-max (the signal value giving a half-maximal "
             "response), parallel to signals")
        .def_readonly("hill_powers", &Hypothesis_Rule::hill_powers,
             "Per-signal Hill exponent (steepness of the response curve), "
             "parallel to signals")
        .def_readonly("applies_to_dead_cells", &Hypothesis_Rule::applies_to_dead_cells,
             "Per-signal flag: whether this signal is still evaluated once the "
             "cell is dead, parallel to signals")
        .def("find_signal", &Hypothesis_Rule::find_signal,
             "Index of the given signal name in signals/half_maxes/hill_powers/... "
             "(-1 if this rule doesn't respond to that signal).")
        .def("add_signal",
             py::overload_cast<std::string, double, double, std::string>(&Hypothesis_Rule::add_signal),
             py::arg("signal"), py::arg("half_max"), py::arg("hill_power"), py::arg("response"),
             "Add a new Hill-function signal to this rule, e.g. "
             "rule.add_signal('oxygen', 10, 4, 'decreases'). response is "
             "'increases' or 'decreases'.")
        .def("set_half_max", &Hypothesis_Rule::set_half_max,
             py::arg("signal"), py::arg("half_max"),
             "Set the Hill half-max for an existing signal on this rule")
        .def("set_hill_power", &Hypothesis_Rule::set_hill_power,
             py::arg("signal"), py::arg("hill_power"),
             "Set the Hill exponent for an existing signal on this rule "
             "(PhysiCell rounds this to the nearest integer)")
        .def("set_response", &Hypothesis_Rule::set_response,
             py::arg("signal"), py::arg("response"),
             "Set whether an existing signal 'increases' or 'decreases' this "
             "rule's behavior")
        .def("evaluate", py::overload_cast<Cell*>(&Hypothesis_Rule::evaluate),
             "Evaluate this rule's current Hill-function response for a live cell "
             "(reads its own signal values) -- does not apply/write anything.")
        .def("apply", &Hypothesis_Rule::apply,
             "Evaluate and immediately write the result into the cell's behavior "
             "(same as what happens automatically once per rules update).");

    py::class_<Hypothesis_Ruleset, std::unique_ptr<Hypothesis_Ruleset, py::nodelete>>(m, "HypothesisRuleset")
        .def_readonly("cell_type", &Hypothesis_Ruleset::cell_type,
             "Name of the cell type this ruleset applies to")
        .def_property_readonly("rules", [](Hypothesis_Ruleset &rs) -> std::vector<Hypothesis_Rule*>& {
            return rs.rules;
        }, py::return_value_policy::reference_internal,
           "Every HypothesisRule registered for this cell type")
        .def("find_behavior", &Hypothesis_Ruleset::find_behavior, py::return_value_policy::reference,
             "The HypothesisRule governing this behavior for this cell type, or None if "
             "no rule targets it.");

    m.def("find_ruleset", [](Cell_Definition *pCD) -> Hypothesis_Ruleset* {
        return find_ruleset(pCD);
    }, py::return_value_policy::reference,
       "The HypothesisRuleset for this cell type, or None if it has no rules at all "
       "(e.g. rules_enabled is false, or no rule in the loaded CSV/XML targets it).");

    m.def("read_rules", [](const std::string &filename) { parse_csv_rules_v3(filename); },
          py::arg("filename"),
          "Parse an additional v3-format cell_rules.csv into the live ruleset, on top "
          "of whatever setup_cell_rules() already loaded from the config's own "
          "<cell_rules> block. Cell types referenced by name in the file must already "
          "be registered (i.e. call this after initialize()). WARNING: re-parsing a "
          "rule that's already present -- same (cell_type, signal, behavior, response) "
          "-- calls PhysiCell's own exit(-1) directly (PhysiCell_rules.cpp), which "
          "kills the whole Python process immediately with no exception and no "
          "traceback -- try/except cannot catch it. If your config's own <cell_rules> "
          "already points at this same file, don't call read_rules() on it again; use "
          "find_ruleset()/HypothesisRuleset.find_behavior() to inspect or edit the "
          "already-loaded rules instead.");

    m.def("add_rule",
          [](const std::string &cell_type, const std::string &signal, const std::string &behavior,
             const std::string &response, py::object use_for_dead) {
              if (use_for_dead.is_none())
                  add_rule(cell_type, signal, behavior, response);
              else
                  add_rule(cell_type, signal, behavior, response, use_for_dead.cast<bool>());
          }, py::arg("cell_type"), py::arg("signal"), py::arg("behavior"), py::arg("response"),
             py::arg("use_for_dead") = py::none(),
          "Add a new rule from Python, e.g. add_rule('villager', 'contact with zombie', "
          "'transform to zombie', 'increases'). response is 'increases' or 'decreases'. "
          "WARNING: adding a (cell_type, signal, behavior, response) that already exists "
          "kills the whole Python process instantly via exit(-1) -- see read_rules()'s "
          "docstring, same underlying PhysiCell behavior.");

    m.def("set_hypothesis_parameters", &set_hypothesis_parameters,
          py::arg("cell_type"), py::arg("signal"), py::arg("behavior"),
          py::arg("half_max"), py::arg("hill_power"),
          "Set an existing rule's Hill-function half_max/hill_power for the given "
          "(cell_type, signal, behavior) triple.");

    m.def("set_behavior_parameters",
          [](const std::string &cell_type, const std::string &behavior,
             double min_value, py::object base_or_max, py::object max_value) {
              if (max_value.is_none())
                  set_behavior_parameters(cell_type, behavior, min_value, base_or_max.cast<double>());
              else
                  set_behavior_parameters(cell_type, behavior, min_value,
                                           base_or_max.cast<double>(), max_value.cast<double>());
          }, py::arg("cell_type"), py::arg("behavior"), py::arg("min_value"),
             py::arg("base_or_max_value"), py::arg("max_value") = py::none(),
          "Set a behavior's (min_value, max_value) -- 3 args -- or "
          "(min_value, base_value, max_value) -- 4 args, pass max_value too.");

    m.def("set_behavior_base_value", &set_behavior_base_value,
          py::arg("cell_type"), py::arg("behavior"), py::arg("base_value"),
          "Set only a behavior's base_value (its value with every signal at its "
          "unstimulated level), leaving min_value/max_value untouched.");
    m.def("set_behavior_min_value", &set_behavior_min_value,
          py::arg("cell_type"), py::arg("behavior"), py::arg("min_value"),
          "Set only a behavior's min_value (the lower bound it saturates toward "
          "under a 'decreases' response), leaving base_value/max_value untouched.");
    m.def("set_behavior_max_value", &set_behavior_max_value,
          py::arg("cell_type"), py::arg("behavior"), py::arg("max_value"),
          "Set only a behavior's max_value (the upper bound it saturates toward "
          "under an 'increases' response), leaving base_value/min_value untouched.");

    // ---------------------------------------------------------------
    // Looking up an already-registered Cell_Definition by name.
    //
    // After pc.initialize(config_path), every <cell_definition name="...">
    // in your XML is registered in the global cell_definitions_by_name
    // map (populated by initialize_cell_definitions_from_pugixml(), which
    // initialize() already calls). find_cell_definition(name) returns a
    // POINTER to the live, registered object -- not a copy -- so mutating
    // fields on the returned CellDefinition changes that cell type for
    // every future create_cell() call against it. This is the normal way
    // to tweak a type's parameters after loading a config, as opposed to
    // pc.CellDefinition(pc.cell_defaults) which starts a brand new,
    // unregistered type from a copy of the defaults.
    // ---------------------------------------------------------------
    m.def("find_cell_definition", [](const std::string &name) -> Cell_Definition* {
        Cell_Definition *pCD = find_cell_definition(name);
        if (!pCD)
            throw py::key_error("no registered cell type named: " + name);
        return pCD;
    }, py::return_value_policy::reference,
       "Look up an already-registered Cell_Definition by name (live reference, not a copy)");

    m.def("cell_type_names", []() {
        std::vector<std::string> names;
        for (auto &kv : cell_definitions_by_name)
            names.push_back(kv.first);
        return names;
    }, "List the names of all registered cell types (populated by pc.initialize())");

    // ---------------------------------------------------------------
    // register_cell_definition(cd) -- make a Python-built CellDefinition
    // findable by name afterward.
    //
    // Constructing a Cell_Definition (default or copy) already appends
    // it to the global cell_definitions_by_index vector automatically --
    // that part happens in the C++ constructors themselves, verified in
    // core/PhysiCell_cell.cpp. What's still missing is the name/type
    // lookup: cell_definitions_by_name and cell_definitions_by_type are
    // only rebuilt by calling build_cell_definitions_maps(), which walks
    // the whole cell_definitions_by_index list and re-keys both maps by
    // each entry's current .name / .type. That's a real PhysiCell
    // function (core/PhysiCell_cell.cpp), not something invented for
    // this binding -- we're just exposing the call.
    //
    // Because build_cell_definitions_maps() re-keys ALL registered types
    // from scratch, an empty or already-used .name/.type will silently
    // collide with (and overwrite the lookup for) an existing type rather
    // than erroring -- hence the explicit checks below before calling it.
    // ---------------------------------------------------------------
    m.def("register_cell_definition", [](Cell_Definition &cd) {
        if (cd.name.empty())
            throw std::runtime_error("Cell_Definition needs a non-empty .name before registering");
        if (cell_definitions_by_name.count(cd.name))
            throw std::runtime_error("a cell type named '" + cd.name + "' is already registered "
                "-- pick a distinct .name, or look it up with find_cell_definition() instead of "
                "re-registering it");
        if (cell_definitions_by_type.count(cd.type))
            throw std::runtime_error("cell type ID " + std::to_string(cd.type) + " is already in use "
                "(by '" + cell_definitions_by_type[cd.type]->name + "') -- set .type to an unused "
                "integer first, e.g. len(pc.cell_type_names())");
        build_cell_definitions_maps();
    }, "Register a CellDefinition built via pc.CellDefinition(other_def) so it becomes "
       "findable via find_cell_definition() and appears in cell_type_names(). "
       "Set a unique .name (and .type, e.g. len(pc.cell_type_names())) first.");

    // Registered last, deliberately: PhysiMeSS_Fibre/PhysiMeSS_Cell derive from
    // Cell in pybind11's type system too (py::class_<Derived, Cell, ...>), so
    // Cell's own py::class_<> above must already exist when this runs.
    add_physimess_bindings(m);
}
