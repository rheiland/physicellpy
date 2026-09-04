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

// Looks up one of PhysiCell_pathology.h's built-in cell_coloring_function
// implementations by name -- see the comment above save_svg() below for
// why this is name-based rather than accepting a Python callable directly.
static std::vector<std::string> (*resolve_cell_coloring_function(const std::string &name))(Cell*)
{
    if (name == "live_dead")         return false_cell_coloring_live_dead;
    if (name == "simple")            return simple_cell_coloring;
    if (name == "cytometry")         return false_cell_coloring_cytometry;
    if (name == "by_number")         return paint_by_number_cell_coloring;
    if (name == "ki67")              return false_cell_coloring_Ki67;
    if (name == "cycling_quiescent") return false_cell_coloring_cycling_quiescent;
    if (name == "hematoxylin_eosin") return hematoxylin_and_eosin_cell_coloring;
    throw std::runtime_error("unknown cell_coloring '" + name + "' -- choose one of: "
        "live_dead, simple, cytometry, by_number, ki67, cycling_quiescent, hematoxylin_eosin");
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
        std::cerr << "[physicell_py] Python update_phenotype callback on cell ID="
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
        std::cerr << "[physicell_py] Python custom_cell_rule callback on cell ID="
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
        std::cerr << "[physicell_py] Python contact_function callback on cell ID="
                   << pMe->ID << " raised an exception:\n" << e.what() << std::endl;
    }
}

PYBIND11_MODULE(physicell_py, m)
{
    m.doc() = "pybind11 bindings for PhysiCell core classes";

    add_microenvironment_bindings(m);

    // ---------------------------------------------------------------
    // Custom_Cell_Data
    // Backed internally by parallel vectors of names/units/values so
    // the natural Python mapping is dict-like access by name.
    // ---------------------------------------------------------------
    py::class_<Custom_Cell_Data>(m, "CustomCellData")
        .def("__getitem__", [](Custom_Cell_Data &d, const std::string &name) {
            return d[name];   // Custom_Cell_Data already overloads operator[](string)
        })
        .def("__setitem__", [](Custom_Cell_Data &d, const std::string &name, double v) {
            d[name] = v;
        })
        .def("__contains__", [](Custom_Cell_Data &d, const std::string &name) {
            return d.find_variable_index(name) >= 0;
        })
        .def("variables", [](Custom_Cell_Data &d) {
            std::vector<std::string> names;
            for (auto &var : d.variables) names.push_back(var.name);
            return names;
        });

    // ---------------------------------------------------------------
    // Volume  (sub-object of Phenotype)
    // ---------------------------------------------------------------
    py::class_<Volume>(m, "Volume")
        .def_readwrite("total", &Volume::total)
        .def_readwrite("nuclear", &Volume::nuclear)
        .def_readwrite("cytoplasmic", &Volume::cytoplasmic)
        .def_readwrite("fluid_fraction", &Volume::fluid_fraction)
        .def_readwrite("target_solid_cytoplasmic", &Volume::target_solid_cytoplasmic)
        .def_readwrite("target_solid_nuclear", &Volume::target_solid_nuclear)
        .def_readwrite("cytoplasmic_biomass_change_rate", &Volume::cytoplasmic_biomass_change_rate)
        .def_readwrite("nuclear_biomass_change_rate", &Volume::nuclear_biomass_change_rate)
        .def("divide", &Volume::divide)
        .def("multiply_by_ratio", &Volume::multiply_by_ratio);

    // ---------------------------------------------------------------
    // Mechanics
    // ---------------------------------------------------------------
    py::class_<Mechanics>(m, "Mechanics")
        .def_readwrite("cell_cell_adhesion_strength", &Mechanics::cell_cell_adhesion_strength)
        .def_readwrite("cell_cell_repulsion_strength", &Mechanics::cell_cell_repulsion_strength)
        .def_readwrite("relative_maximum_adhesion_distance", &Mechanics::relative_maximum_adhesion_distance)
        .def_readwrite("cell_BM_adhesion_strength", &Mechanics::cell_BM_adhesion_strength)
        .def_readwrite("cell_BM_repulsion_strength", &Mechanics::cell_BM_repulsion_strength);

    // ---------------------------------------------------------------
    // Motility
    // ---------------------------------------------------------------
    py::class_<Motility>(m, "Motility")
        .def_readwrite("is_motile", &Motility::is_motile)
        .def_readwrite("persistence_time", &Motility::persistence_time)
        .def_readwrite("migration_speed", &Motility::migration_speed)
        .def_readwrite("migration_bias", &Motility::migration_bias)
        .def_readwrite("migration_bias_direction", &Motility::migration_bias_direction);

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
        .def("check_for_death", &Death::check_for_death)
        .def("trigger_death", &Death::trigger_death)
        .def_readwrite("dead", &Death::dead);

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
        .def_readwrite("secretion_rates", &Secretion::secretion_rates)
        .def_readwrite("uptake_rates", &Secretion::uptake_rates)
        .def_readwrite("saturation_densities", &Secretion::saturation_densities)
        .def_readwrite("net_export_rates", &Secretion::net_export_rates)
        .def("advance", &Secretion::advance,
             "Advance secretion/uptake for one cell by dt against its local voxel")
        .def("set_all_secretion_to_zero", &Secretion::set_all_secretion_to_zero)
        .def("set_all_uptake_to_zero", &Secretion::set_all_uptake_to_zero)
        .def("scale_all_secretion_by_factor", &Secretion::scale_all_secretion_by_factor)
        .def("scale_all_uptake_by_factor", &Secretion::scale_all_uptake_by_factor)
        // built-in name-based accessors -- these return double&, so
        // exposing get/set pairs is simpler than binding the reference directly
        .def("secretion_rate", [](Secretion &s, const std::string &name) { return s.secretion_rate(name); })
        .def("set_secretion_rate", [](Secretion &s, const std::string &name, double v) { s.secretion_rate(name) = v; })
        .def("uptake_rate", [](Secretion &s, const std::string &name) { return s.uptake_rate(name); })
        .def("set_uptake_rate", [](Secretion &s, const std::string &name, double v) { s.uptake_rate(name) = v; })
        .def("saturation_density", [](Secretion &s, const std::string &name) { return s.saturation_density(name); })
        .def("net_export_rate", [](Secretion &s, const std::string &name) { return s.net_export_rate(name); });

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
        .def_readwrite("apoptotic_phagocytosis_rate", &Cell_Interactions::apoptotic_phagocytosis_rate)
        .def_readwrite("necrotic_phagocytosis_rate", &Cell_Interactions::necrotic_phagocytosis_rate)
        .def_readwrite("other_dead_phagocytosis_rate", &Cell_Interactions::other_dead_phagocytosis_rate)
        .def_readwrite("live_phagocytosis_rates", &Cell_Interactions::live_phagocytosis_rates)
        .def_readwrite("attack_rates", &Cell_Interactions::attack_rates)
        .def_readwrite("immunogenicities", &Cell_Interactions::immunogenicities)
        .def_readwrite("attack_damage_rate", &Cell_Interactions::attack_damage_rate)
        .def_readwrite("total_damage_delivered", &Cell_Interactions::total_damage_delivered)
        .def_readwrite("attack_duration", &Cell_Interactions::attack_duration)
        .def_readwrite("fusion_rates", &Cell_Interactions::fusion_rates)
        .def_property_readonly("attack_target", [](Cell_Interactions &ci) { return ci.pAttackTarget; },
             py::return_value_policy::reference)
        // built-in name-based accessors
        .def("live_phagocytosis_rate", [](Cell_Interactions &ci, const std::string &t) { return ci.live_phagocytosis_rate(t); })
        .def("attack_rate", [](Cell_Interactions &ci, const std::string &t) { return ci.attack_rate(t); })
        .def("set_attack_rate", [](Cell_Interactions &ci, const std::string &t, double v) { ci.attack_rate(t) = v; })
        .def("fusion_rate", [](Cell_Interactions &ci, const std::string &t) { return ci.fusion_rate(t); })
        .def("immunogenicity", [](Cell_Interactions &ci, const std::string &t) { return ci.immunogenicity(t); });

    // ---------------------------------------------------------------
    // Cell_Transformations -- spontaneous type-change rates.
    // ---------------------------------------------------------------
    py::class_<Cell_Transformations>(m, "CellTransformations")
        .def_readwrite("transformation_rates", &Cell_Transformations::transformation_rates)
        .def("transformation_rate", [](Cell_Transformations &ct, const std::string &t) { return ct.transformation_rate(t); })
        .def("set_transformation_rate", [](Cell_Transformations &ct, const std::string &t, double v) { ct.transformation_rate(t) = v; });

    // ---------------------------------------------------------------
    // Cell_Integrity -- damage tracking, split out from Cell_State/
    // Cell_Interactions as of the 1.14.x release line.
    // ---------------------------------------------------------------
    py::class_<Cell_Integrity>(m, "CellIntegrity")
        .def_readwrite("damage", &Cell_Integrity::damage)
        .def_readwrite("damage_rate", &Cell_Integrity::damage_rate)
        .def_readwrite("damage_repair_rate", &Cell_Integrity::damage_repair_rate);

    // ---------------------------------------------------------------
    // Phenotype -- the aggregate struct.
    // NOTE: Custom_Cell_Data is NOT a Phenotype member -- it lives
    // directly on Cell and on Cell_Definition instead (see grep below).
    // An earlier draft of this binding incorrectly assumed it was nested
    // in Phenotype; verified against the real header this time:
    //   grep -n "^class Phenotype" -A 30 core/PhysiCell_phenotype.h
    // ---------------------------------------------------------------
    py::class_<Phenotype>(m, "Phenotype")
        .def_readwrite("volume", &Phenotype::volume)
        .def_readwrite("mechanics", &Phenotype::mechanics)
        .def_readwrite("motility", &Phenotype::motility)
        .def_readwrite("death", &Phenotype::death)
        .def_readwrite("secretion", &Phenotype::secretion)
        .def_readwrite("cell_integrity", &Phenotype::cell_integrity)
        .def_readwrite("cell_interactions", &Phenotype::cell_interactions)
        .def_readwrite("cell_transformations", &Phenotype::cell_transformations)
        .def_readwrite("flagged_for_division", &Phenotype::flagged_for_division)
        .def_readwrite("flagged_for_removal", &Phenotype::flagged_for_removal);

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
        .def_readwrite("name", &Cell_Definition::name)
        .def_readwrite("type", &Cell_Definition::type)
        .def_readwrite("phenotype", &Cell_Definition::phenotype)
        .def_readonly("custom_data", &Cell_Definition::custom_data)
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
        })
        .def("set_custom_cell_rule", [](Cell_Definition &cd, py::function f) {
            g_custom_cell_rule_by_definition[&cd] = f;
            cd.functions.custom_cell_rule = python_custom_cell_rule_trampoline;
        }, "Register a Python callable custom_cell_rule(cell, phenotype, dt) hook, "
           "applied to every future create_cell() call against this definition.")
        .def("clear_custom_cell_rule", [](Cell_Definition &cd) {
            g_custom_cell_rule_by_definition.erase(&cd);
            cd.functions.custom_cell_rule = NULL;
        })
        .def("set_contact_function", [](Cell_Definition &cd, py::function f) {
            g_contact_function_by_definition[&cd] = f;
            cd.functions.contact_function = python_contact_function_trampoline;
        }, "Register a Python callable contact_function(cell, phenotype, other_cell, "
           "other_phenotype, dt) hook, called for each spring-attached neighbor. "
           "Applied to every future create_cell() call against this definition.")
        .def("clear_contact_function", [](Cell_Definition &cd) {
            g_contact_function_by_definition.erase(&cd);
            cd.functions.contact_function = NULL;
        });

    // The global template every sample project actually starts from.
    // Exposed as a module-level attribute so Python can do:
    //   my_type = pc.CellDefinition(pc.cell_defaults)
    //   my_type.name = "tumor_cell"
    m.attr("cell_defaults") = py::cast(&cell_defaults, py::return_value_policy::reference);

    // ---------------------------------------------------------------
    // Cell -- the big one.
    // Held with py::nodelete: Python must never own/destroy a Cell; it is
    // owned by the simulation's cell container. Expose position/velocity
    // as read/write via the underlying Basic_Agent accessors, and route
    // creation/removal through PhysiCell's own factory functions instead
    // of Cell's constructor/destructor.
    // ---------------------------------------------------------------
    py::class_<Cell, std::unique_ptr<Cell, py::nodelete>>(m, "Cell")
        .def_property_readonly("ID", [](Cell &c) { return c.ID; })
        .def_property("position",
            [](Cell &c) { return c.position; },
            [](Cell &c, std::vector<double> pos) { c.assign_position(pos[0], pos[1], pos[2]); })
        .def_property_readonly("velocity", [](Cell &c) { return c.velocity; })
        .def_readwrite("phenotype", &Cell::phenotype)
        .def_readwrite("custom_data", &Cell::custom_data)
        .def_readwrite("type_name", &Cell::type_name)
        .def("is_out_of_domain", [](Cell &c) { return c.is_out_of_domain; })
        .def("flag_for_removal", &Cell::flag_for_removal)
        .def("flag_for_division", &Cell::flag_for_division)
        .def("update_position", [](Cell &c, double dt) { c.update_position(dt); })
        .def("set_total_volume", &Cell::set_total_volume)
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
        })
        .def("set_custom_cell_rule", [](Cell &c, py::function f) {
            g_custom_cell_rule_by_cell[&c] = f;
            c.functions.custom_cell_rule = python_custom_cell_rule_trampoline;
        }, "Register a Python callable custom_cell_rule(cell, phenotype, dt) hook "
           "for this cell only.")
        .def("clear_custom_cell_rule", [](Cell &c) {
            g_custom_cell_rule_by_cell.erase(&c);
            c.functions.custom_cell_rule = NULL;
        })
        .def("set_contact_function", [](Cell &c, py::function f) {
            g_contact_function_by_cell[&c] = f;
            c.functions.contact_function = python_contact_function_trampoline;
        }, "Register a Python callable contact_function(cell, phenotype, other_cell, "
           "other_phenotype, dt) hook for this cell only.")
        .def("clear_contact_function", [](Cell &c) {
            g_contact_function_by_cell.erase(&c);
            c.functions.contact_function = NULL;
        });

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
        PhysiCell_globals.current_time += diffusion_dt;
    }, py::call_guard<py::gil_scoped_release>(),
       "Advance the simulation by one diffusion_dt: diffusion/decay, then cell "
       "mechanics/phenotype update, then current_time += diffusion_dt. Call this "
       "from a Python loop to actually step the simulation forward.");

    m.def("current_time", []() { return PhysiCell_globals.current_time; },
          "Current simulation time (minutes), as advanced by run_simulation_step()");

    m.def("max_time", []() { return PhysiCell_settings.max_time; },
          "Simulation end time (minutes) from the loaded config's <max_time>");

    m.def("diffusion_dt", []() { return diffusion_dt; },
          "Diffusion/mechanics time step (minutes) from the loaded config");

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
    // SVG snapshots -- resolve a coloring scheme by name rather than
    // accepting a Python callable. PhysiCell_pathology.h's cell_coloring_
    // function parameter is a raw C function pointer
    // (std::vector<std::string> (*)(Cell*)), and the model-specific
    // functions sample projects normally pass (e.g. main.cpp's
    // my_coloring_function) live in each project's own custom_modules/
    // custom.cpp -- there's no generic one to call by default. Routing
    // Python callables through here would need pybind11/functional.h
    // plus a std::function call site patched into PhysiCell_pathology.cpp,
    // which the README already flags as future work (see "What's
    // deliberately NOT wrapped"). For now, expose PhysiCell's own
    // general-purpose built-ins (PhysiCell_pathology.h) by name.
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
       "current simulation time. cell_coloring picks one of PhysiCell's built-in schemes: "
       "'by_number' (default, colors by cell type), 'live_dead', 'simple', 'cytometry', 'ki67', "
       "'cycling_quiescent', 'hematoxylin_eosin'. Set pc.svg_options.length_bar etc. beforehand "
       "to match main.cpp's PhysiCell_SVG_options.length_bar = 200 convention.");

    m.def("save_svg_legend", [](const std::string &filename, const std::string &cell_coloring) {
        create_plot_legend(filename, resolve_cell_coloring_function(cell_coloring));
    }, py::arg("filename"), py::arg("cell_coloring") = "by_number",
       "Write an SVG legend for the given cell_coloring scheme (see save_svg()), listing every "
       "registered cell type's color.");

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
    m.def("sync_cell_hooks", []() {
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
            if (pCell->functions.contact_function == python_contact_function_trampoline &&
                g_contact_function_by_cell.find(pCell) == g_contact_function_by_cell.end())
            {
                auto cb_it = g_contact_function_by_definition.find(pCD);
                if (cb_it != g_contact_function_by_definition.end())
                    g_contact_function_by_cell[pCell] = cb_it->second;
            }
        }
    }, "Backfill Python phenotype hooks (registered via CellDefinition.set_update_phenotype() "
       "etc.) onto daughter cells created by division since the last call. Division happens "
       "inside PhysiCell's own C++, not through create_cell(), so it doesn't happen "
       "automatically -- call this periodically if cells in your simulation divide and you "
       "rely on per-definition (not per-cell) hook registration.");

    m.def("all_cells", []() -> std::vector<Cell*>& {
        return *all_cells;
    }, py::return_value_policy::reference,
       "Access the global list of all cells currently in the simulation");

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
}
