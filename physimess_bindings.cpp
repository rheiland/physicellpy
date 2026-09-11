// physimess_bindings.cpp
//
// pybind11 wrapping of the PhysiMeSS addon (addons/PhysiMeSS/) -- ECM
// fibres modeled as agents (cylindrical rods with length/radius/
// orientation) alongside ordinary cells, with cell-fibre mechanics
// (pushing, rotating, crosslinking, degradation).
//
// PhysiMeSS_Agent/_Fibre/_Cell are real C++ subclasses of PhysiCell::Cell
// (Cell has a virtual destructor, so it's polymorphic -- pybind11 can
// register derived classes normally). Cell creation still goes through
// this module's existing create_cell() binding unmodified:
// create_cell(Cell_Definition&) already dispatches through
// cd.functions.instantiate_cell if set (core/PhysiCell_cell.cpp), so all
// that's needed here is a way to point a Cell_Definition's
// instantiate_cell/update_velocity/plot_agent_SVG/plot_agent_legend at
// the right PhysiMeSS functions -- see setup_physimess_cell_definition()
// below, which does that in one call instead of exposing four raw
// function-pointer fields to Python.
//
// The actual instantiate_physimess_fibre()/_cell() factory functions are
// NOT part of the addon itself -- they're one-liners
// (`return new PhysiMeSS_Fibre;`) defined by hand in every sample
// project's own custom.cpp (see sample_projects/physimess/custom_modules/
// custom.cpp). Redefined here for the same reason.

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "PhysiMeSS.h"

namespace py = pybind11;
using namespace PhysiCell;

static Cell *instantiate_physimess_fibre() { return new PhysiMeSS_Fibre; }
static Cell *instantiate_physimess_cell() { return new PhysiMeSS_Cell; }

void add_physimess_bindings(py::module_ &m)
{
    py::class_<PhysiMeSS_Fibre, Cell, std::unique_ptr<PhysiMeSS_Fibre, py::nodelete>>(m, "PhysiMeSSFibre")
        .def_readwrite("length", &PhysiMeSS_Fibre::mLength, "Fibre length (micron), set by assign_fibre_orientation()")
        .def_readwrite("radius", &PhysiMeSS_Fibre::mRadius, "Fibre (cylinder) radius (micron), set by assign_fibre_orientation()")
        .def_readwrite("crosslink_count", &PhysiMeSS_Fibre::X_crosslink_count,
             "Number of other fibres this fibre is currently crosslinked to")
        .def("assign_fibre_orientation", &PhysiMeSS_Fibre::assign_fibre_orientation,
             "Set length/radius from this cell's own custom_data ('fibre_length', "
             "'length_normdist_sd', 'fibre_radius') and pick an orientation (random, "
             "or from 'fibre_angle'/'angle_normdist_sd' if custom_data['anisotropic_fibres'] "
             "is set). Call once right after create_cell()+assign_position() for a fibre, "
             "matching every PhysiMeSS sample project's own setup_tissue().")
        .def("check_out_of_bounds", [](PhysiMeSS_Fibre &f, std::vector<double> position) {
            f.check_out_of_bounds(position);
        }, py::arg("position"),
           "Re-roll this fibre's orientation (up to 10 attempts) if its endpoints -- "
           "computed from position +/- length*orientation -- fall outside the domain. "
           "Call after assign_fibre_orientation(); remove_physimess_out_of_bounds_fibres() "
           "removes anything that still fails after this.");

    py::class_<PhysiMeSS_Cell, Cell, std::unique_ptr<PhysiMeSS_Cell, py::nodelete>>(m, "PhysiMeSSCell")
        .def_readwrite("stuck_counter", &PhysiMeSS_Cell::stuck_counter,
             "Consecutive steps this cell has been mechanically stuck against a fibre")
        .def_readwrite("unstuck_counter", &PhysiMeSS_Cell::unstuck_counter,
             "Consecutive steps since this cell last broke free from a fibre");

    m.def("is_fibre", [](py::object obj) {
        if (py::isinstance<Cell_Definition>(obj))
            return isFibre(obj.cast<Cell_Definition *>());
        return isFibre(obj.cast<Cell *>());
    }, "True if this Cell or CellDefinition is a fibre type -- decided purely by name "
       "(case-sensitive substring match on 'ecm', 'matrix', 'fiber', 'fibre', or 'rod'; "
       "see PhysiMeSS_fibre.cpp). No separate registration step exists -- naming a "
       "CellDefinition 'ecm' (etc.) in your XML is what makes it a fibre type.");

    m.def("fibre_cell_definitions", []() {
        std::vector<Cell_Definition *> *raw = getFibreCellDefinitions();
        std::vector<Cell_Definition *> result(*raw);
        delete raw;  // getFibreCellDefinitions() new's this fresh every call
        return result;
    }, py::return_value_policy::reference,
       "Every currently-registered CellDefinition that is_fibre() considers a fibre type.");

    m.def("setup_physimess_cell_definition", [](Cell_Definition &cd, bool is_fibre) {
        cd.functions.instantiate_cell = is_fibre ? instantiate_physimess_fibre : instantiate_physimess_cell;
        cd.functions.update_velocity = physimess_update_cell_velocity;
        cd.functions.plot_agent_SVG = fibre_agent_SVG;
        cd.functions.plot_agent_legend = fibre_agent_legend;
    }, py::arg("cell_definition"), py::arg("is_fibre") = false,
       "Wire a CellDefinition up for PhysiMeSS -- equivalent to the handful of "
       "cd->functions.xxx = ... lines every PhysiMeSS sample project's own "
       "create_cell_types() writes by hand. is_fibre=True makes create_cell() "
       "construct a PhysiMeSSFibre (mechanically a rigid rod) instead of a "
       "PhysiMeSSCell for this type -- call is_fibre()/fibre_cell_definitions() "
       "to decide which, matching the name-based convention every PhysiMeSS "
       "config already relies on. Call this on every registered CellDefinition "
       "(pc.cell_defaults included) before creating any cells of that type -- "
       "instantiate_cell is read once, at create_cell() time.");

    m.def("physimess_mechanics", [](double dt) { physimess_mechanics(dt); }, py::arg("dt"),
          "Advance fibre-fibre/cell-fibre neighbor tracking and crosslinking. Self-gates "
          "on a static last-update-time (same pattern Cell_Container::update_all_cells "
          "uses internally), so it's safe to call unconditionally every "
          "diffusion step -- matches main.cpp's own call site exactly: "
          "pc.physimess_mechanics(pc.mechanics_dt()) right before pc.run_simulation_step().");

    m.def("remove_physimess_out_of_bounds_fibres", []() { remove_physimess_out_of_bounds_fibres(); },
          "Delete any fibre still out-of-bounds after check_out_of_bounds()'s re-roll "
          "attempts were exhausted. Call once after placing all fibres during setup, "
          "matching every PhysiMeSS sample project's own setup_tissue().");
}
