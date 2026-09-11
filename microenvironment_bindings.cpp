// microenvironment_bindings.cpp
//
// Zero-copy NumPy views over BioFVM's Microenvironment.
//
// THE CORE PROBLEM
// -----------------
// BioFVM stores substrate concentrations as:
//
//     std::vector< std::vector<double> > density_vectors;
//
// one inner std::vector<double> per voxel, each of length
// number_of_densities(). This is convenient in C++ (density_vector(i)
// returns a reference you can push_back into during setup) but it means
// the data for a *single voxel* is contiguous, while the data for a
// *single substrate across the whole mesh* is NOT contiguous -- each
// voxel's vector is a separate heap allocation. NumPy arrays need
// contiguous (or at least strided-but-regular) memory, so there are two
// honest options, not one:
//
//   (a) Per-voxel view: real zero-copy. A voxel's concentration vector
//       is one contiguous double[], so we can hand NumPy a pointer
//       directly into it.
//
//   (b) Whole-field-for-one-substrate view: NOT safely zero-copyable
//       against PhysiCell's stock memory layout, because voxel i's data
//       and voxel i+1's data aren't guaranteed adjacent. The honest
//       options are:
//         (b1) copy into a fresh contiguous NumPy array each time you
//              want a whole-field snapshot (simple, safe, costs a copy)
//         (b2) patch BioFVM to store density_vectors as ONE flat
//              std::vector<double> of size num_voxels * num_densities
//              instead of a vector of vectors -- then (a) and (b) both
//              become true zero-copy views. Sketched at the bottom.
//
// LIFETIME
// --------
// A NumPy array wrapping raw C++ memory must not outlive that memory.
// pybind11 handles this with a py::capsule "base" object: we attach the
// owning Microenvironment (or Cell) as the array's base, so NumPy
// increments its refcount and the C++ memory can't be freed while a
// Python array still points into it. We are NOT using py::nodelete here
// because the capsule mechanism is what's actually protecting lifetime;
// nodelete is a separate concern from the earlier Cell binding.

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/numpy.h>

#include "../BioFVM/BioFVM_microenvironment.h"
#include "../core/PhysiCell_cell.h"

namespace py = pybind11;
using namespace BioFVM;

void add_microenvironment_bindings(py::module_ &m)
{
    py::class_<Microenvironment>(m, "Microenvironment")
        .def("find_density_index", &Microenvironment::find_density_index,
             "Index of the named substrate (as registered in the config's "
             "<microenvironment_setup>), or -1 if no substrate has this name")
        // Same call run_simulation_step() makes internally every step --
        // exposed directly too, for scripts that need diffusion/decay
        // without the mechanics/phenotype update that call also does (e.g.
        // pre-conditioning a microenvironment's substrate fields before
        // any cells are actually simulated). No Python callbacks run
        // inside this call (unlike update_all_cells()), so releasing the
        // GIL here is a pure performance win, not a deadlock-avoidance
        // requirement.
        .def("simulate_diffusion_decay", &Microenvironment::simulate_diffusion_decay,
             py::arg("dt"), py::call_guard<py::gil_scoped_release>(),
             "Advance substrate diffusion/decay by dt, without touching any cells")
        .def("density_name", [](Microenvironment &M, int i) { return M.density_names[i]; },
             "Name of the substrate at this index")
        .def_property_readonly("number_of_densities",
            [](Microenvironment &M) { return M.number_of_densities(); },
            "Number of diffusible substrates registered in the microenvironment")
        .def_property_readonly("number_of_voxels",
            [](Microenvironment &M) { return M.number_of_voxels(); },
            "Total number of mesh voxels")

        // ---- (a) per-voxel view: TRUE zero-copy ----
        // One voxel's density_vector(i) is a single contiguous
        // std::vector<double> of length number_of_densities(). We hand
        // NumPy a pointer straight into it.
        .def("density_vector_view", [](Microenvironment &M, int voxel_index) -> py::array_t<double> {
            std::vector<double> &vec = M.density_vector(voxel_index);
            // capsule keeps M alive as long as the returned array exists;
            // note this ties to the *Microenvironment*, not just this one
            // voxel's vector, since that's the object whose destructor
            // would actually free the memory.
            py::capsule keep_alive(&M, [](void *) { /* no-op: M is owned elsewhere */ });
            return py::array_t<double>(
                { (py::ssize_t) vec.size() },        // shape
                { sizeof(double) },                  // strides
                vec.data(),                          // raw pointer -- zero copy
                keep_alive
            );
        }, py::return_value_policy::reference_internal,
           "Zero-copy view of one voxel's concentrations, ordered by substrate index")

        // ---- (b1) whole-field-for-one-substrate: COPY, but convenient ----
        // Walks every voxel's vector and gathers substrate `s` into a
        // fresh contiguous buffer. O(num_voxels) copy, unavoidable given
        // stock BioFVM's memory layout (see header comment).
        .def("substrate_field", [](Microenvironment &M, int substrate_index) -> py::array_t<double> {
            size_t n = M.number_of_voxels();
            py::array_t<double> out(n);
            auto buf = out.mutable_unchecked<1>();
            for (size_t i = 0; i < n; i++)
                buf(i) = M.density_vector(i)[substrate_index];
            return out;
        }, "Copy of one substrate's concentration across every voxel (flat, not reshaped to mesh dims)")

        .def("substrate_field", [](Microenvironment &M, const std::string &name) -> py::array_t<double> {
            int s = M.find_density_index(name);
            if (s < 0) throw py::key_error("no such substrate: " + name);
            size_t n = M.number_of_voxels();
            py::array_t<double> out(n);
            auto buf = out.mutable_unchecked<1>();
            for (size_t i = 0; i < n; i++)
                buf(i) = M.density_vector(i)[s];
            return out;
        }, "Copy of one substrate's concentration across every voxel, looked up by name")

        // ---- voxel centers, for reshaping the flat field above into
        // an (x, y, z) grid on the Python side if the mesh is Cartesian ----
        .def_property_readonly("mesh_shape", [](Microenvironment &M) {
            return std::make_tuple(M.mesh.x_coordinates.size(),
                                    M.mesh.y_coordinates.size(),
                                    M.mesh.z_coordinates.size());
        }, "(nx, ny, nz) voxel counts along each axis, for reshaping a flat "
           "substrate_field() array back into a grid")
        .def_property_readonly("mesh_axes", [](Microenvironment &M) {
            // zero-copy views of the axis coordinate vectors themselves --
            // these ARE stored as single contiguous vectors, so (a)'s
            // technique applies directly.
            auto make_view = [&](std::vector<double> &axis) {
                py::capsule keep_alive(&M, [](void *) {});
                return py::array_t<double>({ (py::ssize_t) axis.size() }, { sizeof(double) },
                                            axis.data(), keep_alive);
            };
            return py::make_tuple(make_view(M.mesh.x_coordinates),
                                   make_view(M.mesh.y_coordinates),
                                   make_view(M.mesh.z_coordinates));
        }, "(x_coords, y_coords, z_coords) voxel-center coordinate arrays, one per axis")
        .def_property_readonly("bounding_box", [](Microenvironment &M) {
            // [Xmin, Ymin, Zmin, Xmax, Ymax, Zmax] -- same layout as the C++
            // member, needed for the same reason sample projects' own
            // setup_tissue() read it: to place cells across the whole domain.
            return M.mesh.bounding_box;
        }, "[Xmin, Ymin, Zmin, Xmax, Ymax, Zmax] extent of the simulation domain");

    // The global microenvironment instance itself, populated by
    // pc.initialize(config_path). Exposed so Python can immediately do
    // pc.microenvironment.substrate_field("oxygen") etc. without needing
    // its own reference-passing plumbing.
    m.attr("microenvironment") = py::cast(&microenvironment, py::return_value_policy::reference);
}

// ---------------------------------------------------------------------
// (b2) THE PATCH: making the whole-field case ALSO zero-copy
// ---------------------------------------------------------------------
// If profiling shows the per-step copy in substrate_field() actually
// matters (it usually only does for large meshes read every timestep),
// the fix is upstream of pybind11 entirely: change BioFVM's storage from
//     std::vector< std::vector<double> > density_vectors;
// to
//     std::vector<double> density_vectors_flat;   // size = num_voxels * num_densities
// with density_vector(i) rewritten to return a pointer/span into
// &density_vectors_flat[i * num_densities] instead of a separate
// heap-allocated vector. That's a real change to BioFVM_microenvironment.h/.cpp,
// not just the bindings -- every existing call site that does
// density_vector(i)[s] or density_vector(i).push_back(...) still compiles
// against a std::vector<double>-like interface if you wrap the flat
// storage behind a thin span/view type, but push_back-during-setup
// semantics need to be handled once at initialization rather than per-step.
//
// Once that's done, the pybind11 side is simple: expose the flat buffer
// directly with NumPy's native 2D shape/stride machinery --
//
//   .def("all_substrates_view", [](Microenvironment &M) {
//       py::capsule keep_alive(&M, [](void *) {});
//       size_t nv = M.number_of_voxels(), ns = M.number_of_densities();
//       return py::array_t<double>(
//           { (py::ssize_t) nv, (py::ssize_t) ns },              // shape
//           { (py::ssize_t)(ns * sizeof(double)), sizeof(double) }, // strides
//           M.density_vectors_flat.data(),
//           keep_alive
//       );
//   })
//
// giving Python a true (num_voxels, num_substrates) zero-copy NumPy array
// that reads AND writes directly into BioFVM's memory -- mutating it from
// Python (e.g. `field[:, 0] += 1.0`) changes the live simulation state
// with no copy in either direction. This is the right target if you're
// doing anything performance-sensitive (RL environments stepping the
// simulation every frame, custom diffusion-adjacent Python code, etc.);
// until then, substrate_field()'s per-call copy is the simpler and safer
// starting point.
