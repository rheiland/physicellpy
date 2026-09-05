# Wrapping PhysiCell's `/core` classes with pybind11

## Why this is different from VTK's approach

VTK auto-generates its Python wrappers from parsed headers because it has
thousands of classes with a consistent macro-based style
(`vtkTypeMacro`, `vtkSetMacro`, etc.) that a parser can exploit. PhysiCell
is a much smaller codebase (a few dozen classes in `/core`) with irregular
conventions (raw public members, function pointers as struct fields,
`operator[]` overloads, global vectors like `all_cells`) that don't lend
themselves to automatic generation. Hand-writing the bindings with
pybind11 is both less work and more correct here.

## What's wrapped

- `Custom_Cell_Data` — dict-like access to per-cell custom variables
- `Volume`, `Mechanics`, `Motility`, `Death`, `Secretion`,
  `Cell_Interactions`, `Cell_Transformations` — all the `Phenotype`
  sub-structs commonly read/written from rules or Python-side logic
- `Phenotype` — the aggregate, now including secretion/interactions/transformations
- `Cell_Definition` — the template used when creating cells
- `Cell` — position, velocity (read-only), phenotype, division/removal flags,
  plus a zero-copy view of its local substrate concentrations
- `Microenvironment` — substrate lookup, per-voxel zero-copy views, and
  whole-field (copying) views; see `microenvironment_bindings.cpp`
- Module-level `create_cell`, `delete_cell`, `all_cells()` — routed through
  PhysiCell's own factory functions, not `Cell`'s constructor, so the
  `Cell_Container`'s spatial indexing doesn't get corrupted

Rate lookups on `Secretion`/`Cell_Interactions`/`Cell_Transformations` use
PhysiCell's own built-in name-based accessors (`secretion_rate("oxygen")`,
`attack_rate("macrophage")`, `transformation_rate("stem_cell")`, etc.) --
these already exist on the real C++ classes and resolve substrate/cell-type
names internally, so the bindings call straight through rather than
re-deriving the lookup logic.

## Microenvironment: NumPy views, and their real limits

BioFVM stores concentrations as `std::vector<std::vector<double>>` — one
heap-allocated vector per voxel. That shape matters for what's actually
zero-copyable:

| Access pattern | Zero-copy? | Method |
|---|---|---|
| One voxel, all substrates | **Yes** — contiguous | `density_vector_view(i)` |
| One cell's local voxel | **Yes** — same as above | `cell.nearest_density_vector()` |
| Mesh axis coordinates | **Yes** — stored as flat vectors | `mesh_axes` |
| One substrate, all voxels | **No** — voxels aren't adjacent in memory | `substrate_field(name)` (copies) |
| Whole field, all voxels × substrates | **No**, not without a storage patch | not exposed as-is |

The per-voxel case is a real zero-copy `py::array_t` built directly over
`std::vector<double>::data()`, with a `py::capsule` tying the array's
lifetime to the owning `Microenvironment`/`Cell` so it can't be freed out
from under NumPy. The whole-field case is honestly a copy — looping
`density_vector(i)[s]` across voxels — because the per-voxel vectors
aren't laid out back-to-back in memory. `microenvironment_bindings.cpp`
has a fully worked-out sketch of the upstream patch (flattening
`density_vectors` into one contiguous buffer) that would make the
whole-field case zero-copy too, including read/write mutation from
Python — worth doing if you're stepping the simulation every frame from
Python (e.g. an RL environment) rather than just sampling checkpoints.

## What's deliberately NOT wrapped (yet)

- `Cycle_Model` / `Cycle_Data` — nontrivial state machine, needs its own
  design pass if you want Python to drive cell-cycle transitions directly
- `Cell_Integrity` — introduced in recent releases (damage moved out of
  `Cell_State`); version-sensitive, see the comment in
  `physicell_bindings.cpp` before adding it
- Function-pointer phenotype hooks (`volume.update`, `custom_rule`, etc.)
  — wrappable via `pybind11/functional.h` so Python callables can serve as
  callbacks, but this needs the C++ call site to actually invoke through a
  `std::function`, which means patching a few PhysiCell headers rather
  than just wrapping them as-is

## Build

```bash
git clone https://github.com/MathCancer/PhysiCell.git
mkdir build && cd build
cmake .. -DPHYSICELL_ROOT=../PhysiCell
cmake --build . -j
```

Produces `physicell_py.<ext>` (`.so` on Linux, `.pyd` on Windows).

## Example usage

```bash
export PYTHONPATH=~/git/physicellpy/build:$PYTHONPATH
```

```python
import physicell_py as pc

# Runs PhysiCell's real startup sequence: load_PhysiCell_config_file(),
# initialize_microenvironment(), initialize_cell_definitions_from_pugixml(),
# and create_cell_container_for_microenvironment() -- see the long comment
# above initialize() in physicell_bindings.cpp for exactly why each of
# those four calls is there and in that order.
pc.initialize("./config/PhysiCell_settings.xml")

# cell_defaults is now populated from your XML's <cell_definitions> --
# NOT the bare, unconfigured values you'd get from pc.CellDefinition()
print(pc.cell_defaults.name, pc.cell_defaults.phenotype.volume.total)

# build a new type by copying cell_defaults, PhysiCell's own convention
tumor_def = pc.CellDefinition(pc.cell_defaults)
tumor_def.name = "tumor_cell"
tumor_def.phenotype.motility.is_motile = True

c = pc.create_cell(tumor_def)
c.position = [0.0, 0.0, 0.0]

for cell in pc.all_cells():
    print(cell, cell.position, cell.phenotype.volume.total)

# secretion, by substrate name (built into PhysiCell's own Secretion class)
c.phenotype.secretion.set_secretion_rate("oxygen", 10.0)

# attack rate against another cell type, by name
c.phenotype.cell_interactions.set_attack_rate("cancer_cell", 0.1)

# zero-copy view of this cell's local substrate concentrations
local = c.nearest_density_vector()   # numpy array, no copy
print(local)

# whole-field snapshot for one substrate, via the global microenvironment
# (this one DOES copy -- see the NumPy views section below)
oxygen_field = pc.microenvironment.substrate_field("oxygen")
nx, ny, nz = pc.microenvironment.mesh_shape
oxygen_grid = oxygen_field.reshape(nz, ny, nx)  # BioFVM's voxel ordering is z-major
```

### What `initialize()` deliberately does NOT do

It does not call `create_cell_types()` or `setup_tissue()` -- both are
user/model-specific functions that live in each sample project's own
`custom_modules/custom.cpp`, and there's no generic version of "place my
initial cells" to call on your behalf. After `pc.initialize(...)`,
placing cells (via `pc.create_cell(...)` + setting `.position`) is your
own Python-side logic to write.

## Biggest gotcha: the simulation main loop stays in C++

PhysiCell's actual time-stepping (`PhysiCell_standard_modules.cpp`'s
`do_mechanics`, diffusion solve, etc.) is not wrapped here — this gives
Python *inspection and setup* access to cells, not a Python-driven
simulation loop. If the goal is to script whole simulations from Python
(rather than just read/modify cell state at checkpoints), you'd also wrap
a `run_simulation_step(dt)` free function and call it from a Python `for`
loop, which is a much lighter lift than replacing the loop itself.
