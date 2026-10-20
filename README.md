# physicellpy

Python bindings (using pybind11) for many of PhysiCell's C++
classes. Currently, we use the local `PhysiCell-development` dir which 
contains 1.14.2, plus some merged PRs. The build requires CMake.

If this project gets officially accepted, it should move into https://github.com/PhysiCell-Tools and we should create a workflow that rebuilds the Python wheels when a new PhysiCell release comes out.

One important task to still do is build and test with Python 3.15 "free-threading" to see if we can speed up simulation run times using
multiple threads. It's likely that we will have issues with certain C++
data structures.

NOTE: this project has made significant use of Claude Code.

## What's wrapped

- `Cell`, `CellDefinition`, `Phenotype` and its sub-structs (`Volume`,
  `Mechanics`, `Motility`, `Death`, `Secretion`, `CellInteractions`,
  `CellTransformations`), and `CustomCellData`
- `Microenvironment`: substrate lookup, per-voxel zero-copy NumPy views,
  and whole-field (copied) views
- `create_cell`, `delete_cell`, `all_cells()`, `find_cell_definition()`
- Simulation control: `initialize()`, `setup_tissue()`, `step()`,
  `current_time()`, `max_time()`, `diffusion_dt()`
- Output: `save_multicellds()`, `save_svg()`, `save_svg_legend()`, `svg_options`
- Python phenotype hooks: `set_update_phenotype()`, `set_custom_cell_rule()`,
  `set_contact_function()`

Not wrapped yet: `Cycle_Model` / `Cycle_Data`.

## Install

From source (macOS needs `brew install libomp`):

```bash
pip install .
```

Or build with CMake directly. By default it builds against the
`PhysiCell-development/` source included in this repo; pass
`-DPHYSICELL_ROOT=...` to use a different checkout:

```bash
mkdir build && cd build && cmake .. && cmake --build . -j
export PYTHONPATH=$PWD:$PYTHONPATH
```

Prebuilt wheels for macOS (arm64), Linux, and Windows are built by the
GitHub Actions workflows in `.github/workflows/`, which you run manually.
See [docs/publishing.md](docs/publishing.md) for publishing to PyPI.

## Quick start

NOTE: test scripts are in https://github.com/rheiland/physicellpy_test

```python
import physicellpy as pc

pc.initialize("./config/PhysiCell_settings.xml")
pc.setup_tissue()   # place cells per <number_of_cells> and/or CSV initial conditions
print(len(pc.all_cells()), "cells")

folder = pc.config_folder()
pc.save_svg(f"{folder}/initial.svg")
pc.save_multicellds(f"{folder}/initial")

i = 0
while pc.current_time() < pc.max_time():
    pc.step()
    if i % 50 == 0:
        pc.save_svg(f"{folder}/snapshot{i:08d}.svg")
        pc.save_multicellds(f"{folder}/output{i:08d}")
    i += 1
```

`step()` advances the simulation by one `diffusion_dt` (diffusion/decay,
then cell updates). Saving output at regular intervals is up to you, as in
the loop above.

### Cells and the microenvironment

```python
tumor_def = pc.CellDefinition(pc.cell_defaults)   # copy the config's default type
tumor_def.name = "tumor_cell"
tumor_def.phenotype.motility.is_motile = True

c = pc.create_cell(tumor_def)
c.position = [0.0, 0.0, 0.0]
c.phenotype.secretion.set_secretion_rate("oxygen", 10.0)
c.phenotype.cell_interactions.set_attack_rate("cancer_cell", 0.1)

local = c.nearest_density_vector()   # zero-copy NumPy view of this cell's voxel

oxygen = pc.microenvironment.substrate_field("oxygen")   # copy of the whole field
nx, ny, nz = pc.microenvironment.mesh_shape
oxygen = oxygen.reshape(nz, ny, nx)
```

Per-voxel views are zero-copy. Whole-field views are copies, because BioFVM
stores each voxel's substrate concentrations in its own separate vector.

### SVG coloring

`save_svg(..., cell_coloring=...)` accepts `"by_number"` (the default, which
colors cells by type), `"live_dead"`, `"simple"`, `"cytometry"`, `"ki67"`,
`"cycling_quiescent"`, `"hematoxylin_eosin"`, or `"custom"`:

```python
def my_coloring(cell):
    # return [fill, outline, nucleus_fill, nucleus_outline]
    if cell.phenotype.death.dead:
        return ["black"] * 4
    return ["rgb(0,255,0)", "rgb(0,255,0)", "rgb(0,100,0)", "rgb(0,100,0)"]

pc.set_svg_coloring_function(my_coloring)
pc.save_svg(f"{folder}/snapshot.svg", cell_coloring="custom")
```

### Python phenotype hooks

```python
def my_update_phenotype(cell, phenotype, dt):
    if not phenotype.death.dead:
        phenotype.secretion.set_secretion_rate("oxygen", 5.0)

cancer_def = pc.find_cell_definition("cancer")
cancer_def.set_update_phenotype(my_update_phenotype)   # every cell of this type
c.set_update_phenotype(my_update_phenotype)            # or just one cell
```

Available hooks:
- `set_update_phenotype(cell, phenotype, dt)`
- `set_custom_cell_rule(cell, phenotype, dt)`
- `set_contact_function(cell, phenotype, other_cell, other_phenotype, dt)`

Each has a matching `clear_*()`. Hooks receive the real phenotype, so
changes you make affect the simulation. Hooks run from OpenMP threads and
hold the GIL while they run, so they slow down the parallel update loop.
`step()` gives daughter cells their parent definition's hooks automatically.
A hook set on a single cell is not passed on when it divides.

## Known issue??

Scripts occasionally crash (segfault or heap corruption) at Python process
exit, usually after all output has been written correctly. This has been
seen with several PhysiCell source trees, compilers, OpenMP runtimes, Python
versions, and thread counts. It is not fixed.

## To do
- test Python 3.15 free-threading (GIL-less)