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
- `run_simulation_step()` — advances the simulation by one `diffusion_dt`
  (diffusion/decay, then cell mechanics/phenotype update, then
  `current_time` advance); `current_time()`, `max_time()`, `diffusion_dt()`
  read the corresponding globals/config values
- `save_multicellds(filename_base)`, `save_svg(filename, cell_coloring, z_slice)`,
  `save_svg_legend(filename, cell_coloring)`, `svg_options` — output-file
  writers, wrapping `save_PhysiCell_to_MultiCellDS_v2` and `SVG_plot`/
  `create_plot_legend` from `modules/PhysiCell_MultiCellDS.h` and
  `modules/PhysiCell_pathology.h`
- `setup_tissue()` — generic initial-cell-placement helper (see below)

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
mkdir build && cd build
cmake ..    # defaults to PHYSICELL_ROOT=../PhysiCell_rheiland_dev (vendored in this repo)
cmake --build . -j
```

To build against a different PhysiCell checkout instead, pass
`-DPHYSICELL_ROOT=/path/to/PhysiCell`.

Produces `physicell_py.<ext>` (`.so` on Linux, `.pyd` on Windows). On macOS this
needs Apple clang + Homebrew's `libomp` (`brew install libomp`) for OpenMP support --
`CMakeLists.txt` detects and wires this up automatically.

### Known issue: intermittent crash under `PhysiCell_monolayer`; not reproduced under `PhysiCell_rheiland_dev`

Running a full simulation (`initialize()` + repeated `run_simulation_step()`)
occasionally crashes -- a `malloc: Heap corruption detected` abort or a plain
segfault, at an unpredictable point. This has been investigated at length and
is **not fixed**; treat it as a real, open risk rather than something with a
workaround. What's known:

- It crashed across every compiler/OpenMP-runtime/Python-version combination
  tried (GCC's `libgomp` and clang's `libomp`; Python 3.11 and 3.12), and
  against both vanilla PhysiCell and the `PhysiCell_monolayer` fork -- ruling
  those out as the variable that matters.
- **`omp_num_threads=1` does NOT reliably prevent it**, despite an earlier
  version of this note claiming otherwise -- that conclusion was drawn from
  too small a sample (0/8 crashes at the time) and was subsequently
  falsified by further testing (2/12 crashes at 1 thread) and by a live
  crash report at `omp_num_threads=1`.
- At least one crash signature (`Heap corruption detected` during
  `initialize()`, specifically while processing a `<cell_definition>`) occurs
  inside `initialize_cell_definitions_from_pugixml()`, which is plain
  single-threaded XML-parsing/struct-copying code -- **not** inside any
  `#pragma omp parallel for` region. That undercuts the original hypothesis
  (a data race in PhysiCell's parallel mechanics/diffusion loops,
  `core/PhysiCell_cell_container.cpp`): thread count was likely never the
  relevant variable for this particular signature, and the earlier
  clean-at-1-thread runs were probably just luck. A second signature (plain
  segfault at Python process exit, after all work completed successfully)
  may be a genuinely different bug.
- It also never reproduced in 10/10 runs of equivalent code as a standalone
  C++ program with no Python involved -- but 10 runs isn't enough to clear
  standalone C++ either, given the crash rates seen under Python.
- Debugging tools tried and ruled out as practical next steps: AddressSanitizer
  was too slow to be usable (ASan-instrumented OpenMP diffusion/mechanics
  loops didn't finish a config-load in 5+ minutes of real CPU time). Running
  under `lldb` with a breakpoint on `malloc_error_break` plus
  `MallocScribble=1 MallocPreScribble=1` looked promising at first (seemed to
  raise the crash rate to 4/4) but that was a false read from a bad `grep`
  check on the log -- corrected testing showed 6/6 clean runs under the
  debugger, i.e. running under a debugger appears to *suppress* the crash
  rather than reproduce it, consistent with a genuine timing-dependent bug
  that standard tools can't easily catch.
- One concrete, unrelated bug WAS found and fixed while investigating this:
  `initialize()` was missing `setup_signal_behavior_dictionaries()` and
  `setup_cell_rules()` -- see the comment above `initialize()` in
  `physicell_bindings.cpp`. Fixing it eliminated the constant (deterministic,
  every run) "having trouble finding X" / "Why would you ask for array[-1]?"
  warning spam and made `<cell_rules>` configs actually take effect (they
  were being silently ignored before). It did **not** change the intermittent
  crash rate (still ~2/8 in a post-fix batch, against `PhysiCell_monolayer`)
  -- confirming it wasn't the same bug, just a real bug found along the way.
- **Update:** switching `PHYSICELL_ROOT` from `PhysiCell_monolayer` to
  `PhysiCell_rheiland_dev` (another personal fork vendored in this repo,
  header-compatible with this project's bindings -- verified by diffing) has
  not reproduced the crash in 18/18 runs so far, including the exact script
  (`test_setup_tissue.py`) and settings that crashed almost every time under
  `PhysiCell_monolayer`, at both the original step count and 6x that. This is
  a strong enough sample (an underlying 20% per-run crash rate would have
  roughly a 2% chance of producing 18 clean runs by luck) to say the bug is
  probably specific to something `PhysiCell_monolayer` changed relative to
  vanilla PhysiCell -- it modifies `core/PhysiCell_cell.cpp`,
  `PhysiCell_cell_container.cpp`, `PhysiCell_phenotype.cpp`, and
  `PhysiCell_standard_models.cpp`, any of which could be where it was
  introduced -- rather than something in vanilla PhysiCell, this project's
  bindings, or the OpenMP/Python/compiler combinations tested above. This
  project now builds against `PhysiCell_rheiland_dev` by default (see
  `CMakeLists.txt`). Not yet root-caused to a specific line, and 18 runs is
  not a proof of absence -- keep an eye out for a recurrence.

Net effect: this was a real, reproducible crash under the `PhysiCell_monolayer`
source tree (observed roughly 1-in-5 to 1-in-3 per run), not caused by this
project's own bindings -- every crash site was inside PhysiCell's own code,
not binding glue code. Building against `PhysiCell_rheiland_dev` instead
appears to avoid it, though the actual root cause in `PhysiCell_monolayer`
was never pinned down to a specific line.

## Example usage

```bash
export PYTHONPATH=~/git/physicellpy/build:$PYTHONPATH
```

```python
import physicell_py as pc

# Runs PhysiCell's real startup sequence: load_PhysiCell_config_file(),
# initialize_microenvironment(), initialize_cell_definitions_from_pugixml(),
# setup_signal_behavior_dictionaries(), setup_cell_rules(), and
# create_cell_container_for_microenvironment() -- see the long comment
# above initialize() in physicell_bindings.cpp for exactly why each of
# those calls is there and in that order. The dictionary/rules calls were
# added after discovering they're only ever called from a sample project's
# own create_cell_types() (never from core/modules) -- without them, every
# name-based signal lookup silently failed and a config's <cell_rules> was
# silently never applied, no matter what its XML said.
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

### Writing output files

`save_multicellds()` and `save_svg()` wrap PhysiCell's own snapshot writers
directly -- same functions `main.cpp` calls, just reachable from Python:

```python
folder = pc.config_folder()   # from the config's <save><folder>
pc.svg_options.length_bar = 200   # mirrors main.cpp's PhysiCell_SVG_options.length_bar = 200

pc.save_svg(f"{folder}/initial.svg")           # cell_coloring="by_number" by default (colors by cell type)
pc.save_svg_legend(f"{folder}/legend.svg")
pc.save_multicellds(f"{folder}/initial")       # writes initial.xml + .mat mesh/microenvironment/cell files

for i in range(200):
    pc.run_simulation_step()
    if i % 50 == 0:
        pc.save_svg(f"{folder}/snapshot{i:08d}.svg")
        pc.save_multicellds(f"{folder}/output{i:08d}")
```

`save_svg`'s `cell_coloring` argument picks one of PhysiCell's built-in
`PhysiCell_pathology.h` coloring schemes by name -- `"by_number"` (default,
colors by cell type), `"live_dead"`, `"simple"`, `"cytometry"`, `"ki67"`,
`"cycling_quiescent"`, `"hematoxylin_eosin"` -- rather than accepting a
Python callable. `"by_number"` is the default because `"live_dead"` only
encodes death status: for any config with several cell types, every live
cell of every type renders identically under `"live_dead"` (confirmed: a
4-type, 621-cell config produced only 2 distinct fill colors total), which
looks broken. The model-specific coloring functions sample projects normally
pass (e.g.
`main.cpp`'s `my_coloring_function`) live in each project's own
`custom_modules/custom.cpp`, so there's no generic one to default to; wiring
an arbitrary Python callable through would need `pybind11/functional.h` plus
a `std::function` call site patched into `PhysiCell_pathology.cpp` --
the same kind of C++-side change already called out under "What's
deliberately NOT wrapped" for the phenotype hooks.

### What `initialize()` deliberately does NOT do

It does not call `create_cell_types()` or a sample project's own
`setup_tissue()` -- both live in each sample project's own
`custom_modules/custom.cpp`, which this module never compiles in, and
`create_cell_types()` in particular is genuinely model-specific (custom
phenotype/rule wiring). After `pc.initialize(...)`, call `pc.setup_tissue()`
for the common case (see below), or place cells yourself via
`pc.create_cell(...)` + setting `.position` for anything more custom.

### `setup_tissue()`

Most sample projects' `setup_tissue()` boils down to a pattern that isn't
actually model-specific: place `parameters.ints("number_of_cells")` cells of
every registered cell type at random positions across the domain, then load
any CSV-specified cells (`<initial_conditions><cell_positions type="csv">`)
and apply `<initial_parameter_distributions>`. `pc.setup_tissue()`
reimplements exactly that (verified against several sample projects'
`custom.cpp`, e.g. `tests/basic_cancer_immune_drug/custom_modules/custom.cpp`)
using only `Cell_Definition`/`Microenvironment` APIs already available to
Python -- it never references a cell type by name, so it works against any
config:

```python
pc.initialize("./config/PhysiCell_settings.xml")
pc.setup_tissue()   # random placement per <number_of_cells>, and/or CSV-loaded cells
print(len(pc.all_cells()), "cells placed")
```

If a config sets `<number_of_cells>0</number_of_cells>` and disables CSV
loading, `setup_tissue()` is a no-op -- same as the C++ version would be.
For anything genuinely custom (a specific initial geometry, non-uniform
seeding), write it in Python instead, the way `tests/run_sim.py` places
cells manually.

## Driving the simulation loop from Python

`run_simulation_step()` is `main.cpp`'s per-iteration loop body (diffusion/
decay via `microenvironment.simulate_diffusion_decay(diffusion_dt)`, then
`Cell_Container::update_all_cells(current_time)`, then advancing
`current_time` by `diffusion_dt`) exposed as one call, so a Python `while`
loop reproduces the real simulation:

```python
while pc.current_time() < pc.max_time():
    pc.run_simulation_step()
```

What's still not wrapped is `main.cpp`'s periodic-save bookkeeping
(`next_full_save_time`/`next_SVG_save_time`, the report file, etc.) --
call `save_multicellds()` / `save_svg()` yourself at whatever cadence you
want, as in the "Writing output files" example above.
