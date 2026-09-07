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
- Python-callable phenotype hooks -- `CellDefinition`/`Cell`
  `.set_update_phenotype()`, `.set_custom_cell_rule()`, `.set_contact_function()`
  (and matching `.clear_*()`), plus module-level `sync_cell_hooks()` (see below)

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

## Build

```bash
mkdir build && cd build
cmake ..    # defaults to PHYSICELL_ROOT=../PhysiCell-development (vendored in this repo)
cmake --build . -j
```

To build against a different PhysiCell checkout instead, pass
`-DPHYSICELL_ROOT=/path/to/PhysiCell`.

Produces `physicellpy.<ext>` (`.so` on Linux, `.pyd` on Windows). On macOS this
needs Apple clang + Homebrew's `libomp` (`brew install libomp`) for OpenMP support --
`CMakeLists.txt` detects and wires this up automatically.

### Packaging (`pip install`)

`pyproject.toml` wraps the same `CMakeLists.txt` via `scikit-build-core` --
there's no separate/parallel build system to keep in sync. Local install:

```bash
python -m venv .venv && source .venv/bin/activate
pip install .
```

The compiled module has no accompanying pure-Python package directory (it
*is* the package), and installs straight to site-packages root per
`[tool.scikit-build] wheel.packages = []` and `CMakeLists.txt`'s
`install(TARGETS physicellpy DESTINATION .)`.

By default this links Homebrew's `libomp.dylib` by absolute path (`otool -L`
the built `.so` to check) -- fine locally, but that exact path has to exist
on any other machine you copy the `.so`/wheel to. Two ways to move this to
another Mac:

1. **Copy the source and build there** (simplest, most robust -- just needs
   `brew install libomp` and a C++ toolchain on the target machine):
   ```bash
   git clone/copy this repo, then on the target Mac:
   pip install .
   ```
2. **Build a portable wheel here and copy just the `.whl`** -- needed if the
   target Mac shouldn't need a C++ toolchain, but only works if its CPU
   architecture (arm64 vs. Intel) and Python minor version match the wheel's
   tag (`cp312-macosx_..._arm64` etc. -- `pip install some.whl` refuses a
   mismatched tag outright, it won't silently do the wrong thing):
   ```bash
   pip install build delocate
   MACOSX_DEPLOYMENT_TARGET=12.0 python -m build --wheel --outdir dist
   delocate-wheel -w dist_fixed dist/physicellpy-*.whl   # bundles libomp.dylib
                                                           # into the wheel itself,
                                                           # removing the Homebrew
                                                           # path dependency entirely
   # copy dist_fixed/*.whl to the other Mac, then there:
   pip install physicellpy-*.whl
   ```
   `MACOSX_DEPLOYMENT_TARGET=12.0` controls the wheel's *filename* tag (read
   from the env var, independent of the compiled binary's actual minimum
   OS -- set via `CMAKE_OSX_DEPLOYMENT_TARGET` in `CMakeLists.txt`, defaulted
   to 12.0 there too). `delocate-wheel` may still raise the final tag above
   that if a bundled dependency itself requires newer macOS than requested
   (verified: Homebrew's `libomp` build required bumping 12.0 -> 15.0 here) --
   that's a real constraint, not a bug to work around.

   This manual, standalone `delocate-wheel` invocation *auto-raises* the tag
   rather than failing. `cibuildwheel`'s own repair step does not extend it
   the same courtesy -- confirmed on a real CI run (`build-macos-wheels.yml`):
   forcing `MACOSX_DEPLOYMENT_TARGET=12.0` there produced a hard failure
   ("Library dependencies do not satisfy target MacOS version 12.0") the
   moment that runner's Homebrew `libomp` needed 14.0 instead. The CI
   workflows deliberately do NOT set this env var for exactly that reason --
   see `build-macos-wheels.yml`'s comment and `CMakeLists.txt`'s
   `CIBUILDWHEEL`-aware guard around the 12.0 default. If you hit the same
   error running this recipe by hand, just drop the `MACOSX_DEPLOYMENT_TARGET=12.0`
   prefix and let the tag reflect whatever your machine's Homebrew `libomp`
   actually needs.

Verified end-to-end: built a wheel, ran `delocate-wheel` on it, installed
the *wheel alone* (no local checkout, no `pip install .`) into a fresh venv,
and ran a real simulation against it successfully -- `otool -L` on the
installed `.so` at that point showed only `@loader_path`-relative and
system libraries, no remaining Homebrew dependency.

### Publishing to PyPI

Everything needed is in this repo already: `LICENSE` (MIT), full metadata
in `pyproject.toml` (author, classifiers, project URLs), and four
`workflow_dispatch`-only GitHub Actions workflows --
`build-macos-wheels.yml` (arm64 + x86_64, native runners),
`build-linux-wheels.yml`, `build-windows-wheels.yml`, and
`publish-pypi.yml` (builds the sdist plus all three platforms' wheels, then
publishes). None of the wheel-building workflows run automatically on
push/PR by design -- trigger them by hand from the Actions tab, or with
`gh workflow run <file>.yml`.

**What's NOT done, and can't be done from here** -- PyPI publishing uses
[Trusted Publishing](https://docs.pypi.org/trusted-publishers/) (OIDC,
no API token stored as a repo secret), which requires one-time setup on
PyPI's own website, tied to your account:

1. Create accounts (if you don't already have them) at
   [pypi.org](https://pypi.org/account/register/) and separately at
   [test.pypi.org](https://test.pypi.org/account/register/) -- these are
   two different sites with two different accounts/logins.
2. On **both** sites, add a pending trusted publisher for a project named
   `physicellpy` that doesn't exist yet (PyPI supports registering a
   trusted publisher before the first upload): PyPI account -> Publishing ->
   "Add a new pending publisher", with:
   - Owner: `rheiland`, Repository: `physicellpy`
   - Workflow filename: `publish-pypi.yml`
   - Environment name: `pypi` (on pypi.org) / `testpypi` (on test.pypi.org)
     -- these must match the environment names `publish-pypi.yml`'s
     `publish` job actually uses.
3. In this repo's Settings -> Environments, create two environments named
   exactly `pypi` and `testpypi` (matching step 2). Consider adding a
   required-reviewer protection rule on `pypi` specifically, so a real
   release needs a manual approval click even if the workflow triggers
   automatically from a GitHub Release.
4. **Test on TestPyPI first**: Actions tab -> "Publish to PyPI" -> Run
   workflow -> target: `testpypi`. Verify the resulting package actually
   installs (`pip install -i https://test.pypi.org/simple/ physicellpy`)
   before ever running with target `pypi` or publishing a real GitHub
   Release (which always publishes to real PyPI, no target choice).

None of steps 1-4 can be done by an agent -- they require your own PyPI
login. Nothing in `publish-pypi.yml` has actually been run end-to-end
either (same caveat as the Windows/Linux wheel workflows -- see their own
files' comments); the TestPyPI dry run in step 4 is where you'd find out.

### Known issue: intermittent crash, present regardless of source tree/Python version

*(This project has since moved on to `PhysiCell-development` as the default
`PHYSICELL_ROOT` -- for git-tracking reasons unrelated to this investigation,
`PhysiCell_rheiland_dev` lived outside version control here. The investigation
log below is kept as a historical record, including a since-falsified
"switching source tree fixes it" theory -- see the recurrence note at the
end before drawing conclusions from the middle of this section.)*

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

- **Recurrence (2026-09-03):** the crash reproduced again, this time against
  `PhysiCell-development` (the current default source tree, a third one
  tried) under Python 3.15.0rc2 in a fresh venv (`~/venv_3.15_pybind11`) --
  `tests/test1.py` crashed 5/6 runs, and a much smaller repro (just
  `initialize()` + `cell_type_names()`, no runtime cell-type registration)
  still crashed 2/6. This **falsifies the "switching source tree fixes it"
  conclusion above** -- that 18/18-clean result was still just a large but
  finite sample, not proof the bug lives in `PhysiCell_monolayer`
  specifically. Same signature as always: the script's own output
  completes correctly (confirmed by diffing full logs -- every print
  statement, including the final one, executes and produces correct
  output) and the crash (`SIGSEGV` or `SIGKILL`, no Python traceback) hits
  during interpreter shutdown afterward. Consistent with the standalone-C++
  data point earlier in this list, and with more cell-type-registration
  activity correlating with a higher crash rate (`test1.py`'s 5/6 vs. the
  minimal repro's 2/6) rather than a different bug -- more allocator
  activity between the actual corruption and process exit gives it more
  chances to be detected before exit, not more chances to happen.

Net effect: this is a real, still-unresolved, intermittent crash at Python
process exit, reproduced under three different vendored source trees
(`PhysiCell_monolayer`, `PhysiCell_rheiland_dev` -- eventually -- and
`PhysiCell-development`) and three Python versions (3.11, 3.12, 3.15rc2).
No combination of source tree, compiler, OpenMP runtime, Python version, or
thread count tried so far has proven reliably safe -- every "clean" result
in this log turned out to be a finite sample that later saw a recurrence,
not a fix. Treat any script using this module as having a real, unquantified
per-run chance of crashing at exit, and don't trust a small number of clean
runs as evidence a particular configuration is safe. Every crash site found
so far has been inside PhysiCell's own code, not this project's binding glue
code.

## Example usage

```bash
export PYTHONPATH=~/git/physicellpy/build:$PYTHONPATH
```

```python
import physicellpy as pc

# Runs PhysiCell's real startup sequence: load_PhysiCell_config_file(),
# initialize_microenvironment(), initialize_default_cell_definition(),
# initialize_cell_definitions_from_pugixml(),
# setup_signal_behavior_dictionaries(), setup_cell_rules(), and
# create_cell_container_for_microenvironment() -- see the long comment
# above initialize() in physicell_bindings.cpp for exactly why each of
# those calls is there and in that order. The default-cell-definition,
# dictionary, and rules calls were added after discovering they're only
# ever called from a sample project's own create_cell_types() (never from
# core/modules) -- without initialize_default_cell_definition() in
# particular, no cell ever moved at all (see "Fixed bug: cells never moved"
# below). Without the dictionary/rules calls, every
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
`"cycling_quiescent"`, `"hematoxylin_eosin"` -- or `"custom"` for a
Python-defined one. `"by_number"` is the default because `"live_dead"` only
encodes death status: for any config with several cell types, every live
cell of every type renders identically under `"live_dead"` (confirmed: a
4-type, 621-cell config produced only 2 distinct fill colors total), which
looks broken. The model-specific coloring functions sample projects normally
pass (e.g. `main.cpp`'s `my_coloring_function`) live in each project's own
`custom_modules/custom.cpp`, so there's no generic one to default to --
`"custom"` is the escape hatch for that case:

```python
def my_coloring_function(cell):
    # must return exactly 4 color strings: [fill, outline, nucleus_fill, nucleus_outline]
    if cell.phenotype.death.dead:
        return ["black", "black", "black", "black"]
    return ["rgb(0,255,0)", "rgb(0,255,0)", "rgb(0,100,0)", "rgb(0,100,0)"]

pc.set_svg_coloring_function(my_coloring_function)
pc.save_svg(f"{folder}/snapshot.svg", cell_coloring="custom")
```

Only one Python coloring function can be registered at a time (`SVG_plot`
applies one scheme uniformly across the whole plot, so there's no per-cell
or per-definition state to key off the way `update_phenotype` etc. have);
`set_svg_coloring_function()` replaces whatever was registered before.
`resolve_cell_coloring_function()`'s error if `"custom"` is requested with
nothing registered, and the trampoline's exception-safe fallback to
`"by_number"` if your function raises or returns the wrong shape, are both
covered in `tests/heterogeneity_coloring.py` -- a verified port of the
`heterogeneity` sample project's own `heterogeneity_coloring_function`,
deliberately including one of its real bugs (`output[0][0]` in the original
C++ indexes a *character* of the `"rgb(...)"` string it just built, not a
numeric channel, so the nucleus color comes out as an oncoprotein-independent
constant) for exact output parity with the real C++ build. This needed no
changes to the vendored `PhysiCell_pathology.cpp` -- `SVG_plot`'s
`cell_coloring_function` parameter is the same raw-C-function-pointer shape
as the `Cell_Functions` fields the phenotype hooks below wrap, so the same
trampoline pattern applies directly. It's also simpler than the phenotype
hooks in one respect: `SVG_plot`/`create_plot_legend` call the coloring
function from a plain sequential loop, never an OpenMP parallel region, so
the trampoline never needs its own GIL acquire/release -- the calling
Python thread already holds the GIL for the whole `save_svg()` call.

### Fixed bug: cells never moved (no mechanics, no motility) before this

Until this was found, **no cell placed through this module ever moved** --
not from mechanics (adhesion/repulsion forces), not from active motility
(random walk or chemotaxis), regardless of `is_motile`, `migration_speed`,
or config settings. `update_position()` (which integrates velocity into
position, and does run every mechanics step) had nothing but a zero
velocity to integrate, because `Cell_Functions::update_velocity` -- the
function pointer `Cell_Container::update_all_cells()` calls to actually
compute that velocity from forces and motility -- stayed `NULL` for every
cell type. It's only ever assigned a real implementation
(`standard_update_cell_velocity`) inside `initialize_default_cell_definition()`
(`core/PhysiCell_standard_models.cpp`), which -- like
`setup_signal_behavior_dictionaries()`/`setup_cell_rules()` before it -- is
only ever called from a sample project's own `create_cell_types()`, never
from `core`/`modules` themselves. `pc.initialize()` didn't call it either,
so `Cell_Definition`'s own constructor default (`NULL`) is what every cell
actually got. Confirmed directly: a macrophage with `is_motile=True`,
`migration_speed=1.0` held its exact initial position over 2000 simulation
steps before this fix, and moved normally after it.

`pc.initialize()` now calls `initialize_default_cell_definition()` right
after `initialize_microenvironment()`, matching the order every sample
project's `create_cell_types()` uses. One deliberate deviation: that
function also assigns `cell_defaults.functions.update_phenotype` the
generic O2-based model (`update_cell_and_death_parameters_O2_based`) --
`pc.initialize()` immediately resets it back to `NULL` afterward, matching
what every sample project's own `create_cell_types()` also does, since this
project's phenotype updates go through `setup_cell_rules()`'s
`apply_ruleset()` instead, and silently turning on both at once was never
something any config running through this binding was designed to expect.

This means any results from a script run before this fix (any physicellpy
version prior to it) had completely static cells -- worth re-running
anything where cell movement or mechanical relaxation mattered.

### Fixed bug: crash at exit when using the Python phenotype hooks

Separately from the crash documented below: using any of
`set_update_phenotype()`/`set_custom_cell_rule()`/`set_contact_function()`
(see "Python-callable phenotype hooks") reliably crashed the process at
exit with `pybind11::handle::dec_ref() ... GIL is either not held or
invalid` -- a clean, specific pybind11 safety check, not a silent segfault,
and confirmed to not reproduce in scripts that never used a phenotype hook.
Cause: the side tables mapping a `Cell*`/`Cell_Definition*` to its
registered `py::function` were plain `static` maps, destroyed by a static
destructor at process exit; each destroyed `py::function` decrefs its
underlying `PyObject`, and static destructors run in an unspecified order
relative to `Py_Finalize()` tearing down the interpreter. Fixed by making
those maps heap-allocated and deliberately never deleted (bound to
references, not values) -- see the comment above
`g_update_phenotype_by_cell` in `physicell_bindings.cpp`. Verified 5/5 clean
runs of `tests/test_python_hooks.py` after the fix, vs. reproducing on
essentially every run before it.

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

### Python-callable phenotype hooks

`Cell_Functions`' fields (`update_phenotype`, `custom_cell_rule`,
`contact_function`) are raw C function pointers in PhysiCell, which can't
directly hold a Python callable. Rather than patching PhysiCell's headers to
use `std::function` (this project wraps PhysiCell unmodified, it doesn't
fork it), each hook gets one fixed C++ trampoline installed as the real
function pointer; the trampoline looks up a registered `py::function` in a
side table keyed by the calling `Cell*` and invokes it, passing the cell and
its **real** phenotype (not a copy -- mutations from Python actually change
the simulation):

```python
def my_update_phenotype(cell, phenotype, dt):
    if phenotype.death.dead:
        return
    phenotype.secretion.set_secretion_rate("oxygen", 5.0)

cancer_def = pc.find_cell_definition("cancer")
cancer_def.set_update_phenotype(my_update_phenotype)   # applies to every future create_cell(cancer_def)

c = pc.create_cell(cancer_def)
c.set_update_phenotype(my_other_hook)   # per-cell override, this instance only

# clear with cancer_def.clear_update_phenotype() / c.clear_update_phenotype()
```

Available hooks: `set_update_phenotype(cell, phenotype, dt)`,
`set_custom_cell_rule(cell, phenotype, dt)`, and
`set_contact_function(cell, phenotype, other_cell, other_phenotype, dt)`
(fires per spring-attached neighbor). Each has a matching `clear_*()`.

Two things to know before relying on this:

- **These hooks run from OpenMP worker threads**, since `update_phenotype`/
  `custom_cell_rule` are called from inside `update_all_cells()`'s
  `#pragma omp parallel for` regions. Each invocation acquires Python's GIL
  first, which necessarily serializes the Python-side work across
  threads -- registering a hook trades away some of the mechanics/phenotype
  step's parallelism for the ability to run Python at all. `run_simulation_step()`
  releases the GIL for the duration of the call specifically so this
  works (`py::call_guard<py::gil_scoped_release>()`) -- without that, worker
  threads trying to acquire the GIL would deadlock against the calling
  Python thread that never gave it up.
- **Division doesn't propagate hooks automatically.** A dividing cell's
  daughter is created entirely inside PhysiCell's own C++
  (`Cell::copy_function_pointers()`), never through this module's
  `create_cell()` -- so the daughter's raw function pointer is correctly
  copied from its parent, but this module's side table (`Cell*` ->
  `py::function`) has no way to know the new cell exists. The trampoline
  fires for it but silently no-ops.
  `run_simulation_step()` calls `sync_cell_hooks()` automatically after
  every step now, so daughter cells get backfilled with no action needed on
  your part -- `pc.sync_cell_hooks()` is still exposed standalone for
  callers advancing time some other way. This used to be a manual,
  easy-to-forget step, and forgetting it is a severe, silent bug, not a
  cosmetic one: confirmed on a real 5-day tumor-growth run that without it,
  daughter cells never got their `update_phenotype` hook re-attached, so an
  O2-based standard-model hook (proliferation/necrosis regulation) stopped
  applying to the growing majority of the population born after the first
  few divisions -- population came out ~2x too large and the necrotic-cell
  count ~10x too high compared to the equivalent C++ build, purely from
  unregulated late-generation cells. It only recovers per-definition hooks,
  not per-cell overrides, since a per-cell override was never anything the
  definition (or a division) knew about.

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
