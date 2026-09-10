# Set before project() so it actually takes effect. Left unset, CMake
# inherits whatever the active Xcode/CommandLineTools SDK's default is
# (observed: 16.0 on this machine's SDK, i.e. the current OS at build time)
# -- needlessly restrictive for a wheel meant to run on a different Mac,
# possibly on an older macOS. 12.0 (Monterey) covers effectively every
# Apple Silicon Mac in practical use (arm64 Macs shipped starting with
# macOS 11). Only applies if not already set (e.g. via
# -DCMAKE_OSX_DEPLOYMENT_TARGET=... or the MACOSX_DEPLOYMENT_TARGET env var).
#
# Skipped entirely under cibuildwheel (which sets CIBUILDWHEEL=1 in its
# build environment): confirmed on a real CI run that forcing 12.0 there
# fails outright -- delocate-wheel refuses to produce a wheel claiming 12.0
# when the libomp.dylib it's bundling was itself built with a higher
# minimum (14.0 on that GitHub macos-14 runner; 15.0 was seen testing
# locally on a different machine on a different day). That floor isn't
# something this project controls -- it's whatever Homebrew's current
# libomp bottle for that specific OS/arch happened to be built with, and
# it only ever goes up over time. Asserting our own lower number is
# fighting a constraint we don't get to set; letting cibuildwheel/delocate
# report whatever the real minimum actually is produces a correct wheel
# instead of a failed build. Plain local builds/pip installs (no
# cibuildwheel involved) keep trying for 12.0 as a permissive default --
# that path already tested fine, since a plain `delocate-wheel` invocation
# (not cibuildwheel's) auto-raises the tag instead of erroring.
if(APPLE AND NOT DEFINED CMAKE_OSX_DEPLOYMENT_TARGET AND NOT DEFINED ENV{CIBUILDWHEEL})
    set(CMAKE_OSX_DEPLOYMENT_TARGET "12.0" CACHE STRING "Minimum macOS version")
endif()

cmake_minimum_required(VERSION 3.15)
project(physicellpy LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
# Not just a modernization: PhysiCell-development's modules/PhysiCell_settings.cpp
# has two create_directory() implementations -- a portable std::filesystem
# one, gated behind #ifdef __cpp_lib_filesystem (only defined in C++17+),
# and a POSIX mkdir(path, mode) fallback otherwise. At C++11 that fallback
# is what actually compiles, and MSVC's mkdir (from <direct.h>) takes a
# single argument -- no such 2-argument overload exists, so this would fail
# to compile on Windows. C++17 makes PhysiCell's own already-written
# cross-platform code path the one that's actually used, instead of patching
# around it here.

# Path to your PhysiCell checkout (adjust or pass with -DPHYSICELL_ROOT=...).
# Defaults to PhysiCell-development, vendored directly in this repo's own
# git history (unlike the personal-fork checkouts used earlier in this
# project's life, e.g. PhysiCell_rheiland_dev/PhysiCell_monolayer, which
# lived outside version control here and needed a separate CI checkout
# step) -- verified this exposes the same API surface this project's
# bindings depend on (Cell, Phenotype, Cell_Definition, Microenvironment,
# PhysiCell_settings, Cell_Functions hooks, setup_signal_behavior_dictionaries,
# setup_cell_rules, etc.) by grepping the real signatures directly, same
# version (1.14.2).
set(PHYSICELL_ROOT "${CMAKE_SOURCE_DIR}/PhysiCell-development" CACHE PATH "PhysiCell source root")

# --- Step 1: build /core and /BioFVM sources as a plain static library ---
# PhysiCell has no CMakeLists of its own (it ships a Makefile), so we glob
# the sources ourselves. /core depends on /BioFVM, so both are included.
#
# IMPORTANT: /core also depends on globals defined in /modules --
# specifically modules/PhysiCell_settings.cpp defines the global
# `PhysiCell::parameters` (a User_Parameters object) that's declared
# `extern` in modules/PhysiCell_settings.h and referenced throughout
# /core. Omitting /modules compiles fine (headers are still found via
# the include path) but leaves that symbol undefined -- on macOS this
# doesn't even fail at link time, because pybind11_add_module links with
# -undefined dynamic_lookup, so the missing symbol only surfaces as a
# dlopen() error at `import` time. If you see a "symbol not found in
# flat namespace" ImportError, this glob is the first thing to check.
file(GLOB CORE_SOURCES     "${PHYSICELL_ROOT}/core/*.cpp")
file(GLOB BIOFVM_SOURCES   "${PHYSICELL_ROOT}/BioFVM/*.cpp")
file(GLOB MODULES_SOURCES  "${PHYSICELL_ROOT}/modules/*.cpp")
# PhysiMeSS: ECM-fibre-as-agent addon (addons/PhysiMeSS/), not part of
# /core|/BioFVM|/modules and not built by default -- bundled into the same
# physicell_core static lib below rather than a separate target, since
# nothing else here needs PhysiMeSS optional/toggleable.
file(GLOB PHYSIMESS_SOURCES "${PHYSICELL_ROOT}/addons/PhysiMeSS/*.cpp")

# PhysiCell_digital_cell_line.cpp is legacy/dead code: it has a build rule
# in PhysiCell's own upstream Makefile, but is deliberately left out of
# that Makefile's PhysiCell_core_OBJECTS (the actual link list) -- it
# defines Volume::multiply_by_ratio()/Volume::divide() a second time,
# duplicating PhysiCell_phenotype.cpp's definitions. Globbing core/*.cpp
# pulls it in anyway, which our official upstream build never does. This
# went unnoticed on macOS (ld64 didn't surface it through the static
# archive) until it hit a hard "multiple definition" link error on Linux.
list(REMOVE_ITEM CORE_SOURCES "${PHYSICELL_ROOT}/core/PhysiCell_digital_cell_line.cpp")

add_library(physicell_core STATIC ${CORE_SOURCES} ${BIOFVM_SOURCES} ${MODULES_SOURCES} ${PHYSIMESS_SOURCES})
# physicell_core is a static lib linked into physicellpy, a shared object
# (the Python extension module) -- on Linux, linking a non-PIC static lib
# into a shared object fails at link time ("relocation R_X86_64_32 ...
# can not be used when making a shared object"). -fPIC is a no-op on
# macOS (position-independent code is the default there) but is an
# unrecognized flag on MSVC's cl.exe, so gate it the same way the -O3
# flag below is gated.
if(NOT MSVC)
    target_compile_options(physicell_core PRIVATE -fPIC)
endif()
target_include_directories(physicell_core PUBLIC
    "${PHYSICELL_ROOT}/core"
    "${PHYSICELL_ROOT}/BioFVM"
    "${PHYSICELL_ROOT}/modules"
    "${PHYSICELL_ROOT}/addons/PhysiMeSS"
)
# PhysiCell uses OpenMP internally for the mechanics/diffusion loops.
#
# On Apple, prefer Apple clang + Homebrew's libomp over GCC's libgomp.
# GCC's libgomp has a confirmed bad interaction with being dlopen()'d as
# a Python extension module on macOS: its thread-pool/teardown races
# intermittently once loaded into a running Python process (heap
# corruption or segfaults), even though the exact same PhysiCell/BioFVM
# code runs cleanly every time as a normal linked C++ executable --
# verified directly (10/10 clean standalone runs vs. intermittent
# crashes only when the GCC-built module was imported into Python).
# Apple clang has no bundled OpenMP runtime, hence the libomp dependency
# (`brew install libomp`).
if(APPLE)
    execute_process(
        COMMAND brew --prefix libomp
        OUTPUT_VARIABLE LIBOMP_PREFIX
        OUTPUT_STRIP_TRAILING_WHITESPACE
        ERROR_QUIET
    )
    if(NOT LIBOMP_PREFIX)
        set(LIBOMP_PREFIX "/opt/homebrew/opt/libomp")
    endif()
    if(EXISTS "${LIBOMP_PREFIX}/include/omp.h")
        set(OpenMP_CXX_FLAGS "-Xpreprocessor -fopenmp -I${LIBOMP_PREFIX}/include")
        set(OpenMP_CXX_LIB_NAMES "omp")
        set(OpenMP_omp_LIBRARY "${LIBOMP_PREFIX}/lib/libomp.dylib")
    else()
        message(WARNING "libomp not found at ${LIBOMP_PREFIX} -- install it with "
            "'brew install libomp'. Without it, find_package(OpenMP) below may fall "
            "back to GCC's libgomp (e.g. if CMAKE_CXX_COMPILER=g++-14 is cached/passed "
            "explicitly), which is known to crash intermittently once this module is "
            "imported into Python -- see the comment above this block.")
    endif()
endif()

find_package(OpenMP REQUIRED)
target_link_libraries(physicell_core PUBLIC OpenMP::OpenMP_CXX)

# --- Step 2: the pybind11 extension module itself ---
# Opt pybind11 into the modern FindPython module (Python3::Python etc.)
# instead of the deprecated FindPythonLibsNew, which trips CMake's
# CMP0148 deprecation warning on newer CMake versions.
set(PYBIND11_FINDPYTHON ON)
find_package(pybind11 CONFIG REQUIRED)   # pip install pybind11[global], or use FetchContent

pybind11_add_module(physicellpy physicell_bindings.cpp microenvironment_bindings.cpp physimess_bindings.cpp)
target_link_libraries(physicellpy PRIVATE physicell_core)

# pybind11_add_module links with -undefined,dynamic_lookup on macOS by
# default (needed so PyInit_* resolves at load time). Side effect: ANY
# missing symbol -- not just Python's -- gets silently deferred to
# dlopen() instead of failing the build, which is how the /modules
# omission above turned into a runtime ImportError instead of a linker
# error. Overriding back to strict resolution surfaces future missing
# symbols immediately, at `cmake --build .` time, with a real symbol
# name and call site instead of a bare mangled name from dlopen.
if(APPLE)
    target_link_options(physicellpy PRIVATE -Wl,-undefined,error)
endif()

# Build type note: PhysiCell's Makefile normally builds with -O3 and
# per-platform OpenMP flags (-fopenmp on gcc/clang, /openmp on MSVC).
# Match that here for consistent numerical behavior vs. the reference build:
if(MSVC)
    # -O3 is a GCC/clang flag; MSVC's cl.exe doesn't recognize it (harmless
    # "unknown option" warning, not a build failure, but does nothing) --
    # /O2 ("maximize speed") is its closest equivalent. CMake's own default
    # Release flags already include /O2 for MSVC, so this is mostly making
    # the intent explicit/portable rather than changing actual behavior.
    target_compile_options(physicell_core PRIVATE /O2)
else()
    target_compile_options(physicell_core PRIVATE -O3)
endif()

# --- Step 3: install rule, needed for `pip install .` (scikit-build-core) ---
# physicellpy has no accompanying pure-Python package directory -- the
# compiled module IS the importable package -- so it installs straight to
# the wheel root (site-packages), matching pyproject.toml's
# [tool.scikit-build] wheel.packages = []. A plain `cmake --build .` for
# local/manual use (no `pip install`) never runs this; it only matters for
# packaging.
install(TARGETS physicellpy DESTINATION .)
