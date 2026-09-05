cmake_minimum_required(VERSION 3.15)
project(physicell_py LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Path to your PhysiCell checkout (adjust or pass with -DPHYSICELL_ROOT=...).
# Defaults to the PhysiCell_rheiland_dev fork vendored in this repo rather than
# vanilla PhysiCell -- headers this project's bindings depend on (Cell,
# Phenotype, Cell_Definition, Microenvironment, PhysiCell_settings, etc.)
# are compatible between the two, verified by diffing them directly.
set(PHYSICELL_ROOT "${CMAKE_SOURCE_DIR}/PhysiCell_rheiland_dev" CACHE PATH "PhysiCell source root")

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
file(GLOB CORE_SOURCES    "${PHYSICELL_ROOT}/core/*.cpp")
file(GLOB BIOFVM_SOURCES  "${PHYSICELL_ROOT}/BioFVM/*.cpp")
file(GLOB MODULES_SOURCES "${PHYSICELL_ROOT}/modules/*.cpp")

add_library(physicell_core STATIC ${CORE_SOURCES} ${BIOFVM_SOURCES} ${MODULES_SOURCES})
target_include_directories(physicell_core PUBLIC
    "${PHYSICELL_ROOT}/core"
    "${PHYSICELL_ROOT}/BioFVM"
    "${PHYSICELL_ROOT}/modules"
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

pybind11_add_module(physicell_py physicell_bindings.cpp microenvironment_bindings.cpp)
target_link_libraries(physicell_py PRIVATE physicell_core)

# pybind11_add_module links with -undefined,dynamic_lookup on macOS by
# default (needed so PyInit_* resolves at load time). Side effect: ANY
# missing symbol -- not just Python's -- gets silently deferred to
# dlopen() instead of failing the build, which is how the /modules
# omission above turned into a runtime ImportError instead of a linker
# error. Overriding back to strict resolution surfaces future missing
# symbols immediately, at `cmake --build .` time, with a real symbol
# name and call site instead of a bare mangled name from dlopen.
if(APPLE)
    target_link_options(physicell_py PRIVATE -Wl,-undefined,error)
endif()

# Build type note: PhysiCell's Makefile normally builds with -O3 and
# per-platform OpenMP flags (-fopenmp on gcc/clang, /openmp on MSVC).
# Match that here for consistent numerical behavior vs. the reference build:
target_compile_options(physicell_core PRIVATE -O3)
