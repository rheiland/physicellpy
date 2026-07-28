cmake_minimum_required(VERSION 3.15)
project(physicell_py LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Path to your PhysiCell checkout (adjust or pass with -DPHYSICELL_ROOT=...)
set(PHYSICELL_ROOT "${CMAKE_SOURCE_DIR}/../PhysiCell" CACHE PATH "PhysiCell source root")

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
# PhysiCell uses OpenMP internally for the mechanics/diffusion loops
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
