cmake_minimum_required(VERSION 3.16)
project(FastFourier LANGUAGES Fortran C)

find_package(Python3 REQUIRED COMPONENTS Interpreter)

# --------------------------------------------------------------------
# CMake module path (for custom FindFFTW)
# --------------------------------------------------------------------
list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

function(read_nccl_header_version INCLUDE_DIR OUT_VAR)
    set(_NCCL_HEADER "")
    if(EXISTS "${INCLUDE_DIR}/nccl.h")
        set(_NCCL_HEADER "${INCLUDE_DIR}/nccl.h")
    elseif(EXISTS "${INCLUDE_DIR}/rccl/rccl.h")
        set(_NCCL_HEADER "${INCLUDE_DIR}/rccl/rccl.h")
    endif()

    set(_NCCL_VERSION "unknown")
    if(_NCCL_HEADER)
        set(_NCCL_MAJOR "")
        set(_NCCL_MINOR "")
        set(_NCCL_PATCH "")
        file(STRINGS "${_NCCL_HEADER}" _NCCL_MAJOR_LINE REGEX "^#define[ \t]+NCCL_MAJOR[ \t]+[0-9]+")
        file(STRINGS "${_NCCL_HEADER}" _NCCL_MINOR_LINE REGEX "^#define[ \t]+NCCL_MINOR[ \t]+[0-9]+")
        file(STRINGS "${_NCCL_HEADER}" _NCCL_PATCH_LINE REGEX "^#define[ \t]+NCCL_PATCH[ \t]+[0-9]+")
        if(_NCCL_MAJOR_LINE MATCHES "^#define[ \t]+NCCL_MAJOR[ \t]+([0-9]+)")
            set(_NCCL_MAJOR "${CMAKE_MATCH_1}")
        endif()
        if(_NCCL_MINOR_LINE MATCHES "^#define[ \t]+NCCL_MINOR[ \t]+([0-9]+)")
            set(_NCCL_MINOR "${CMAKE_MATCH_1}")
        endif()
        if(_NCCL_PATCH_LINE MATCHES "^#define[ \t]+NCCL_PATCH[ \t]+([0-9]+)")
            set(_NCCL_PATCH "${CMAKE_MATCH_1}")
        endif()
        if(_NCCL_MAJOR AND _NCCL_MINOR AND _NCCL_PATCH)
            set(_NCCL_VERSION "${_NCCL_MAJOR}.${_NCCL_MINOR}.${_NCCL_PATCH}")
        endif()
    endif()

    set(${OUT_VAR} "${_NCCL_VERSION}" PARENT_SCOPE)
endfunction()

function(read_nccl_header_has_alltoall INCLUDE_DIR OUT_VAR)
    set(_NCCL_HEADER "")
    if(EXISTS "${INCLUDE_DIR}/nccl.h")
        set(_NCCL_HEADER "${INCLUDE_DIR}/nccl.h")
    elseif(EXISTS "${INCLUDE_DIR}/rccl/rccl.h")
        set(_NCCL_HEADER "${INCLUDE_DIR}/rccl/rccl.h")
    endif()

    set(_NCCL_HAS_ALLTOALL OFF)
    if(_NCCL_HEADER)
        file(STRINGS "${_NCCL_HEADER}" _NCCL_ALLTOALL_DECL REGEX "ncclAlltoAll[ \t]*\\(")
        if(_NCCL_ALLTOALL_DECL)
            set(_NCCL_HAS_ALLTOALL ON)
        endif()
    endif()

    set(${OUT_VAR} "${_NCCL_HAS_ALLTOALL}" PARENT_SCOPE)
endfunction()

# --------------------------------------------------------------------
# Sources
# --------------------------------------------------------------------
set(FF_SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/src")
set(FF_NCCL_P2P_SOURCE "${FF_SOURCE_DIR}/common/gpu/ff_nccl_p2p.c")

# --------------------------------------------------------------------
# fypp preprocessing
# --------------------------------------------------------------------
# Sources ending in .fypp are expanded to .f90 in the build tree.  fypp leaves
# cpp directives (#include, #ifdef) untouched, so the usual -cpp pass still
# runs afterwards on the generated file.
find_program(FYPP_EXECUTABLE fypp HINTS "$ENV{HOME}/ibmc/bin" "$ENV{HOME}/.local/bin")
if(NOT FYPP_EXECUTABLE)
    message(FATAL_ERROR "fypp not found. Install it (pip install fypp) or pass -DFYPP_EXECUTABLE=/path/to/fypp")
endif()

# Directories holding shared fypp definitions (.fypph).  Both the -I list the
# expander is given and the dependency glob below are built from this one list,
# so a new definition directory only has to be named once.
set(FF_FYPP_INCLUDE_DIRS
    "${FF_SOURCE_DIR}/channel/physics"
    "${FF_SOURCE_DIR}/channel/numerics"
    "${FF_SOURCE_DIR}/channel/io"
    "${FF_SOURCE_DIR}/channel/linsolve")

set(FF_FYPP_INCLUDE_FLAGS)
foreach(dir IN LISTS FF_FYPP_INCLUDE_DIRS)
    list(APPEND FF_FYPP_INCLUDE_FLAGS -I "${dir}")
endforeach()

# Re-expand whenever any shared definition file changes, not just the .fypp itself.
set(FF_FYPP_INCLUDE_GLOBS)
foreach(dir IN LISTS FF_FYPP_INCLUDE_DIRS)
    list(APPEND FF_FYPP_INCLUDE_GLOBS "${dir}/*.fypph")
endforeach()
file(GLOB FF_FYPP_INCLUDES ${FF_FYPP_INCLUDE_GLOBS})

function(ff_fypp_generate out_var)
    set(generated)
    foreach(infile IN LISTS ARGN)
        get_filename_component(base "${infile}" NAME_WE)
        set(outfile "${CMAKE_CURRENT_BINARY_DIR}/generated/${base}.f90")
        add_custom_command(
            OUTPUT "${outfile}"
            COMMAND ${CMAKE_COMMAND} -E make_directory "${CMAKE_CURRENT_BINARY_DIR}/generated"
            COMMAND ${FYPP_EXECUTABLE} ${FF_FYPP_INCLUDE_FLAGS}
                    --line-length=132 --folding-mode=smart
                    "${infile}" "${outfile}"
            DEPENDS "${infile}" ${FF_FYPP_INCLUDES}
            COMMENT "fypp: ${base}.fypp -> ${base}.f90"
            VERBATIM)
        list(APPEND generated "${outfile}")
    endforeach()
    set(${out_var} "${generated}" PARENT_SCOPE)
endfunction()

ff_fypp_generate(COMMON_GENERATED_SOURCES
    ${FF_SOURCE_DIR}/common/util/byte_workspace.fypp
    ${FF_SOURCE_DIR}/common/fft/ffts.fypp
)

ff_fypp_generate(CHANNEL_GENERATED_SOURCES
    ${FF_SOURCE_DIR}/channel/numerics/compact_component_solve.fypp
    ${FF_SOURCE_DIR}/channel/physics/channel_equations.fypp
    ${FF_SOURCE_DIR}/channel/io/pressure_output.fypp
    ${FF_SOURCE_DIR}/channel/io/runtime_diagnostics.fypp
    ${FF_SOURCE_DIR}/channel/io/convvelo.fypp
    ${FF_SOURCE_DIR}/channel/run/channel_setup.fypp
    ${FF_SOURCE_DIR}/channel/linsolve/compact_line_solvers.fypp
    ${FF_SOURCE_DIR}/channel/linsolve/y_line_solvers.fypp
)

ff_fypp_generate(CHANNEL_GENERATED_TEST_SOURCES
    ${FF_SOURCE_DIR}/channel/test/test_convvelo_utils.fypp
)

# One library per directory of src/.  ff_common (src/common) is the part
# that knows nothing about the geometry or the equations being solved: the grid
# and decomposition, the run state, the FFTs, the transposes and the spectral
# <-> physical round trip with its products.  ff_channel (src/channel) adds
# the plane channel (v-eta equations, compact wall-normal solvers, deck,
# restart, statistics, autotune, driver) on top; ff_pipe (src/pipe) adds the
# pipe.  Both link ff_common alone, and ff_common links nothing above
# it: that is what keeps the layering honest.
#
# Every target_* setting below is applied to all core libraries (foreach over
# FF_LIBS, which includes ff_pipe), so they always compile with the
# same definitions, include paths and libraries, PRIVATE ones included.
#
# Grouped by layer, in the order the layers stack.  CMake resolves Fortran
# module dependencies itself, so this order is for the reader.
add_library(ff_common
    # common/util/ -- no domain vocabulary, depends on nothing in the code
    ${FF_SOURCE_DIR}/common/util/env_options.f90
    ${FF_SOURCE_DIR}/common/util/roctx.f90
    ${FF_SOURCE_DIR}/common/util/emu_round.f90
    # common/numerics/ -- grid, dense linear algebra, the state the equations act on
    ${FF_SOURCE_DIR}/common/numerics/ff_grid.f90
    ${FF_SOURCE_DIR}/common/numerics/banded_lu.f90
    ${FF_SOURCE_DIR}/common/fft/fft_kinds.f90
    ${FF_SOURCE_DIR}/common/numerics/ff_state.f90
    # communication
    ${FF_SOURCE_DIR}/common/gpu/y_pipeline_nccl.f90
    ${FF_SOURCE_DIR}/common/mpi/mpi_transpose.f90
    # expanded from .fypp: byte_workspace, ffts
    ${COMMON_GENERATED_SOURCES}
    # the round trip and its products
    ${FF_SOURCE_DIR}/common/numerics/spectral_products.f90
    ${FF_SOURCE_DIR}/common/numerics/ff_transforms.f90
)

add_library(ff_channel
    # channel/numerics/ -- the compact stencils
    ${FF_SOURCE_DIR}/channel/numerics/stencil_coefficients.f90
    # channel/physics/ -- wall conditions and the start field
    ${FF_SOURCE_DIR}/channel/physics/channel_bcs.f90
    ${FF_SOURCE_DIR}/channel/physics/initial_condition.f90
    # wall-normal solvers and decomposition choice
    ${FF_SOURCE_DIR}/channel/linsolve/y_schur_solver.f90
    ${FF_SOURCE_DIR}/channel/run/mpi_autotune.f90
    # channel/io/ -- the deck, restart files, convvelo output
    ${FF_SOURCE_DIR}/channel/io/config.f90
    ${FF_SOURCE_DIR}/channel/io/restart_io.f90
    ${FF_SOURCE_DIR}/channel/io/convvelo_io.f90
    # everything else expanded from .fypp
    ${CHANNEL_GENERATED_SOURCES}
    # channel/run/
    ${FF_SOURCE_DIR}/channel/run/channel_driver.f90
)
target_link_libraries(ff_channel PUBLIC ff_common)
set(FF_LIBS ff_common ff_channel)

# The pipe target: dns-pipe's discretisation (coupled p, u, v, w in cylindrical
# coordinates, see src/pipe) on ff_common, without the channel physics.
# It runs on the FFTW (CPU), HIP and CUDA backends; built by default with GNU
# Fortran and nvfortran, elsewhere on request (-DCHANNEL_BUILD_PIPE=ON).
if(CMAKE_Fortran_COMPILER_ID MATCHES "GNU|NVHPC")
    set(_pipe_default ON)
else()
    set(_pipe_default OFF)
endif()
option(CHANNEL_BUILD_PIPE "Build the pipe target (src/pipe)" ${_pipe_default})
if(CHANNEL_BUILD_PIPE)
    ff_fypp_generate(PIPE_GENERATED_SOURCES
        ${FF_SOURCE_DIR}/pipe/pipe_linsolve.fypp
    )
    add_library(ff_pipe
        ${FF_SOURCE_DIR}/pipe/pipe_grid.f90
        ${FF_SOURCE_DIR}/pipe/pipe_fields.f90
        ${FF_SOURCE_DIR}/pipe/pipe_setup.f90
        ${FF_SOURCE_DIR}/pipe/pipe_io.f90
        ${PIPE_GENERATED_SOURCES}
        ${FF_SOURCE_DIR}/pipe/pipe_flowrate.f90
        ${FF_SOURCE_DIR}/pipe/pipe_rhs.f90
        ${FF_SOURCE_DIR}/pipe/pipe_driver.f90
    )
    target_link_libraries(ff_pipe PUBLIC ff_common)
    list(APPEND FF_LIBS ff_pipe)
    message(STATUS "Pipe target: on")
endif()

foreach(_lib IN LISTS FF_LIBS)
    target_include_directories(${_lib} PUBLIC "${FF_SOURCE_DIR}/common/util")
endforeach()

# --------------------------------------------------------------------
# Physics options
# --------------------------------------------------------------------
# This changes the problem being solved, so it is an option here rather than a
# #define a user has to edit into a source header.  It stays compile-time
# because it selects which stencil rows close the wall and how the mesh is
# stretched; a runtime switch would put a branch in kernels that run every
# mode, every substep.  PUBLIC so every target that includes build_options.h
# agrees about it.
option(CHANNEL_HALF_CHANNEL "Solve a half channel instead of a full one" OFF)

if(CHANNEL_HALF_CHANNEL)
    foreach(_lib IN LISTS FF_LIBS)
        target_compile_definitions(${_lib} PUBLIC halfchannel)
    endforeach()
    message(STATUS "Physics option: half channel")
endif()

# --------------------------------------------------------------------
# Single precision (src/common/fft/fft_kinds.f90, RHS_COMPLEX in build_options.h)
# --------------------------------------------------------------------
# The xz round trip in single precision -- the z and x transforms, the
# physical-space fields and their products (VVdz, VVdx, rVVdx, products) and
# the xz transpose buffers -- and the storage of oldrhs/newrhs (the explicit
# terms kept between substeps) and rhs_stash (the transformed products
# buildrhs differentiates in y), which are still computed in double.  The
# state, the right-hand side and every wall-normal operation stay double.
# GPU backends only (hipFFT or cuFFT); the FFTW build stops with an error.
option(CHANNEL_SINGLE "Single-precision xz transforms and explicit-term storage" OFF)
if(CHANNEL_SINGLE)
    foreach(_lib IN LISTS FF_LIBS)
        target_compile_definitions(${_lib} PUBLIC CHANNEL_SINGLE)
    endforeach()
    message(STATUS "Precision option: single-precision xz transforms and explicit-term storage")
endif()
# The three options CHANNEL_SINGLE replaced: a build tree that still sets one
# would otherwise build in double without a word.
foreach(_old CHANNEL_FFT_Z_SINGLE CHANNEL_FFT_X_SINGLE CHANNEL_RHS_SINGLE)
    if(${_old})
        message(FATAL_ERROR "${_old} is gone: reconfigure with -U${_old} -DCHANNEL_SINGLE=ON.")
    endif()
    unset(${_old} CACHE)
endforeach()

# The scalar wall condition used to be the compile-time option
# CHANNEL_PHI_NEUMANN, all scalars or none.  It is a deck setting now, per
# scalar -- `[scalars] bc = dirichlet neumann ...` -- because a run that
# carries both conditions over the same velocity field is the only way to
# compare them without also comparing two samples.  Fail loudly rather than
# ignore a flag that no longer does anything.
if(CHANNEL_PHI_NEUMANN)
    message(FATAL_ERROR
        "CHANNEL_PHI_NEUMANN is gone.  Set the condition per scalar in the deck:\n"
        "    [scalars]\n"
        "    bc = dirichlet neumann    # one word, or one per scalar\n"
        "Then reconfigure without -DCHANNEL_PHI_NEUMANN.")
elseif(DEFINED CHANNEL_PHI_NEUMANN)
    # A build tree configured before the option was retired still caches it as
    # OFF.  That meant nothing then and means nothing now, so drop it quietly
    # rather than making an old tree unconfigurable.
    unset(CHANNEL_PHI_NEUMANN CACHE)
endif()

# --------------------------------------------------------------------
# MPI
# --------------------------------------------------------------------
find_package(MPI REQUIRED Fortran)
foreach(_lib IN LISTS FF_LIBS)
    target_link_libraries(${_lib} PUBLIC MPI::MPI_Fortran)
endforeach()

# --------------------------------------------------------------------
# Executables
# --------------------------------------------------------------------
# ff runs either geometry (src/ff.f90): from its argument, else from the name it
# runs under, else from the deck it finds.  The targets channel and pipe build
# ff and the links of that name next to it, so `channel` and `pipe` work as
# they always did, and `--target channel` / `--target pipe` still build them.
add_executable(ff ${FF_SOURCE_DIR}/ff.f90)
target_link_libraries(ff PRIVATE ff_channel)
set(FF_GEOMETRIES channel)
if(CHANNEL_BUILD_PIPE)
    target_link_libraries(ff PRIVATE ff_pipe)
    target_compile_definitions(ff PRIVATE FF_WITH_PIPE)
    list(APPEND FF_GEOMETRIES pipe)
endif()
foreach(_geometry IN LISTS FF_GEOMETRIES)
    add_custom_target(${_geometry} ALL
        COMMAND ${CMAKE_COMMAND} -E remove -f ${_geometry}
        COMMAND ${CMAKE_COMMAND} -E create_symlink ff ${_geometry}
        WORKING_DIRECTORY $<TARGET_FILE_DIR:ff>
        COMMENT "${_geometry} -> ff"
        VERBATIM)
    add_dependencies(${_geometry} ff)
endforeach()

add_executable(post_pressure ${FF_SOURCE_DIR}/channel/post/post_pressure.f90)
target_link_libraries(post_pressure PRIVATE ff_channel)

add_executable(post_convvelo ${FF_SOURCE_DIR}/channel/post/post_convvelo.f90)
target_link_libraries(post_convvelo PRIVATE ff_channel)

# --------------------------------------------------------------------
# Tests
# --------------------------------------------------------------------

set(TEST_NPROCS 1 CACHE STRING "Number of MPI ranks for regression test")

add_executable(test_regression ${FF_SOURCE_DIR}/channel/test/test_regression.f90)
target_link_libraries(test_regression PRIVATE ff_channel)

add_executable(test_regression_scalar ${FF_SOURCE_DIR}/channel/test/test_regression_scalar.f90)
target_link_libraries(test_regression_scalar PRIVATE ff_channel)

add_executable(test_pressure_dpdy ${FF_SOURCE_DIR}/channel/test/test_pressure_dpdy.f90)
target_link_libraries(test_pressure_dpdy PRIVATE ff_channel)

# Shared by three test executables.  Compiling it once as its own target keeps
# parallel builds from racing to write the same Fortran module file.
add_library(test_convvelo_utils STATIC ${CHANNEL_GENERATED_TEST_SOURCES})
target_link_libraries(test_convvelo_utils PUBLIC ff_channel)

add_executable(test_convvelo_stats ${FF_SOURCE_DIR}/channel/test/test_convvelo_stats.f90)
target_link_libraries(test_convvelo_stats PRIVATE test_convvelo_utils)

add_executable(test_convvelo_direct ${FF_SOURCE_DIR}/channel/test/test_convvelo_direct.f90)
target_link_libraries(test_convvelo_direct PRIVATE ff_channel)

add_executable(test_convvelo_runtime ${FF_SOURCE_DIR}/channel/test/test_convvelo_runtime.f90)
target_link_libraries(test_convvelo_runtime PRIVATE test_convvelo_utils)

add_executable(test_convvelo_mpi_io ${FF_SOURCE_DIR}/channel/test/test_convvelo_mpi_io.f90)
target_link_libraries(test_convvelo_mpi_io PRIVATE ff_channel)

add_executable(test_post_convvelo ${FF_SOURCE_DIR}/channel/test/test_post_convvelo.f90)
target_link_libraries(test_post_convvelo PRIVATE test_convvelo_utils)

add_executable(test_y_pencil_transpose ${FF_SOURCE_DIR}/channel/test/test_y_pencil_transpose.f90)
target_link_libraries(test_y_pencil_transpose PRIVATE ff_channel)

add_executable(test_mean_correction ${FF_SOURCE_DIR}/channel/test/test_mean_correction.f90)
target_link_libraries(test_mean_correction PRIVATE ff_channel)

add_executable(test_mpi_autotune_candidates ${FF_SOURCE_DIR}/channel/test/test_mpi_autotune_candidates.f90)
target_link_libraries(test_mpi_autotune_candidates PRIVATE ff_channel)

add_executable(test_scalar_neumann ${FF_SOURCE_DIR}/channel/test/test_scalar_neumann.f90)
target_link_libraries(test_scalar_neumann PRIVATE ff_channel)

# Add a CTest target
enable_testing()
include(cmake/channel_tests.cmake)
include(cmake/ff_tests.cmake)
if(CHANNEL_BUILD_PIPE)
    include(cmake/pipe_tests.cmake)
endif()

# --------------------------------------------------------------------
# Compiler flags
# --------------------------------------------------------------------



if (CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -cpp -O0 -malign-double -fall-intrinsics -ffree-line-length-none -g -fcheck=all -fbacktrace -Wall")

    foreach(_lib IN LISTS FF_LIBS)
        target_compile_definitions(${_lib} PRIVATE HAVE_FFTW)
    endforeach()
    find_package(FFTW REQUIRED COMPONENTS DOUBLE_LIB)
    foreach(_lib IN LISTS FF_LIBS)
        target_link_libraries(${_lib} PUBLIC FFTW::Double)
    endforeach()


elseif (CMAKE_Fortran_COMPILER_ID MATCHES "NVHPC")
    find_package(CUDAToolkit REQUIRED)

    if(CMAKE_CUDA_ARCHITECTURES LESS 75)
        set(CMAKE_CUDA_ARCHITECTURES 75 80 86 90 100 120)
    endif()

    foreach(_lib IN LISTS FF_LIBS)
        target_include_directories(${_lib} PRIVATE ${CMAKE_CUDA_TOOLKIT_INCLUDE_DIRECTORIES})
    endforeach()
    foreach(_lib IN LISTS FF_LIBS)
        target_link_libraries(${_lib} PUBLIC CUDA::cufft CUDA::cudart CUDA::cusparse)
    endforeach()

    set(_NCCL_ROOT_HINTS)
    foreach(_NCCL_ENV_PATH IN ITEMS
        "$ENV{CPATH}"
        "$ENV{C_INCLUDE_PATH}"
        "$ENV{LD_LIBRARY_PATH}"
        "$ENV{LIBRARY_PATH}"
    )
        if(_NCCL_ENV_PATH)
            string(REPLACE ":" ";" _NCCL_ENV_HINTS "${_NCCL_ENV_PATH}")
            foreach(_NCCL_ENV_HINT IN LISTS _NCCL_ENV_HINTS)
                list(APPEND _NCCL_ROOT_HINTS "${_NCCL_ENV_HINT}")
                get_filename_component(_NCCL_ENV_ROOT "${_NCCL_ENV_HINT}" DIRECTORY)
                list(APPEND _NCCL_ROOT_HINTS "${_NCCL_ENV_ROOT}")
            endforeach()
        endif()
    endforeach()
    foreach(_NCCL_ROOT IN ITEMS
        "$ENV{NCCL_HOME}"
        "$ENV{NVHPC_ROOT}"
        "$ENV{NVCOMPILER}"
        "$ENV{NVHPC}"
    )
        if(_NCCL_ROOT)
            list(APPEND _NCCL_ROOT_HINTS "${_NCCL_ROOT}")
            file(GLOB _NCCL_VERSIONED_HINTS
                "${_NCCL_ROOT}/comm_libs/${CUDAToolkit_VERSION}/nccl*"
                "${_NCCL_ROOT}/comm_libs/${CUDAToolkit_VERSION}/openmpi*/latest/nccl"
                "${_NCCL_ROOT}/Linux_x86_64/*/comm_libs/${CUDAToolkit_VERSION}/nccl*"
                "${_NCCL_ROOT}/Linux_x86_64/*/comm_libs/${CUDAToolkit_VERSION}/openmpi*/latest/nccl"
            )
            if(_NCCL_VERSIONED_HINTS)
                list(SORT _NCCL_VERSIONED_HINTS)
                list(REVERSE _NCCL_VERSIONED_HINTS)
            endif()
            list(APPEND _NCCL_ROOT_HINTS ${_NCCL_VERSIONED_HINTS})
            file(GLOB _NCCL_GLOB_HINTS
                "${_NCCL_ROOT}/comm_libs/*/nccl*"
                "${_NCCL_ROOT}/comm_libs/*/openmpi*/latest/nccl"
                "${_NCCL_ROOT}/Linux_x86_64/*/comm_libs/*/nccl*"
                "${_NCCL_ROOT}/Linux_x86_64/*/comm_libs/*/openmpi*/latest/nccl"
                "${_NCCL_ROOT}/REDIST/comm_libs/*/nccl*"
                "${_NCCL_ROOT}/Linux_x86_64/*/REDIST/comm_libs/*/nccl*"
            )
            if(_NCCL_GLOB_HINTS)
                list(SORT _NCCL_GLOB_HINTS)
                list(REVERSE _NCCL_GLOB_HINTS)
            endif()
            list(APPEND _NCCL_ROOT_HINTS ${_NCCL_GLOB_HINTS})
        endif()
    endforeach()

    list(REMOVE_DUPLICATES _NCCL_ROOT_HINTS)
    set(_NCCL_CANDIDATE_ROOTS)
    foreach(_NCCL_CANDIDATE IN LISTS _NCCL_ROOT_HINTS)
        if(EXISTS "${_NCCL_CANDIDATE}/include/nccl.h"
           AND EXISTS "${_NCCL_CANDIDATE}/lib/libnccl.so")
            list(APPEND _NCCL_CANDIDATE_ROOTS "${_NCCL_CANDIDATE}")
        endif()
    endforeach()
    if(_NCCL_CANDIDATE_ROOTS)
        list(REMOVE_DUPLICATES _NCCL_CANDIDATE_ROOTS)
        message(STATUS "NCCL candidates found:")
        foreach(_NCCL_CANDIDATE IN LISTS _NCCL_CANDIDATE_ROOTS)
            read_nccl_header_version("${_NCCL_CANDIDATE}/include" _NCCL_CANDIDATE_VERSION)
            message(STATUS "  NCCL ${_NCCL_CANDIDATE_VERSION}: ${_NCCL_CANDIDATE}")
        endforeach()
    endif()

    foreach(_NCCL_CANDIDATE IN LISTS _NCCL_ROOT_HINTS)
        if(NOT NCCL_ROOT_DIR
           AND EXISTS "${_NCCL_CANDIDATE}/include/nccl.h"
           AND EXISTS "${_NCCL_CANDIDATE}/lib/libnccl.so")
            set(NCCL_ROOT_DIR "${_NCCL_CANDIDATE}" CACHE PATH "NCCL installation root" FORCE)
        endif()
    endforeach()

    if(NCCL_ROOT_DIR)
        set(NCCL_INCLUDE_DIR "${NCCL_ROOT_DIR}/include" CACHE PATH "NCCL include directory" FORCE)
        set(NCCL_LIBRARY "${NCCL_ROOT_DIR}/lib/libnccl.so" CACHE FILEPATH "NCCL library" FORCE)
    else()
        find_path(NCCL_INCLUDE_DIR nccl.h
            HINTS ${_NCCL_ROOT_HINTS}
            PATH_SUFFIXES include
        )
        find_library(NCCL_LIBRARY nccl
            HINTS ${_NCCL_ROOT_HINTS}
            PATH_SUFFIXES lib lib64
        )
    endif()
    if(NCCL_INCLUDE_DIR AND NCCL_LIBRARY)
        target_sources(ff_common PRIVATE ${FF_NCCL_P2P_SOURCE})
        foreach(_lib IN LISTS FF_LIBS)
            target_include_directories(${_lib} PRIVATE ${NCCL_INCLUDE_DIR})
        endforeach()
        foreach(_lib IN LISTS FF_LIBS)
            target_link_libraries(${_lib} PUBLIC ${NCCL_LIBRARY})
        endforeach()
        foreach(_lib IN LISTS FF_LIBS)
            target_compile_definitions(${_lib} PRIVATE HAVE_NCCL)
        endforeach()
        read_nccl_header_version("${NCCL_INCLUDE_DIR}" NCCL_VERSION)
        read_nccl_header_has_alltoall("${NCCL_INCLUDE_DIR}" NCCL_HAS_NATIVE_ALLTOALL)
        if(NCCL_HAS_NATIVE_ALLTOALL)
            foreach(_lib IN LISTS FF_LIBS)
                target_compile_definitions(${_lib} PRIVATE HAVE_NCCL_ALLTOALL)
            endforeach()
        endif()
        message(STATUS "NCCL y-pipeline backend enabled: version ${NCCL_VERSION}, native AlltoAll=${NCCL_HAS_NATIVE_ALLTOALL}, ${NCCL_LIBRARY}")
    else()
        message(STATUS "NCCL not found; y-pipeline NCCL backend disabled")
    endif()
    # roctx.f90 binds to the NVTX v2 entry points (nvtxRangePushA/nvtxRangePop).
    # Up to CUDA 12.8 those lived in libnvToolsExt; from 12.9 on NVTX v3 is
    # header-only and the v2 ABI is provided by libnvtx3interop instead, which
    # FindCUDAToolkit does not report. Look for either, and fall back to
    # compiling the ranges out rather than failing to link.
    if(TARGET CUDA::nvToolsExt)
        foreach(_lib IN LISTS FF_LIBS)
            target_link_libraries(${_lib} PUBLIC CUDA::nvToolsExt)
        endforeach()
        set(CHANNEL_HAVE_NVTX ON)
    elseif(CUDA_nvToolsExt_LIBRARY)
        foreach(_lib IN LISTS FF_LIBS)
            target_link_libraries(${_lib} PUBLIC ${CUDA_nvToolsExt_LIBRARY})
        endforeach()
        set(CHANNEL_HAVE_NVTX ON)
    else()
        find_library(CUDA_nvtx3interop_LIBRARY
            NAMES nvtx3interop
            HINTS ${CUDAToolkit_LIBRARY_DIR} ${CUDAToolkit_LIBRARY_ROOT}
            PATH_SUFFIXES lib lib64 targets/x86_64-linux/lib)
        if(CUDA_nvtx3interop_LIBRARY)
            foreach(_lib IN LISTS FF_LIBS)
                target_link_libraries(${_lib} PUBLIC ${CUDA_nvtx3interop_LIBRARY})
            endforeach()
            set(CHANNEL_HAVE_NVTX ON)
        endif()
    endif()
    if(CHANNEL_HAVE_NVTX)
        foreach(_lib IN LISTS FF_LIBS)
            target_compile_definitions(${_lib} PRIVATE HAVE_NVTX)
        endforeach()
        message(STATUS "NVTX profiling ranges enabled")
    else()
        message(STATUS "NVTX library not found; roctx ranges compiled out")
    endif()

    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -cpp -O3 -mp -mp=gpu -Minfo=mp -Mcache_align -cuda") #
    foreach(_lib IN LISTS FF_LIBS)
        target_compile_definitions(${_lib} PRIVATE HAVE_CUDA)
    endforeach()
elseif (CMAKE_Fortran_COMPILER_ID MATCHES "Intel")
    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -fpp -O0 -fp-model=precise")
    foreach(_lib IN LISTS FF_LIBS)
        target_compile_definitions(${_lib} PRIVATE HAVE_FFTW)
    endforeach()
    find_package(FFTW REQUIRED COMPONENTS DOUBLE_LIB)
    foreach(_lib IN LISTS FF_LIBS)
        target_link_libraries(${_lib} PUBLIC FFTW::Double)
    endforeach()

elseif (CMAKE_Fortran_COMPILER_ID MATCHES "Cray")
    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -e Z -O2 -hfp0 -homp -lrocprofiler-sdk-roctx")

    find_package(hipfort REQUIRED COMPONENTS hip hipfft)
    foreach(_lib IN LISTS FF_LIBS)
        target_link_libraries(${_lib} PRIVATE hipfort::hip hipfort::hipfft)
    endforeach()
    find_path(RCCL_INCLUDE_DIR
        NAMES rccl/rccl.h nccl.h
        HINTS ENV RCCL_HOME ENV ROCM_PATH /opt/rocm
        PATH_SUFFIXES include
    )
    find_library(RCCL_LIBRARY
        NAMES rccl
        HINTS ENV RCCL_HOME ENV ROCM_PATH /opt/rocm
        PATH_SUFFIXES lib lib64
    )
    if(RCCL_INCLUDE_DIR AND RCCL_LIBRARY)
        target_sources(ff_common PRIVATE ${FF_NCCL_P2P_SOURCE})
        foreach(_lib IN LISTS FF_LIBS)
            target_include_directories(${_lib} PRIVATE ${RCCL_INCLUDE_DIR})
        endforeach()
        foreach(_lib IN LISTS FF_LIBS)
            target_link_libraries(${_lib} PRIVATE ${RCCL_LIBRARY})
        endforeach()
        foreach(_lib IN LISTS FF_LIBS)
            target_compile_definitions(${_lib} PRIVATE HAVE_NCCL HAVE_RCCL)
        endforeach()
        read_nccl_header_version("${RCCL_INCLUDE_DIR}" RCCL_VERSION)
        read_nccl_header_has_alltoall("${RCCL_INCLUDE_DIR}" RCCL_HAS_NATIVE_ALLTOALL)
        if(RCCL_HAS_NATIVE_ALLTOALL)
            foreach(_lib IN LISTS FF_LIBS)
                target_compile_definitions(${_lib} PRIVATE HAVE_NCCL_ALLTOALL)
            endforeach()
        endif()
        message(STATUS "RCCL communication backend enabled: version ${RCCL_VERSION}, native AlltoAll=${RCCL_HAS_NATIVE_ALLTOALL}, ${RCCL_LIBRARY}")
    else()
        message(STATUS "RCCL not found; CHANNEL_COMM=nccl backend disabled for HIP")
    endif()
    foreach(_lib IN LISTS FF_LIBS)
        target_compile_definitions(${_lib} PRIVATE HAVE_HIP)
    endforeach()
    message(STATUS "hipfort_DIR = ${hipfort_DIR}")
elseif (CMAKE_Fortran_COMPILER_ID MATCHES "LLVMFlang")
    # The offload linker requires position-independent host objects, in every
    # core library: ff_nccl_p2p.c and roctx.f90 sit in ff_common, and
    # the pipe target links ff_common without ff_channel.
    find_package(rocprofiler-sdk-roctx REQUIRED CONFIG)
    foreach(_lib IN LISTS FF_LIBS)
        set_target_properties(${_lib} PROPERTIES POSITION_INDEPENDENT_CODE ON)
        target_link_libraries(${_lib} PUBLIC rocprofiler-sdk-roctx::rocprofiler-sdk-roctx)
    endforeach()
    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -cpp -O2 -fopenmp -fopenmp -fopenmp-targets=amdgcn-amd-amdhsa --offload-arch=gfx942")

    find_package(hipfort REQUIRED COMPONENTS hip hipfft)
    foreach(_lib IN LISTS FF_LIBS)
        target_link_libraries(${_lib} PUBLIC hipfort::hip hipfort::hipfft)
    endforeach()
    find_path(RCCL_INCLUDE_DIR
        NAMES rccl/rccl.h nccl.h
        HINTS ENV RCCL_HOME ENV ROCM_PATH /opt/rocm
        PATH_SUFFIXES include
    )
    find_library(RCCL_LIBRARY
        NAMES rccl
        HINTS ENV RCCL_HOME ENV ROCM_PATH /opt/rocm
        PATH_SUFFIXES lib lib64
    )
    if(RCCL_INCLUDE_DIR AND RCCL_LIBRARY)
        target_sources(ff_common PRIVATE ${FF_NCCL_P2P_SOURCE})
        foreach(_lib IN LISTS FF_LIBS)
            target_include_directories(${_lib} PRIVATE ${RCCL_INCLUDE_DIR})
        endforeach()
        foreach(_lib IN LISTS FF_LIBS)
            target_link_libraries(${_lib} PUBLIC ${RCCL_LIBRARY})
        endforeach()
        foreach(_lib IN LISTS FF_LIBS)
            target_compile_definitions(${_lib} PRIVATE HAVE_NCCL HAVE_RCCL)
        endforeach()
        read_nccl_header_version("${RCCL_INCLUDE_DIR}" RCCL_VERSION)
        read_nccl_header_has_alltoall("${RCCL_INCLUDE_DIR}" RCCL_HAS_NATIVE_ALLTOALL)
        if(RCCL_HAS_NATIVE_ALLTOALL)
            foreach(_lib IN LISTS FF_LIBS)
                target_compile_definitions(${_lib} PRIVATE HAVE_NCCL_ALLTOALL)
            endforeach()
        endif()
        message(STATUS "RCCL communication backend enabled: version ${RCCL_VERSION}, native AlltoAll=${RCCL_HAS_NATIVE_ALLTOALL}, ${RCCL_LIBRARY}")
    else()
        message(STATUS "RCCL not found; CHANNEL_COMM=nccl backend disabled for HIP")
    endif()
    foreach(_lib IN LISTS FF_LIBS)
        target_compile_definitions(${_lib} PRIVATE HAVE_HIP)
    endforeach()
    message(STATUS "hipfort_DIR = ${hipfort_DIR}")
endif()

# --------------------------------------------------------------------
# Physics-option compile check
# --------------------------------------------------------------------
# Registered here, not in cmake/channel_tests.cmake, because it needs
# CMAKE_Fortran_FLAGS -- which is set in the block above, after channel_tests.cmake is
# included.  GNU only: the check passes gfortran's -fsyntax-only and -J, and
# the GPU compilers are exercised by hand anyway.
if(CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
    add_test(NAME physics_options_compile
        COMMAND ${CMAKE_COMMAND}
            -DFC=${CMAKE_Fortran_COMPILER}
            -DFFLAGS=${CMAKE_Fortran_FLAGS}
            -DBUILD_DIR=${CMAKE_CURRENT_BINARY_DIR}
            -DSRC_DIR=${FF_SOURCE_DIR}
            -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/check_physics_options.cmake
    )
    set_tests_properties(physics_options_compile PROPERTIES PROCESSORS 1)
endif()
