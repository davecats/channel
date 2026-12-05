# Tests of the pipe target (src/pipe), against dns-pipe's reference data in
# tests/pipe/data (tests/pipe/reference/README.md).  Each test program takes the
# data directory as its argument and writes nothing there.  The comparison is
# against dns-pipe's own axis rows, so all tests run with CHANNEL_PIPE_AXIS=ref.

set(PIPE_TEST_DATA ${CMAKE_SOURCE_DIR}/tests/pipe/data)
set(PIPE_TEST_DATA_X6 ${CMAKE_SOURCE_DIR}/tests/pipe/data_x6)

add_library(pipe_test_utils STATIC ${CHANNEL_SOURCE_DIR}/pipe/test/pipe_test_utils.f90)
target_link_libraries(pipe_test_utils PUBLIC pipe_core)

function(add_pipe_test name)
    add_executable(${name} ${CHANNEL_SOURCE_DIR}/pipe/test/${name}.f90)
    target_link_libraries(${name} PRIVATE pipe_test_utils)
    add_test(NAME ${name} COMMAND $<TARGET_FILE:${name}> ${PIPE_TEST_DATA}
             WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(${name} PROPERTIES PROCESSORS 1 ENVIRONMENT CHANNEL_PIPE_AXIS=ref)
endfunction()

# The end-to-end test drives the whole pipe (MPI included) and writes its
# output files, so each run gets its own working directory.  Besides one rank,
# it runs on several y ranks (CHANNEL_NPY) with different splits
# (CHANNEL_PIPE_YSPLIT), each against the same serial dns-pipe reference, chosen
# so that every special case of the distributed solve occurs (rows of the case:
# iy0 = 0 0 0 2 4 7 10 14 18):
#   npy3 uniform  (first rows 8, 16)    iy0 = 7: the axis closure of a line
#                 takes the equations of its next row from the rank above
#   npy4 uniform  (6, 12, 18)           iy0 = 18: a line starts on the first
#                 row of a rank, the rank below needs its axis row as ghost
#   npy3 3,12                           a two-row rank holding the axis
add_executable(test_pipe_steps ${CHANNEL_SOURCE_DIR}/pipe/test/test_pipe_steps.f90)
target_link_libraries(test_pipe_steps PRIVATE pipe_test_utils)

function(add_pipe_steps_test name nprocs data)
    set(dir ${CMAKE_CURRENT_BINARY_DIR}/${name}.run)
    file(MAKE_DIRECTORY ${dir})
    add_test(NAME ${name}
             COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${nprocs} ${MPIEXEC_PREFLAGS}
                     $<TARGET_FILE:test_pipe_steps> ${data} ${MPIEXEC_POSTFLAGS}
             WORKING_DIRECTORY ${dir})
    set_tests_properties(${name} PROPERTIES PROCESSORS ${nprocs} ENVIRONMENT "CHANNEL_PIPE_AXIS=ref;${ARGN}")
endfunction()

add_pipe_steps_test(test_pipe_steps 1 ${PIPE_TEST_DATA})
add_pipe_steps_test(test_pipe_steps_npy2 2 ${PIPE_TEST_DATA} CHANNEL_NPY=2)
add_pipe_steps_test(test_pipe_steps_npy3 3 ${PIPE_TEST_DATA} CHANNEL_NPY=3)
add_pipe_steps_test(test_pipe_steps_npy4 4 ${PIPE_TEST_DATA} CHANNEL_NPY=4)
add_pipe_steps_test(test_pipe_steps_npy3_fft 3 ${PIPE_TEST_DATA} CHANNEL_NPY=3 CHANNEL_PIPE_YSPLIT=fft)
add_pipe_steps_test(test_pipe_steps_npy3_list 3 ${PIPE_TEST_DATA} CHANNEL_NPY=3 CHANNEL_PIPE_YSPLIT=3,12)

# The x/z split, alone and with the y split, on the second reference case
# (data_x6: 6 axial modes, so they divide over 2 and 3 ranks; nzd = 24).
add_pipe_steps_test(test_pipe_steps_x6 1 ${PIPE_TEST_DATA_X6})
add_pipe_steps_test(test_pipe_steps_x6_npxz2 2 ${PIPE_TEST_DATA_X6} CHANNEL_NPY=1)
add_pipe_steps_test(test_pipe_steps_x6_npxz3 3 ${PIPE_TEST_DATA_X6} CHANNEL_NPY=1)
add_pipe_steps_test(test_pipe_steps_x6_npy2_npxz2 4 ${PIPE_TEST_DATA_X6} CHANNEL_NPY=2)
add_pipe_steps_test(test_pipe_steps_x6_npy3_npxz2 6 ${PIPE_TEST_DATA_X6} CHANNEL_NPY=3 CHANNEL_PIPE_YSPLIT=fft)

add_pipe_test(test_pipe_setup)
add_pipe_test(test_pipe_linsolve)
add_pipe_test(test_pipe_flowrate)
add_pipe_test(test_pipe_buildrhs)
