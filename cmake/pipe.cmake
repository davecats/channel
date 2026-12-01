# Tests of the pipe target (src/pipe), against dns-pipe's reference data in
# tests/pipe/data (tests/pipe/reference/README.md).  Each test program takes the
# data directory as its argument and writes nothing there.

set(PIPE_TEST_DATA ${CMAKE_SOURCE_DIR}/tests/pipe/data)

add_library(pipe_test_utils STATIC ${CHANNEL_SOURCE_DIR}/pipe/test/pipe_test_utils.f90)
target_link_libraries(pipe_test_utils PUBLIC pipe_core)

function(add_pipe_test name)
    add_executable(${name} ${CHANNEL_SOURCE_DIR}/pipe/test/${name}.f90)
    target_link_libraries(${name} PRIVATE pipe_test_utils)
    add_test(NAME ${name} COMMAND $<TARGET_FILE:${name}> ${PIPE_TEST_DATA}
             WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(${name} PROPERTIES PROCESSORS 1)
endfunction()

# The end-to-end test drives the whole pipe (MPI included) and writes its
# output files, so it gets its own working directory.
add_executable(test_pipe_steps ${CHANNEL_SOURCE_DIR}/pipe/test/test_pipe_steps.f90)
target_link_libraries(test_pipe_steps PRIVATE pipe_test_utils)
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/pipe_steps)
add_test(NAME test_pipe_steps
         COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
                 $<TARGET_FILE:test_pipe_steps> ${PIPE_TEST_DATA} ${MPIEXEC_POSTFLAGS}
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/pipe_steps)
set_tests_properties(test_pipe_steps PROPERTIES PROCESSORS 1)

add_pipe_test(test_pipe_setup)
add_pipe_test(test_pipe_linsolve)
add_pipe_test(test_pipe_flowrate)
add_pipe_test(test_pipe_buildrhs)
