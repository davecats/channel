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

add_pipe_test(test_pipe_setup)
add_pipe_test(test_pipe_linsolve)
add_pipe_test(test_pipe_flowrate)
add_pipe_test(test_pipe_buildrhs)
