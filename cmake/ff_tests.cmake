# Tests of the geometry choice of ff (src/ff.f90): the argument wins over the
# name it runs under, which wins over the deck in the working directory; two
# decks, no deck or an unknown argument stop it.  Each case runs two steps of a
# tiny deck (the channel regression deck, the pipe reference deck) in a
# directory of the build tree.

set(FF_TEST_DIR ${CMAKE_CURRENT_BINARY_DIR}/ff_tests)

function(ff_test_dir name)
    set(dir ${FF_TEST_DIR}/${name})
    file(REMOVE_RECURSE ${dir})
    file(MAKE_DIRECTORY ${dir})
    foreach(what IN LISTS ARGN)
        if(what STREQUAL "channel")
            configure_file(${CMAKE_SOURCE_DIR}/tests/channel/data/dns_test.in ${dir}/dns.in COPYONLY)
            configure_file(${CMAKE_SOURCE_DIR}/tests/channel/data/start_field.out ${dir}/Dati.cart.out COPYONLY)
        elseif(what STREQUAL "pipe")
            configure_file(${CMAKE_SOURCE_DIR}/tests/pipe/data/cyl.in ${dir}/cyl.in COPYONLY)
            configure_file(${CMAKE_SOURCE_DIR}/tests/pipe/data/S0.dat ${dir}/S0.dat COPYONLY)
        endif()
    endforeach()
endfunction()

ff_test_dir(channel channel)
ff_test_dir(pipe pipe)
ff_test_dir(both channel pipe)
ff_test_dir(none)

# name  exe(ff|channel|pipe)  args  dir  expect  [match]
function(add_ff_test name exe args dir expect)
    set(match "${ARGN}")
    # the launcher and its flags, |-separated (a ; would split the argument)
    string(REPLACE ";" "|" launch "${MPIEXEC_EXECUTABLE};${MPIEXEC_NUMPROC_FLAG};1;${MPIEXEC_PREFLAGS}")
    add_test(NAME ${name}
        COMMAND ${CMAKE_COMMAND}
            "-DLAUNCH=${launch}"
            -DEXE=$<TARGET_FILE_DIR:ff>/${exe}
            "-DARGS=${args}"
            -DWORKDIR=${FF_TEST_DIR}/${dir}
            -DEXPECT=${expect}
            "-DMATCH=${match}"
            -P ${CMAKE_SOURCE_DIR}/cmake/run_ff_test.cmake)
    # the restart file is an input here: keep it; one run per directory at a time
    set_tests_properties(${name} PROPERTIES PROCESSORS 1
        ENVIRONMENT CHANNEL_DISABLE_RESTART_WRITE=1 RESOURCE_LOCK ff_tests_${dir})
endfunction()

add_ff_test(ff_deck_channel        ff      ""      channel channel)
add_ff_test(ff_argument_channel    ff      channel both    channel)
add_ff_test(ff_name_channel        channel ""      both    channel)
add_ff_test(ff_two_decks           ff      ""      both    error "both dns.in")
add_ff_test(ff_no_deck             ff      ""      none    error "no dns.in")
add_ff_test(ff_unknown_argument    ff      tube    channel error "unknown geometry")
if(CHANNEL_BUILD_PIPE)
    add_ff_test(ff_deck_pipe          ff      ""      pipe    pipe)
    add_ff_test(ff_argument_pipe      ff      pipe    both    pipe)
    add_ff_test(ff_name_pipe          pipe    ""      both    pipe)
    add_ff_test(ff_argument_over_name channel pipe    both    pipe)
else()
    add_ff_test(ff_no_pipe_build      ff      pipe    pipe    error "has no pipe")
endif()
