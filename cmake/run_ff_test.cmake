# One run of ff for cmake/ff_tests.cmake: which geometry it picks, or that it
# refuses.  Invoked with -DLAUNCH (the launcher and its flags, |-separated),
# -DEXE, -DARGS (may be empty), -DWORKDIR, -DEXPECT (channel, pipe or error) and,
# for error, -DMATCH (a regex the output must contain).
#
# A channel run is recognised by Runtimedata, a pipe run by Runtime.dat: each
# must appear, and the other must not.
file(REMOVE "${WORKDIR}/Runtimedata" "${WORKDIR}/Runtimedata.phi" "${WORKDIR}/Runtime.dat")
file(GLOB _old "${WORKDIR}/vfield*.dat")
if(_old)
    file(REMOVE ${_old})
endif()

string(REPLACE "|" ";" launch "${LAUNCH}")
list(REMOVE_ITEM launch "")
execute_process(
    COMMAND ${launch} ${EXE} ${ARGS}
    WORKING_DIRECTORY "${WORKDIR}"
    RESULT_VARIABLE status
    OUTPUT_VARIABLE out
    ERROR_VARIABLE err)
set(log "${out}${err}")

if(EXPECT STREQUAL "error")
    if(status EQUAL 0)
        message(FATAL_ERROR "ff should have refused, but exited 0:\n${log}")
    endif()
    if(NOT log MATCHES "${MATCH}")
        message(FATAL_ERROR "ff refused, but not with \"${MATCH}\":\n${log}")
    endif()
    return()
endif()

if(NOT status EQUAL 0)
    message(FATAL_ERROR "ff exited ${status}:\n${log}")
endif()
if(EXPECT STREQUAL "channel")
    set(want "Runtimedata")
    set(other "Runtime.dat")
else()
    set(want "Runtime.dat")
    set(other "Runtimedata")
endif()
if(NOT EXISTS "${WORKDIR}/${want}" OR EXISTS "${WORKDIR}/${other}")
    message(FATAL_ERROR "expected a ${EXPECT} run (${want}, no ${other}):\n${log}")
endif()
message(STATUS "ff ran the ${EXPECT}")
