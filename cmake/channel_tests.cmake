function(add_channel_mpi_test)
    set(options)
    set(one_value_args NAME TARGET NPROCS PROCESSORS)
    set(multi_value_args ARGS ENVIRONMENT)
    cmake_parse_arguments(TEST "${options}" "${one_value_args}" "${multi_value_args}" ${ARGN})

    if(NOT TEST_NAME OR NOT TEST_TARGET OR NOT TEST_NPROCS OR NOT TEST_PROCESSORS)
        message(FATAL_ERROR "add_channel_mpi_test requires NAME, TARGET, NPROCS, and PROCESSORS")
    endif()

    set(test_command
        ${MPIEXEC_EXECUTABLE}
        ${MPIEXEC_NUMPROC_FLAG} ${TEST_NPROCS}
        ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:${TEST_TARGET}>
        ${TEST_ARGS}
        ${MPIEXEC_POSTFLAGS}
    )

    add_test(NAME ${TEST_NAME}
        COMMAND ${test_command}
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    # These all run in the source tree and write fixed output names
    # (Runtimedata, Dati.cart.out, ...), and the test programs also default to
    # relative input paths, so they cannot run concurrently with each other.
    # The lock keeps "ctest -j" correct; giving each test its own directory
    # would need the hardcoded defaults in src/channel/test/*.f90 to go first.
    set_tests_properties(${TEST_NAME} PROPERTIES
        PROCESSORS ${TEST_PROCESSORS}
        ENVIRONMENT "${TEST_ENVIRONMENT}"
        RESOURCE_LOCK channel_source_tree_workdir
    )
endfunction()

add_channel_mpi_test(
    NAME regression_test_1rank
    TARGET test_regression
    NPROCS 1
    PROCESSORS 1
)

add_channel_mpi_test(
    NAME regression_test_4rank
    TARGET test_regression
    NPROCS 2
    PROCESSORS 4
)

add_channel_mpi_test(
    NAME regression_test_autotune_default_2rank
    TARGET test_regression
    NPROCS 2
    PROCESSORS 2
    ARGS tests/channel/data/dns_test_npy2.in
    ENVIRONMENT CHANNEL_MPI_AUTOTUNE_REPEATS=1
)

add_channel_mpi_test(
    NAME regression_test_autotune_report_2rank
    TARGET test_regression
    NPROCS 2
    PROCESSORS 2
    ARGS tests/channel/data/dns_test_npy2.in
    ENVIRONMENT CHANNEL_MPI_AUTOTUNE=report CHANNEL_MPI_AUTOTUNE_REPEATS=1
)

add_channel_mpi_test(
    NAME regression_test_manual_decomp_2rank
    TARGET test_regression
    NPROCS 2
    PROCESSORS 2
    ARGS tests/channel/data/dns_test_npy2.in
    ENVIRONMENT CHANNEL_NPXZ=1 CHANNEL_NPY=2 CHANNEL_Y_SCHUR_PASSES=2 CHANNEL_Y_SCHUR_EXCHANGE=allgather CHANNEL_MPI_AUTOTUNE_REPEATS=1
)

add_channel_mpi_test(
    NAME regression_test_pipelined_lu_npy2_2rank
    TARGET test_regression
    NPROCS 2
    PROCESSORS 2
    ARGS tests/channel/data/dns_test_npy2.in
    ENVIRONMENT CHANNEL_NPY=2 CHANNEL_Y_SOLVER=pipelined_lu
)

add_channel_mpi_test(
    NAME regression_test_pipelined_lu_npy3_3rank
    TARGET test_regression
    NPROCS 3
    PROCESSORS 3
    ARGS tests/channel/data/dns_test.in
    ENVIRONMENT CHANNEL_NPY=3 CHANNEL_Y_SOLVER=pipelined_lu
)

add_channel_mpi_test(
    NAME pressure_dpdy_1rank
    TARGET test_pressure_dpdy
    NPROCS 1
    PROCESSORS 1
)

add_channel_mpi_test(
    NAME pressure_dpdy_2rank
    TARGET test_pressure_dpdy
    NPROCS 2
    PROCESSORS 2
)

add_channel_mpi_test(
    NAME pressure_dpdy_npy2_2rank
    TARGET test_pressure_dpdy
    NPROCS 2
    PROCESSORS 2
    ARGS tests/channel/data/dns_test_npy2.in
    ENVIRONMENT CHANNEL_NPY=2
)

add_channel_mpi_test(
    NAME pressure_dpdy_npy2_2rank_schur
    TARGET test_pressure_dpdy
    NPROCS 2
    PROCESSORS 2
    ARGS tests/channel/data/dns_test_npy2.in
    ENVIRONMENT CHANNEL_NPY=2
)

add_channel_mpi_test(
    NAME pressure_dpdy_npy3_3rank_schur
    TARGET test_pressure_dpdy
    NPROCS 3
    PROCESSORS 3
    ARGS tests/channel/data/dns_test.in
    ENVIRONMENT CHANNEL_NPY=3
)

add_channel_mpi_test(
    NAME convvelo_stats_1rank
    TARGET test_convvelo_stats
    NPROCS 1
    PROCESSORS 1
)

add_channel_mpi_test(
    NAME convvelo_direct_1rank
    TARGET test_convvelo_direct
    NPROCS 1
    PROCESSORS 1
)

add_channel_mpi_test(
    NAME convvelo_direct_2rank
    TARGET test_convvelo_direct
    NPROCS 2
    PROCESSORS 2
)

add_channel_mpi_test(
    NAME convvelo_runtime_1rank
    TARGET test_convvelo_runtime
    NPROCS 1
    PROCESSORS 1
    ARGS full
)

add_channel_mpi_test(
    NAME convvelo_runtime_minimal_1rank
    TARGET test_convvelo_runtime
    NPROCS 1
    PROCESSORS 1
    ARGS minimal
)

add_channel_mpi_test(
    NAME regression_test_scalar_1rank
    TARGET test_regression_scalar
    NPROCS 1
    PROCESSORS 1
    ARGS tests/channel/data/dns_test_scalar.in
)

add_channel_mpi_test(
    NAME regression_test_scalar_4rank
    TARGET test_regression_scalar
    NPROCS 2
    PROCESSORS 4
    ARGS tests/channel/data/dns_test_scalar.in
)

add_channel_mpi_test(
    NAME regression_test_scalar_6rank_np4
    TARGET test_regression_scalar
    NPROCS 6
    PROCESSORS 8
    ARGS tests/channel/data/dns_test_scalar_npy3.in
    ENVIRONMENT CHANNEL_NPY=3
)

add_channel_mpi_test(
    NAME regression_test_scalar_6rank_np4_schur
    TARGET test_regression_scalar
    NPROCS 6
    PROCESSORS 8
    ARGS tests/channel/data/dns_test_scalar_npy3.in
    ENVIRONMENT CHANNEL_NPY=3
)

add_channel_mpi_test(
    NAME regression_test_scalar_pipelined_lu_npy3
    TARGET test_regression_scalar
    NPROCS 6
    PROCESSORS 8
    ARGS tests/channel/data/dns_test_scalar_npy3.in
    ENVIRONMENT CHANNEL_NPY=3 CHANNEL_Y_SOLVER=pipelined_lu
)

add_channel_mpi_test(
    NAME regression_test_scalar_npy4_1rank
    TARGET test_regression_scalar
    NPROCS 1
    PROCESSORS 1
    ARGS tests/channel/data/dns_test_scalar_npy4.in tests/channel/data/start_field_scalar_npy4.out tests/channel/data/end_field_scalar_npy4.out
    ENVIRONMENT CHANNEL_NPY=1
)

set(POST_PRESSURE_NPROCS 1)
set(POST_PRESSURE_EXE ${CMAKE_CURRENT_BINARY_DIR}/post_pressure)
configure_file(cmake/run_post_pressure_test.cmake.in ${CMAKE_CURRENT_BINARY_DIR}/run_post_pressure_test.cmake @ONLY)

add_test(NAME post_pressure_1rank
    COMMAND ${CMAKE_COMMAND} -P ${CMAKE_CURRENT_BINARY_DIR}/run_post_pressure_test.cmake
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
)
set_tests_properties(post_pressure_1rank PROPERTIES PROCESSORS 1)

set(POST_CONVVELO_NPROCS 1)
set(POST_CONVVELO_EXE ${CMAKE_CURRENT_BINARY_DIR}/post_convvelo)
set(TEST_POST_CONVVELO_EXE ${CMAKE_CURRENT_BINARY_DIR}/test_post_convvelo)
configure_file(cmake/run_post_convvelo_test.cmake.in ${CMAKE_CURRENT_BINARY_DIR}/run_post_convvelo_test.cmake @ONLY)

add_test(NAME post_convvelo_1rank
    COMMAND ${CMAKE_COMMAND} -P ${CMAKE_CURRENT_BINARY_DIR}/run_post_convvelo_test.cmake
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
)
set_tests_properties(post_convvelo_1rank PROPERTIES PROCESSORS 1)

set(CONVVELO_MPI_IO_NPROCS 4)
set(TEST_CONVVELO_MPI_IO_EXE ${CMAKE_CURRENT_BINARY_DIR}/test_convvelo_mpi_io)
configure_file(cmake/run_convvelo_mpi_io_test.cmake.in ${CMAKE_CURRENT_BINARY_DIR}/run_convvelo_mpi_io_test.cmake @ONLY)

add_test(NAME convvelo_mpi_io_npxz2_npy2
    COMMAND ${CMAKE_COMMAND} -P ${CMAKE_CURRENT_BINARY_DIR}/run_convvelo_mpi_io_test.cmake
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
)
set_tests_properties(convvelo_mpi_io_npxz2_npy2 PROPERTIES PROCESSORS 4)

add_channel_mpi_test(
    NAME reduced_ghost_backend_2rank
    TARGET test_y_pencil_transpose
    NPROCS 2
    PROCESSORS 2
)

add_channel_mpi_test(
    NAME reduced_ghost_backend_2rank_schur
    TARGET test_y_pencil_transpose
    NPROCS 2
    PROCESSORS 2
)

add_channel_mpi_test(
    NAME reduced_ghost_backend_2rank_pipelined_lu
    TARGET test_y_pencil_transpose
    NPROCS 2
    PROCESSORS 2
    ENVIRONMENT CHANNEL_Y_SOLVER=pipelined_lu CHANNEL_Y_PIPELINE_BATCHES=2
)

add_channel_mpi_test(
    NAME mean_correction_npy2_2rank
    TARGET test_mean_correction
    NPROCS 2
    PROCESSORS 2
    ENVIRONMENT CHANNEL_NPY=2
)

# Solves one wall-normal scalar line against an exact quartic, with the value
# rows and with the gradient rows, at both k = 0 and k /= 0 and at both a mild
# and the production lambda.  Independent of -DCHANNEL_PHI_NEUMANN: it builds
# both row sets itself, and separately checks that the rows the build assembles
# are the ones it pins.
add_channel_mpi_test(
    NAME scalar_wall_closure_1rank
    TARGET test_scalar_neumann
    NPROCS 1
    PROCESSORS 1
)

add_channel_mpi_test(
    NAME scalar_wall_closure_npy2_2rank
    TARGET test_scalar_neumann
    NPROCS 2
    PROCESSORS 2
    ENVIRONMENT CHANNEL_NPY=2
)

add_test(NAME mpi_autotune_candidate_generation
    COMMAND $<TARGET_FILE:test_mpi_autotune_candidates>
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
)
set_tests_properties(mpi_autotune_candidate_generation PROPERTIES PROCESSORS 1)

add_channel_mpi_test(
    NAME mean_correction_npy2_2rank_schur
    TARGET test_mean_correction
    NPROCS 2
    PROCESSORS 2
    ENVIRONMENT CHANNEL_NPY=2
)

# Drives the channel binary itself (four short runs at np=1 and np=2) rather
# than a test_* program, because the property under test -- that a seeded start
# field does not depend on the decomposition -- only exists across whole runs.
# Each run works in its own temporary directory, so no RESOURCE_LOCK is needed.
add_test(NAME seeded_start_field
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_SOURCE_DIR}/tests/channel/check_seeded_start.py
        $<TARGET_FILE_DIR:ff>/channel
        ${MPIEXEC_EXECUTABLE}
)
set_tests_properties(seeded_start_field PROPERTIES PROCESSORS 2)

# Also drives the binary: the isoflux wall condition is a property of a whole
# run (the row has to survive the explicit half of the time step, and the global
# balance only exists in time), and scalar_wall_closure can only see one solve.
# Runs in its own temporary directory, so no RESOURCE_LOCK.
add_test(NAME scalar_isoflux_balance
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_SOURCE_DIR}/tests/channel/check_scalar_isoflux.py
        $<TARGET_FILE_DIR:ff>/channel
        ${MPIEXEC_EXECUTABLE}
)
set_tests_properties(scalar_isoflux_balance PROPERTIES PROCESSORS 1)

# Drives the binary too: the active scalar ([scalars] ri) and the velocity-
# weighted sink against the laminar mixed-convection solution, with the Cf and
# Nu diagnostics.  Own temporary directories.
add_test(NAME buoyancy_laminar
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_SOURCE_DIR}/tests/channel/check_buoyancy_laminar.py
        $<TARGET_FILE_DIR:ff>/channel
        ${MPIEXEC_EXECUTABLE}
)
set_tests_properties(buoyancy_laminar PROPERTIES PROCESSORS 1)
