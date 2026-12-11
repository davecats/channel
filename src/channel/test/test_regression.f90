PROGRAM regression_test
  USE channel_setup
  USE channel_driver
#include "build_options.h"
  IMPLICIT NONE

  CHARACTER(len=256) :: config_file, restart_in, restart_expected
  CHARACTER(len=256) :: arg
  COMPLEX(C_DOUBLE_COMPLEX), ALLOCATABLE :: V_expected(:, :, :, :)
  REAL(C_DOUBLE) :: diffnorm, tol
  integer(C_INT) :: n

  ! Filenames (adapt for your tests/channel/data/ structure)
  config_file = "tests/channel/data/dns_test.in"
  restart_in = "tests/channel/data/start_field.out"
  restart_expected = "tests/channel/data/end_field.out"
  call get_command_argument(1, arg)
  if (len_trim(arg) > 0) config_file = trim(arg)
  call get_command_argument(2, arg)
  if (len_trim(arg) > 0) restart_in = trim(arg)
  call get_command_argument(3, arg)
  if (len_trim(arg) > 0) restart_expected = trim(arg)

  ! Initialise with test input/restart
  CALL initialize(config_file, restart_in)

  CALL timeloop()
  !$omp target update from(V)

  ! Allocate and read expected result
  ALLOCATE (V_expected, SOURCE=V)
  CALL read_restart_file(restart_expected, V_expected)

  ! Zero out the scalar
  do n = 1, nPhi
    V(:, :, :, 3 + n) = 0.d0
    V_expected(:, :, :, 3 + n) = 0.d0
  end do

  ! Compare fields (L2 norm of difference)
  diffnorm = SQRT(SUM(ABS(V - V_expected)**2))
  tol = 1.0e-12_C_DOUBLE

  IF (diffnorm < tol) THEN
    WRITE (*, *) "Regression test PASSED, diffnorm = ", diffnorm
  ELSE
    WRITE (*, *) "Regression test FAILED, diffnorm = ", diffnorm
    CALL MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
  END IF

  CALL free_memory(.TRUE.)
  CALL MPI_Finalize()
END PROGRAM regression_test
