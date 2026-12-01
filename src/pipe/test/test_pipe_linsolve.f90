#include "build_options.h"

! The implicit solve of each Runge-Kutta substep against dns-pipe: the
! right-hand side buildrhs left in V (rhsK.bin) is solved with lambda =
! (16, 4, 10)/60 deltat and compared with V after linsolve (solK.bin), all
! rows from iy0 (axis closure) to the wall.  Argument: tests/pipe/data.
program test_pipe_linsolve
  use, intrinsic :: iso_c_binding
  use channel_grid
  use channel_state
  use pipe_grid
  use pipe_io
  use pipe_fields
  use pipe_linsolve
  use pipe_test_utils
  implicit none
  complex(C_DOUBLE_COMPLEX), allocatable :: G(:, :, :, :), Gref(:, :, :, :), Gout(:, :, :, :)
  real(C_DOUBLE), parameter :: rk_implicit(3) = [16.0d0, 4.0d0, 10.0d0]/60.0d0
  character(len=4096) :: dir
  character(len=1) :: k
  integer :: nfail, isub

  nfail = 0
  call get_command_argument(1, dir)
  call setup_from_reference_deck(trim(dir), G)
  do isub = 1, 3
    write (k, '(I1)') isub
    call read_dump_v(trim(dir)//'/rhs'//k//'.bin', G)
    call pipe_scatter(G)           ! the wall values
    call pipe_scatter(G, prhs)     ! the right-hand side
    call pipe_linsolve_run(rk_implicit(isub)*deltat)
    allocate (Gout(0:ny, 0:nx, -nz:nz, 3)); Gout = 0
    call pipe_gather_local(Gout)
    call read_dump_v(trim(dir)//'/sol'//k//'.bin', Gref)
    call compare_fields('linsolve substep '//k, Gout, Gref, 1.0d-13, nfail)
    deallocate (Gout)
  end do

  if (nfail > 0) then
    print *, nfail, ' check(s) failed'
    error stop 1
  end if
  print *, 'test_pipe_linsolve passed'
end program test_pipe_linsolve
