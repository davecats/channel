#include "build_options.h"

! The pipe end to end against the dns-pipe executable: 10 time steps from S0
! (steps.in), the fields after 1 and 10 steps against dns-pipe's (step1.dat,
! step10.dat), and every line of Runtime.dat against dns-pipe's
! (step10.runtime) to the precision dns-pipe prints it with.  Writes
! Runtime.dat and vfield<n>.dat in the working directory.
! Argument: tests/pipe/data.
program test_pipe_steps
  use, intrinsic :: iso_c_binding
  use channel_grid
  use channel_state
  use pipe_grid
  use pipe_io
  use pipe_driver
  use pipe_test_utils, only: compare_fields, check
  implicit none
  complex(C_DOUBLE_COMPLEX), allocatable :: Gt(:, :, :, :), Gref(:, :, :, :)
  character(len=4096) :: dir
  ! time, wall shear, centreline velocity, flow rate, energy, CFL*dt, dt;
  ! dns-pipe prints 9, 9, 6, 6, 12, 6, 6 significant digits
  real(C_DOUBLE), parameter :: col_tol(7) = [1.0d-9, 1.0d-8, 1.0d-5, 1.0d-5, 1.0d-11, 1.0d-5, 1.0d-5]
  character(len=13), parameter :: col_name(7) = ['time         ', 'wall shear   ', 'centreline u ', &
                                                 'flow rate    ', 'energy       ', 'CFL*deltat   ', 'deltat       ']
  real(C_DOUBLE) :: ours(7, 11), ref(7, 11), err
  integer :: nfail, u, i, c, ierr
  logical :: rank0

  nfail = 0
  call get_command_argument(1, dir)
  call pipe_initialize(trim(dir)//'/steps.in', trim(dir)//'/S0.dat')
  call pipe_timeloop()
  rank0 = has_terminal
  call pipe_finalize()
  if (.not. rank0) stop

  call pipe_read_vfield('vfield1.dat', Gt, .false.)
  call pipe_read_vfield(trim(dir)//'/step1.dat', Gref, .false.)
  call compare_fields('field after 1 step', Gt, Gref, 1.0d-13, nfail)
  call pipe_read_vfield('vfield10.dat', Gt, .false.)
  call pipe_read_vfield(trim(dir)//'/step10.dat', Gref, .false.)
  call compare_fields('field after 10 steps', Gt, Gref, 1.0d-13, nfail)

  open (newunit=u, file='Runtime.dat', status='old', action='read')
  read (u, *, iostat=ierr) ours
  close (u)
  call check('Runtime.dat: 11 lines of 7', merge(0.0d0, 1.0d0, ierr == 0), 0.0d0, nfail)
  open (newunit=u, file=trim(dir)//'/step10.runtime', status='old', action='read')
  read (u, *) ref
  close (u)
  do c = 1, 7
    err = 0.0d0
    do i = 1, 11
      err = max(err, abs(ours(c, i) - ref(c, i))/max(abs(ref(c, i)), 1.0d-300))
    end do
    if (all(ref(c, :) == 0.0d0)) err = maxval(abs(ours(c, :)))
    call check('Runtime.dat '//trim(col_name(c)), err, col_tol(c), nfail)
  end do

  if (nfail > 0) then
    print *, nfail, ' check(s) failed'
    error stop 1
  end if
  print *, 'test_pipe_steps passed'
end program test_pipe_steps
