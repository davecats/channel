#include "build_options.h"

! The flow-rate correction against dns-pipe: per substep, the solve of the
! previous test (rhsK.bin -> V), then the correction, compared with V after
! computeflowrate (VK.bin); after the third substep flowx against flowx.bin.
! Argument: tests/pipe/data.
program test_pipe_flowrate
  use, intrinsic :: iso_c_binding
  use channel_grid
  use channel_state
  use pipe_grid
  use pipe_io
  use pipe_fields
  use pipe_linsolve
  use pipe_flowrate
  use pipe_test_utils
  implicit none
  complex(C_DOUBLE_COMPLEX), allocatable :: G(:, :, :, :), Gref(:, :, :, :), Gout(:, :, :, :)
  real(C_DOUBLE), parameter :: rk_implicit(3) = [16.0d0, 4.0d0, 10.0d0]/60.0d0
  real(C_DOUBLE) :: flowx_ref
  character(len=4096) :: dir
  character(len=1) :: k
  integer :: nfail, isub, u

  nfail = 0
  call get_command_argument(1, dir)
  call setup_from_reference_deck(trim(dir), G)
  call check('meanflowx set in the deck', merge(0.0d0, 1.0d0, abs(meanflowx) > 1.0d-10), 0.0d0, nfail)
  do isub = 1, 3
    write (k, '(I1)') isub
    call read_dump_v(trim(dir)//'/rhs'//k//'.bin', G)
    call pipe_scatter(G)           ! the wall values
    call pipe_scatter(G, prhs)     ! the right-hand side
    call pipe_linsolve_run(rk_implicit(isub)*deltat)
    call pipe_correct_flowrate()
    allocate (Gout(0:ny, 0:nx, -nz:nz, 3)); Gout = 0
    call pipe_gather_local(Gout)
    call read_dump_v(trim(dir)//'/V'//k//'.bin', Gref)
    call compare_fields('solve + flow rate, substep '//k, Gout, Gref, 1.0d-13, nfail)
    deallocate (Gout)
  end do
  open (newunit=u, file=trim(dir)//'/flowx.bin', access='stream', form='unformatted', status='old', action='read')
  read (u) flowx_ref
  close (u)
  call check('flowx', abs(flowx - flowx_ref)/abs(flowx_ref), 1.0d-13, nfail)
  call check('flowx = meanflowx', abs(flowx - meanflowx)/abs(meanflowx), 1.0d-13, nfail)

  if (nfail > 0) then
    print *, nfail, ' check(s) failed'
    error stop 1
  end if
  print *, 'test_pipe_flowrate passed'
end program test_pipe_flowrate
