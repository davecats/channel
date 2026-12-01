#include "build_options.h"

! The setup of the pipe against dns-pipe's (setup.bin): grid and iy0 read
! from the restart field, the default grid, the transform sizes, the stencils
! d0, d1, drd, the one-sided derivatives at axis and wall, the axis closure.
! Argument: the directory of the reference data (tests/pipe/data).
program test_pipe_setup
  use, intrinsic :: iso_c_binding
  use channel_grid
  use pipe_grid
  use pipe_setup
  use pipe_io, only: pipe_read_vfield
  use pipe_test_utils
  implicit none
  type(pipe_deck) :: deck
  type(reference_setup) :: ref
  complex(C_DOUBLE_COMPLEX), allocatable :: G(:, :, :, :)
  real(C_DOUBLE), allocatable :: y_file(:)
  integer(C_INT), allocatable :: iy0_file(:)
  integer :: nfail, k
  character(len=4096) :: dir
  character(len=3), parameter :: stencil_name(0:2) = ['d0 ', 'd1 ', 'drd']

  nfail = 0
  call get_command_argument(1, dir)
  call read_cyl_in(trim(dir)//'/cyl.in', deck)
  call read_reference_setup(trim(dir)//'/setup.bin', ref)
  call check('deck nx, ny, nz', real(abs(nx - ref%nx) + abs(ny - ref%ny) + abs(nz - ref%nz), C_DOUBLE), 0.0d0, nfail)

  ! The default grid (no restart file) against the grid of the field.
  call pipe_default_grid()
  y_file = ref%y; iy0_file = ref%iy0
  call check('default grid y', max_rel_diff(y(0:ny), y_file), 4.0d-16, nfail)
  call check('default grid iy0', real(maxval(abs(iy0(0:nz) - iy0_file)), C_DOUBLE), 0.0d0, nfail)

  ! The run's grid comes from the restart field.
  call pipe_read_vfield(trim(dir)//'/'//deck%restart_file, G, .true.)
  call check('restart grid y', max_rel_diff(y(0:ny), ref%y), 0.0d0, nfail)
  call check('restart grid iy0', real(maxval(abs(iy0(0:nz) - ref%iy0)) + maxval(abs(iy0(-nz:-1) - iy0(nz:1:-1))), &
                                      C_DOUBLE), 0.0d0, nfail)

  call pipe_transform_sizes()
  call check('nxd', real(abs(nxd - ref%nxd), C_DOUBLE), 0.0d0, nfail)
  call check('nzd(iy)', real(maxval(abs(nzdy(0:ny) - ref%nzdy)), C_DOUBLE), 0.0d0, nfail)
  call check('nzd = max nzd(iy)', real(abs(nzd - maxval(ref%nzdy)), C_DOUBLE), 0.0d0, nfail)

  call pipe_setup_derivatives()
  do k = 0, 2
    call check('stencil '//trim(stencil_name(k)), &
               max_rel_diff(reshape(pder(:, k, :), [3*(ny - 1)]), reshape(ref%der(:, k, :), [3*(ny - 1)])), &
               1.0d-12, nfail)
  end do
  call check('d10', max_rel_diff(d10, ref%d10), 1.0d-12, nfail)
  call check('d1n', max_rel_diff(d1n, ref%d1n), 1.0d-12, nfail)
  call check('axis closure dc', max_rel_diff(reshape(dc, [size(dc)]), reshape(ref%dc, [size(ref%dc)])), 1.0d-12, nfail)

  if (nfail > 0) then
    print *, nfail, ' check(s) failed'
    error stop 1
  end if
  print *, 'test_pipe_setup passed'
end program test_pipe_setup
