#include "build_options.h"

! The explicit part of each substep against dns-pipe: from V before the
! substep (V0.bin, V1.bin, V2.bin) and the carried-over explicit terms
! (none, old1.bin, old2.bin), the products through the transforms and the
! right-hand side, compared with dns-pipe's V after buildrhs (rhsK.bin) and
! its oldrhs (oldK.bin).  Argument: tests/pipe/data.
program test_pipe_buildrhs
  use, intrinsic :: iso_c_binding
  use channel_grid
  use channel_state
  use pipe_grid
  use pipe_io
  use pipe_fields
  use pipe_rhs
  use pipe_test_utils
  implicit none
  complex(C_DOUBLE_COMPLEX), allocatable :: G(:, :, :, :), Gref(:, :, :, :), Gout(:, :, :, :)
  character(len=4096) :: dir
  character(len=1) :: k, km1
  integer :: nfail, isub

  nfail = 0
  call get_command_argument(1, dir)
  call setup_from_reference_deck(trim(dir), G)
  call pipe_rhs_init()
  do isub = 1, 3
    write (k, '(I1)') isub
    write (km1, '(I1)') isub - 1
    call read_dump_v(trim(dir)//'/V'//km1//'.bin', G)
    call pipe_scatter(G)
    pold = 0
    if (isub > 1) then
      call read_dump_old(trim(dir)//'/old'//km1//'.bin', G)
      call pipe_scatter(G, pold)
    end if
    call pipe_pold_to_device()
    call pipe_V_to_device()
    call pipe_buildrhs(isub)
    allocate (Gout(0:ny, 0:nx, -nz:nz, 3))
    ! the right-hand side on the rows iy0..ny-1 (zero on iy0)
    Gout = 0
    call pipe_prhs_from_device()
    call gather_rows(prhs, Gout)
    call read_dump_v(trim(dir)//'/rhs'//k//'.bin', Gref)
    Gref(ny, :, :, :) = 0                    ! the wall row is V there, not a right-hand side
    call compare_fields('buildrhs substep '//k, Gout, Gref, 1.0d-13, nfail)
    Gout = 0
    call pipe_pold_from_device()
    call gather_rows(pold, Gout)
    call read_dump_old(trim(dir)//'/old'//k//'.bin', Gref)
    call compare_fields('oldrhs substep '//k, Gout, Gref, 1.0d-13, nfail, 1)
    deallocate (Gout)
  end do

  if (nfail > 0) then
    print *, nfail, ' check(s) failed'
    error stop 1
  end if
  print *, 'test_pipe_buildrhs passed'

contains

  subroutine gather_rows(F, Gt)
    complex(C_DOUBLE_COMPLEX), intent(in) :: F(ny0 - 2:, -nz:, nx0:, :)
    complex(C_DOUBLE_COMPLEX), intent(inout) :: Gt(0:, 0:, -nz:, :)
    integer :: iy, ix, iz
    do ix = nx0, nxN
      do iz = -nz, nz
        do iy = max(0, iy0(iz)), ny - 1
          Gt(iy, ix, iz, :) = F(iy, iz, ix, :)
        end do
      end do
    end do
  end subroutine gather_rows

end program test_pipe_buildrhs
