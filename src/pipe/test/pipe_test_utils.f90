#include "build_options.h"

! Reading the dns-pipe reference data of tests/pipe/data (see
! tests/pipe/reference/README.md) and comparing against it.
module pipe_test_utils

  use, intrinsic :: iso_c_binding
  use channel_grid
  use pipe_grid

  implicit none
  private

  public :: reference_setup, read_reference_setup, read_dump_v, read_dump_old, &
            max_rel_diff, check

  type :: reference_setup
    integer(C_INT) :: nx, ny, nz, nxd
    real(C_DOUBLE), allocatable :: y(:)
    integer(C_INT), allocatable :: iy0(:), nzdy(:)
    real(C_DOUBLE), allocatable :: der(:, :, :)     ! (iy, 0:2, -1:1)
    real(C_DOUBLE) :: d10(-1:1), d1n(-1:1)
    real(C_DOUBLE), allocatable :: dc(:, :, :)      ! (0:nz, 0:3, 0:2)
  end type reference_setup

contains

  subroutine read_reference_setup(filename, s)
    character(len=*), intent(in) :: filename
    type(reference_setup), intent(out) :: s
    integer :: u, iy, j, iz, ieq
    open (newunit=u, file=filename, access='stream', form='unformatted', status='old', action='read')
    read (u) s%nx, s%ny, s%nz, s%nxd
    allocate (s%y(0:s%ny), s%iy0(0:s%nz), s%nzdy(0:s%ny), s%der(1:s%ny - 1, 0:2, -1:1), s%dc(0:s%nz, 0:3, 0:2))
    read (u) s%y, s%iy0, s%nzdy
    do iy = 1, s%ny - 1
      do j = -1, 1
        read (u) s%der(iy, 0, j), s%der(iy, 1, j), s%der(iy, 2, j)
      end do
    end do
    read (u) s%d10, s%d1n
    do iz = 0, s%nz
      do ieq = 0, 3
        do j = 0, 2
          read (u) s%dc(iz, ieq, j)
        end do
      end do
    end do
    close (u)
  end subroutine read_reference_setup

  ! A dumpV file: rows 0..ny where iy >= iy0, as G(0:ny, 0:nx, -nz:nz, 3).
  subroutine read_dump_v(filename, G)
    character(len=*), intent(in) :: filename
    complex(C_DOUBLE_COMPLEX), allocatable, intent(out) :: G(:, :, :, :)
    call read_dump(filename, G, 0)
  end subroutine read_dump_v

  ! A dumpold file: rows 1..ny-1 where iy >= iy0 + 1.
  subroutine read_dump_old(filename, G)
    character(len=*), intent(in) :: filename
    complex(C_DOUBLE_COMPLEX), allocatable, intent(out) :: G(:, :, :, :)
    call read_dump(filename, G, 1)
  end subroutine read_dump_old

  subroutine read_dump(filename, G, shift)
    character(len=*), intent(in) :: filename
    complex(C_DOUBLE_COMPLEX), allocatable, intent(out) :: G(:, :, :, :)
    integer, intent(in) :: shift
    integer :: u, iy, ix, iz, sz
    integer(C_INT64_T) :: n
    allocate (G(0:ny, 0:nx, -nz:nz, 3))
    G = 0
    open (newunit=u, file=filename, access='stream', form='unformatted', status='old', action='read')
    n = 0
    do iy = shift, ny - shift
      do ix = 0, nx
        do iz = -nz, nz
          if (iy < iy0(iz) + shift) cycle
          read (u) G(iy, ix, iz, 1:3)
          n = n + 1
        end do
      end do
    end do
    inquire (unit=u, size=sz)
    close (u)
    if (int(sz, C_INT64_T) /= n*48) then
      print *, 'ERROR: ', trim(filename), ' has ', sz, ' bytes, expected ', n*48
      error stop 1
    end if
  end subroutine read_dump

  ! max |a - b| / max(max |b|, tiny)
  real(C_DOUBLE) function max_rel_diff(a, b) result(r)
    real(C_DOUBLE), intent(in) :: a(:), b(:)
    r = maxval(abs(a - b))/max(maxval(abs(b)), tiny(1.0d0))
  end function max_rel_diff

  ! Prints the comparison and counts a failure.
  subroutine check(what, err, tol, nfail)
    character(len=*), intent(in) :: what
    real(C_DOUBLE), intent(in) :: err, tol
    integer, intent(inout) :: nfail
    character(len=4) :: verdict
    verdict = merge('ok  ', 'FAIL', err <= tol)
    if (err > tol) nfail = nfail + 1
    write (*, '(A4,2X,A,T48,ES10.3,A,ES9.2,A)') verdict, what, err, '  (tol ', tol, ')'
  end subroutine check

end module pipe_test_utils
