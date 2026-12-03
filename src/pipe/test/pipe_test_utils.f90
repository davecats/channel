#include "build_options.h"

! Reading the dns-pipe reference data of tests/pipe/data (see
! tests/pipe/reference/README.md) and comparing against it.
module pipe_test_utils

  use, intrinsic :: iso_c_binding
  use channel_grid
  use channel_state
  use pipe_grid
  use pipe_setup
  use pipe_io
  use pipe_fields
  use mpi_transpose, only: fft_transpose_is_local

  implicit none
  private

  public :: reference_setup, read_reference_setup, read_dump_v, read_dump_old, &
            max_rel_diff, check, serial_layout, setup_from_reference_deck, compare_fields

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

  ! One rank owning everything, without MPI: the decomposition variables
  ! init_MPI would set for nproc = 1, and V allocated as channel's init_memory
  ! allocates it.
  subroutine serial_layout()
    npy_grid = 1; npxz = 1; ipy = 0; ipxz = 0
    ny0 = 1; nyN = ny - 1
    nx0 = 0; nxN = nx; nxB = nx + 1
    nz0 = 0; nzN = nzd - 1; nzB = nzd
    has_terminal = .true.; has_average = .true.
    fft_transpose_is_local = .true.; overlapping = .false.
    ! the device copies of channel_grid's declare-target scalars, as init_MPI updates them
    !$omp target update to(npy_grid, npxz, ipy, ipxz, nx0, nxN, nxB, nz0, nzN, nzB, ny0, nyN)
    call pipe_set_ownership()
    if (allocated(V)) deallocate (V)
    allocate (V(ny0 - 2:nyN + 2, -nz:nz, nx0:nxN, 1:3 + nPhi))
    V = 0
    if (allocated(prhs)) deallocate (prhs)
    if (allocated(pold)) deallocate (pold)
    allocate (prhs(ny0 - 2:nyN + 2, -nz:nz, nx0:nxN, 3), pold(ny0 - 2:nyN + 2, -nz:nz, nx0:nxN, 3))
    prhs = 0; pold = 0
  end subroutine serial_layout

  ! Deck, grid (from the restart field), transform sizes and tables of the
  ! reference case in directory dir; serial layout; G = the restart field.
  subroutine setup_from_reference_deck(dir, G)
    character(len=*), intent(in) :: dir
    complex(C_DOUBLE_COMPLEX), allocatable, intent(out) :: G(:, :, :, :)
    type(pipe_deck) :: deck
    call read_cyl_in(dir//'/cyl.in', deck)
    call pipe_read_vfield(dir//'/'//deck%restart_file, G, .true.)
    call pipe_transform_sizes()
    call pipe_setup_derivatives()
    call pipe_set_rinv()
    call serial_layout()
  end subroutine setup_from_reference_deck

  ! max |a - b| / max |b| over the entries that exist (iy >= iy0 + shift),
  ! per velocity component, printed and checked.
  subroutine compare_fields(what, Gt, Gref, tol, nfail, shift)
    character(len=*), intent(in) :: what
    complex(C_DOUBLE_COMPLEX), intent(in) :: Gt(0:, 0:, -nz:, :), Gref(0:, 0:, -nz:, :)
    real(C_DOUBLE), intent(in) :: tol
    integer, intent(inout) :: nfail
    integer, intent(in), optional :: shift
    character(len=1), parameter :: comp(3) = ['u', 'v', 'w']
    real(C_DOUBLE) :: dmax, rmax
    integer :: c, iy, ix, iz, sh
    sh = 0
    if (present(shift)) sh = shift
    do c = 1, 3
      dmax = 0.0d0; rmax = 0.0d0
      do iz = -nz, nz
        do ix = 0, nx
          do iy = iy0(iz) + sh, ny - sh
            dmax = max(dmax, abs(Gt(iy, ix, iz, c) - Gref(iy, ix, iz, c)))
            rmax = max(rmax, abs(Gref(iy, ix, iz, c)))
          end do
        end do
      end do
      call check(what//' '//comp(c), dmax/max(rmax, tiny(1.0d0)), tol, nfail)
    end do
  end subroutine compare_fields

end module pipe_test_utils
