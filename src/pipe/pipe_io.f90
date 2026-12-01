#include "build_options.h"

! dns-pipe field files (vfield*.dat), the format of primcylsync.cpl:
!   a text header of name=value lines (nx ny nz alpha0 htcoef Re, meanpx or
!   meanflowx, u_conv, time), padded to byte 1024;
!   float64 y(0:ny); int32 iy0(0:nz);
!   for iy = 1..ny, ix = 0..nx, iz = -nz..nz with iy >= iy0(|iz|):
!   complex128 (u, v, w).
! Row 0 is not stored: the reader rebuilds it from the axis closure.
!
! Fields are exchanged through a global array G(0:ny, 0:nx, -nz:nz, 3) that
! every rank holds, from which it copies its own part of V.  That is simple and
! enough for tests and modest sizes; the ragged layout makes an MPI-IO view
! awkward, so a distributed reader/writer is left for when it is needed.
module pipe_io

  use, intrinsic :: iso_c_binding
  use channel_grid
  use channel_state
  use pipe_grid
  use pipe_setup, only: normalize_deck, deck_value

  implicit none
  private

  public :: pipe_read_vfield, pipe_write_vfield, pipe_scatter, pipe_gather_local, &
            pipe_axis_rows, PIPE_HEADER_BYTES

  integer, parameter :: PIPE_HEADER_BYTES = 1024

contains

  ! Reads a field file into G (allocated here).  With grid_from_file, y and iy0
  ! are (re)allocated and taken from the file; otherwise they must match it.
  ! time is set from the header when time_from_restart.
  subroutine pipe_read_vfield(filename, G, grid_from_file)
    character(len=*), intent(in) :: filename
    complex(C_DOUBLE_COMPLEX), allocatable, intent(out) :: G(:, :, :, :)
    logical, intent(in) :: grid_from_file
    character(len=PIPE_HEADER_BYTES) :: head
    character(len=:), allocatable :: text, s
    integer :: u, iy, ix, iz
    integer(C_INT64_T) :: pos
    integer(C_INT) :: f_nx, f_ny, f_nz, f_iy0(0:nz)
    real(C_DOUBLE) :: f_y(0:ny)
    logical :: found

    open (newunit=u, file=filename, access='stream', form='unformatted', status='old', action='read')
    read (u, pos=1) head
    text = normalize_deck(head)
    s = deck_value(text, 'nx', found); read (s, *) f_nx
    s = deck_value(text, 'ny', found); read (s, *) f_ny
    s = deck_value(text, 'nz', found); read (s, *) f_nz
    if (f_nx /= nx .or. f_ny /= ny .or. f_nz /= nz) then
      print *, 'ERROR: ', trim(filename), ' is ', f_nx, f_ny, f_nz, ', the deck says ', nx, ny, nz
      error stop 1
    end if
    if (time_from_restart) then
      s = deck_value(text, 'time', found)
      if (found) read (s, *) time
    end if
    pos = PIPE_HEADER_BYTES + 1
    read (u, pos=pos) f_y, f_iy0
    if (grid_from_file) then
      if (allocated(y)) deallocate (y)
      if (allocated(iy0)) deallocate (iy0)
      allocate (y(-1:ny + 1), iy0(-nz:nz))
      y(0:ny) = f_y
      y(-1) = -y(1); y(ny + 1) = 2.0d0*y(ny) - y(ny - 1)
      iy0(0:nz) = f_iy0
      do iz = 1, nz
        iy0(-iz) = iy0(iz)
      end do
    else if (any(f_y /= y(0:ny)) .or. any(f_iy0 /= iy0(0:nz))) then
      print *, 'ERROR: the grid of ', trim(filename), ' differs from the run''s'
      error stop 1
    end if
    allocate (G(0:ny, 0:nx, -nz:nz, 3))
    G = 0
    do iy = 1, ny
      do ix = 0, nx
        do iz = -nz, nz
          if (iy < iy0(iz)) cycle
          read (u) G(iy, ix, iz, 1:3)
        end do
      end do
    end do
    close (u)
  end subroutine pipe_read_vfield

  ! Writes G as a field file at the given time.  Rank 0 only.
  subroutine pipe_write_vfield(filename, G, t)
    character(len=*), intent(in) :: filename
    complex(C_DOUBLE_COMPLEX), intent(in) :: G(0:, 0:, -nz:, :)
    real(C_DOUBLE), intent(in) :: t
    character(len=PIPE_HEADER_BYTES) :: head
    character(len=512) :: line
    integer :: u, iy, ix, iz, k

    write (line, '(A,I0,A,I0,A,I0,A)') 'nx=', nx, char(9)//'ny=', ny, char(9)//'nz=', nz, new_line('a')
    head = trim(line)
    write (line, '(4A)') 'alpha0=', g6(alfa0), char(9)//'htcoef=', g6(a)
    write (line, '(4A)') trim(line), char(9)//'Re=', g6(1.0d0/ni), new_line('a')
    k = len_trim(head); head(k + 1:) = trim(line)
    if (abs(meanpx) > 0.0d0) then
      line = 'meanpx='//g6(meanpx)//new_line('a')
    else
      line = 'meanflowx='//g6(meanflowx)//new_line('a')
    end if
    k = len_trim(head); head(k + 1:) = trim(line)
    line = 'u_conv='//g6(u_conv)//new_line('a')//'time='//g6(t)//new_line('a')
    k = len_trim(head); head(k + 1:) = trim(line)
    k = len_trim(head)
    head(k + 1:) = repeat(new_line('a'), PIPE_HEADER_BYTES - k)
    open (newunit=u, file=filename, access='stream', form='unformatted', status='replace', action='write')
    write (u) head, y(0:ny), iy0(0:nz)
    do iy = 1, ny
      do ix = 0, nx
        do iz = -nz, nz
          if (iy < iy0(iz)) cycle
          write (u) G(iy, ix, iz, 1:3)
        end do
      end do
    end do
    close (u)
  end subroutine pipe_write_vfield

  ! C's %g with 6 significant digits, as CPL writes numbers: fixed notation
  ! for 1e-4 <= |x| < 1e6, exponent notation otherwise, trailing zeros dropped.
  function g6(x) result(s)
    real(C_DOUBLE), intent(in) :: x
    character(len=:), allocatable :: s
    character(len=40) :: b, m, ex
    integer :: e, k
    if (x == 0.0d0) then
      s = '0'
      return
    end if
    write (b, '(ES14.5E3)') x                  ! d.ddddde+eee, rounded to 6 digits
    k = index(b, 'E')
    read (b(k + 1:), *) e
    if (e >= -4 .and. e < 6) then
      write (m, '(F40.'//itoa(5 - e)//')') x
      s = strip(trim(adjustl(m)))
    else
      m = strip(trim(adjustl(b(1:k - 1))))
      write (ex, '(I3.2)') abs(e)
      s = trim(m)//'e'//merge('-', '+', e < 0)//trim(adjustl(ex))
    end if
  contains
    function strip(t) result(r)
      character(len=*), intent(in) :: t
      character(len=:), allocatable :: r
      integer :: n
      r = t
      if (index(r, '.') == 0) return
      n = len(r)
      do while (r(n:n) == '0')
        n = n - 1
      end do
      if (r(n:n) == '.') n = n - 1
      r = r(1:n)
    end function strip
    function itoa(i) result(r)
      integer, intent(in) :: i
      character(len=:), allocatable :: r
      character(len=12) :: t
      write (t, '(I0)') i
      r = trim(t)
    end function itoa
  end function g6

  ! This rank's part of a field in V's layout (V itself by default) from the
  ! global field.  Rows below iy0 are zeroed.
  subroutine pipe_scatter(G, F)
    complex(C_DOUBLE_COMPLEX), intent(in) :: G(0:, 0:, -nz:, :)
    complex(C_DOUBLE_COMPLEX), intent(inout), optional :: F(ny0 - 2:, -nz:, nx0:, :)
    if (present(F)) then
      call scatter_into(F)
    else
      call scatter_into(V)
    end if
  contains
    subroutine scatter_into(X)
      complex(C_DOUBLE_COMPLEX), intent(inout) :: X(ny0 - 2:, -nz:, nx0:, :)
      integer :: iy, ix, iz
      X(:, :, :, 1:3) = 0
      do ix = nx0, nxN
        do iz = -nz, nz
          do iy = max(ny0 - 2, iy0(iz)), min(nyN + 2, ny)
            X(iy, iz, ix, 1:3) = G(iy, ix, iz, 1:3)
          end do
        end do
      end do
    end subroutine scatter_into
  end subroutine pipe_scatter

  ! The rows this rank owns (py_lo..py_hi, and the wall row on the last y rank)
  ! of V into a global field; other entries untouched.
  subroutine pipe_gather_local(G)
    complex(C_DOUBLE_COMPLEX), intent(inout) :: G(0:, 0:, -nz:, :)
    integer :: iy, ix, iz
    do ix = nx0, nxN
      do iz = -nz, nz
        do iy = max(py_lo, iy0(iz)), merge(ny, py_hi, py_last)
          G(iy, ix, iz, 1:3) = V(iy, iz, ix, 1:3)
        end do
      end do
    end do
  end subroutine pipe_gather_local

  ! Row 0 of the modes that reach the axis, from the axis closure, as the
  ! restart reader of primcylsync.cpl does: f(0) = -sum_{j=1,2} dc(|m|, c, j) f(j).
  subroutine pipe_axis_rows(G)
    complex(C_DOUBLE_COMPLEX), intent(inout) :: G(0:, 0:, -nz:, :)
    integer :: ix, iz, c
    do ix = 0, nx
      do iz = -nz, nz
        if (iy0(iz) > 0) cycle
        do c = 1, 3
          G(0, ix, iz, c) = -(dc(abs(iz), c, 1)*G(1, ix, iz, c) + dc(abs(iz), c, 2)*G(2, ix, iz, c))
        end do
      end do
    end do
  end subroutine pipe_axis_rows

end module pipe_io
