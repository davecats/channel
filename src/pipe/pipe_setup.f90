#include "build_options.h"

! Deck, grid and coefficient tables of the pipe, ported from dns-pipe's
! primcylsync.cpl (deck, grid, iy0) and pipedata.cpl (transform sizes,
! setup_derivatives).
!
! The deck is dns-pipe's cyl.in, read the way CPL's READ BY NAME reads it:
! name=value pairs separated by white space, spaces around '=' allowed, and
! the alternatives "meanpx OR meanflowx" and "deltat OR cflmax".  The same
! deck therefore runs both codes.
module pipe_setup

  use, intrinsic :: iso_c_binding
  use channel_grid
  use channel_state
  use pipe_grid
  use banded_lu, only: LUdecomp, operator(.bs.)
  use env_options, only: env_text

  implicit none
  private

  public :: pipe_deck, read_cyl_in, deck_value, normalize_deck, fft_fit, pipe_default_grid, &
            pipe_transform_sizes, pipe_setup_derivatives, pipe_set_rinv, pipe_set_ownership, &
            pipe_ysplit_rows

  ! What the deck says beyond the names channel_state already has
  ! (ni, meanpx, meanflowx, deltat, cflmax, t_max, dt_field, time_from_restart).
  type :: pipe_deck
    character(len=:), allocatable :: restart_file
    logical :: flow_given = .false.    ! meanflowx rather than meanpx
  end type pipe_deck

contains

  ! Deck text as deck_value expects it: white space turned into blanks, no
  ! blanks around '=', and one blank at either end.
  function normalize_deck(raw) result(text)
    character(len=*), intent(in) :: raw
    character(len=:), allocatable :: text
    character(len=len(raw)) :: s
    integer :: i, k, n
    n = len(raw)
    s = raw
    do i = 1, n
      if (iachar(s(i:i)) < 32) s(i:i) = ' '
    end do
    k = 0
    do i = 1, n
      if (s(i:i) == ' ') then
        if (i < n) then
          if (s(i + 1:i + 1) == '=') cycle
        end if
        if (k > 0) then
          if (s(k:k) == '=') cycle
        end if
      end if
      k = k + 1
      s(k:k) = s(i:i)
    end do
    text = ' '//s(1:k)//' '
  end function normalize_deck

  ! Value of `name` in the normalised deck text, or '' (found = .false.).
  function deck_value(text, name, found) result(v)
    character(len=*), intent(in) :: text, name
    logical, intent(out) :: found
    character(len=:), allocatable :: v
    integer :: i, j, n
    n = len(text)
    found = .false.
    v = ''
    i = 1
    do while (i <= n)
      j = index(text(i:), name//'=')
      if (j == 0) return
      j = i + j - 1
      ! a whole name: at the start or after white space
      if (j == 1) exit
      if (text(j - 1:j - 1) == ' ') exit
      i = j + 1
    end do
    if (i > n) return
    found = .true.
    i = j + len(name) + 1
    j = i
    do while (j <= n)
      if (text(j:j) == ' ') exit
      j = j + 1
    end do
    v = text(i:j - 1)
  end function deck_value

  ! Reads cyl.in into channel_grid / channel_state / pipe_grid.
  subroutine read_cyl_in(filename, deck)
    character(len=*), intent(in) :: filename
    type(pipe_deck), intent(out) :: deck
    character(len=:), allocatable :: text
    integer :: u, sz
    logical :: f
    real(C_DOUBLE) :: re

    open (newunit=u, file=filename, access='stream', form='unformatted', status='old', action='read')
    inquire (unit=u, size=sz)
    allocate (character(len=sz) :: text)
    read (u) text
    close (u)
    text = normalize_deck(text)

    nx = ival('nx'); ny = ival('ny'); nz = ival('nz')
    alfa0 = rval('alpha0'); a = rval('htcoef'); re = rval('Re')
    ni = 1.0d0/re
    beta0 = 1.0d0; ymin = 0.0d0; ymax = 1.0d0
    meanpx = 0.0d0; meanflowx = 0.0d0
    v_meanpx: block
      character(len=:), allocatable :: s
      s = deck_value(text, 'meanpx', f)
      if (f) then
        read (s, *) meanpx
      else
        meanflowx = rval('meanflowx'); deck%flow_given = .true.
      end if
    end block v_meanpx
    u_conv = rval('u_conv')
    deltat = 0.0d0; cflmax = 0.0d0
    v_dt: block
      character(len=:), allocatable :: s
      s = deck_value(text, 'deltat', f)
      if (f) then
        read (s, *) deltat
      else
        cflmax = rval('cflmax')
      end if
    end block v_dt
    t_max = rval('t_max'); dt_field = rval('dt_field')
    v_tfr: block
      character(len=:), allocatable :: s
      s = deck_value(text, 'time_from_restart', f)
      time_from_restart = f .and. (s == 'yes' .or. s == 'YES' .or. s == 'true' .or. s == 'TRUE' .or. s == 'T')
    end block v_tfr
    deck%restart_file = deck_value(text, 'restart_file', f)
    nPhi = 0

  contains

    integer function ival(name)
      character(len=*), intent(in) :: name
      character(len=:), allocatable :: s
      logical :: found
      s = deck_value(text, name, found)
      if (.not. found) call missing(name)
      read (s, *) ival
    end function ival

    real(C_DOUBLE) function rval(name)
      character(len=*), intent(in) :: name
      character(len=:), allocatable :: s
      logical :: found
      s = deck_value(text, name, found)
      if (.not. found) call missing(name)
      read (s, *) rval
    end function rval

    subroutine missing(name)
      character(len=*), intent(in) :: name
      print *, 'ERROR: '//trim(filename)//' does not set '//name
      error stop 1
    end subroutine missing

  end subroutine read_cyl_in

  ! dns-pipe's FFTfit: at least 8, and 2^k or 3*2^k.
  logical function fft_fit(n_in)
    integer(C_INT), intent(in) :: n_in
    integer(C_INT) :: n
    n = n_in
    if (n < 8) then
      fft_fit = .false.
      return
    end if
    do while (mod(n, 2) == 0)
      n = n/2
    end do
    fft_fit = (n == 1 .or. n == 3)
  end function fft_fit

  ! The grid of a run without restart file: y(i) = tanh(htcoef i/ny)/tanh(htcoef)
  ! (uniform with y(ny) = 1 - htcoef when htcoef ~ 0, dns-pipe's workaround), and
  ! iy0(m) = the first row with y(iy0 + 3)*(nz - 1/2) >= m - 1.  Allocates y and iy0.
  subroutine pipe_default_grid()
    integer(C_INT) :: i, m
    if (allocated(y)) deallocate (y)
    if (allocated(iy0)) deallocate (iy0)
    allocate (y(-1:ny + 1), iy0(-nz:nz))
    if (abs(a) < 1.0d-10) then
      do i = 0, ny
        y(i) = ymin + ymax*real(i, C_DOUBLE)/real(ny, C_DOUBLE)
      end do
      y(ny) = 1.0d0 - a
    else
      do i = 0, ny
        y(i) = ymin + (ymax - ymin)*tanh(a*(real(i, C_DOUBLE)/real(ny, C_DOUBLE)))/tanh(a)
      end do
    end if
    do m = 0, nz
      i = 0
      do while (.not. (y(i + 3)*(real(nz, C_DOUBLE) - 0.5d0) >= real(m - 1, C_DOUBLE)*ymax))
        i = i + 1
      end do
      iy0(m) = i
      iy0(-m) = i
    end do
    call pipe_ghost_rows()
  end subroutine pipe_default_grid

  ! y(-1) and y(ny+1) are never used by the equations; give them finite values.
  subroutine pipe_ghost_rows()
    y(-1) = -y(1)
    y(ny + 1) = 2.0d0*y(ny) - y(ny - 1)
  end subroutine pipe_ghost_rows

  ! nxd (axial) and the azimuthal sizes nzdy(iy), as pipedata.cpl:
  ! nxd = 3 nx/2 - 1 and nzdy = 3 M(iy) - 1, each raised to the next fft_fit
  ! size, with M(iy) the largest mode present at radius iy.  nzd = max nzdy.
  subroutine pipe_transform_sizes()
    integer(C_INT) :: iy, m
    nxd = 3*nx/2 - 1
    do
      nxd = nxd + 1
      if (fft_fit(nxd)) exit
    end do
    if (allocated(nzdy)) deallocate (nzdy)
    if (allocated(mmaxy)) deallocate (mmaxy)
    allocate (nzdy(-1:ny + 1), mmaxy(-1:ny + 1))
    do iy = 0, ny
      m = nz + 1
      do
        m = m - 1
        if (m == 0) exit
        if (iy >= iy0(m)) exit
      end do
      mmaxy(iy) = m
      nzdy(iy) = 3*m - 1
      do
        nzdy(iy) = nzdy(iy) + 1
        if (fft_fit(nzdy(iy))) exit
      end do
    end do
    nzdy(-1) = nzdy(0); nzdy(ny + 1) = nzdy(ny)
    mmaxy(-1) = mmaxy(0); mmaxy(ny + 1) = mmaxy(ny)
    nzd = maxval(nzdy)
  end subroutine pipe_transform_sizes

  ! setup_derivatives of pipedata.cpl: pder, d10, d1n, dc.
  subroutine pipe_setup_derivatives()
    real(C_DOUBLE) :: M(0:2, 0:2), t(0:2), d0(-1:1), d1(-1:1), h
    real(C_DOUBLE), allocatable :: dc4(:, :, :)
    integer(C_INT) :: iy, i, j, k, iz
    if (allocated(pder)) deallocate (pder)
    if (allocated(dc)) deallocate (dc)
    allocate (pder(1:ny - 1, 0:2, -1:1), dc(0:nz, 0:3, 0:2), dc4(0:nz, 0:1, 0:2))
    pder = 0.0d0; dc = 0.0d0; dc4 = 0.0d0
    do iy = 1, ny - 1
      ! d1: three-point first derivative, exact for quadratics
      do i = 0, 2; do j = 0, 2
          M(i, j) = (y(iy - 1 + j) - y(iy))**(2 - i)
        end do; end do
      call LUdecomp(M)
      d1 = M.bs. [0.0d0, 1.0d0, 0.0d0]
      ! d0: the weighting that makes d0 f' = d1 f exact up to cubics
      do i = 0, 2; do j = 0, 2
          M(i, j) = real(3 - i, C_DOUBLE)*(y(iy - 1 + j) - y(iy))**(2 - i)
        end do; end do
      call LUdecomp(M)
      do i = 0, 2
        t(i) = 0.0d0
        do j = -1, 1
          t(i) = t(i) + d1(j)*(y(iy + j) - y(iy))**(3 - i)
        end do
      end do
      d0 = M.bs.t
      ! drd: d0 (r f')' for f = (r - y)^2, r - y, 1
      do i = 0, 2; do j = 0, 2
          M(i, j) = (y(iy - 1 + j) - y(iy))**(2 - i)
        end do; end do
      call LUdecomp(M)
      t = 0.0d0
      do j = -1, 1
        h = y(iy + j) - y(iy)
        t(0) = t(0) + d0(j)*(2.0d0*h + 2.0d0*y(iy + j))
        t(1) = t(1) + d0(j)
      end do
      pder(iy, 0, :) = d0
      pder(iy, 1, :) = d1
      pder(iy, 2, :) = M.bs.t
    end do
    do i = 0, 2; do j = 0, 2
        M(i, j) = (y(ny - 2 + j) - y(ny))**(2 - i)
      end do; end do
    call LUdecomp(M)
    d1n = M.bs. [0.0d0, 1.0d0, 0.0d0]
    do i = 0, 2; do j = 0, 2
        M(i, j) = (y(0 + j) - y(0))**(2 - i)
      end do; end do
    call LUdecomp(M)
    d10 = M.bs. [0.0d0, 1.0d0, 0.0d0]
    ! Axis closure: exact for a r^k + b r^(k+2), k = |m| (p, u) or |m| - 1 (v, w).
    do k = 0, 1
      do iz = k, nz
        M(0, :) = [1.0d0, 0.0d0, 0.0d0]
        do i = 0, 1; do j = 0, 2
            M(1 + i, j) = y(j + iy0(iz))**(iz - k + 2*i)
          end do; end do
        call LUdecomp(M)
        dc4(iz, k, :) = M.bs. [1.0d0, 0.0d0, 0.0d0]
      end do
    end do
    dc4(0, 1, :) = dc4(2, 1, :)
    dc(:, 0, :) = dc4(:, 0, :); dc(:, 1, :) = dc4(:, 0, :)
    dc(:, 2, :) = dc4(:, 1, :); dc(:, 3, :) = dc4(:, 1, :)
  end subroutine pipe_setup_derivatives

  ! py_lo, py_hi, py_first, py_last from the decomposition (ny0, nyN, ipy).
  subroutine pipe_set_ownership()
    py_first = (ipy == 0)
    py_last = (ipy == npy_grid - 1)
    py_lo = merge(0, ny0, py_first)
    py_hi = nyN
    if (py_hi < py_lo + 1 .and. npy_grid > 1) then
      print *, 'ERROR: y rank ', ipy, ' owns fewer than two rows (', py_lo, '..', py_hi, ')'
      error stop 1
    end if
  end subroutine pipe_set_ownership

  ! First interior row of each y rank (first(0:npy), first(npy) = ny) for a
  ! split of the interior rows 1..ny-1 by
  !   'uniform'  equal numbers of rows,
  !   'fft'      equal azimuthal-plus-axial FFT work, dns-pipe's procfun
  !              nxd nzd(iy) (log nxd + log nzd(iy)), as dns-pipe splits its slabs,
  !   'cost[:f]' equal modelled step cost: a fraction f (default 0.58, the
  !              right-hand side's share of a 1-GPU step) spread evenly over the
  !              rows, 1 - f in proportion to the solve's lines per row
  !              (azimuthal modes with iy0(m) <= iy),
  !   a list     the first rows of ranks 1..npy-1, e.g. "9,15,19".
  ! Every rank keeps at least two rows.
  subroutine pipe_ysplit_rows(how, np, first)
    character(len=*), intent(in) :: how
    integer(C_INT), intent(in) :: np
    integer(C_INT), intent(out) :: first(0:np)
    real(C_DOUBLE), allocatable :: w(:)
    real(C_DOUBLE) :: total, acc, f
    integer(C_INT) :: k, iy, io
    first(0) = 1; first(np) = ny
    select case (trim(how))
    case ('', 'uniform')
      do k = 1, np - 1
        first(k) = 1 + k*(ny - 1)/np
      end do
    case ('fft')
      allocate (w(0:ny - 1))
      do iy = 0, ny - 1
        w(iy) = real(nxd, C_DOUBLE)*real(nzdy(iy), C_DOUBLE)*(log(real(nxd, C_DOUBLE)) + log(real(nzdy(iy), C_DOUBLE)))
      end do
      call split_by_weight(w)
    case default
      if (how(1:min(4, len(how))) == 'cost') then
        f = 0.58d0
        if (len(how) > 5) then
          read (how(6:), *, iostat=io) f
          if (io /= 0 .or. how(5:5) /= ':') f = -1
        end if
        if (f < 0 .or. f > 1) then
          print *, 'ERROR: CHANNEL_PIPE_YSPLIT = "', trim(how), '": cost:f needs 0 <= f <= 1'
          error stop 1
        end if
        allocate (w(0:ny - 1))
        do iy = 0, ny - 1
          w(iy) = real(count(iy0(-nz:nz) <= iy), C_DOUBLE)
        end do
        w = f/real(ny, C_DOUBLE) + (1 - f)*w/sum(w)
        call split_by_weight(w)
        go to 100
      end if
      read (how, *, iostat=io) first(1:np - 1)
      if (io /= 0) then
        print *, 'ERROR: CHANNEL_PIPE_YSPLIT = "', trim(how), '": uniform, fft, cost[:f] or ', np - 1, ' first rows'
        error stop 1
      end if
    end select
100 continue
    do k = 1, np
      first(k) = max(first(k), first(k - 1) + 2)
    end do
    if (first(np) > ny) then
      print *, 'ERROR: y split ', first, ' leaves a rank fewer than two rows'
      error stop 1
    end if
  contains
    ! first(1:np-1) where the running sum of w over rows 0..iy reaches k/np of the total
    subroutine split_by_weight(w)
      real(C_DOUBLE), intent(in) :: w(0:)
      total = sum(w)
      acc = 0.0d0
      k = 1
      do iy = 0, ny - 1
        acc = acc + w(iy)
        do while (k < np)
          if (acc < total*k/np) exit
          first(k) = iy + 1
          k = k + 1
        end do
      end do
    end subroutine split_by_weight
  end subroutine pipe_ysplit_rows

  subroutine pipe_set_rinv()
    integer(C_INT) :: iy
    character(len=64) :: mode
    real(C_DOUBLE) :: dd
    if (allocated(rinv)) deallocate (rinv)
    allocate (rinv(-1:ny + 1))
    do iy = -1, ny + 1
      rinv(iy) = merge(1.0d0/y(iy), 0.0d0, iy > 0)
    end do
    ! Axis treatment (CHANNEL_PIPE_AXIS): limit (default) imposes the r -> 0
    ! limits of the viscous 1/r terms on row 1; ref keeps dns-pipe's rows
    ! (first order at the axis; the reference tests use it).
    axq = 0.0d0
    axis_limit = y(0) == 0.0d0 .and. ny >= 3
    if (env_text('CHANNEL_PIPE_AXIS', mode)) then
      select case (trim(mode))
      case ('limit', '')
      case ('ref', 'reference')
        axis_limit = .false.
      case default
        print *, 'ERROR: CHANNEL_PIPE_AXIS = "', trim(mode), '": ref or limit'
        error stop 1
      end select
    end if
    if (axis_limit) then
      ! f = a r + b r^3 through rows 1, 2: f'(0) = a
      dd = y(1)*y(2)**3 - y(2)*y(1)**3
      axq(1) = y(2)**3/dd
      axq(2) = -y(1)**3/dd
    end if
  end subroutine pipe_set_rinv

end module pipe_setup
