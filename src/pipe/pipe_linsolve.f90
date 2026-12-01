#include "build_options.h"

! The implicit solve of one Runge-Kutta substep: per Fourier mode (ix, m), the
! coupled system for p, u, i*v, w on the rows iy0(m)..ny, a faithful port of
! Step1, applybc0, applybcn, LUdecompStep, LeftLUDivStep1/2 and Step2 of
! dns-pipe's primcylsync.cpl / parbmat.cpl, distributed over the y ranks
! (see below).
!
! Unknowns are interleaved, row r = NV*iy + k with k = PP, PU, PV, PW, so the
! three-point stencils give a band of half-width BW = 2*NV - 1 = 7; A(r, j) is
! the coefficient of unknown r + j in equation r.  The system is real: the
! unknown of the v component is i*v (V%v = -i*solution), and the real and
! imaginary parts of the right-hand side are solved separately.
!
! Rows:
!   iy0(m)              axis closure: sum_j dc(|m|, k, j) f(iy0 + j) = 0, with
!                       f(iy0 + 2) eliminated through the equations of row
!                       iy0 + 1, so that the band holds (applybc0);
!   iy0(m)+1 .. ny-1    continuity and the three momentum equations, all
!                       weighted by r and by the compact weighting d0;
!   ny-1, v equation    replaced by continuity at the wall (d1n), after using
!                       it to eliminate p(ny) from the u and w equations
!                       (applybcn; not for the mean mode, where p(ny) = 0 fixes
!                       the pressure level);
!   ny                  the wall: known values, never factorised.
! The factorisation runs from the wall towards the axis (UL), without pivoting,
! with dns-pipe's order of operations, so that results agree to round-off.
!
! Two details of dns-pipe are kept as they are: the wall value of v enters the
! system unrotated (var = V%v rather than i*V%v) and comes out rotated by -i,
! and it is counted twice in the continuity row at the wall.  Both vanish for a
! wall at rest, the only case dns-pipe is used for.
!
! The right-hand side comes from prhs (pipe_rhs), the wall values from V.
!
! Distributed in y: each rank holds the rows py_lo..py_hi of every line that
! reaches them (iy0(m) <= py_hi), plus the first node of the rank above (top =
! py_hi + 1; the wall node on the last rank).  The operations are those of the
! serial solve, in two sweeps along the chain of y ranks:
!   wall -> axis: assemble, close, factorise and reduce the own rows; the rank
!     above first sends, per line, its factorised first node (NV rows of the
!     band) and the reduced right-hand side there, and for lines whose axis
!     row iy0 is this rank's last row also the unfactorised equations and the
!     right-hand side of that node, which the axis closure needs;
!   axis -> wall: back substitution; the rank below sends the solution of its
!     last node.  The back substitution through the factorised first node of
!     the rank above gives the upper ghost row with exactly that rank's
!     arithmetic, and the message from below is the lower ghost row.  Only the
!     lines that start on the first row of the rank above (iy0 = py_hi + 1)
!     never reach this rank; their axis row, which the products of the ghost
!     plane need, comes in one more message.  V is then complete on
!     py_lo-1..py_hi+1.
! The lower band fills in only within the next node (the UL elimination takes
! its fill from the rows above), so one node per message is enough.
!
! CPU reference implementation, one line at a time.
module pipe_linsolve

  use, intrinsic :: iso_c_binding
  use channel_grid
  use channel_state
  use pipe_grid
  use pipe_fields, only: prhs
  use banded_lu, only: LUdecomp, operator(.bs.)
  use mpi_f08
  use mpi_transpose, only: MPI_COMM_Y

  implicit none
  private

  public :: pipe_linsolve_run, pipe_linsolve_free, NV, BW, PP, PU, PV, PW
  public :: ucorrA, ucorrAbc, ucorr_row0, ucorr_top, ldiv_step1, ldiv_step2

  integer, parameter :: NV = 4, BW = 2*NV - 1
  integer, parameter :: PP = 0, PU = 1, PV = 2, PW = 3

  ! The factorised system of the mean mode (ix = 0, m = 0) and the rows of its
  ! first interior node before factorisation, kept for the flow-rate correction.
  real(C_DOUBLE), allocatable, save :: ucorrA(:, :)
  real(C_DOUBLE), save :: ucorrAbc(0:NV - 1, -BW:BW)
  integer(C_INT), save :: ucorr_row0 = 0, ucorr_top = 0

  integer, parameter :: TAG_DOWN = 711, TAG_UP = 712, TAG_GHOST = 713

contains

  ! linsolve(lambda) of primcylsync.cpl: lambda = (implicit RK coefficient)*deltat.
  subroutine pipe_linsolve_run(lambda)
    real(C_DOUBLE), intent(in) :: lambda
    real(C_DOUBLE), allocatable :: A(:, :, :), xr(:, :), xi(:, :), abc_out(:, :, :), xbc_out(:, :)
    real(C_DOUBLE), allocatable :: buf(:)
    integer(C_INT), allocatable :: lix(:), lm(:)
    real(C_DOUBLE) :: abc(0:NV - 1, -BW:BW), xbcr(0:NV - 1), xbci(0:NV - 1)
    integer(C_INT) :: nl, l, ix, iz, m, n0, top, rlo, rhi, iy, k, pos, nmsg, xlo
    integer :: ierr
    complex(C_DOUBLE_COMPLEX) :: c

    top = py_hi + 1
    rhi = NV*top + NV - 1
    ! the lines reaching this rank
    nl = 0
    do ix = nx0, nxN
      do iz = -nz, nz
        if (iy0(iz) <= py_hi) nl = nl + 1
      end do
    end do
    allocate (lix(nl), lm(nl))
    l = 0
    do ix = nx0, nxN
      do iz = -nz, nz
        if (iy0(iz) > py_hi) cycle
        l = l + 1; lix(l) = ix; lm(l) = iz
      end do
    end do
    allocate (A(NV*py_lo:rhi, -BW:BW, nl), xr(NV*(py_lo - 1):rhi, nl), xi(NV*(py_lo - 1):rhi, nl))
    allocate (abc_out(0:NV - 1, -BW:BW, nl), xbc_out(0:2*NV - 1, nl))

    ! right-hand side and equations of the own rows
    do l = 1, nl
      ix = lix(l); m = lm(l)
      n0 = max(iy0(m), py_lo); rlo = NV*n0
      xr(:, l) = 0.0d0; xi(:, l) = 0.0d0
      do iy = n0, min(py_hi, ny - 1)
        do k = PU, PW
          xr(NV*iy + k, l) = dreal(prhs(iy, m, ix, k)); xi(NV*iy + k, l) = dimag(prhs(iy, m, ix, k))
        end do
      end do
      if (py_last) then
        do k = PU, PW
          xr(NV*ny + k, l) = dreal(V(ny, m, ix, k)); xi(NV*ny + k, l) = dimag(V(ny, m, ix, k))
        end do
      end if
      call assemble(A(rlo:, :, l), rlo, ix, m, lambda)
      ! the equations of this rank's first node, for the axis closure below
      if (iy0(m) == py_lo - 1) then
        abc_out(:, :, l) = A(NV*py_lo:NV*py_lo + NV - 1, :, l)
        xbc_out(0:NV - 1, l) = xr(NV*py_lo:NV*py_lo + NV - 1, l)
        xbc_out(NV:2*NV - 1, l) = xi(NV*py_lo:NV*py_lo + NV - 1, l)
      end if
    end do

    ! wall -> axis
    if (.not. py_last) then
      nmsg = 0
      do l = 1, nl
        nmsg = nmsg + NV*(2*BW + 1) + 2*NV
        if (iy0(lm(l)) == py_hi) nmsg = nmsg + NV*(2*BW + 1) + 2*NV
      end do
      allocate (buf(nmsg))
      call MPI_Recv(buf, nmsg, MPI_DOUBLE_PRECISION, ipy + 1, TAG_DOWN, MPI_COMM_Y, MPI_STATUS_IGNORE, ierr)
    end if
    pos = 0
    do l = 1, nl
      ix = lix(l); m = lm(l)
      n0 = max(iy0(m), py_lo); rlo = NV*n0
      if (.not. py_last) then
        A(NV*top:rhi, :, l) = reshape(buf(pos + 1:pos + NV*(2*BW + 1)), [NV, 2*BW + 1]); pos = pos + NV*(2*BW + 1)
        xr(NV*top:rhi, l) = buf(pos + 1:pos + NV); pos = pos + NV
        xi(NV*top:rhi, l) = buf(pos + 1:pos + NV); pos = pos + NV
      end if
      if (iy0(m) >= py_lo) then
        if (iy0(m) < py_hi) then
          abc = A(NV*(iy0(m) + 1):NV*(iy0(m) + 1) + NV - 1, :, l)
          xbcr = xr(NV*(iy0(m) + 1):NV*(iy0(m) + 1) + NV - 1, l)
          xbci = xi(NV*(iy0(m) + 1):NV*(iy0(m) + 1) + NV - 1, l)
        else
          abc = reshape(buf(pos + 1:pos + NV*(2*BW + 1)), [NV, 2*BW + 1]); pos = pos + NV*(2*BW + 1)
          xbcr = buf(pos + 1:pos + NV); pos = pos + NV
          xbci = buf(pos + 1:pos + NV); pos = pos + NV
        end if
        call apply_bc_axis(A(rlo:, :, l), xr(rlo - NV:, l), xi(rlo - NV:, l), rlo, ix, m, abc, xbcr, xbci)
      end if
      if (py_last) call apply_bc_wall(A(rlo:, :, l), xr(rlo - NV:, l), xi(rlo - NV:, l), rlo, ix, m)
      call lu_step(A(rlo:, :, l), rlo, rhi)
      call ldiv_step1(A(rlo:, :, l), xr(rlo - NV:, l), rlo, rhi)
      call ldiv_step1(A(rlo:, :, l), xi(rlo - NV:, l), rlo, rhi)
      if (ix == 0 .and. m == 0 .and. abs(meanflowx) > 1.0d-10) then
        if (allocated(ucorrA)) deallocate (ucorrA)
        allocate (ucorrA(rlo:rhi, -BW:BW))
        ucorrA = A(rlo:rhi, :, l)
        ucorr_row0 = rlo; ucorr_top = top
      end if
    end do
    if (allocated(buf)) deallocate (buf)
    if (.not. py_first) then
      nmsg = 0
      do l = 1, nl
        if (iy0(lm(l)) > py_lo - 1) cycle
        nmsg = nmsg + NV*(2*BW + 1) + 2*NV
        if (iy0(lm(l)) == py_lo - 1) nmsg = nmsg + NV*(2*BW + 1) + 2*NV
      end do
      allocate (buf(nmsg))
      pos = 0
      do l = 1, nl
        if (iy0(lm(l)) > py_lo - 1) cycle
        buf(pos + 1:pos + NV*(2*BW + 1)) = reshape(A(NV*py_lo:NV*py_lo + NV - 1, :, l), [NV*(2*BW + 1)])
        pos = pos + NV*(2*BW + 1)
        buf(pos + 1:pos + NV) = xr(NV*py_lo:NV*py_lo + NV - 1, l); pos = pos + NV
        buf(pos + 1:pos + NV) = xi(NV*py_lo:NV*py_lo + NV - 1, l); pos = pos + NV
        if (iy0(lm(l)) == py_lo - 1) then
          buf(pos + 1:pos + NV*(2*BW + 1)) = reshape(abc_out(:, :, l), [NV*(2*BW + 1)]); pos = pos + NV*(2*BW + 1)
          buf(pos + 1:pos + 2*NV) = xbc_out(:, l); pos = pos + 2*NV
        end if
      end do
      call MPI_Send(buf, nmsg, MPI_DOUBLE_PRECISION, ipy - 1, TAG_DOWN, MPI_COMM_Y, ierr)
      deallocate (buf)
    end if

    ! axis -> wall
    if (.not. py_first) then
      nmsg = 0
      do l = 1, nl
        if (iy0(lm(l)) <= py_lo - 1) nmsg = nmsg + 2*NV
      end do
      allocate (buf(nmsg))
      call MPI_Recv(buf, nmsg, MPI_DOUBLE_PRECISION, ipy - 1, TAG_UP, MPI_COMM_Y, MPI_STATUS_IGNORE, ierr)
    end if
    pos = 0
    do l = 1, nl
      m = lm(l)
      n0 = max(iy0(m), py_lo); rlo = NV*n0
      xlo = rlo
      if (iy0(m) <= py_lo - 1) then
        xr(rlo - NV:rlo - 1, l) = buf(pos + 1:pos + NV); pos = pos + NV
        xi(rlo - NV:rlo - 1, l) = buf(pos + 1:pos + NV); pos = pos + NV
        xlo = rlo - NV
      end if
      call ldiv_step2(xr(rlo - NV:, l), A(rlo:, :, l), rlo, rhi, xlo)
      call ldiv_step2(xi(rlo - NV:, l), A(rlo:, :, l), rlo, rhi, xlo)
    end do
    if (allocated(buf)) deallocate (buf)
    if (.not. py_last) then
      allocate (buf(2*NV*nl))
      do l = 1, nl
        buf(2*NV*(l - 1) + 1:2*NV*(l - 1) + NV) = xr(NV*py_hi:NV*py_hi + NV - 1, l)
        buf(2*NV*(l - 1) + NV + 1:2*NV*l) = xi(NV*py_hi:NV*py_hi + NV - 1, l)
      end do
      call MPI_Send(buf, 2*NV*nl, MPI_DOUBLE_PRECISION, ipy + 1, TAG_UP, MPI_COMM_Y, ierr)
      deallocate (buf)
    end if

    ! Lines that start on this rank's first row (iy0 = py_lo) do not reach the
    ! rank below, which still needs their axis row as its upper ghost row: the
    ! products of that plane couple all modes.
    if (.not. py_first) then
      nmsg = 0
      do l = 1, nl
        if (iy0(lm(l)) == py_lo) nmsg = nmsg + 2*NV
      end do
      allocate (buf(nmsg))
      pos = 0
      do l = 1, nl
        if (iy0(lm(l)) /= py_lo) cycle
        buf(pos + 1:pos + NV) = xr(NV*py_lo:NV*py_lo + NV - 1, l); pos = pos + NV
        buf(pos + 1:pos + NV) = xi(NV*py_lo:NV*py_lo + NV - 1, l); pos = pos + NV
      end do
      call MPI_Send(buf, nmsg, MPI_DOUBLE_PRECISION, ipy - 1, TAG_GHOST, MPI_COMM_Y, ierr)
      deallocate (buf)
    end if
    if (.not. py_last) then
      nmsg = 0
      do ix = nx0, nxN
        do iz = -nz, nz
          if (iy0(iz) == top) nmsg = nmsg + 2*NV
        end do
      end do
      allocate (buf(nmsg))
      call MPI_Recv(buf, nmsg, MPI_DOUBLE_PRECISION, ipy + 1, TAG_GHOST, MPI_COMM_Y, MPI_STATUS_IGNORE, ierr)
      pos = 0
      do ix = nx0, nxN
        do iz = -nz, nz
          if (iy0(iz) /= top) cycle
          V(top, iz, ix, 1) = dcmplx(buf(pos + 1 + PU), buf(pos + 1 + NV + PU))
          c = dcmplx(buf(pos + 1 + PV), buf(pos + 1 + NV + PV))
          V(top, iz, ix, 2) = dcmplx(dimag(c), -dreal(c))
          V(top, iz, ix, 3) = dcmplx(buf(pos + 1 + PW), buf(pos + 1 + NV + PW))
          pos = pos + 2*NV
        end do
      end do
      deallocate (buf)
    end if

    ! V on py_lo-1 (where the line reaches below)..top
    do l = 1, nl
      ix = lix(l); m = lm(l)
      n0 = max(iy0(m), py_lo)
      if (iy0(m) <= py_lo - 1) n0 = py_lo - 1
      do iy = n0, top
        V(iy, m, ix, 1) = dcmplx(xr(NV*iy + PU, l), xi(NV*iy + PU, l))
        c = dcmplx(xr(NV*iy + PV, l), xi(NV*iy + PV, l))
        V(iy, m, ix, 2) = dcmplx(dimag(c), -dreal(c))       ! -i*c
        V(iy, m, ix, 3) = dcmplx(xr(NV*iy + PW, l), xi(NV*iy + PW, l))
      end do
    end do
  end subroutine pipe_linsolve_run

  subroutine pipe_linsolve_free()
    if (allocated(ucorrA)) deallocate (ucorrA)
  end subroutine pipe_linsolve_free

  ! The equations of the rows iy0+1..ny-1: continuity (cont) and the momentum
  ! equations d0 r u - lambda Dt(u) etc. of primcylsync.cpl, coefficient by
  ! coefficient (what CPL's symbolic D(expression, unknown) produces).
  subroutine assemble(A, rlo, ix, m, lambda)
    integer(C_INT), intent(in) :: rlo, ix, m
    real(C_DOUBLE), intent(inout) :: A(rlo:, -BW:)
    real(C_DOUBLE), intent(in) :: lambda
    real(C_DOUBLE) :: alpha, d0, d1, drd, r, ri, lapl, rm
    integer(C_INT) :: iy, j, row, o
    alpha = ix*alfa0
    rm = real(m, C_DOUBLE)
    A = 0.0d0
    do iy = max(iy0(m) + 1, py_lo), min(ny - 1, py_hi)
      do j = -1, 1
        d0 = pder(iy, 0, j); d1 = pder(iy, 1, j); drd = pder(iy, 2, j)
        r = y(iy + j); ri = rinv(iy + j)
        lapl = drd - d0*(alpha**2*r + rm**2*ri)
        o = NV*j
        ! continuity: d0 (alpha r u + m w) - d1 r (i v)
        row = NV*iy + PP
        A(row, o + PU - PP) = d0*alpha*r
        A(row, o + PV - PP) = -(d1*r)
        A(row, o + PW - PP) = d0*rm
        ! x momentum: d0 r u - lambda (ni lapl u - alpha d0 r p)
        row = NV*iy + PU
        A(row, o + PP - PU) = lambda*(alpha*d0*r)
        A(row, o + PU - PU) = d0*r - lambda*(ni*lapl)
        ! r momentum: d0 r (iv) - lambda (ni [(lapl - d0/r) iv + 2 m d0/r w] - (d1 r - d0) p)
        row = NV*iy + PV
        A(row, o + PP - PV) = lambda*(d1*r - d0)
        A(row, o + PV - PV) = d0*r - lambda*(ni*(lapl - d0*ri))
        A(row, o + PW - PV) = -(lambda*(ni*(2*rm*d0*ri)))
        ! theta momentum: d0 r w - lambda (ni [(lapl - d0/r) w + 2 m d0/r iv] - m d0 p)
        row = NV*iy + PW
        A(row, o + PP - PW) = lambda*(rm*d0)
        A(row, o + PV - PW) = -(lambda*(ni*(2*rm*d0*ri)))
        A(row, o + PW - PW) = d0*r - lambda*(ni*(lapl - d0*ri))
      end do
    end do
  end subroutine assemble

  ! applybc0: the axis closure on row iy0, with f(iy0 + 2) eliminated through
  ! the equations Abc (right-hand side xbc) of row iy0 + 1.
  subroutine apply_bc_axis(A, xr, xi, rlo, ix, m, Abc, xbcr, xbci)
    integer(C_INT), intent(in) :: rlo, ix, m
    real(C_DOUBLE), intent(inout) :: A(rlo:, -BW:), xr(rlo - NV:), xi(rlo - NV:)
    real(C_DOUBLE), intent(in) :: Abc(0:NV - 1, -BW:BW), xbcr(0:NV - 1), xbci(0:NV - 1)
    real(C_DOUBLE) :: Mm(0:NV - 1, 0:NV - 1), t(0:NV - 1, -2:2*NV - 1)
    integer(C_INT) :: n0, k, c
    n0 = iy0(m)
    if (ix == 0 .and. m == 0) ucorrAbc = Abc
    do k = 0, NV - 1
      do c = 0, NV - 1
        Mm(k, c) = Abc(k, c - k + NV)               ! unknowns of row iy0 + 2
      end do
      do c = 0, 2*NV - 1
        t(k, c) = Abc(k, c - k - NV)                ! unknowns of rows iy0, iy0 + 1
      end do
    end do
    t(:, -1) = xbcr
    t(:, -2) = xbci
    call LUdecomp(Mm)
    do c = -2, 2*NV - 1
      t(:, c) = Mm.bs.t(:, c)
    end do
    do k = 0, NV - 1
      A(k + NV*n0, 0) = dc(abs(m), k, 0)
      A(k + NV*n0, NV) = dc(abs(m), k, 1)
      do c = 0, 2*NV - 1
        A(k + NV*n0, c - k) = A(k + NV*n0, c - k) - dc(abs(m), k, 2)*t(k, c)
      end do
      xr(k + NV*n0) = -dc(abs(m), k, 2)*t(k, -1)
      xi(k + NV*n0) = -dc(abs(m), k, 2)*t(k, -2)
    end do
  end subroutine apply_bc_axis

  ! applybcn: continuity at the wall in place of the v equation of row ny - 1.
  subroutine apply_bc_wall(A, xr, xi, rlo, ix, m)
    integer(C_INT), intent(in) :: rlo, ix, m
    real(C_DOUBLE), intent(inout) :: A(rlo:, -BW:), xr(rlo - NV:), xi(rlo - NV:)
    real(C_DOUBLE) :: piv
    integer(C_INT) :: rv, rk, k, c
    complex(C_DOUBLE_COMPLEX) :: b
    if (ix == 0 .and. m == 0) return
    rv = PV + NV*(ny - 1)
    do k = PU, PW, PW - PU
      rk = k + NV*(ny - 1)
      piv = A(rk, PP - k + NV)/A(rv, PP - PV + NV)
      do c = -NV, 2*NV - 1
        A(rk, c - k) = A(rk, c - k) - piv*A(rv, c - PV)
      end do
      xr(rk) = xr(rk) - piv*xr(rv)
      xi(rk) = xi(rk) - piv*xi(rv)
    end do
    A(rv, :) = 0.0d0
    A(rv, -NV) = d1n(-1); A(rv, 0) = d1n(0); A(rv, NV) = d1n(1)
    b = -dcmplx(0.0d0, ix*alfa0)*V(ny, m, ix, 1) - dcmplx(0.0d0, real(m, C_DOUBLE))*V(ny, m, ix, 3)/y(ny) &
        - (d1n(1) + 1/y(ny))*V(ny, m, ix, 2)
    xr(rv) = dreal(b); xi(rv) = dimag(b)
  end subroutine apply_bc_wall

  ! LUdecompStep: rows from the last row below the top node down to rlo; the
  ! top node (the wall, or the factorised first node of the rank above) is given.
  subroutine lu_step(A, rlo, rhi)
    integer(C_INT), intent(in) :: rlo, rhi
    real(C_DOUBLE), intent(inout) :: A(rlo:, -BW:)
    real(C_DOUBLE) :: piv
    integer(C_INT) :: i, k, j
    do i = rhi - NV, rlo, -1
      do k = min(BW, rhi - i), 1, -1
        piv = A(i, k)
        do j = -1, -BW, -1
          A(i, j + k) = A(i, j + k) - piv*A(i + k, j)
        end do
      end do
      piv = 1/A(i, 0)
      A(i, 0) = piv
      do j = -BW, -1
        A(i, j) = A(i, j)*piv
      end do
    end do
  end subroutine lu_step

  ! LeftLUDivStep1: x(rlo..rhi-NV) from the wall down (x(rhi-NV+1..rhi) known).
  subroutine ldiv_step1(A, x, rlo, rhi)
    integer(C_INT), intent(in) :: rlo, rhi
    real(C_DOUBLE), intent(in) :: A(rlo:, -BW:)
    real(C_DOUBLE), intent(inout) :: x(rlo - NV:)
    real(C_DOUBLE) :: s
    integer(C_INT) :: i, j
    do i = rhi - NV, rlo, -1
      s = x(i)
      do j = min(BW, rhi - i), 1, -1
        s = s - A(i, j)*x(i + j)
      end do
      x(i) = s*A(i, 0)
    end do
  end subroutine ldiv_step1

  ! LeftLUDivStep2: x(rlo..rhi) from the axis up; x below xlo (default rlo) is
  ! not referenced (the solution of the rank below starts at xlo).
  subroutine ldiv_step2(x, A, rlo, rhi, xlo)
    integer(C_INT), intent(in) :: rlo, rhi
    real(C_DOUBLE), intent(inout) :: x(rlo - NV:)
    real(C_DOUBLE), intent(in) :: A(rlo:, -BW:)
    integer(C_INT), intent(in), optional :: xlo
    real(C_DOUBLE) :: s
    integer(C_INT) :: i, j, lo
    lo = rlo
    if (present(xlo)) lo = xlo
    do i = rlo, rhi
      s = 0.0d0
      do j = max(-BW, lo - i), -1
        s = s + A(i, j)*x(i + j)
      end do
      x(i) = x(i) - s
    end do
  end subroutine ldiv_step2

end module pipe_linsolve
