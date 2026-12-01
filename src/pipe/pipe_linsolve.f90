#include "build_options.h"

! The implicit solve of one Runge-Kutta substep: per Fourier mode (ix, m), the
! coupled system for p, u, i*v, w on the rows iy0(m)..ny, a faithful port of
! Step1, applybc0, applybcn, LUdecompStep, LeftLUDivStep1/2 and Step2 of
! dns-pipe's primcylsync.cpl / parbmat.cpl for a single process.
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
! CPU reference implementation, one line at a time; a single rank in y.
module pipe_linsolve

  use, intrinsic :: iso_c_binding
  use channel_grid
  use channel_state
  use pipe_grid
  use pipe_fields, only: prhs
  use banded_lu, only: LUdecomp, operator(.bs.)

  implicit none
  private

  public :: pipe_linsolve_run, pipe_linsolve_free, NV, BW, PP, PU, PV, PW
  public :: ucorrA, ucorrAbc, ucorr_row0, ldiv_step1, ldiv_step2

  integer, parameter :: NV = 4, BW = 2*NV - 1
  integer, parameter :: PP = 0, PU = 1, PV = 2, PW = 3

  ! The factorised system of the mean mode (ix = 0, m = 0) and the rows of its
  ! first interior node before factorisation, kept for the flow-rate correction.
  real(C_DOUBLE), allocatable, save :: ucorrA(:, :)
  real(C_DOUBLE), save :: ucorrAbc(0:NV - 1, -BW:BW)
  integer(C_INT), save :: ucorr_row0 = 0

contains

  ! linsolve(lambda) of primcylsync.cpl: lambda = (implicit RK coefficient)*deltat.
  subroutine pipe_linsolve_run(lambda)
    real(C_DOUBLE), intent(in) :: lambda
    integer(C_INT) :: ix, iz
    if (npy_grid /= 1) error stop 'pipe_linsolve: one rank in y only (so far)'
    do ix = nx0, nxN
      do iz = -nz, nz
        if (iy0(iz) > ny - 1) cycle
        call solve_line(ix, iz, lambda)
      end do
    end do
  end subroutine pipe_linsolve_run

  subroutine pipe_linsolve_free()
    if (allocated(ucorrA)) deallocate (ucorrA)
  end subroutine pipe_linsolve_free

  subroutine solve_line(ix, m, lambda)
    integer(C_INT), intent(in) :: ix, m
    real(C_DOUBLE), intent(in) :: lambda
    real(C_DOUBLE), allocatable :: A(:, :), xr(:), xi(:)
    integer(C_INT) :: n0, rlo, rhi, iy
    complex(C_DOUBLE_COMPLEX) :: c

    n0 = iy0(m)
    rlo = NV*n0; rhi = NV*(ny + 1) - 1
    allocate (A(rlo:rhi, -BW:BW), xr(rlo - NV:rhi), xi(rlo - NV:rhi))
    ! Step1: right-hand side (prhs on the rows iy0..ny-1, the wall values of V
    ! on row ny) and matrix
    xr = 0.0d0; xi = 0.0d0
    do iy = n0, ny - 1
      xr(NV*iy + PU) = dreal(prhs(iy, m, ix, 1)); xi(NV*iy + PU) = dimag(prhs(iy, m, ix, 1))
      xr(NV*iy + PV) = dreal(prhs(iy, m, ix, 2)); xi(NV*iy + PV) = dimag(prhs(iy, m, ix, 2))
      xr(NV*iy + PW) = dreal(prhs(iy, m, ix, 3)); xi(NV*iy + PW) = dimag(prhs(iy, m, ix, 3))
    end do
    xr(NV*ny + PU) = dreal(V(ny, m, ix, 1)); xi(NV*ny + PU) = dimag(V(ny, m, ix, 1))
    xr(NV*ny + PV) = dreal(V(ny, m, ix, 2)); xi(NV*ny + PV) = dimag(V(ny, m, ix, 2))
    xr(NV*ny + PW) = dreal(V(ny, m, ix, 3)); xi(NV*ny + PW) = dimag(V(ny, m, ix, 3))
    call assemble(A, rlo, ix, m, lambda)
    call apply_bc_axis(A, xr, xi, rlo, ix, m)
    call apply_bc_wall(A, xr, xi, rlo, ix, m)
    call lu_step(A, rlo, rhi)
    call ldiv_step1(A, xr, rlo, rhi)
    call ldiv_step1(A, xi, rlo, rhi)
    if (ix == 0 .and. m == 0 .and. abs(meanflowx) > 1.0d-10) then
      if (allocated(ucorrA)) deallocate (ucorrA)
      allocate (ucorrA(rlo:rhi, -BW:BW))
      ucorrA = A
      ucorr_row0 = rlo
    end if
    ! Step2
    call ldiv_step2(xr, A, rlo, rhi)
    call ldiv_step2(xi, A, rlo, rhi)
    do iy = n0, ny
      V(iy, m, ix, 1) = dcmplx(xr(NV*iy + PU), xi(NV*iy + PU))
      c = dcmplx(xr(NV*iy + PV), xi(NV*iy + PV))
      V(iy, m, ix, 2) = dcmplx(dimag(c), -dreal(c))       ! -i*c
      V(iy, m, ix, 3) = dcmplx(xr(NV*iy + PW), xi(NV*iy + PW))
    end do
  end subroutine solve_line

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
    do iy = iy0(m) + 1, ny - 1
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
  ! the equations of row iy0 + 1.
  subroutine apply_bc_axis(A, xr, xi, rlo, ix, m)
    integer(C_INT), intent(in) :: rlo, ix, m
    real(C_DOUBLE), intent(inout) :: A(rlo:, -BW:), xr(rlo - NV:), xi(rlo - NV:)
    real(C_DOUBLE) :: Abc(0:NV - 1, -BW:BW), Mm(0:NV - 1, 0:NV - 1), t(0:NV - 1, -2:2*NV - 1)
    real(C_DOUBLE) :: rhs(0:NV - 1)
    integer(C_INT) :: n0, k, c
    n0 = iy0(m)
    Abc = A(NV*(n0 + 1):NV*(n0 + 1) + NV - 1, :)
    if (ix == 0 .and. m == 0) ucorrAbc = Abc
    do k = 0, NV - 1
      do c = 0, NV - 1
        Mm(k, c) = Abc(k, c - k + NV)               ! unknowns of row iy0 + 2
      end do
      do c = 0, 2*NV - 1
        t(k, c) = Abc(k, c - k - NV)                ! unknowns of rows iy0, iy0 + 1
      end do
    end do
    t(:, -1) = xr(NV*(n0 + 1):NV*(n0 + 1) + NV - 1)
    t(:, -2) = xi(NV*(n0 + 1):NV*(n0 + 1) + NV - 1)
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

  ! LUdecompStep (single process): rows from the last row of node ny - 1 down
  ! to the first of node iy0; the rows of node ny stay unfactorised.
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

  ! LeftLUDivStep1 (single process): x(rlo..rhi-NV) from the wall down.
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

  ! LeftLUDivStep2 (single process): x(rlo..rhi) from the axis up.
  subroutine ldiv_step2(x, A, rlo, rhi)
    integer(C_INT), intent(in) :: rlo, rhi
    real(C_DOUBLE), intent(inout) :: x(rlo - NV:)
    real(C_DOUBLE), intent(in) :: A(rlo:, -BW:)
    real(C_DOUBLE) :: s
    integer(C_INT) :: i, j
    do i = rlo, rhi
      s = 0.0d0
      do j = max(-BW, rlo - i), -1
        s = s + A(i, j)*x(i + j)
      end do
      x(i) = x(i) - s
    end do
  end subroutine ldiv_step2

end module pipe_linsolve
