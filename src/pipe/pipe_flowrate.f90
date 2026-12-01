#include "build_options.h"

! The flow-rate correction after each implicit solve, a port of
! computeflowrate and yz_integr of dns-pipe's primcylsync.cpl (single rank in
! y).  With meanflowx set, the mean axial velocity gets as much of ucorr, the
! response of the factorised mean-mode system to a uniform unit pressure
! gradient, as brings the flow rate integral(u r dr) to meanflowx.  flowx is
! the flow rate after the correction.
module pipe_flowrate

  use, intrinsic :: iso_c_binding
  use channel_grid
  use channel_state
  use pipe_grid
  use pipe_linsolve, only: ucorrA, ucorrAbc, ucorr_row0, NV, PU, ldiv_step1, ldiv_step2
  use banded_lu, only: LUdecomp, operator(.bs.)

  implicit none
  private

  public :: pipe_correct_flowrate, pipe_yz_integr, flowx

  real(C_DOUBLE), save :: flowx = 0.0d0

contains

  ! integral(f r dr) over the rows 0..ny: dns-pipe's three-point rule on the
  ! pairs of intervals around the odd rows (ny even).
  real(C_DOUBLE) function pipe_yz_integr(f) result(s)
    real(C_DOUBLE), intent(in) :: f(0:)
    real(C_DOUBLE) :: yp1, ym1, a1, a2, a3
    integer(C_INT) :: iy
    s = 0.0d0
    do iy = 1, ny - 1, 2
      yp1 = y(iy + 1) - y(iy); ym1 = y(iy - 1) - y(iy)
      a1 = -1.0d0/3.0d0*ym1 + 1.0d0/6.0d0*yp1 + 1.0d0/6.0d0*yp1*yp1/ym1
      a3 = +1.0d0/3.0d0*yp1 - 1.0d0/6.0d0*ym1 - 1.0d0/6.0d0*ym1*ym1/yp1
      a2 = yp1 - ym1 - a1 - a3
      s = s + a1*f(iy - 1)*y(iy - 1) + a2*f(iy)*y(iy) + a3*f(iy + 1)*y(iy + 1)
    end do
  end function pipe_yz_integr

  subroutine pipe_correct_flowrate()
    real(C_DOUBLE), allocatable :: ucorr(:), u(:)
    real(C_DOUBLE) :: M(0:NV - 1, 0:NV - 1), t(0:NV - 1), xbc(0:NV - 1), fr_u, fr_uc, coeff, s
    integer(C_INT) :: iy, j, k, rlo, rhi
    if (npy_grid /= 1) error stop 'pipe_correct_flowrate: one rank in y only (so far)'
    if (.not. has_average) return
    rlo = ucorr_row0; rhi = NV*(ny + 1) - 1
    allocate (ucorr(rlo - NV:rhi), u(0:ny))
    ucorr = 0.0d0
    ! the weighted unit forcing d0 r of the axial equation
    do iy = 1, ny - 1
      s = 0.0d0
      do j = -1, 1
        s = s + pder(iy, 0, j)*y(iy + j)
      end do
      ucorr(NV*iy + PU) = s
    end do
    if (allocated(ucorrA)) then
      ! the axis closure of the mean mode (iy0 = 0), as applybc0 builds it
      xbc = ucorr(NV:2*NV - 1)
      do k = 0, NV - 1
        do j = 0, NV - 1
          M(k, j) = ucorrAbc(k, j - k + NV)
        end do
      end do
      t = xbc
      call LUdecomp(M)
      t = M.bs.t
      do k = 0, NV - 1
        ucorr(k) = ucorr(k) - dc(0, k, 2)*t(k)
      end do
      call ldiv_step1(ucorrA, ucorr, rlo, rhi)
      call ldiv_step2(ucorr, ucorrA, rlo, rhi)
    end if
    u = dreal(V(0:ny, 0, 0, 1))
    fr_u = pipe_yz_integr(u) + 0.5d0*(ymax**2 - ymin**2)*u_conv
    fr_uc = pipe_yz_integr(ucorr(PU:NV*ny + PU:NV))
    if (abs(meanflowx) > 1.0d-10) then
      coeff = (meanflowx - fr_u)/fr_uc
      do iy = 0, ny
        V(iy, 0, 0, 1) = dcmplx(dreal(V(iy, 0, 0, 1)) + ucorr(NV*iy + PU)*coeff, dimag(V(iy, 0, 0, 1)))
      end do
    end if
    u = dreal(V(0:ny, 0, 0, 1))
    flowx = pipe_yz_integr(u) + 0.5d0*(ymax**2 - ymin**2)*u_conv
  end subroutine pipe_correct_flowrate

end module pipe_flowrate
