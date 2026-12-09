#include "build_options.h"

! The flow-rate correction after each implicit solve, a port of
! computeflowrate and yz_integr of dns-pipe's primcylsync.cpl.  With meanflowx
! set, the mean axial velocity gets as much of ucorr, the response of the
! factorised mean-mode system to a uniform unit pressure gradient, as brings
! the flow rate integral(u r dr) to meanflowx.  flowx is the flow rate after
! the correction.  Distributed in y like pipe_linsolve: ucorr through the same
! two sweeps with the stored factorisation, the integrals summed per rank over
! its odd rows and reduced over the y ranks.
module pipe_flowrate

  use, intrinsic :: iso_c_binding
  use channel_grid
  use channel_state
  use pipe_grid
  use pipe_linsolve, only: ucorrA, ucorrAbc, ucorr_row0, ucorr_top, NV, PU, ldiv_step1, ldiv_step2
  use banded_lu, only: LUdecomp, operator(.bs.)
  use mpi_f08
  use mpi_transpose, only: MPI_COMM_Y

  implicit none
  private

  public :: pipe_correct_flowrate, pipe_yz_integr, flowx

  real(C_DOUBLE), save :: flowx = 0.0d0
  integer, parameter :: TAG_FR_DOWN = 721, TAG_FR_UP = 722

contains

  ! integral(f r dr) over the rows 0..ny: dns-pipe's three-point rule on the
  ! pairs of intervals around the odd rows (ny even).
  real(C_DOUBLE) function pipe_yz_integr(f) result(s)
    real(C_DOUBLE), intent(in) :: f(0:)
    s = yz_partial(f, 0, 1, ny - 1)
  end function pipe_yz_integr

  ! The part of it from the odd rows ilo..ihi; f(flo:) must cover ilo-1..ihi+1.
  real(C_DOUBLE) function yz_partial(f, flo, ilo, ihi) result(s)
    integer(C_INT), intent(in) :: flo, ilo, ihi
    real(C_DOUBLE), intent(in) :: f(flo:)
    real(C_DOUBLE) :: yp1, ym1, a1, a2, a3
    integer(C_INT) :: iy
    s = 0.0d0
    do iy = ilo + 1 - mod(ilo, 2), ihi, 2
      yp1 = y(iy + 1) - y(iy); ym1 = y(iy - 1) - y(iy)
      a1 = -1.0d0/3.0d0*ym1 + 1.0d0/6.0d0*yp1 + 1.0d0/6.0d0*yp1*yp1/ym1
      a3 = +1.0d0/3.0d0*yp1 - 1.0d0/6.0d0*ym1 - 1.0d0/6.0d0*ym1*ym1/yp1
      a2 = yp1 - ym1 - a1 - a3
      s = s + a1*f(iy - 1)*y(iy - 1) + a2*f(iy)*y(iy) + a3*f(iy + 1)*y(iy + 1)
    end do
  end function yz_partial

  ! The integral over all y ranks of the column (each sums its own odd rows).
  real(C_DOUBLE) function yz_all(f, flo) result(s)
    integer(C_INT), intent(in) :: flo
    real(C_DOUBLE), intent(in) :: f(flo:)
    integer :: ierr
    s = yz_partial(f, flo, max(1, py_lo), min(ny - 1, py_hi))
    if (npy_grid > 1) call MPI_Allreduce(MPI_IN_PLACE, s, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_Y, ierr)
  end function yz_all

  subroutine pipe_correct_flowrate()
    real(C_DOUBLE), allocatable :: x(:), u(:), uc(:)
    real(C_DOUBLE) :: M(0:NV - 1, 0:NV - 1), t(0:NV - 1), xbc(0:NV - 1), fr_u, fr_uc, coeff, s
    integer(C_INT) :: iy, j, k, rlo, rhi, flo, top, xlo
    integer :: ierr
    if (.not. has_average) return
    top = py_hi + 1
    flo = merge(0, py_lo - 1, py_first)
    allocate (u(flo:top), uc(flo:top))
    uc = 0.0d0
    if (allocated(ucorrA)) then
      rlo = ucorr_row0; rhi = NV*ucorr_top + NV - 1
      allocate (x(rlo - NV:rhi))
      x = 0.0d0
      ! the weighted unit forcing d0 r of the axial equation
      do iy = max(1, py_lo), min(ny - 1, py_hi)
        s = 0.0d0
        do j = -1, 1
          s = s + pder(iy, 0, j)*y(iy + j)
        end do
        x(NV*iy + PU) = s
      end do
      ! wall -> axis
      if (.not. py_last) call MPI_Recv(x(NV*top:rhi), NV, MPI_DOUBLE_PRECISION, ipy + 1, TAG_FR_DOWN, &
                                       MPI_COMM_Y, MPI_STATUS_IGNORE, ierr)
      if (py_first) then
        ! the axis closure of the mean mode (iy0 = 0), as applybc0 builds it
        xbc = x(NV:2*NV - 1)
        do k = 0, NV - 1
          do j = 0, NV - 1
            M(k, j) = ucorrAbc(k, j - k + NV)
          end do
        end do
        t = xbc
        call LUdecomp(M)
        t = M.bs.t
        do k = 0, NV - 1
          x(k) = x(k) - dc(0, k, 2)*t(k)
        end do
      end if
      call ldiv_step1(ucorrA, x, rlo, rhi)
      if (.not. py_first) call MPI_Send(x(rlo:rlo + NV - 1), NV, MPI_DOUBLE_PRECISION, ipy - 1, TAG_FR_DOWN, &
                                        MPI_COMM_Y, ierr)
      ! axis -> wall
      xlo = rlo
      if (.not. py_first) then
        call MPI_Recv(x(rlo - NV:rlo - 1), NV, MPI_DOUBLE_PRECISION, ipy - 1, TAG_FR_UP, MPI_COMM_Y, &
                      MPI_STATUS_IGNORE, ierr)
        xlo = rlo - NV
      end if
      call ldiv_step2(x, ucorrA, rlo, rhi, xlo)
      if (.not. py_last) call MPI_Send(x(NV*py_hi:NV*py_hi + NV - 1), NV, MPI_DOUBLE_PRECISION, ipy + 1, &
                                       TAG_FR_UP, MPI_COMM_Y, ierr)
      do iy = flo, top
        uc(iy) = x(NV*iy + PU)
      end do
    end if
    ! the mean mode's u from the device (where the solve left V), and back below
    !$omp target update from(V(flo:top, 0, 0, 1))
    u = dreal(V(flo:top, 0, 0, 1))
    fr_u = yz_all(u, flo) + 0.5d0*(ymax**2 - ymin**2)*u_conv
    fr_uc = yz_all(uc, flo)
    if (abs(meanflowx) > 1.0d-10) then
      coeff = (meanflowx - fr_u)/fr_uc
      do iy = flo, top
        V(iy, 0, 0, 1) = dcmplx(dreal(V(iy, 0, 0, 1)) + uc(iy)*coeff, dimag(V(iy, 0, 0, 1)))
      end do
    end if
    !$omp target update to(V(flo:top, 0, 0, 1))
    u = dreal(V(flo:top, 0, 0, 1))
    flowx = yz_all(u, flo) + 0.5d0*(ymax**2 - ymin**2)*u_conv
  end subroutine pipe_correct_flowrate

end module pipe_flowrate
