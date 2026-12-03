#include "build_options.h"

! The explicit part of a Runge-Kutta substep of the pipe: the nonlinear
! products and the right-hand side of the implicit solve, a port of buildrhs
! and convolutions of dns-pipe's primcylsync.cpl.
!
! The round trip is channel_transforms' (transposes, x transforms, products of
! spectral_products, overlap), with the z steps replaced through its hooks:
! dns-pipe transforms radius iy in the azimuthal direction with nzdy(iy) points
! (3 times the largest mode present there, rounded up to 2^k or 3*2^k), so
! modes are placed and read with that radius's size, each radius has its own
! plan, and the products are normalised by 1/(2 nxd nzdy(iy)).  Matching these
! sizes matters: they are not completely alias-free, and dns-pipe's results
! depend on them beyond round-off.
!
! The right-hand side of row iy (iy0(m) < iy < ny) of mode (ix, m), summed over
! the three-point stencil j = -1..1 (r = y(iy + j), every term weighted by r
! and d0):
!   unknown  D0V   = d0 r (u, i v, w)
!   implicit impl  = ni (lapl u, (lapl - d0/r) iv + 2 m d0/r w, (lapl - d0/r) w + 2 m d0/r iv)
!   explicit expl  = the divergence of the products (Dtuc, i Dtvc, Dtwc)
!                    plus d0 r meanpx in the mean axial equation
! and with the substep's coefficients (a, b, c)/60 = (16, 32, 17), (4, 25, 25),
! (10, 45, 0):  prhs = D0V + deltat (a impl + b expl - pold)/60,  pold = c expl.
!
! The CFL number is sampled in the first substep of every step, as dns-pipe
! does, into channel_state's cfl (the maximum since outstats last read it).
!
! CPU (FFTW) only so far.
module pipe_rhs

  use, intrinsic :: iso_c_binding
  use channel_grid
  use channel_state
  use pipe_grid
  use pipe_fields
  use spectral_products, only: rhs_stash, spectral_products_allocate
  use channel_transforms, only: transform_to_physical, transform_back_and_build_rhs
  use ffts

  implicit none
  private

  public :: pipe_rhs_init, pipe_buildrhs, pipe_rhs_free, pipe_rk_implicit, pipe_start_cfl

  real(C_DOUBLE), parameter :: PI = 3.141592653589793238462643383279502884d0

  ! dns-pipe's RK_rai: implicit, explicit and carried-over coefficients (/60).
  real(C_DOUBLE), parameter :: RK_A(3) = [16.0d0, 4.0d0, 10.0d0]
  real(C_DOUBLE), parameter :: RK_B(3) = [32.0d0, 25.0d0, 45.0d0]
  real(C_DOUBLE), parameter :: RK_C(3) = [17.0d0, 25.0d0, 0.0d0]

  integer(C_INT), save :: rk_substep = 1

#if defined(HAVE_FFTW) && !defined(HAVE_CUDA) && !defined(HAVE_HIP)
  ! One forward and one backward plan per distinct azimuthal size, and the
  ! plan of every radius.
  type(C_PTR), allocatable, save :: zplan_f(:), zplan_b(:)
  integer(C_INT), allocatable, save :: zplan_of_y(:)
#endif

contains

  ! lambda of the implicit solve of substep k: RK_A(k)/60 deltat.
  real(C_DOUBLE) function pipe_rk_implicit(k)
    integer(C_INT), intent(in) :: k
    pipe_rk_implicit = RK_A(k)/60.0d0*deltat
  end function pipe_rk_implicit

  ! After the grid and the decomposition: the transform buffers (ffts), prhs,
  ! pold, the stash, the plans.
  subroutine pipe_rhs_init()
#if defined(HAVE_FFTW) && !defined(HAVE_CUDA) && !defined(HAVE_HIP)
    integer(C_INT) :: i, k, nsizes, sizes(64), n(1), emb(1)
#endif
    if (allocated(prhs)) deallocate (prhs)
    if (allocated(pold)) deallocate (pold)
    allocate (prhs(ny0 - 2:nyN + 2, -nz:nz, nx0:nxN, 3), pold(ny0 - 2:nyN + 2, -nz:nz, nx0:nxN, 3))
    prhs = 0; pold = 0
    if (.not. allocated(rhs_stash)) call spectral_products_allocate()
    factor = 1.0d0/(2.0d0*nxd*nzd)
#if defined(HAVE_FFTW) && !defined(HAVE_CUDA) && !defined(HAVE_HIP)
    call init_fft(nxd, nxB, nzd, nzB, nPhi, overlapping)
    nsizes = 0
    allocate (zplan_of_y(fft_y0:fft_yN))
    do i = fft_y0, fft_yN
      k = findloc(sizes(1:nsizes), nzdy(i), 1)
      if (k == 0) then
        nsizes = nsizes + 1
        sizes(nsizes) = nzdy(i)
        k = nsizes
      end if
      zplan_of_y(i) = k
    end do
    allocate (zplan_f(nsizes), zplan_b(nsizes))
    emb = [nzd]
    do k = 1, nsizes
      n = [sizes(k)]
      zplan_f(k) = fftw_plan_many_dft(1, n, nxB, VVdz(:, :, fft_y0, 1), emb, 1, nzd, &
                                      VVdz(:, :, fft_y0, 1), emb, 1, nzd, FFTW_FORWARD, &
                                      ior(plan_type, FFTW_UNALIGNED))
      zplan_b(k) = fftw_plan_many_dft(1, n, nxB, VVdz(:, :, fft_y0, 1), emb, 1, nzd, &
                                      VVdz(:, :, fft_y0, 1), emb, 1, nzd, FFTW_BACKWARD, &
                                      ior(plan_type, FFTW_UNALIGNED))
    end do
#else
    error stop 'pipe_rhs: the pipe has no GPU transform path yet'
#endif
  end subroutine pipe_rhs_init

  subroutine pipe_rhs_free()
#if defined(HAVE_FFTW) && !defined(HAVE_CUDA) && !defined(HAVE_HIP)
    integer :: k
    if (allocated(zplan_f)) then
      do k = 1, size(zplan_f)
        call fftw_destroy_plan(zplan_f(k)); call fftw_destroy_plan(zplan_b(k))
      end do
      deallocate (zplan_f, zplan_b, zplan_of_y)
    end if
#endif
    if (allocated(prhs)) deallocate (prhs)
    if (allocated(pold)) deallocate (pold)
  end subroutine pipe_rhs_free

  ! buildrhs of substep k (1, 2, 3): prhs and pold from V.
  subroutine pipe_buildrhs(k)
    integer(C_INT), intent(in) :: k
    real(C_DOUBLE) :: ode(3)
    rk_substep = k
    ode = [RK_A(k), RK_B(k), RK_C(k)]
    call transform_to_physical(pipe_assemble)
    ! dns-pipe samples the CFL number in the first substep of a step
    if (k == 1) call pipe_compute_cfl()
    call transform_back_and_build_rhs(ode, pipe_stash_product, pipe_zforward)
  end subroutine pipe_buildrhs

  ! The CFL number of the start field (dns-pipe's initial convolutions).
  subroutine pipe_start_cfl()
    call transform_to_physical(pipe_assemble)
    call pipe_compute_cfl()
  end subroutine pipe_start_cfl

  ! max over the own radii (of 0..ny-1) of |u|/dx + |v|/dy + |w|/(r dz), each maximum
  ! taken separately over the plane, on the odd x points only (dns-pipe reads
  ! the imaginary halves of its packed real transform), rVVdx in physical space.
  subroutine pipe_compute_cfl()
    real(C_DOUBLE) :: dx, dyl, dzl, rad, mu, mv, mw
    integer(C_INT) :: i, j, k
    dx = PI/(alfa0*nxd)
    do i = py_lo, min(py_hi, ny - 1)
      dyl = y(i + 1) - y(i)
      dzl = 2*PI/max(1, nzdy(i))
      rad = 0.5d0*(y(i + 1) + y(i))
      mu = 0.0d0; mv = 0.0d0; mw = 0.0d0
      do j = 1, nzB
        if (nz0 + j - 1 >= nzdy(i)) cycle
        do k = 2, 2*nxd, 2
          mu = max(mu, abs(rVVdx(k, j, i, 1)))
          mv = max(mv, abs(rVVdx(k, j, i, 2)))
          mw = max(mw, abs(rVVdx(k, j, i, 3)))
        end do
      end do
      cfl = max(cfl, mu/dx + mv/dyl + mw/(rad*dzl))
    end do
  end subroutine pipe_compute_cfl


  ! Component m of V into VVdz(:, :, :, to), each radius with its own size,
  ! then to physical space in z.
  subroutine pipe_assemble(m, to)
    integer(C_INT), intent(in) :: m, to
    integer(C_INT) :: i, j, iz, k
    do i = fft_y0, fft_yN
      do j = 1, nxB
        VVdz(:, j, i, to) = 0
        do iz = -mmaxy(i), mmaxy(i)
          k = merge(iz + 1, nzdy(i) + iz + 1, iz >= 0)
          VVdz(k, j, i, to) = V(i, iz, nx0 + j - 1, m)
        end do
      end do
    end do
    call ztransform(to, .false.)
  end subroutine pipe_assemble

  subroutine pipe_zforward(from)
    integer(C_INT), intent(in) :: from
    call ztransform(from, .true.)
  end subroutine pipe_zforward

  subroutine ztransform(buf, forward)
    integer(C_INT), intent(in) :: buf
    logical, intent(in) :: forward
#if defined(HAVE_FFTW) && !defined(HAVE_CUDA) && !defined(HAVE_HIP)
    integer(C_INT) :: i
    do i = fft_y0, fft_yN
      if (forward) then
        call fftw_execute_dft(zplan_f(zplan_of_y(i)), VVdz(:, :, i, buf), VVdz(:, :, i, buf))
      else
        call fftw_execute_dft(zplan_b(zplan_of_y(i)), VVdz(:, :, i, buf), VVdz(:, :, i, buf))
      end if
    end do
#else
    error stop 'pipe_rhs: the pipe has no GPU transform path yet'
#endif
  end subroutine ztransform

  ! The rhs builder of transform_back_and_build_rhs: product `component`
  ! (uu, vv, ww, uv, vw, uw = 1..6) from VVdz(:, :, :, from) into rhs_stash,
  ! normalised by 1/(2 nxd nzdy(iy)) (build_products applied 1/(2 nxd nzd));
  ! after the sixth, the right-hand side.
  subroutine pipe_stash_product(ODE, component, from)
    real(C_DOUBLE), intent(in) :: ODE(1:3)
    integer(C_INT), intent(in) :: component, from
    integer(C_INT) :: i, ix, iz, k
    real(C_DOUBLE) :: scale
    do ix = nx0, nxN
      do iz = -nz, nz
        do i = fft_y0, fft_yN
          if (abs(iz) > mmaxy(i)) then
            rhs_stash(i, iz, ix, component) = 0
          else
            scale = real(nzd, C_DOUBLE)/real(nzdy(i), C_DOUBLE)
            k = merge(iz + 1, nzdy(i) + iz + 1, iz >= 0)
            rhs_stash(i, iz, ix, component) = VVdz(k, ix - nx0 + 1, i, from)*scale
          end if
        end do
      end do
    end do
    if (component == 6) call explicit_rhs(ODE)
  end subroutine pipe_stash_product

  ! prhs and pold of the own rows above iy0(m) (zero on and below iy0).
  subroutine explicit_rhs(ODE)
    real(C_DOUBLE), intent(in) :: ODE(1:3)
    complex(C_DOUBLE_COMPLEX), parameter :: I1 = (0.0d0, 1.0d0)
    complex(C_DOUBLE_COMPLEX) :: u, iv, w, uu, vv, ww, uv, vw, uw
    complex(C_DOUBLE_COMPLEX) :: d0vu, d0vv, d0vw, imu, imv, imw, exu, exv, exw
    real(C_DOUBLE) :: alpha, rm, d0, d1, drd, r, ri, lapl
    integer(C_INT) :: ix, iz, iy, j
    do ix = nx0, nxN
      alpha = alfa0*ix
      do iz = -nz, nz
        rm = real(iz, C_DOUBLE)
        do iy = py_lo, min(py_hi, ny - 1)
          if (iy <= iy0(iz)) then
            prhs(iy, iz, ix, :) = 0
            cycle
          end if
          d0vu = 0; d0vv = 0; d0vw = 0; imu = 0; imv = 0; imw = 0; exu = 0; exv = 0; exw = 0
          do j = -1, 1
            d0 = pder(iy, 0, j); d1 = pder(iy, 1, j); drd = pder(iy, 2, j)
            r = y(iy + j); ri = rinv(iy + j)
            u = V(iy + j, iz, ix, 1); iv = I1*V(iy + j, iz, ix, 2); w = V(iy + j, iz, ix, 3)
            uu = rhs_stash(iy + j, iz, ix, 1); vv = rhs_stash(iy + j, iz, ix, 2)
            ww = rhs_stash(iy + j, iz, ix, 3); uv = rhs_stash(iy + j, iz, ix, 4)
            vw = rhs_stash(iy + j, iz, ix, 5); uw = rhs_stash(iy + j, iz, ix, 6)
            lapl = drd - d0*(alpha**2*r + rm**2*ri)
            d0vu = d0vu + d0*r*u; d0vv = d0vv + d0*r*iv; d0vw = d0vw + d0*r*w
            imu = imu + ni*lapl*u
            imv = imv + ni*((lapl - d0*ri)*iv + 2*rm*d0*ri*w)
            imw = imw + ni*((lapl - d0*ri)*w + 2*rm*d0*ri*iv)
            exu = exu + (-I1*alpha*d0*r*uu - d1*r*uv - I1*rm*d0*uw)
            exv = exv + I1*(-I1*alpha*d0*r*uv - d1*r*vv - I1*rm*d0*vw + d0*ww)
            exw = exw + (-I1*alpha*d0*r*uw - (d1*r + d0)*vw - I1*rm*d0*ww)
            if (ix == 0 .and. iz == 0) exu = exu + d0*r*meanpx
          end do
          prhs(iy, iz, ix, 1) = d0vu + deltat*(ODE(1)*imu + ODE(2)*exu - pold(iy, iz, ix, 1))/60.0d0
          prhs(iy, iz, ix, 2) = d0vv + deltat*(ODE(1)*imv + ODE(2)*exv - pold(iy, iz, ix, 2))/60.0d0
          prhs(iy, iz, ix, 3) = d0vw + deltat*(ODE(1)*imw + ODE(2)*exw - pold(iy, iz, ix, 3))/60.0d0
          pold(iy, iz, ix, 1) = ODE(3)*exu
          pold(iy, iz, ix, 2) = ODE(3)*exv
          pold(iy, iz, ix, 3) = ODE(3)*exw
        end do
      end do
    end do
  end subroutine explicit_rhs

end module pipe_rhs
