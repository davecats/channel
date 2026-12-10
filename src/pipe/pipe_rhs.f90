#include "build_options.h"

! The explicit part of a Runge-Kutta substep of the pipe: the nonlinear
! products and the right-hand side of the implicit solve, a port of buildrhs
! and convolutions of dns-pipe's primcylsync.cpl.
!
! The round trip is channel_transforms' (transposes, x transforms, products of
! spectral_products, overlap), with the z steps replaced through its hooks:
! dns-pipe transforms radius iy in the azimuthal direction with nzdy(iy) points
! (3 times the largest mode present there, rounded up to 2^k or 3*2^k), so
! modes are placed and read with that radius's size, each size has its own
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
! Device: the assembly, the stash of the products, the right-hand side and the
! CFL number are target kernels; the azimuthal transforms are FFTW plans on
! the CPU and hipFFT / cuFFT plans on the GPU, one per group of consecutive
! radii with the same size; the transform buffers live in the FFT workspace
! (ffts), which is acquired around each round trip.  V is updated to the device
! at the start of pipe_buildrhs and prhs back to the host at its end; pold
! stays on the device.
module pipe_rhs

  use, intrinsic :: iso_c_binding
#if defined(HAVE_CUDA)
  ! First, before anything that brings channel_grid's y: nvfortran 25.9 then
  ! rejects every default(none) kernel that names y ("y must appear in a SHARED
  ! or PRIVATE clause") once cudafor is seen after y -- here through
  ! spectral_products and ffts.  COMPATIBILITY.md, section 3.
  use cudafor, only: cudaDeviceSynchronize
#endif
  use channel_grid
  use channel_state
  use pipe_grid
  use pipe_fields
  use spectral_products, only: rhs_stash, spectral_products_allocate
  use channel_transforms, only: transform_to_physical, transform_back_and_build_rhs
  use ffts
  use fft_kinds, only: fk
  use env_options, only: env_flag, env_text
#if defined(HAVE_HIP) || defined(HAVE_CUDA)
  use byte_workspace, only: workspace_reserve
#endif

  implicit none
  private

  public :: pipe_rhs_init, pipe_buildrhs, pipe_rhs_free, pipe_rk_implicit, pipe_start_cfl
  public :: pipe_pold_to_device, pipe_pold_from_device, pipe_V_to_device, pipe_V_from_device, pipe_prhs_from_device

  real(C_DOUBLE), parameter :: PI = 3.141592653589793238462643383279502884d0

  ! dns-pipe's RK_rai: implicit, explicit and carried-over coefficients (/60).
  real(C_DOUBLE), parameter :: RK_A(3) = [16.0d0, 4.0d0, 10.0d0]
  real(C_DOUBLE), parameter :: RK_B(3) = [32.0d0, 25.0d0, 45.0d0]
  real(C_DOUBLE), parameter :: RK_C(3) = [17.0d0, 25.0d0, 0.0d0]

  integer(C_INT), save :: rk_substep = 1

  ! The groups of consecutive radii (in fft_y0..fft_yN) with the same azimuthal
  ! size: radii grp_y0(g)..grp_y1(g), one forward and one backward plan each.
  integer(C_INT), allocatable, save :: grp_y0(:), grp_y1(:)
  ! the velocity maxima per (component, z point, radius) of pipe_compute_cfl
  real(C_DOUBLE), allocatable, save :: cflpart(:, :, :)
  ! CHANNEL_PIPE_CFL=point (read on the first CFL sample)
  logical, save :: cfl_point = .false., cfl_mode_read = .false.
#if defined(HAVE_HIP)
  type(C_PTR), allocatable, save :: zplan_f(:), zplan_b(:)
#elif defined(HAVE_CUDA)
  integer, allocatable, save :: zplan_f(:), zplan_b(:)
#elif defined(HAVE_FFTW)
  type(C_PTR), allocatable, save :: zplan_f(:), zplan_b(:)
#endif

contains

  ! lambda of the implicit solve of substep k: RK_A(k)/60 deltat.
  real(C_DOUBLE) function pipe_rk_implicit(k)
    integer(C_INT), intent(in) :: k
    pipe_rk_implicit = RK_A(k)/60.0d0*deltat
  end function pipe_rk_implicit

  ! After the grid and the decomposition, with V allocated: the transform
  ! buffers, prhs, pold, the stash, the plans, and the data on the device.
  subroutine pipe_rhs_init()
    integer(C_INT) :: i, g, ng
#if defined(HAVE_HIP) || defined(HAVE_CUDA)
    integer(C_SIZE_T) :: nbytes
#endif
    if (allocated(prhs)) deallocate (prhs)
    if (allocated(pold)) deallocate (pold)
    allocate (prhs(ny0 - 2:nyN + 2, -nz:nz, nx0:nxN, 3), pold(ny0 - 2:nyN + 2, -nz:nz, nx0:nxN, 3))
    prhs = 0; pold = 0
    if (.not. allocated(rhs_stash)) call spectral_products_allocate()
    factor = 1.0d0/(2.0d0*nxd*nzd)
    !$omp target update to(ny)
    !$omp target enter data map(to: V, prhs, pold, y, iy0, nzdy, mmaxy, pder, rinv)

#if defined(HAVE_HIP)
    call init_hipfft(nxd, nxB, nzd, nzB, nPhi, overlapping)
    call get_fft_workspace_bytes_for_dims(nxd, nxB, nzd, nzB, nPhi, overlapping, nbytes)
    call workspace_reserve(nbytes)
#elif defined(HAVE_CUDA)
    call init_cufft(nxd, nxB, nzd, nzB, nPhi, overlapping)
    call get_fft_workspace_bytes_for_dims(nxd, nxB, nzd, nzB, nPhi, overlapping, nbytes)
    call workspace_reserve(nbytes)
#elif defined(HAVE_FFTW)
    call init_fft(nxd, nxB, nzd, nzB, nPhi, overlapping)
#endif

    ! groups of consecutive radii with the same size
    ng = 1
    do i = fft_y0 + 1, fft_yN
      if (nzdy(i) /= nzdy(i - 1)) ng = ng + 1
    end do
    if (allocated(grp_y0)) deallocate (grp_y0, grp_y1)
    allocate (grp_y0(ng), grp_y1(ng))
    g = 1; grp_y0(1) = fft_y0
    do i = fft_y0 + 1, fft_yN
      if (nzdy(i) /= nzdy(i - 1)) then
        grp_y1(g) = i - 1
        g = g + 1
        grp_y0(g) = i
      end if
    end do
    grp_y1(ng) = fft_yN
    call make_zplans()
  end subroutine pipe_rhs_init

#if defined(HAVE_HIP)
#ifdef CHANNEL_SINGLE
#define PIPE_HIPFFT_TYPE HIPFFT_C2C
#define PIPE_HIPFFT_EXEC hipfftExecC2C
#else
#define PIPE_HIPFFT_TYPE HIPFFT_Z2Z
#define PIPE_HIPFFT_EXEC hipfftExecZ2Z
#endif
  ! One plan per group: nzdy points, the nxB lines of each of its radii, lines
  ! nzd apart (VVdz(1:nzd, 1:nxB, iy)).
  subroutine make_zplans()
    use hipfort
    use hipfort_hipfft
    integer, dimension(1), target :: n, emb
    integer(C_INT) :: g, istat
    allocate (zplan_f(size(grp_y0)), zplan_b(size(grp_y0)))
    emb(1) = nzd
    do g = 1, size(grp_y0)
      n(1) = nzdy(grp_y0(g))
      istat = hipfftCreate(zplan_f(g))
      istat = hipfftPlanMany(zplan_f(g), int(1, C_INT), c_loc(n), c_loc(emb), int(1, C_INT), int(nzd, C_INT), &
                             c_loc(emb), int(1, C_INT), int(nzd, C_INT), PIPE_HIPFFT_TYPE, &
                             int(nxB*(grp_y1(g) - grp_y0(g) + 1), C_INT))
      if (istat /= 0) print *, 'pipe_rhs: hipfftPlanMany failed', istat
      istat = hipfftCreate(zplan_b(g))
      istat = hipfftPlanMany(zplan_b(g), int(1, C_INT), c_loc(n), c_loc(emb), int(1, C_INT), int(nzd, C_INT), &
                             c_loc(emb), int(1, C_INT), int(nzd, C_INT), PIPE_HIPFFT_TYPE, &
                             int(nxB*(grp_y1(g) - grp_y0(g) + 1), C_INT))
      if (istat /= 0) print *, 'pipe_rhs: hipfftPlanMany failed', istat
    end do
  end subroutine make_zplans

  ! The address the plans run on is taken as ffts does: from a dummy argument
  ! with the target attribute, not from the module pointer VVdz (CCE gives a
  ! wrong address for use_device_addr on the pointer itself).
  subroutine ztransform(buf, forward)
    integer(C_INT), intent(in) :: buf
    logical, intent(in) :: forward
    call ztransform_buffer(VVdz(:, :, :, buf), forward)
  end subroutine ztransform

  subroutine ztransform_buffer(x, forward)
    use hipfort
    use hipfort_hipfft
    complex(fk), intent(inout), target :: x(:, :, ny0 - 2:)
    logical, intent(in) :: forward
    integer(C_INT) :: g, istat
    !$omp target data use_device_addr(x)
    istat = hipStreamSynchronize(c_null_ptr)
    do g = 1, size(grp_y0)
      if (forward) then
        istat = PIPE_HIPFFT_EXEC(zplan_f(g), c_loc(x(1, 1, grp_y0(g))), c_loc(x(1, 1, grp_y0(g))), HIPFFT_FORWARD)
      else
        istat = PIPE_HIPFFT_EXEC(zplan_b(g), c_loc(x(1, 1, grp_y0(g))), c_loc(x(1, 1, grp_y0(g))), HIPFFT_BACKWARD)
      end if
      if (istat /= 0) print *, 'pipe_rhs: hipfftExec failed', istat
    end do
    istat = hipStreamSynchronize(c_null_ptr)
    !$omp end target data
  end subroutine ztransform_buffer

  subroutine destroy_zplans()
    use hipfort_hipfft
    integer(C_INT) :: g, istat
    if (.not. allocated(zplan_f)) return
    do g = 1, size(zplan_f)
      istat = hipfftDestroy(zplan_f(g)); istat = hipfftDestroy(zplan_b(g))
    end do
    deallocate (zplan_f, zplan_b)
  end subroutine destroy_zplans

#elif defined(HAVE_CUDA)
#ifdef CHANNEL_SINGLE
#define PIPE_CUFFT_TYPE CUFFT_C2C
#define PIPE_CUFFT_EXEC cufftExecC2C
#else
#define PIPE_CUFFT_TYPE CUFFT_Z2Z
#define PIPE_CUFFT_EXEC cufftExecZ2Z
#endif
  ! As the HIP plans: one per group, nzdy points, the nxB lines of each of its
  ! radii, lines nzd apart (VVdz(1:nzd, 1:nxB, iy)).
  subroutine make_zplans()
    use cufft
    integer :: n(1), emb(1)
    integer(C_INT) :: g, istat
    allocate (zplan_f(size(grp_y0)), zplan_b(size(grp_y0)))
    emb(1) = nzd
    do g = 1, size(grp_y0)
      n(1) = nzdy(grp_y0(g))
      istat = cufftCreate(zplan_f(g))
      if (istat == 0) istat = cufftPlanMany(zplan_f(g), 1, n, emb, 1, nzd, emb, 1, nzd, PIPE_CUFFT_TYPE, &
                                            nxB*(grp_y1(g) - grp_y0(g) + 1))
      if (istat /= 0) print *, 'pipe_rhs: cufftPlanMany failed', istat
      istat = cufftCreate(zplan_b(g))
      if (istat == 0) istat = cufftPlanMany(zplan_b(g), 1, n, emb, 1, nzd, emb, 1, nzd, PIPE_CUFFT_TYPE, &
                                            nxB*(grp_y1(g) - grp_y0(g) + 1))
      if (istat /= 0) print *, 'pipe_rhs: cufftPlanMany failed', istat
    end do
  end subroutine make_zplans

  ! The device address from a target dummy, as ffts does.
  subroutine ztransform(buf, forward)
    integer(C_INT), intent(in) :: buf
    logical, intent(in) :: forward
    call ztransform_buffer(VVdz(:, :, :, buf), forward)
  end subroutine ztransform

  subroutine ztransform_buffer(x, forward)
    use cufft
    complex(fk), intent(inout), target :: x(:, :, ny0 - 2:)
    logical, intent(in) :: forward
    integer(C_INT) :: g, istat
    !$omp target data use_device_addr(x)
    istat = cudaDeviceSynchronize()
    do g = 1, size(grp_y0)
      if (forward) then
        istat = PIPE_CUFFT_EXEC(zplan_f(g), x(1, 1, grp_y0(g)), x(1, 1, grp_y0(g)), CUFFT_FORWARD)
      else
        istat = PIPE_CUFFT_EXEC(zplan_b(g), x(1, 1, grp_y0(g)), x(1, 1, grp_y0(g)), CUFFT_INVERSE)
      end if
      if (istat /= 0) print *, 'pipe_rhs: cufftExec failed', istat
    end do
    istat = cudaDeviceSynchronize()
    !$omp end target data
  end subroutine ztransform_buffer

  subroutine destroy_zplans()
    use cufft
    integer(C_INT) :: g, istat
    if (.not. allocated(zplan_f)) return
    do g = 1, size(zplan_f)
      istat = cufftDestroy(zplan_f(g)); istat = cufftDestroy(zplan_b(g))
    end do
    deallocate (zplan_f, zplan_b)
  end subroutine destroy_zplans

#elif defined(HAVE_FFTW)
  subroutine make_zplans()
    integer(C_INT) :: g, n(1), emb(1)
    allocate (zplan_f(size(grp_y0)), zplan_b(size(grp_y0)))
    emb = [nzd]
    do g = 1, size(grp_y0)
      n = [nzdy(grp_y0(g))]
      zplan_f(g) = fftw_plan_many_dft(1, n, nxB, VVdz(:, :, fft_y0, 1), emb, 1, nzd, &
                                      VVdz(:, :, fft_y0, 1), emb, 1, nzd, FFTW_FORWARD, &
                                      ior(plan_type, FFTW_UNALIGNED))
      zplan_b(g) = fftw_plan_many_dft(1, n, nxB, VVdz(:, :, fft_y0, 1), emb, 1, nzd, &
                                      VVdz(:, :, fft_y0, 1), emb, 1, nzd, FFTW_BACKWARD, &
                                      ior(plan_type, FFTW_UNALIGNED))
    end do
  end subroutine make_zplans

  ! FFTW plans one radius at a time (nxB lines each).
  subroutine ztransform(buf, forward)
    integer(C_INT), intent(in) :: buf
    logical, intent(in) :: forward
    integer(C_INT) :: g, i
    do g = 1, size(grp_y0)
      do i = grp_y0(g), grp_y1(g)
        if (forward) then
          call fftw_execute_dft(zplan_f(g), VVdz(:, :, i, buf), VVdz(:, :, i, buf))
        else
          call fftw_execute_dft(zplan_b(g), VVdz(:, :, i, buf), VVdz(:, :, i, buf))
        end if
      end do
    end do
  end subroutine ztransform

  subroutine destroy_zplans()
    integer :: g
    if (.not. allocated(zplan_f)) return
    do g = 1, size(zplan_f)
      call fftw_destroy_plan(zplan_f(g)); call fftw_destroy_plan(zplan_b(g))
    end do
    deallocate (zplan_f, zplan_b)
  end subroutine destroy_zplans

#endif

  subroutine pipe_rhs_free()
    call destroy_zplans()
    if (allocated(cflpart)) then
      !$omp target exit data map(delete: cflpart)
      deallocate (cflpart)
    end if
    if (allocated(prhs)) then
      !$omp target exit data map(delete: prhs, pold)
      deallocate (prhs, pold)
    end if
  end subroutine pipe_rhs_free

  ! pold lives on the device; tests that set or read it on the host use these.
  subroutine pipe_pold_to_device()
    !$omp target update to(pold)
  end subroutine pipe_pold_to_device

  subroutine pipe_pold_from_device()
    !$omp target update from(pold)
  end subroutine pipe_pold_from_device

  ! V and prhs live on the device between buildrhs and the solve; host code
  ! that sets or reads them uses these.
  subroutine pipe_V_to_device()
    !$omp target update to(V)
  end subroutine pipe_V_to_device

  subroutine pipe_V_from_device()
    !$omp target update from(V)
  end subroutine pipe_V_from_device

  subroutine pipe_prhs_from_device()
    !$omp target update from(prhs)
  end subroutine pipe_prhs_from_device

  subroutine acquire_workspace(owner)
    character(len=*), intent(in) :: owner
#if defined(HAVE_HIP) || defined(HAVE_CUDA)
    call acquire_fft_workspace(owner)
#endif
  end subroutine acquire_workspace

  subroutine release_workspace(owner)
    character(len=*), intent(in) :: owner
#if defined(HAVE_HIP) || defined(HAVE_CUDA)
    call release_fft_workspace(owner)
#endif
  end subroutine release_workspace

  ! buildrhs of substep k (1, 2, 3): prhs and pold from V.
  subroutine pipe_buildrhs(k)
    integer(C_INT), intent(in) :: k
    real(C_DOUBLE) :: ode(3)
    rk_substep = k
    ode = [RK_A(k), RK_B(k), RK_C(k)]
    call acquire_workspace('pipe_rk')
    call transform_to_physical(pipe_assemble)
    ! dns-pipe samples the CFL number in the first substep of a step
    if (k == 1) call pipe_compute_cfl()
    call transform_back_and_build_rhs(ode, pipe_stash_product, pipe_zforward)
    call release_workspace('pipe_rk')
  end subroutine pipe_buildrhs

  ! The CFL number of the start field (dns-pipe's initial convolutions).
  subroutine pipe_start_cfl()
    !$omp target update to(V)
    call acquire_workspace('pipe_cfl')
    call transform_to_physical(pipe_assemble)
    call pipe_compute_cfl()
    call release_workspace('pipe_cfl')
  end subroutine pipe_start_cfl

  ! max over the own radii (of 0..ny-1) of |u|/dx + |v|/dy + |w|/(r dz), on the
  ! odd x points only (dns-pipe reads the imaginary halves of its packed real
  ! transform), rVVdx in physical space.  CHANNEL_PIPE_CFL selects how the
  ! terms combine: ref (default, dns-pipe) takes each maximum separately over
  ! the plane and adds them; point adds them at each point and takes the
  ! maximum of the sum, as channel's compute_cfl does.  The maxima per
  ! (radius, z point) first (cflpart(1:3): |u|, |v|, |w|; cflpart(4): the
  ! point sum), then per radius.
  subroutine pipe_compute_cfl()
    real(C_DOUBLE) :: dx, dyl, dzl, rad, mu, mv, mw, mp, au, av, aw
    integer(C_INT) :: i, j, k, lo, hi, l_nz0, l_nzB, l_nxd
    logical :: l_point
    character(len=64) :: mode
    ! module scalars as locals in the clauses, as channel's kernels do
    if (.not. cfl_mode_read) then
      cfl_mode_read = .true.
      if (env_text('CHANNEL_PIPE_CFL', mode)) then
        select case (trim(mode))
        case ('point'); cfl_point = .true.
        case ('ref', 'reference', ''); cfl_point = .false.
        case default
          print *, 'ERROR: CHANNEL_PIPE_CFL = "', trim(mode), '": ref or point'
          error stop 1
        end select
      end if
    end if
    l_point = cfl_point
    dx = PI/(alfa0*nxd)
    lo = py_lo; hi = min(py_hi, ny - 1)
    if (hi < lo) return
    l_nz0 = nz0; l_nzB = nzB; l_nxd = nxd
    if (allocated(cflpart)) then
      if (size(cflpart, 2) /= nzB .or. lbound(cflpart, 3) /= lo .or. ubound(cflpart, 3) /= hi) then
        !$omp target exit data map(delete: cflpart)
        deallocate (cflpart)
      end if
    end if
    if (.not. allocated(cflpart)) then
      allocate (cflpart(4, nzB, lo:hi))
      !$omp target enter data map(alloc: cflpart)
    end if
    ! the maxima per radius and z point, then per radius over z
    !$omp target teams distribute parallel do collapse(2) default(none) &
    !$omp shared(rVVdx, nzdy, y, dx, cflpart, l_nz0, l_nzB, l_nxd, lo, hi) &
    !$omp private(i, j, k, mu, mv, mw, mp, au, av, aw, dyl, dzl, rad)
    do i = lo, hi
      do j = 1, l_nzB
        dyl = y(i + 1) - y(i)
        dzl = 2*PI/max(1, nzdy(i))
        rad = 0.5d0*(y(i + 1) + y(i))
        mu = 0.0d0; mv = 0.0d0; mw = 0.0d0; mp = 0.0d0
        if (l_nz0 + j - 1 < nzdy(i)) then
          do k = 2, 2*l_nxd, 2
            au = abs(real(rVVdx(k, j, i, 1), C_DOUBLE))
            av = abs(real(rVVdx(k, j, i, 2), C_DOUBLE))
            aw = abs(real(rVVdx(k, j, i, 3), C_DOUBLE))
            mu = max(mu, au); mv = max(mv, av); mw = max(mw, aw)
            mp = max(mp, au/dx + av/dyl + aw/(rad*dzl))
          end do
        end if
        cflpart(1, j, i) = mu; cflpart(2, j, i) = mv; cflpart(3, j, i) = mw; cflpart(4, j, i) = mp
      end do
    end do
    !$omp target teams distribute parallel do default(none) reduction(max:cfl) &
    !$omp shared(y, nzdy, cflpart, l_nzB, lo, hi, dx, l_point) private(i, j, dyl, dzl, rad, mu, mv, mw, mp)
    do i = lo, hi
      dyl = y(i + 1) - y(i)
      dzl = 2*PI/max(1, nzdy(i))
      rad = 0.5d0*(y(i + 1) + y(i))
      mu = 0.0d0; mv = 0.0d0; mw = 0.0d0; mp = 0.0d0
      do j = 1, l_nzB
        mu = max(mu, cflpart(1, j, i)); mv = max(mv, cflpart(2, j, i)); mw = max(mw, cflpart(3, j, i))
        mp = max(mp, cflpart(4, j, i))
      end do
      if (l_point) then
        cfl = max(cfl, mp)
      else
        cfl = max(cfl, mu/dx + mv/dyl + mw/(rad*dzl))
      end if
    end do
    call cfl_diagnostic(dx, lo, hi)
  end subroutine pipe_compute_cfl

  ! CHANNEL_PIPE_CFL_DIAG=1: on the first call and every 200th, each rank
  ! prints the three terms of the ref CFL number (|u|/dx, |v|/dy, |w|/(r dz))
  ! of its largest radius and of the radii 0..3 it owns, the largest ref CFL
  ! number over the radii >= 1, 2, 4 and 8, and the point CFL number (what deltat would be limited by if
  ! the azimuthal resolution near the axis were coarser).  Diagnostic only.
  subroutine cfl_diagnostic(dx, lo, hi)
    real(C_DOUBLE), intent(in) :: dx
    integer(C_INT), intent(in) :: lo, hi
    logical, save :: first = .true., on = .false.
    integer(C_INT), save :: ncall = 0
    real(C_DOUBLE) :: t(3), tot, best, from(4), pt, pbest
    integer(C_INT) :: i, ib, k
    integer(C_INT), parameter :: FROM_ROW(4) = [1, 2, 4, 8]
    if (first) then
      call env_flag('CHANNEL_PIPE_CFL_DIAG', on)
      first = .false.
    end if
    if (.not. on) return
    ncall = ncall + 1
    if (mod(ncall - 1, 200) /= 0) return
    !$omp target update from(cflpart)
    best = -1.0d0; ib = lo; from = 0.0d0; pbest = 0.0d0
    do i = lo, hi
      call terms(i, t)
      tot = sum(t)
      pbest = max(pbest, maxval(cflpart(4, :, i)))
      if (tot > best) then
        best = tot; ib = i
      end if
      do k = 1, 4
        if (i >= FROM_ROW(k)) from(k) = max(from(k), tot)
      end do
    end do
    call terms(ib, t)
    write (*, '(A,I0,A,I0,A,I0,A,F9.6,A,I0,A,3ES11.3,A,ES11.3,A,4ES11.3,A,ES11.3)') 'CFL_DIAG call ', ncall, ' rank ', iproc, &
      ' max row ', ib, ' r ', 0.5d0*(y(ib) + y(ib + 1)), ' nzdy ', nzdy(ib), ' u,v,w terms', t, ' total', best, &
      ' max rows>=1,2,4,8', from, ' point', pbest
    do i = lo, min(hi, 3)
      call terms(i, t)
      pt = maxval(cflpart(4, :, i))
      write (*, '(A,I0,A,I0,A,F9.6,A,I0,A,3ES11.3,A,ES11.3,A,ES11.3)') 'CFL_DIAG call ', ncall, ' row ', i, ' r ', &
        0.5d0*(y(i) + y(i + 1)), ' nzdy ', nzdy(i), ' u,v,w terms', t, ' total', sum(t), ' point', pt
    end do
  contains
    subroutine terms(i, t)
      integer(C_INT), intent(in) :: i
      real(C_DOUBLE), intent(out) :: t(3)
      t(1) = maxval(cflpart(1, :, i))/dx
      t(2) = maxval(cflpart(2, :, i))/(y(i + 1) - y(i))
      t(3) = maxval(cflpart(3, :, i))/(0.5d0*(y(i + 1) + y(i))*2*PI/max(1, nzdy(i)))
    end subroutine terms
  end subroutine cfl_diagnostic

  ! Component m of V into VVdz(:, :, :, to), each radius with its own size
  ! (modes 0..M at 1..M+1, -M..-1 at N-M+1..N, zero elsewhere and beyond N),
  ! then to physical space in z.
  subroutine pipe_assemble(m, to)
    integer(C_INT), intent(in) :: m, to
    integer(C_INT) :: i, j, k, n, mm, iz, y_first, y_last, l_nxB, l_nzd, l_nx0, l_m, l_to
    ! module scalars (and the arguments) as locals in the clauses, as channel's kernels do
    y_first = fft_y0; y_last = fft_yN; l_nxB = nxB; l_nzd = nzd; l_nx0 = nx0; l_m = m; l_to = to
    !$omp target teams distribute parallel do collapse(3) default(none) &
    !$omp shared(VVdz, V, nzdy, mmaxy, y_first, y_last, l_nxB, l_nzd, l_nx0, l_m, l_to) private(i, j, k, n, mm, iz)
    do i = y_first, y_last
      do j = 1, l_nxB
        do k = 1, l_nzd
          n = nzdy(i); mm = mmaxy(i)
          if (k - 1 <= mm) then
            VVdz(k, j, i, l_to) = V(i, k - 1, l_nx0 + j - 1, l_m)
          else if (k <= n .and. k - 1 - n >= -mm) then
            iz = k - 1 - n
            VVdz(k, j, i, l_to) = V(i, iz, l_nx0 + j - 1, l_m)
          else
            VVdz(k, j, i, l_to) = 0
          end if
        end do
      end do
    end do
    call ztransform(to, .false.)
  end subroutine pipe_assemble

  subroutine pipe_zforward(from)
    integer(C_INT), intent(in) :: from
    call ztransform(from, .true.)
  end subroutine pipe_zforward

  ! The rhs builder of transform_back_and_build_rhs: product `component`
  ! (uu, vv, ww, uv, vw, uw = 1..6) from VVdz(:, :, :, from) into rhs_stash,
  ! normalised by 1/(2 nxd nzdy(iy)) (build_products applied 1/(2 nxd nzd));
  ! after the sixth, the right-hand side.
  subroutine pipe_stash_product(ODE, component, from)
    real(C_DOUBLE), intent(in) :: ODE(1:3)
    integer(C_INT), intent(in) :: component, from
    integer(C_INT) :: i, ix, iz, k, y_first, y_last, l_nx0, l_nxN, l_nz, l_nzd, l_c, l_from
    real(C_DOUBLE) :: scale
    ! module scalars (and the arguments) as locals in the clauses, as channel's kernels do
    y_first = fft_y0; y_last = fft_yN; l_nx0 = nx0; l_nxN = nxN; l_nz = nz; l_nzd = nzd
    l_c = component; l_from = from
    !$omp target teams distribute parallel do collapse(3) default(none) &
    !$omp shared(rhs_stash, VVdz, nzdy, mmaxy, l_nx0, l_nxN, l_nz, l_nzd, y_first, y_last, l_c, l_from) &
    !$omp private(i, ix, iz, k, scale)
    ! iz fastest: VVdz is read along z (a stride of nzd nxB over i would be MBs)
    do i = y_first, y_last
      do ix = l_nx0, l_nxN
        do iz = -l_nz, l_nz
          if (abs(iz) > mmaxy(i)) then
            rhs_stash(i, iz, ix, l_c) = 0
          else
            scale = real(l_nzd, C_DOUBLE)/real(nzdy(i), C_DOUBLE)
            k = merge(iz + 1, nzdy(i) + iz + 1, iz >= 0)
            rhs_stash(i, iz, ix, l_c) = VVdz(k, ix - l_nx0 + 1, i, l_from)*scale
          end if
        end do
      end do
    end do
    if (component == 6) call explicit_rhs(ODE(1), ODE(2), ODE(3))
  end subroutine pipe_stash_product

  ! prhs and pold of the own rows above iy0(m) (zero on and below iy0).
  subroutine explicit_rhs(o1, o2, o3)
    real(C_DOUBLE), intent(in) :: o1, o2, o3
    complex(C_DOUBLE_COMPLEX), parameter :: I1 = (0.0d0, 1.0d0)
    complex(C_DOUBLE_COMPLEX) :: u, iv, w, uu, vv, ww, uv, vw, uw
    complex(C_DOUBLE_COMPLEX) :: d0vu, d0vv, d0vw, imu, imv, imw, exu, exv, exw
    real(C_DOUBLE) :: alpha, rm, d0, d1, drd, r, ri, lapl
    integer(C_INT) :: ix, iz, iy, j, lo, hi, l_nx0, l_nxN, l_nz
    real(C_DOUBLE) :: l_alfa0, l_ni, l_meanpx, l_dt, l_o1, l_o2, l_o3, l_q1, l_q2
    logical :: l_axl
    ! module scalars (and the arguments) as locals in the clauses, as channel's kernels do
    lo = py_lo; hi = min(py_hi, ny - 1)
    l_nx0 = nx0; l_nxN = nxN; l_nz = nz
    l_alfa0 = alfa0; l_ni = ni; l_meanpx = meanpx; l_dt = deltat; l_o1 = o1; l_o2 = o2; l_o3 = o3
    l_axl = axis_limit; l_q1 = axq(1); l_q2 = axq(2)
    !$omp target teams distribute parallel do collapse(3) default(none) &
    !$omp shared(prhs, pold, V, rhs_stash, pder, y, rinv, iy0, l_nx0, l_nxN, l_nz, lo, hi, l_alfa0, l_ni, &
    !$omp        l_meanpx, l_dt, l_o1, l_o2, l_o3, l_axl, l_q1, l_q2) &
    !$omp private(ix, iz, iy, j, alpha, rm, d0, d1, drd, r, ri, lapl, u, iv, w, uu, vv, ww, uv, vw, uw, &
    !$omp         d0vu, d0vv, d0vw, imu, imv, imw, exu, exv, exw)
    do ix = l_nx0, l_nxN
      do iz = -l_nz, l_nz
        do iy = lo, hi
          alpha = l_alfa0*ix
          rm = real(iz, C_DOUBLE)
          if (iy <= iy0(iz)) then
            prhs(iy, iz, ix, 1) = 0; prhs(iy, iz, ix, 2) = 0; prhs(iy, iz, ix, 3) = 0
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
            imu = imu + l_ni*lapl*u
            imv = imv + l_ni*((lapl - d0*ri)*iv + 2*rm*d0*ri*w)
            imw = imw + l_ni*((lapl - d0*ri)*w + 2*rm*d0*ri*iv)
            exu = exu + (-I1*alpha*d0*r*uu - d1*r*uv - I1*rm*d0*uw)
            exv = exv + I1*(-I1*alpha*d0*r*uv - d1*r*vv - I1*rm*d0*vw + d0*ww)
            exw = exw + (-I1*alpha*d0*r*uw - (d1*r + d0)*vw - I1*rm*d0*ww)
            if (ix == 0 .and. iz == 0) exu = exu + d0*r*l_meanpx
          end do
          ! CHANNEL_PIPE_AXIS=limit: the axis values of the viscous f/r terms of row 1
          if (l_axl .and. iy == 1 .and. iy0(iz) == 0) then
            d0 = pder(1, 0, -1)
            if (abs(iz) == 1) then
              imu = imu - l_ni*d0*rm**2*(l_q1*V(1, iz, ix, 1) + l_q2*V(2, iz, ix, 1))
            else if (abs(iz) == 0 .or. abs(iz) == 2) then
              u = I1*(l_q1*V(1, iz, ix, 2) + l_q2*V(2, iz, ix, 2))    ! (iv)'(0)
              w = l_q1*V(1, iz, ix, 3) + l_q2*V(2, iz, ix, 3)         ! w'(0)
              imv = imv + l_ni*d0*(-(rm**2 + 1)*u + 2*rm*w)
              imw = imw + l_ni*d0*(-(rm**2 + 1)*w + 2*rm*u)
            end if
          end if
          prhs(iy, iz, ix, 1) = d0vu + l_dt*(l_o1*imu + l_o2*exu - pold(iy, iz, ix, 1))/60.0d0
          prhs(iy, iz, ix, 2) = d0vv + l_dt*(l_o1*imv + l_o2*exv - pold(iy, iz, ix, 2))/60.0d0
          prhs(iy, iz, ix, 3) = d0vw + l_dt*(l_o1*imw + l_o2*exw - pold(iy, iz, ix, 3))/60.0d0
          pold(iy, iz, ix, 1) = l_o3*exu
          pold(iy, iz, ix, 2) = l_o3*exv
          pold(iy, iz, ix, 3) = l_o3*exw
        end do
      end do
    end do
  end subroutine explicit_rhs

end module pipe_rhs
