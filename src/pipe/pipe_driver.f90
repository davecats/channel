#include "build_options.h"

! Start-up, time loop and run-time output of the pipe, after dns-pipe's
! pipe.cpl and primcylsync.cpl:
!
!   while time < t_max - deltat/2:
!     outstats; time += deltat
!     for each RK substep: buildrhs; linsolve; flow-rate correction
!
! outstats writes one line of Runtime.dat per step (time, wall shear
! -d1n.umean(ny-2:ny), centreline velocity, flow rate, kinetic energy of the
! fluctuations, CFL*deltat, deltat), adapts deltat when cflmax is set, and
! writes vfield<n>.dat whenever time crosses a multiple of dt_field.
!
! CHANNEL_PIPE_TIMING=1 prints the mean wall time per step of each stage from
! the third step on (maximum over the ranks) at the end.
!
! Ranks in y: CHANNEL_NPY, split by CHANNEL_PIPE_YSPLIT (pipe_ysplit_rows, default cost);
! the ranks of a y slab share x through channel's transposes.
module pipe_driver

  use, intrinsic :: iso_c_binding
  use mpi_f08
  use channel_grid
  use channel_state
  use pipe_grid
  use pipe_fields
  use pipe_setup
  use pipe_io
  use pipe_linsolve
  use pipe_flowrate
  use pipe_rhs
  use mpi_transpose, only: init_MPI, free_MPI
  use env_options, only: env_int, env_text
  use ffts

  implicit none
  private

  public :: pipe_initialize, pipe_timeloop, pipe_finalize

  integer, save :: runtime_unit = 0, nfield = 0
  logical, save :: runtime_open = .false.     ! newunit numbers are negative
  real(C_DOUBLE), parameter :: PI = 3.141592653589793238462643383279502884d0
  ! stage timers: outstats, buildrhs, linsolve, flow rate, whole step
  integer, parameter :: NT = 5
  real(C_DOUBLE), save :: tstage(NT) = 0.0d0
  integer, save :: nsteps = 0, ntimed = 0
  character(len=9), parameter :: tname(NT) = ['outstats ', 'buildrhs ', 'linsolve ', 'flowrate ', 'step     ']

contains

  ! restart_override replaces the deck's restart_file (tests run from another
  ! directory than the data).
  subroutine pipe_initialize(deck_file, restart_override)
    character(len=*), intent(in) :: deck_file
    character(len=*), intent(in), optional :: restart_override
    type(pipe_deck) :: deck
    complex(C_DOUBLE_COMPLEX), allocatable :: G(:, :, :, :)
    character(len=:), allocatable :: restart
    integer :: ierr, iy
    integer(C_INT) :: npy_env
    integer(C_INT), allocatable :: yfirst(:)
    character(len=256) :: ysplit

    call MPI_Init(ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD, iproc, ierr)
    call MPI_Comm_size(MPI_COMM_WORLD, nproc, ierr)

    call read_cyl_in(deck_file, deck)
    time = 0.0d0                     ! the restart header sets it with time_from_restart
    restart = deck%restart_file
    if (present(restart_override)) restart = restart_override
    if (len(restart) > 0) then
      call pipe_read_vfield(restart, G, .true.)
    else
      call pipe_default_grid()
    end if
    call pipe_transform_sizes()
    if (.not. env_int('CHANNEL_NPY', npy_env)) npy_env = 1
    overlapping = .false.
    ! the y split: CHANNEL_PIPE_YSPLIT = cost (default), uniform, fft, cost:f, or a list of
    ! the first rows of y ranks 1..npy-1
    if (.not. env_text('CHANNEL_PIPE_YSPLIT', ysplit)) ysplit = 'cost'
    allocate (yfirst(0:npy_env))
    call pipe_ysplit_rows(trim(ysplit), npy_env, yfirst)
    if (iproc == 0 .and. npy_env > 1) print '(a,a,a,*(1x,i0))', ' y split ', trim(ysplit), ': first rows', yfirst
    call init_MPI(nx + 1, nz, ny, nzd, nPhi, overlapping, npy_env, y_first_rows=yfirst)
    call pipe_set_ownership()
    allocate (V(ny0 - 2:nyN + 2, -nz:nz, nx0:nxN, 1:3))
    V = 0
    call pipe_setup_derivatives()
    call pipe_set_rinv()
    call pipe_rhs_init()

    if (len(restart) > 0) then
      call pipe_axis_rows(G)
      call pipe_scatter(G)
      deallocate (G)
    else if (has_average) then
      do iy = max(py_lo - 1, 0), min(py_hi + 1, ny - 1)
        V(iy, 0, 0, 3) = 1.0d0
      end do
    end if
    if (has_average) V(:, 0, 0, 1) = V(:, 0, 0, 1) - u_conv
    flowx = 0.0d0

    if (has_terminal) then
      write (*, '(A,I0,A,I0)') 'nproc=', nproc, char(9)//'npxz=', npxz
      write (*, '(A,I0,A,I0,A,I0,A,G0.6,A,G0.6,A,G0.6)') 'nx=', nx, char(9)//'ny=', ny, char(9)//'nz=', nz, &
        char(9)//'htcoef=', a, char(9)//'2*PI/alpha0=', 2*PI/alfa0, char(9)//'Re=', 1/ni
      write (*, '(A,G0.6,A,G0.6,A,G0.6,A,G0.6,A,G0.6)') 'deltat=', deltat, char(9)//'cflmax=', cflmax, &
        char(9)//'t_max=', t_max, char(9)//'dt_field=', dt_field, char(9)//'u_conv=', u_conv
      write (*, '(A,I0,A,I0)') 'nxd=', nxd, char(9)//'nzd(wall)=', nzd
      open (newunit=runtime_unit, file='Runtime.dat', status='replace', action='write')
      runtime_open = .true.
    end if

    ! the CFL number of the start field, as the initial convolutions do
    cfl = 0.0d0
    call pipe_start_cfl()
  end subroutine pipe_initialize

  subroutine pipe_timeloop()
    integer(C_INT) :: k
    real(C_DOUBLE) :: t(0:NT - 1), t0, acc(NT)
    do while (time < t_max - deltat/2)
      nsteps = nsteps + 1
      acc = 0.0d0
      t0 = MPI_Wtime()
      call outstats()
      acc(1) = MPI_Wtime() - t0
      time = time + deltat
      do k = 1, 3
        t(0) = MPI_Wtime()
        call pipe_buildrhs(k)
        t(1) = MPI_Wtime()
        call pipe_linsolve_run(pipe_rk_implicit(k))
        t(2) = MPI_Wtime()
        call pipe_correct_flowrate()
        t(3) = MPI_Wtime()
        acc(2:4) = acc(2:4) + (t(1:3) - t(0:2))
      end do
      acc(5) = MPI_Wtime() - t0
      if (nsteps == 2) call pipe_solve_timing_reset()
      if (nsteps >= 3) then
        tstage = tstage + acc
        ntimed = ntimed + 1
      end if
    end do
  end subroutine pipe_timeloop

  subroutine print_timing()
    integer(C_INT) :: on
    real(C_DOUBLE) :: tmax(NT)
    integer :: ierr, i
    call MPI_Comm_rank(MPI_COMM_WORLD, i, ierr)
    call pipe_solve_timing_report(i)
    if (.not. env_int('CHANNEL_PIPE_TIMING', on)) return
    if (on == 0 .or. ntimed == 0) return
    call MPI_Allreduce(tstage, tmax, NT, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, ierr)
    if (has_terminal) then
      do i = 1, NT
        write (*, '(A,A,F12.3,A)') 'PIPE_TIMING ', tname(i), 1.0d3*tmax(i)/ntimed, ' ms/step'
      end do
    end if
  end subroutine print_timing

  subroutine pipe_finalize()
    integer :: ierr
    call print_timing()
    if (runtime_open) close (runtime_unit)
    runtime_open = .false.
    call pipe_rhs_free()
    call pipe_linsolve_free()
    call MPI_Finalize(ierr)
  end subroutine pipe_finalize

  ! The energy per radius and the mean profile come from the device; V is
  ! copied to the host only when a field is written.
  subroutine outstats()
    real(C_DOUBLE), allocatable :: slice_en(:), umean(:), part(:, :)
    real(C_DOUBLE) :: en, cflm, s, shear
    integer(C_INT) :: iy, ix, iz, lo, hi, l_nx0, l_nxN, l_nz, umax
    integer :: ierr
    character(len=64) :: name
    complex(C_DOUBLE_COMPLEX), allocatable :: G(:, :, :, :)

    allocate (slice_en(0:ny), umean(0:ny))
    slice_en = 0.0d0; umean = 0.0d0
    ! per radius and ix the sum over m, then over ix on the host
    lo = py_lo; hi = min(py_hi, ny - 1)
    l_nx0 = nx0; l_nxN = nxN; l_nz = nz
    if (hi >= lo) then
      allocate (part(lo:hi, nx0:nxN))
      !$omp target enter data map(alloc: part)
      !$omp target teams distribute parallel do collapse(2) default(none) &
      !$omp shared(V, iy0, part, lo, hi, l_nx0, l_nxN, l_nz) private(iy, ix, iz, s)
      do ix = l_nx0, l_nxN
        do iy = lo, hi
          s = 0.0d0
          do iz = -l_nz, l_nz
            if ((ix == 0 .and. iz == 0) .or. iy < iy0(iz)) cycle
            s = s + 0.5d0*(dreal(V(iy, iz, ix, 1))**2 + dimag(V(iy, iz, ix, 1))**2 &
                           + dreal(V(iy, iz, ix, 2))**2 + dimag(V(iy, iz, ix, 2))**2 &
                           + dreal(V(iy, iz, ix, 3))**2 + dimag(V(iy, iz, ix, 3))**2) &
                *merge(1.0d0, 2.0d0, ix == 0)
          end do
          part(iy, ix) = s
        end do
      end do
      !$omp target update from(part)
      !$omp target exit data map(delete: part)
      do iy = lo, hi
        slice_en(iy) = sum(part(iy, :))
      end do
      deallocate (part)
    end if
    call MPI_Allreduce(MPI_IN_PLACE, slice_en, ny + 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
    en = pipe_yz_integr(slice_en)
    call MPI_Allreduce(cfl, cflm, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, ierr)
    cfl = 0.0d0
    if (has_average) then
      umax = merge(ny, py_hi, py_last)
      !$omp target update from(V(py_lo:umax, 0, 0, 1))
      do iy = py_lo, umax
        umean(iy) = dreal(V(iy, 0, 0, 1))
      end do
    end if
    call MPI_Allreduce(MPI_IN_PLACE, umean, ny + 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
    if (abs(cflmax) > 1.0d-15) deltat = cflmax/cflm
    if (has_terminal) then
      shear = -(d1n(-1)*umean(ny - 2) + d1n(0)*umean(ny - 1) + d1n(1)*umean(ny))
      write (runtime_unit, '(7(ES24.16E3))') time, shear, umean(0) + u_conv, flowx, en, cflm*deltat, deltat
      flush (runtime_unit)
      write (*, '(F12.6,2X,ES16.9,2X,F10.6,2X,F10.6,2X,ES19.12,2X,F10.6,2X,ES12.5)') &
        time, shear, umean(0) + u_conv, flowx, en, cflm*deltat, deltat
    end if
    ! a diverged field (en and cflm are the same on every rank): stop rather than
    ! loop with deltat -> 0 until the time limit
    if (.not. (abs(en) < 1.0d30 .and. abs(cflm) < 1.0d30) .or. .not. (deltat > 1.0d-10)) then
      if (has_terminal) print '(a,es12.4,a,es12.4,a,es12.4)', ' pipe: diverged at time ', time, &
        ': energy ', en, ', deltat ', deltat
      error stop 2
    end if

    if (time > 0 .and. floor((time + deltat/2)/dt_field) > floor((time - deltat/2)/dt_field)) then
      nfield = nfield + 1
      call pipe_V_from_device()
      allocate (G(0:ny, 0:nx, -nz:nz, 3))
      G = 0
      call pipe_gather_local(G)
      call MPI_Allreduce(MPI_IN_PLACE, G, size(G), MPI_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD, ierr)
      G(:, 0, 0, 1) = G(:, 0, 0, 1) + u_conv
      if (has_terminal) then
        write (name, '(A,I0,A)') 'vfield', nfield, '.dat'
        call pipe_write_vfield(trim(name), G, time)
      end if
    end if
  end subroutine outstats

end module pipe_driver
