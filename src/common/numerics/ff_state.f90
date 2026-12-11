#include "build_options.h"

! The state of a running simulation: the fields, the boundary planes, the
! physical parameters and the clock.
!
! Declarations only, and deliberately no `use` of any other module.  That is a
! hard constraint, not a style choice: nvfortran fails to resolve a used
! module's declare-target variables inside downstream target regions when the
! module it comes from both `use`s something and declares its own
! declare-target variables.  A use-free declaration module is the shape that
! is known to work.  Anything needing `use` belongs elsewhere.
!
! Everything here is filled in by channel_setup (read_dnsin, init_memory) and
! consumed by the solver, the statistics and the I/O.
! Called channel_state until Dec 2026, when the pipe started sharing it.
module ff_state

  use, intrinsic :: iso_c_binding

  implicit none

  !-------------------------------------------------------------------------
  ! Solution fields.
  !
  ! V(iy,iz,ix,i)      i = 1:u, 2:v, 3:w, 4..3+nPhi: scalars
  ! oldrhs(iy,iz,ix,i) i = 1:eta, 2:d2v, 3..2+nPhi: scalars
  !-------------------------------------------------------------------------
  complex(C_DOUBLE_COMPLEX), allocatable, target :: V(:, :, :, :)
  ! oldrhs: the explicit terms of the previous substep; newrhs: those of this
  ! substep, filled by buildrhs.  Pointers into rhs_store_a / rhs_store_b,
  ! swapped after each substep (rhs_swap).
  ! Double, or single with CHANNEL_SINGLE.
  RHS_COMPLEX, pointer :: oldrhs(:, :, :, :) => null(), newrhs(:, :, :, :) => null()
  RHS_COMPLEX, allocatable, target :: rhs_store_a(:, :, :, :), rhs_store_b(:, :, :, :)

  !-------------------------------------------------------------------------
  ! Boundary planes.  bc0/bcn(iz,ix,i) with i = 1:u, 2:v, 3:w, 4:vy, 5:eta,
  ! 6..5+nPhi: scalars.  zero_bc is a homogeneous plane passed where a
  ! component has no inhomogeneous condition.
  !-------------------------------------------------------------------------
  complex(C_DOUBLE_COMPLEX), allocatable, target :: bc0(:, :, :), bcn(:, :, :), zero_bc(:, :)

  ! Wall coefficient rows for each component: the row enforcing the condition
  ! at the wall, and the row for the ghost node just outside it.  Computed by
  ! setup_boundary_conditions from the compact stencils.
  real(C_DOUBLE), dimension(-2:2) :: v0bc, v0m1bc, vnbc, vnp1bc
  real(C_DOUBLE), dimension(-2:2) :: eta0bc, eta0m1bc, etanbc, etanp1bc
  ! The scalars carry one row set each, (-2:2, 1:nPhi): which pair of physical
  ! rows a scalar gets is its own choice, so a single run can hold isothermal
  ! and isoflux scalars side by side in the same velocity field.
  real(C_DOUBLE), allocatable :: phi0bc(:, :), phi0m1bc(:, :), phinbc(:, :), phinp1bc(:, :)

  ! Which condition each scalar's wall rows enforce, from [scalars] bc.
  !   Dirichlet: phi = t0 at the wall                  (isothermal, H1)
  !   Neumann:   dphi/dy = t0 at the wall              (isoflux,    H2)
  ! Both are rows on the total instantaneous field, uniform in x, z and t.
  integer(C_INT), parameter :: PHI_BC_DIRICHLET = 0_C_INT, PHI_BC_NEUMANN = 1_C_INT
  integer(C_INT), allocatable :: phi_bc_kind(:)

  !-------------------------------------------------------------------------
  ! Physical parameters.  ni is the inverse Reynolds number; pra holds the
  ! inverse Prandtl number of each scalar.  u0/uN are the wall velocities
  ! driving Couette-like cases; t0s/tNs are the per-scalar wall values, read
  ! through that scalar's rows -- a temperature under Dirichlet, a gradient
  ! under Neumann.
  !-------------------------------------------------------------------------
  real(C_DOUBLE) :: ni, gamma
  !$omp declare target(ni)
  real(C_DOUBLE) :: u0, uN
  !$omp declare target(u0, uN)
  real(C_DOUBLE), allocatable :: t0s(:), tNs(:)
  real(C_DOUBLE), allocatable :: pra(:)
  ! [scalars] ri: Boussinesq force ri_buoy*phi_1 on u (buoyant = ri_buoy /= 0).
  real(C_DOUBLE) :: ri_buoy = 0.0d0
  logical :: buoyant = .false.
  ! [scalars] sink = velocity: -phi_sink(i)*u in scalar i's equation (else 0).
  real(C_DOUBLE), allocatable :: phi_sink(:)
  real(C_DOUBLE) :: perturbation_amplitude = 5.54d-5
  ! Seed for the perturbation of a generated start field, from [velocity] seed.
  ! INITIAL_SEED_UNSET means the deck did not give one, and the start field is
  ! drawn from the unseeded intrinsic generator as it always was -- i.e. a
  ! different field every run.  See physics/initial_condition.f90.
  integer(C_INT), parameter :: INITIAL_SEED_UNSET = -1_C_INT
  integer(C_INT) :: initial_seed = INITIAL_SEED_UNSET

  !-------------------------------------------------------------------------
  ! Mean flow forcing and the corrections that hold the flow rate fixed.
  !-------------------------------------------------------------------------
  real(C_DOUBLE) :: meanpx, meanpz, meanflowx, meanflowz, meantx, meantb
  real(C_DOUBLE) :: corrpx = 0.d0, corrpz = 0.d0
  real(C_DOUBLE), allocatable :: corrtx(:)
  complex(C_DOUBLE_COMPLEX), allocatable :: ucor(:), tcor(:, :)
  ! Flow rates: 1:x, 2:z, 3:correction, then one per scalar and its correction.
  real(C_DOUBLE), allocatable :: fr(:)

  !-------------------------------------------------------------------------
  ! Clock and step control.
  !-------------------------------------------------------------------------
  real(C_DOUBLE) :: time, time0 = 0, deltat, cflmax, cfl = 0.0d0
  real(C_DOUBLE) :: dt_field, dt_save, t_max
  integer(C_SIZE_T) :: istep, nstep, ifield
  logical :: time_from_restart
  logical :: disable_restart_write = .false.
  logical :: overlapping

  !-------------------------------------------------------------------------
  ! Three-stage Runge-Kutta coefficients, one column per substep.
  !-------------------------------------------------------------------------
  real(C_DOUBLE), dimension(3, 3) :: RK_rai = reshape( &
                                     (/120.0d0/32.0d0, 2.0d0, 0.0d0, &
                                       120.0d0/8.0d0, 50.0d0/8.0d0, 34.0d0/8.0d0, &
                                       120.0d0/20.0d0, 90.0d0/20.0d0, 50.0d0/20.0d0/), &
                                     shape=(/3, 3/))

end module ff_state
