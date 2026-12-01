#include "build_options.h"

! The nonlinear products and the stash of their transforms: the part of the
! right-hand side that does not depend on the geometry or the formulation.
!
! build_products multiplies the physical-space velocities (and scalars) of
! rVVdx into the products buffer that transform_back_and_build_rhs takes back
! to spectral space:
!   m = 1, 2, 3          : uu, vv, ww
!   m = 4, 5, 6          : uv, vw, uw
!   m = 7, 8, 9, ...     : (u, v, w)*phi for each scalar
! buildrhs_stash copies each transformed product out of VVdz into rhs_stash,
! y-fastest, where the formulation's right-hand-side kernels read it.
!
! Kept apart from channel_equations so that a different set of equations (the
! pipe target) can reuse the transforms, the products and the stash without the
! channel physics.
module spectral_products

  use, intrinsic :: iso_c_binding
  use channel_grid
  use ffts
  use emu_round
  implicit none
  ! VVdz products stashed y-fastest for the fused buildrhs (buildrhs_stash).
  RHS_COMPLEX, allocatable, target, save :: rhs_stash(:, :, :, :)

contains

  ! The stash: one slot per velocity product (a scalar's three products reuse
  ! slots 1..3).
  subroutine spectral_products_allocate()
    allocate (rhs_stash(ny0 - 2:nyN + 2, -nz:nz, nx0:nxN, 6))
    !$omp target enter data map(alloc: rhs_stash)
  end subroutine spectral_products_allocate

  SUBROUTINE build_products(m, to)
    IMPLICIT NONE
    integer(C_INT), intent(in) :: m, to
    integer(C_INT) :: iPhi, component, first, second, y_first, y_last
    integer(C_INT) :: i, j, k
    real(C_DOUBLE) :: a, b
    y_first = ny0
    y_last = nyN

    if (m > 6) then ! scalar cases 7, ...
      iPhi = (m - 4)/3
      component = mod(m - 4, 3) + 1
      !$omp target teams distribute parallel do collapse(3) default(none) &
      !$omp shared(rVVdx, products, nxd, nzB, y_first, y_last, factor, iPhi, component, to)
      DO i = y_first - 2, y_last + 2
        DO j = 1, nzB
          DO k = 1, 2*nxd
            products(k, j, i, to) = rVVdx(k, j, i, component)*rVVdx(k, j, i, 3 + iPhi)*factor
          END DO
        END DO
      END DO
    else if (m > 3) then !cases 4, 5, 6
      first = mod(m - 1, 3) + 1
      second = mod(m, 3) + 1
      !$omp target teams distribute parallel do collapse(3) default(none) &
      !$omp shared(rVVdx, products, nxd, nzB, y_first, y_last, factor, first, second, m, to) private(a, b)
      DO i = y_first - 2, y_last + 2
        DO j = 1, nzB
          DO k = 1, 2*nxd
            a = rVVdx(k, j, i, first)
            b = rVVdx(k, j, i, second)
            products(k, j, i, to) = a*b*factor
          END DO
        END DO
      END DO
    else ! cases 1, 2, 3
      !$omp target teams distribute parallel do collapse(3) default(none) &
      !$omp shared(rVVdx, products, nxd, nzB, y_first, y_last, factor, m, to) private(a)
      DO i = y_first - 2, y_last + 2
        DO j = 1, nzB
          DO k = 1, 2*nxd
            a = rVVdx(k, j, i, m)
            products(k, j, i, to) = a*a*factor
          END DO
        END DO
      END DO
    end if
  END SUBROUTINE build_products


  ! Copy the spectral modes buildrhs needs from VVdz (z-fastest) into
  ! rhs_stash (y-fastest), slot 1..6 for the velocity products and 1..3 for a
  ! scalar's.  (iz, iy) tiles, with the tile origins moved down by (sz, sy)
  ! elements so that every tile row is exactly one 128-byte line of VVdz and
  ! every tile column one line of rhs_stash:
  ! each wavefront then reads 8 whole lines and writes 8 whole lines.  With
  ! the origin at (-nz, y_first - 2) the rows straddled two lines each (3.2 ->
  ! 2.6 ms per call at 1364 x 1365 x 116; only one of the eight z phases is
  ! aligned).  The phases come from the host addresses, which are the device
  ! addresses where the offload runtime maps without copying; elsewhere a
  ! wrong phase only costs the gain.
  subroutine buildrhs_stash(component, from)
    integer(C_INT), intent(in) :: component, from
    integer(C_INT) :: iy, iz, ix, slot, y_first, y_last, izb, iyb, izi, iyi, sz, sy
    integer(C_INT), parameter :: RHS_TILE = 8
    integer(C_INTPTR_T) :: addr
    y_first = ny0
    y_last = nyN
    slot = merge(component, MODULO(component - 4, 3) + 1, component <= 6)
    ! VVdz(k, ...) holds iz = k - 1 - nzd for the negative modes: the tile that
    ! starts at iz = -nz - sz starts at element nzd - nz - sz of its z line.
    addr = transfer(c_loc(VVdz(1, 1, lbound(VVdz, 3), from)), addr)
    sz = int(modulo(addr/(storage_size(VVdz)/8) + int(nzd - nz, C_INTPTR_T), int(RHS_TILE, C_INTPTR_T)), C_INT)
    addr = transfer(c_loc(rhs_stash(y_first - 2, -nz, nx0, slot)), addr)
    sy = int(modulo(addr/(storage_size(rhs_stash)/8), int(RHS_TILE, C_INTPTR_T)), C_INT)
    !$omp target teams distribute parallel do collapse(5) default(none) &
    !$omp shared(rhs_stash, VVdz, nz, nzd, nx0, nxN, y_first, y_last, slot, from, sz, sy) &
    !$omp private(iz, ix, iy, izb, iyb, izi, iyi)
    DO ix = nx0, nxN
      DO izb = 0, (2*nz + sz)/RHS_TILE
        DO iyb = 0, (y_last - y_first + 4 + sy)/RHS_TILE
          DO iyi = 0, RHS_TILE - 1
            DO izi = 0, RHS_TILE - 1
              iz = -nz - sz + izb*RHS_TILE + izi
              iy = y_first - 2 - sy + iyb*RHS_TILE + iyi
              IF (iz < -nz .OR. iz > nz .OR. iy < y_first - 2 .OR. iy > y_last + 2) CYCLE
              ! izd(iz) + 1 computed rather than looked up: one load less per element
              rhs_stash(iy, iz, ix, slot) = VVdz(merge(iz + 1, nzd + iz + 1, iz >= 0), ix + 1 - nx0, iy, from)
            END DO
          END DO
        END DO
      END DO
    END DO
#ifndef CHANNEL_SINGLE
    if (emu_stash) call emu_round_array(rhs_stash(:, :, :, slot:slot))
#endif
  end subroutine buildrhs_stash


end module spectral_products
