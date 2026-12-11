#include "build_options.h"

! The spectral <-> physical round trip each Runge-Kutta substep runs, and the
! CFL number read off the physical-space velocities while they exist.
!
! transform_to_physical takes V forward: assemble the z-padded buffer, inverse
! transform in z, transpose z->x, zero the x padding, inverse transform in x.
! transform_back_and_build_rhs takes the nonlinear products the other way and
! hands each one, as it arrives in VVdz, to the caller's right-hand-side
! builder (channel_equations' buildrhs for the channel), so that this module
! does not depend on the equations being solved.  Both walk one component per iteration and,
! when overlapping is on, run one iteration ahead so the alltoall of component
! m overlaps the transforms of component m-1 -- which is why the loop bound and
! the two buffer indices are MERGE expressions rather than constants.
!
! compute_cfl lives here because it consumes rVVdx inside the same fft
! workspace window as the forward transform; the cross-rank reduction of what
! it leaves in cfl, and the timestep adaptation, are in statistics.

! Called channel_transforms until Dec 2026, when the pipe started sharing it.
module ff_transforms

  use, intrinsic :: iso_c_binding
  use ff_grid
  use ff_state
  use spectral_products, only: build_products
  use mpi_transpose
  use roctx, only: roctxPush, roctxPop
  use ffts
  use fft_kinds, only: fk

  IMPLICIT NONE

  ! The right-hand-side builder transform_back_and_build_rhs calls once per
  ! product: component is the product number (build_products' m) and from the
  ! VVdz buffer that holds its transform.
  !
  ! The two optional hooks replace the steps that depend on how the z
  ! direction is discretised (the pipe transforms each radius with its own
  ! size): component_assembler fills VVdz(:, :, :, to) with component m of V
  ! and transforms it to physical space in z (default: assemble_vvdz + IFT);
  ! buffer_ztransform takes VVdz(:, :, :, from) back to spectral space in z
  ! (default: FFT).
  abstract interface
    subroutine rhs_builder(ODE, component, from)
      import :: C_DOUBLE, C_INT
      real(C_DOUBLE), intent(in) :: ODE(1:3)
      integer(C_INT), intent(in) :: component, from
    end subroutine rhs_builder
    subroutine component_assembler(m, to)
      import :: C_INT
      integer(C_INT), intent(in) :: m, to
    end subroutine component_assembler
    subroutine buffer_ztransform(from)
      import :: C_INT
      integer(C_INT), intent(in) :: from
    end subroutine buffer_ztransform
  end interface

CONTAINS

  SUBROUTINE assemble_vvdz(m, to)
    IMPLICIT NONE
    integer(C_INT) :: i, j, k, iz, y_first, y_last, ib, kb, ii, ki, sz, sy
    integer(C_INT), intent(in) :: m, to
    integer(C_INTPTR_T) :: addr
    y_first = ny0
    y_last = nyN

    ! Every VVdz element is written (the dealiasing band as zero), so no
    ! separate zeroing pass.  The 2nz+1 retained modes are a transpose (VVdz is
    ! z-fastest, V y-fastest): 8x8 (iz, i) tiles over the modes only.  The
    ! tile origins are moved down by (sz, sy) elements so that every tile row
    ! is exactly one 128-byte line of VVdz and every tile column one line of V
    ! (see buildrhs_stash; the phases come from the host addresses, and a wrong
    ! phase only costs the gain).  The band between the two halves of the
    ! modes (half the column for nzd ~ 4nz) is a plain z-innermost zero fill:
    ! with both in one tiled kernel the zeros went through the transpose tiles too.
    addr = transfer(c_loc(VVdz(1, 1, lbound(VVdz, 3), to)), addr)
    sz = int(modulo(addr/(storage_size(VVdz)/8) + int(nzd - nz, C_INTPTR_T), 8_C_INTPTR_T), C_INT)
    addr = transfer(c_loc(V(y_first - 2, -nz, nx0, m)), addr)
    sy = int(modulo(addr/(storage_size(V)/8), 8_C_INTPTR_T), C_INT)
    !$omp target teams distribute parallel do collapse(5) default(none) &
    !$omp shared(V, VVdz) shared(nx0, nxN, nz, nzd, y_first, y_last, m, to, sz, sy) private(i, j, k, iz, ib, kb, ii, ki)
    DO j = nx0, nxN
    DO ib = 0, (y_last - y_first + 4 + sy)/8
    DO kb = 0, (2*nz + sz)/8
    DO ii = 0, 7
    DO ki = 0, 7
        iz = -nz - sz + kb*8 + ki
        i = y_first - 2 - sy + ib*8 + ii
        IF (iz < -nz .OR. iz > nz .OR. i < y_first - 2 .OR. i > y_last + 2) CYCLE
        k = merge(iz + 1, nzd + iz + 1, iz >= 0)
        VVdz(k, j - nx0 + 1, i, to) = V(i, iz, j, m)
    END DO
    END DO
    END DO
    END DO
    END DO
    !$omp target teams distribute parallel do collapse(3) default(none) &
    !$omp shared(VVdz) shared(nx0, nxN, nz, nzd, y_first, y_last, to) private(i, j, k)
    DO i = y_first - 2, y_last + 2
    DO j = nx0, nxN
    DO k = nz + 2, nzd - nz
        VVdz(k, j - nx0 + 1, i, to) = 0.0d0
    END DO
    END DO
    END DO
  END SUBROUTINE assemble_vvdz

  SUBROUTINE zero_vvdx_hft(to)
    IMPLICIT NONE
    integer(C_INT) :: i, j, k, y_first, y_last
    integer(C_INT), intent(in) :: to
    y_first = ny0
    y_last = nyN
    !$omp target teams distribute parallel do collapse(3) default(none) &
    !$omp shared(VVdx, nx, nxd, nzB, y_first, y_last, to) private(i,j,k)
    DO i = y_first - 2, y_last + 2
      DO j = 1, nzB
        DO k = nx + 2, nxd + 1
          VVdx(k, j, i, to) = 0.0
        END DO
      END DO
    END DO
  END SUBROUTINE zero_vvdx_hft

  subroutine compute_cfl()
    implicit none
    integer(C_INT) :: i, j, k, y_first, y_last
    real(C_DOUBLE) :: tmp
    y_first = ny0
    y_last = nyN
    !$omp target teams distribute parallel do collapse(3) default(none) &
    !$omp private(i,j,k,tmp) reduction(max:cfl) &
    !$omp shared(rVVdx, dx, dy, dz, ny, y_first, y_last, nxd, nzB)
    ! x (j) innermost: rVVdx is x-fastest, so a wavefront reads contiguous lines.
    ! With y innermost every thread read three values 6 MB apart (20 ms -> ~1.5 ms).
    do i = max(y_first - 2, 1_C_INT), min(y_last + 2, ny - 1)
      do k = 1, nzB
        do j = 1, 2*nxd
          tmp = abs(rVVdx(j, k, i, 1))/dx + abs(rVVdx(j, k, i, 2))/dy(i) + abs(rVVdx(j, k, i, 3))/dz
          cfl = max(cfl, tmp)
        end do
      end do
    end do
  END SUBROUTINE compute_cfl

  SUBROUTINE transform_to_physical(assemble)
    IMPLICIT NONE
    procedure(component_assembler), optional :: assemble
    integer(C_INT) ::  m, to, from, mm1
    type(MPI_Request), dimension(:) :: requests(3 + nPhi)
    DO m = 1, MERGE(3 + nPhi + 1, 3 + nPhi, overlapping)

      ! Compute indices depending on overlap mode
      mm1 = MERGE(m - 1, m, overlapping)
      to = MERGE(mod(m - 1, 2) + 1, 1, overlapping)
      from = MERGE(mod(mm1 - 1, 2) + 1, 1, overlapping)

      ! Step 1: assemble, pack, post alltoall (only if in range)
      if (m <= 3 + nPhi) then
        if (present(assemble)) then
          call roctxPush("transform_to_physical assemble")
          call assemble(m, to)
          call roctxPop("transform_to_physical assemble")
        else
          call roctxPush("transform_to_physical assemble_vvdz")
          CALL assemble_vvdz(m, to)
          call roctxPop("transform_to_physical assemble_vvdz")
          call roctxPush("transform_to_physical IFT")
          CALL IFT(VVdz(:, :, :, to))
          call roctxPop("transform_to_physical IFT")
        end if
        if (fft_transpose_is_local) then
          call roctxPush("transform_to_physical repack_zTOx_local")
          call repack_zTOx_local(VVdz(:, :, :, to), VVdx(:, :, :, to))
          call roctxPop("transform_to_physical repack_zTOx_local")
        else
          call roctxPush("transform_to_physical pack_zTOx")
          CALL pack_zTOx(VVdz(:, :, :, to), sendbuf_t(:, to))
          call roctxPop("transform_to_physical pack_zTOx")
          CALL alltoall(sendbuf(:, to), recvbuf(:, to), requests(m), "zTOx transform_to_physical", to)
        end if
      end if

      ! Step 2: wait, unpack, FFT (depending on overlap)
      if (MERGE(m > 1, .true., overlapping)) then
        if (.not. fft_transpose_is_local) then
          call roctxPush("MPI_Wait zTOx transform_to_physical")
          CALL alltoall_wait(requests(mm1), from)
          call roctxPop("MPI_Wait zTOx transform_to_physical")
          call roctxPush("transform_to_physical unpack_zTOx")
          CALL unpack_zTOx(recvbuf_t(:, from), VVdx(:, :, :, from))
          call roctxPop("transform_to_physical unpack_zTOx")
        end if
        call roctxPush("transform_to_physical zero_vvdx_hft")
        CALL zero_vvdx_hft(from)
        call roctxPop("transform_to_physical zero_vvdx_hft")
        call roctxPush("transform_to_physical RFT")
        CALL RFT(VVdx(:, :, :, from), rVVdx(:, :, :, mm1))
        call roctxPop("transform_to_physical RFT")
      end if
    END DO
  END SUBROUTINE transform_to_physical

  SUBROUTINE transform_back_and_build_rhs(ODE, buildrhs, zforward)
    IMPLICIT NONE
    integer(C_INT) ::  m, mm1, to, from
    real(C_DOUBLE), intent(in) :: ODE(1:3)
    procedure(rhs_builder) :: buildrhs
    procedure(buffer_ztransform), optional :: zforward
    type(MPI_Request), dimension(:) :: requests(6 + 3*nPhi)
    ! Reverse pass to build rVVdx
    DO m = 1, MERGE(6 + 3*nPhi + 1, 6 + 3*nPhi, overlapping)

      ! Buffer indices depend on overlap mode

      mm1 = MERGE(m - 1, m, overlapping)
      to = MERGE(mod(m - 1, 2) + 1, 1, overlapping)
      from = MERGE(mod(m, 2) + 1, 1, overlapping)

      ! Step 1: Build, HFT, pack, and post alltoall
      if (m <= 6 + 3*nPhi) then
        call roctxPush("transform_back build_products")
        call build_products(m, to)
        call roctxPop("transform_back build_products")
        call roctxPush("transform_back HFT")
        call HFT(products(:, :, :, to), VVdx(:, :, :, to))
        call roctxPop("transform_back HFT")
        if (fft_transpose_is_local) then
          call roctxPush("transform_back repack_xTOz_local")
          call repack_xTOz_local(VVdx(:, :, :, to), VVdz(:, :, :, to))
          call roctxPop("transform_back repack_xTOz_local")
        else
          call roctxPush("transform_back pack_xTOz")
          call pack_xTOz(VVdx(:, :, :, to), sendbuf_t(:, to))
          call roctxPop("transform_back pack_xTOz")
          call alltoall(sendbuf(:, to), recvbuf(:, to), requests(m), "xTOz transform_back_and_build_rhs", to)
        end if
      end if

      ! Step 2: Wait, unpack, FFT, and build RHS
      if (MERGE(m > 1, .true., overlapping)) then
        if (.not. fft_transpose_is_local) then
          call roctxPush("MPI_Wait xTOz transform_back_and_build_rhs")
          call alltoall_wait(requests(mm1), from)
          call roctxPop("MPI_Wait xTOz transform_back_and_build_rhs")
          call roctxPush("transform_back unpack_xTOz")
          call unpack_xTOz(recvbuf_t(:, from), VVdz(:, :, :, from))
          call roctxPop("transform_back unpack_xTOz")
        end if
        call roctxPush("transform_back FFT")
        if (present(zforward)) then
          call zforward(from)
        else
          call FFT(VVdz(:, :, :, from))
        end if
        call roctxPop("transform_back FFT")
        call roctxPush("transform_back buildrhs")
        call buildrhs(ODE, mm1, from)
        call roctxPop("transform_back buildrhs")
      end if
    END DO
  END SUBROUTINE transform_back_and_build_rhs

  ! The same round trip for a single field, without the pipelining above: one
  ! field is already sitting in VVdz(:,:,:,1), so there is nothing to overlap
  ! the alltoall with and the four steps stay in sequence.  convvelo and
  ! pressure_output both drive it -- they differ only in what they load into
  ! the buffer beforehand and what they do with the result -- so the label
  ! argument is what shows up in the profile.
  SUBROUTINE spectral_field_to_real_x(rx, label)
    IMPLICIT NONE
    real(C_DOUBLE), intent(out) :: rx(:, :, ny0 - 2:)
    character(len=*), intent(in) :: label

    call IFT(VVdz(:, :, :, 1))
    call transpose_zTOx(VVdz(:, :, :, 1), VVdx(:, :, :, 1), label)
    call zero_vvdx_hft(1)
#ifdef CHANNEL_SINGLE
    ! Single-precision x transform: through products(:, :, :, 1), which is
    ! idle outside transform_back_and_build_rhs.
    call RFT(VVdx(:, :, :, 1), products(:, :, :, 1))
    call copy_x_to_double(products(:, :, :, 1), rx)
#else
    call RFT(VVdx(:, :, :, 1), rx)
#endif
  END SUBROUTINE spectral_field_to_real_x

#ifdef CHANNEL_SINGLE
  SUBROUTINE copy_x_to_double(src, dst)
    real(fk), intent(in) :: src(:, :, :)
    real(C_DOUBLE), intent(out) :: dst(:, :, :)
    integer(C_INT) :: i, j, k
    !$omp target teams distribute parallel do collapse(3) default(none) shared(src, dst) private(i, j, k)
    do k = 1, size(dst, 3)
      do j = 1, size(dst, 2)
        do i = 1, size(dst, 1)
          dst(i, j, k) = src(i, j, k)
        end do
      end do
    end do
  END SUBROUTINE copy_x_to_double

  SUBROUTINE copy_x_from_double(src, dst)
    real(C_DOUBLE), intent(in) :: src(:, :, :)
    real(fk), intent(out) :: dst(:, :, :)
    integer(C_INT) :: i, j, k
    !$omp target teams distribute parallel do collapse(3) default(none) shared(src, dst) private(i, j, k)
    do k = 1, size(src, 3)
      do j = 1, size(src, 2)
        do i = 1, size(src, 1)
          dst(i, j, k) = src(i, j, k)
        end do
      end do
    end do
  END SUBROUTINE copy_x_from_double
#endif

  SUBROUTINE real_x_to_spectral_field(rx, field, label)
    IMPLICIT NONE
    real(C_DOUBLE), intent(in) :: rx(:, :, ny0 - 2:)
    complex(C_DOUBLE_COMPLEX), intent(out) :: field(ny0 - 2:nyN + 2, -nz:nz, nx0:nxN)
    character(len=*), intent(in) :: label
    integer(C_INT) :: ix, iz, iy, y_first, y_last
    y_first = ny0
    y_last = nyN

#ifdef CHANNEL_SINGLE
    call copy_x_from_double(rx, products(:, :, :, 1))
    call HFT(products(:, :, :, 1), VVdx(:, :, :, 1))
#else
    call HFT(rx, VVdx(:, :, :, 1))
#endif
    call transpose_xTOz(VVdx(:, :, :, 1), VVdz(:, :, :, 1), label)
    call FFT(VVdz(:, :, :, 1))
    !$omp target teams distribute parallel do collapse(3) default(none) &
    !$omp shared(VVdz, nx0, nxN, ny, y_first, y_last, nz, field) private(ix, iz, iy)
    do ix = nx0, nxN
      do iy = y_first - 2, y_last + 2
        do iz = 0, nz
          field(iy, iz, ix) = VVdz(iz + 1, ix - nx0 + 1, iy, 1)
        end do
      end do
    end do
    !$omp target teams distribute parallel do collapse(3) default(none) &
    !$omp shared(VVdz, nx0, nxN, ny, y_first, y_last, nz, field, izd) private(ix, iz, iy)
    do ix = nx0, nxN
      do iy = y_first - 2, y_last + 2
        do iz = -nz, -1
          field(iy, iz, ix) = VVdz(izd(iz) + 1, ix - nx0 + 1, iy, 1)
        end do
      end do
    end do
  END SUBROUTINE real_x_to_spectral_field
end module ff_transforms
