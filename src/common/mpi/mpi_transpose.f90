!============================================!
!                                            !
!            Distributed Transpose           !
!                  for the                   !
!      Direct Numerical Simulation (DNS)     !
!    of turbulent channel and pipe flows     !
!                                            !
!============================================!
!
! Authors: Dr.-Ing. Davide Gatti
!          Dr.-Ing. Jonathan Neuhauser
! The code has been developed using Claude Code with the Opus and Fable models.
! Date  : 15/Apr/2019
!

#include "build_options.h"

#define SPLIT_BLOCK(total, nparts, part, start, count) \
  count = (total)/(nparts); \
  if ((part) < mod((total), (nparts))) count = count + 1; \
  start = (part)*((total)/(nparts)) + min((part), mod((total), (nparts))) + 1

#define YSLAB_RANGE_FROM_CACHE(rank, ny, lower_pad, upper_pad, include_physical_ghosts, first_y, last_y) \
  first_y = yslab_active_first_y_by_rank(rank) - (lower_pad); \
  if ((include_physical_ghosts) .and. (rank) == 0) first_y = min(first_y, -1_C_INT); \
  if ((rank) == npy_grid - 1) then; \
    last_y = (ny) - 1 + (upper_pad); \
  else; \
    last_y = yslab_active_first_y_by_rank((rank) + 1) - 1 + (upper_pad); \
  end if; \
  if ((include_physical_ghosts) .and. (rank) == npy_grid - 1) last_y = max(last_y, (ny) + 1)

  MODULE mpi_transpose

    USE, intrinsic :: iso_c_binding
    USE, intrinsic :: iso_fortran_env
    USE mpi_f08
#if defined(HAVE_CUDA) || defined(HAVE_HIP)
    use omp_lib
#endif
    use roctx
    use ff_grid
    use fft_kinds, only: fk
    use y_pipeline_nccl, only: channel_comm_alltoall_complex, channel_comm_alltoall_wait, channel_comm_cache, &
                               channel_comm_cache_reserve, channel_comm_cache_finalize

    IMPLICIT NONE

    TYPE(MPI_Comm) :: MPI_CART_COMM, MPI_COMM_X, MPI_COMM_Y
#if defined(HAVE_HIP)
    complex(C_DOUBLE_COMPLEX), pointer:: sendbuf(:, :), recvbuf(:, :)
    complex(C_DOUBLE_COMPLEX), pointer:: ycomm_sendbuf(:), ycomm_recvbuf(:)
#else
    complex(C_DOUBLE_COMPLEX), allocatable, target :: sendbuf(:, :), recvbuf(:, :)
    complex(C_DOUBLE_COMPLEX), allocatable, target :: ycomm_sendbuf(:), ycomm_recvbuf(:)
#endif
#if defined(HAVE_HIP)
    type(c_ptr), save :: xcomm_sendptr = c_null_ptr, xcomm_recvptr = c_null_ptr
    type(c_ptr), save :: ycomm_sendptr = c_null_ptr, ycomm_recvptr = c_null_ptr
#endif
    integer(C_INT), save :: ycomm_send_capacity = 0, ycomm_recv_capacity = 0
    complex(C_DOUBLE_COMPLEX), allocatable, target, save :: yslab_workspace(:, :)
    integer(C_INT), save :: yslab_scratch_rows = -1
    integer(C_INT), save :: yslab_scratch_lines = -1
    integer(C_INT), allocatable, save :: yslab_first_line_by_rank(:), yslab_line_count_by_rank(:)
    integer(C_INT), allocatable, save :: yslab_active_first_y_by_rank(:)
    integer, allocatable, target, save :: yslab_send_counts(:), yslab_recv_counts(:)
    integer, allocatable, target, save :: yslab_send_displs(:), yslab_recv_displs(:)
    integer(C_INT), save :: yslab_owned_first_line = 1
    integer(C_INT), save :: yslab_owned_line_count = 0
    ! The mesh and the decomposition itself live in ff_grid; init_MPI
    ! below fills them in.  Only the quantities specific to the transposes are
    ! declared here.
    integer(C_INT), save :: ierr, sendcount
    !$omp declare target(sendcount)
    ! The xz transposes move FFT data, so they travel in the FFT precision fk.  sendbuf_t / recvbuf_t view the
    ! same memory as sendbuf / recvbuf (column j starts at the same byte), with blocks of sendcount_t elements
    ! per peer (sendcount rounded up to whole 16-byte units).  alltoall counts in 16-byte units: xz_a2a_count.
    ! With fk = double all of this is identical to sendbuf / recvbuf / sendcount.  sendbuf / recvbuf stay
    ! double complex: the alltoall (MPI and NCCL) counts in double-complex elements, and the y-slab transposes
    ! use them as double-complex scratch.
    complex(fk), pointer, save :: sendbuf_t(:, :) => null(), recvbuf_t(:, :) => null()
    integer(C_INT), save :: sendcount_t, xz_a2a_count
    !$omp declare target(sendcount_t)

    logical, save :: fft_transpose_is_local
    logical, save :: mpi_transpose_initialized = .false.
    TYPE(MPI_Datatype), save :: writeview_type, owned2write_type, vel_read_type, vel_field_type
    type(channel_comm_cache), save :: xcomm_nccl_contexts

  CONTAINS

    subroutine setup_y_decomposition(ny, nlines_z, nx_lines, y_first_rows)
      implicit none
      integer(C_INT), intent(in) :: ny, nlines_z, nx_lines
      integer(C_INT), optional, intent(in) :: y_first_rows(0:)
      integer(C_INT) :: rank, first_x, x_count, base_count, remainder

      ! For y slabs, the x subrange is further decomposed instead of a pencil decomposition
      ! That way we can always keep the full z range in the local workspace, which makes the code simpler
      ! Computationally it makes no difference since the line solve does not require any x/z ghost information,
      ! and the number of systems we solve per rank is identical

      if (allocated(yslab_first_line_by_rank)) then
        !$omp target exit data map(delete: yslab_first_line_by_rank, yslab_line_count_by_rank, &
        !$omp& yslab_active_first_y_by_rank, yslab_send_counts, yslab_recv_counts, &
        !$omp& yslab_send_displs, yslab_recv_displs)
        deallocate (yslab_first_line_by_rank, yslab_line_count_by_rank, &
                    yslab_active_first_y_by_rank, yslab_send_counts, yslab_recv_counts, &
                    yslab_send_displs, yslab_recv_displs)
      end if

      allocate (yslab_first_line_by_rank(0:npy_grid - 1), yslab_line_count_by_rank(0:npy_grid - 1), &
                yslab_active_first_y_by_rank(0:npy_grid - 1), yslab_send_counts(npy_grid), &
                yslab_recv_counts(npy_grid), yslab_send_displs(npy_grid), yslab_recv_displs(npy_grid))

      base_count = nx_lines/npy_grid
      remainder = mod(nx_lines, npy_grid)

      do rank = 0, npy_grid - 1
        x_count = base_count
        if (rank < remainder) x_count = x_count + 1
        first_x = rank*base_count + min(rank, remainder)

        yslab_line_count_by_rank(rank) = x_count*nlines_z
        yslab_first_line_by_rank(rank) = first_x*nlines_z + 1

        if (present(y_first_rows)) then
          yslab_active_first_y_by_rank(rank) = y_first_rows(rank)
        else
          yslab_active_first_y_by_rank(rank) = y_split_first(rank, ny, npy_grid)
        end if
      end do

      yslab_owned_first_line = yslab_first_line_by_rank(ipy)
      yslab_owned_line_count = yslab_line_count_by_rank(ipy)

      !$omp target enter data map(to: yslab_first_line_by_rank, yslab_line_count_by_rank, &
      !$omp& yslab_active_first_y_by_rank, yslab_send_counts, yslab_recv_counts, &
      !$omp& yslab_send_displs, yslab_recv_displs)
    end subroutine setup_y_decomposition

    ! First interior y row (1 .. ny-1) of y rank `rank`; rank = np gives ny, one past the last.  The even split of
    ! ny+1 rows, from which the two wall ranks give back one row each (they do the extra boundary work), e.g.
    ! ny = 751 on 16 ranks: 46, 47 x 14, 46; with fewer than 3 ranks the even split of the ny-1 interior rows.
    ! ny0/nyN and the y-slab ranges both come from here, so they cannot disagree.
    integer function y_split_first(rank, ny_value, np)
      integer, intent(in) :: rank, ny_value, np
      integer :: total

      if (np < 3) then
        y_split_first = 1 + rank*(ny_value - 1)/np
        return
      end if
      total = ny_value + 1
      if (rank <= 0) then
        y_split_first = 1
      else if (rank >= np) then
        y_split_first = ny_value
      else
        y_split_first = rank*total/np
      end if
    end function y_split_first

    subroutine prepare_yslab_scratch(nrows, nlines)
      implicit none
      integer(C_INT), intent(in) :: nrows, nlines

      if (nlines <= 0) return
      if (allocated(yslab_workspace)) then
        ! Treat nlines as a minimum capacity.  This lets pressure_output reserve
        ! extra y-slab columns for transposed V while the common line solve reuses
        ! the first block for the RHS/solution.
        if (yslab_scratch_rows /= nrows .or. yslab_scratch_lines < nlines) then
          !$omp target exit data map(delete: yslab_workspace)
          deallocate (yslab_workspace)
          yslab_scratch_rows = -1
          yslab_scratch_lines = -1
        end if
      end if
      if (.not. allocated(yslab_workspace)) then
        allocate (yslab_workspace(-1:nrows - 2, nlines))
        !$omp target enter data map(alloc: yslab_workspace)
        yslab_scratch_rows = nrows
        yslab_scratch_lines = nlines
      end if
    end subroutine prepare_yslab_scratch

    subroutine release_yslab_scratch()
      implicit none

      if (.not. allocated(yslab_workspace)) return
      !$omp target exit data map(delete: yslab_workspace)
      deallocate (yslab_workspace)
      yslab_scratch_rows = -1
      yslab_scratch_lines = -1
    end subroutine release_yslab_scratch

    subroutine ensure_ycomm_buffers(send_elems, recv_elems)
      implicit none
      integer(C_INT), intent(in) :: send_elems, recv_elems

      if (send_elems <= ycomm_send_capacity .and. recv_elems <= ycomm_recv_capacity) return

#if defined(HAVE_HIP)
      if (c_associated(ycomm_sendptr)) call omp_target_free(ycomm_sendptr, omp_get_default_device())
      if (c_associated(ycomm_recvptr)) call omp_target_free(ycomm_recvptr, omp_get_default_device())
      ycomm_sendptr = omp_target_alloc(int(max(1_C_INT, send_elems), c_size_t)*int(16, c_size_t), omp_get_default_device())
      ycomm_recvptr = omp_target_alloc(int(max(1_C_INT, recv_elems), c_size_t)*int(16, c_size_t), omp_get_default_device())
      call c_f_pointer(ycomm_sendptr, ycomm_sendbuf, [max(1_C_INT, send_elems)])
      call c_f_pointer(ycomm_recvptr, ycomm_recvbuf, [max(1_C_INT, recv_elems)])
#else
      if (allocated(ycomm_sendbuf)) then
        !$omp target exit data map(delete: ycomm_sendbuf, ycomm_recvbuf)
        deallocate (ycomm_sendbuf, ycomm_recvbuf)
      end if
      allocate (ycomm_sendbuf(max(1_C_INT, send_elems)), ycomm_recvbuf(max(1_C_INT, recv_elems)))
      !$omp target enter data map(alloc: ycomm_sendbuf, ycomm_recvbuf)
#endif
      ycomm_send_capacity = max(1_C_INT, send_elems)
      ycomm_recv_capacity = max(1_C_INT, recv_elems)
    end subroutine ensure_ycomm_buffers

    subroutine yslab_transpose_to_full(field, slab, ny, nz, nlines, nlines_z, include_physical_ghosts)
      implicit none
      integer(C_INT), intent(in) :: ny, nz, nlines, nlines_z
      complex(C_DOUBLE_COMPLEX), intent(in) :: field(ny0 - 2:nyN + 2, -nz:nz, nx0:nxN)
      complex(C_DOUBLE_COMPLEX), intent(inout) :: slab(-1:, :)
      logical, intent(in) :: include_physical_ghosts
      integer(C_INT) :: dest, src, first_line, line_count
      integer(C_INT) :: y_first, y_last, rows, local_rows, peer_rows, total_send, total_recv
      integer(C_INT) :: ilocal, iline, ix, iz, iy, p

      if (npy_grid == 1) then
        call roctxPush("yslab_to_full local_copy")
        call yslab_copy_to_full(field, slab, ny, nz, 1_C_INT, nlines, nlines_z)
        call roctxPop("yslab_to_full local_copy")
        return
      end if

      call roctxPush("yslab_to_full setup_counts")
      total_send = 0
      total_recv = 0
      YSLAB_RANGE_FROM_CACHE(ipy, ny, 0_C_INT, 0_C_INT, include_physical_ghosts, y_first, y_last)
      local_rows = y_last - y_first + 1
      do dest = 0, npy_grid - 1
        line_count = yslab_line_count_by_rank(dest)
        yslab_send_counts(dest + 1) = line_count*local_rows
        yslab_send_displs(dest + 1) = total_send
        total_send = total_send + yslab_send_counts(dest + 1)

        YSLAB_RANGE_FROM_CACHE(dest, ny, 0_C_INT, 0_C_INT, include_physical_ghosts, y_first, y_last)
        peer_rows = y_last - y_first + 1
        yslab_recv_counts(dest + 1) = yslab_owned_line_count*peer_rows
        yslab_recv_displs(dest + 1) = total_recv
        total_recv = total_recv + yslab_recv_counts(dest + 1)
      end do
      call roctxPop("yslab_to_full setup_counts")

      if (total_send > size(sendbuf, 1) .or. total_recv > size(recvbuf, 1)) then
        error stop "yslab_transpose_to_full: persistent transpose buffers too small"
      end if
      !$omp target update to(yslab_send_displs, yslab_recv_displs)

      YSLAB_RANGE_FROM_CACHE(ipy, ny, 0_C_INT, 0_C_INT, include_physical_ghosts, y_first, y_last)
      rows = y_last - y_first + 1
      call roctxPush("yslab_to_full pack")
      !$omp target teams distribute parallel do collapse(3) default(none) &
      !$omp shared(field, sendbuf, yslab_send_displs, nlines_z, rows, y_first, y_last, nlines, nz, nx0, npy_grid) &
      !$omp shared(yslab_first_line_by_rank, yslab_line_count_by_rank) &
      !$omp private(dest, ilocal, iy, first_line, line_count, iline, ix, iz, p)
      do dest = 0, npy_grid - 1
        do ilocal = 1, nlines
          do iy = y_first, y_last
            first_line = yslab_first_line_by_rank(dest)
            line_count = yslab_line_count_by_rank(dest)
            if (ilocal > line_count) cycle
            iline = first_line + ilocal - 1
            ix = (iline - 1)/nlines_z + nx0
            iz = mod(iline - 1, nlines_z) - nz
            p = yslab_send_displs(dest + 1) + (ilocal - 1)*rows + (iy - y_first + 1)
            sendbuf(p, 1) = field(iy, iz, ix)
          end do
        end do
      end do
      !$omp end target teams distribute parallel do
      call roctxPop("yslab_to_full pack")

      call roctxPush("MPI_Alltoallv yslab_to_full")
#ifndef HAVE_HIP
      !$omp target data use_device_addr(sendbuf, recvbuf)
#endif
      call MPI_Alltoallv(sendbuf(1:total_send, 1), yslab_send_counts, yslab_send_displs, MPI_DOUBLE_COMPLEX, &
                         recvbuf(1:total_recv, 1), yslab_recv_counts, yslab_recv_displs, MPI_DOUBLE_COMPLEX, MPI_COMM_Y, ierr)
#ifndef HAVE_HIP
      !$omp end target data
#endif
      call roctxPop("MPI_Alltoallv yslab_to_full")

      call roctxPush("yslab_to_full unpack")
      !$omp target teams distribute parallel do collapse(3) default(none) &
      !$omp shared(slab, recvbuf, yslab_recv_displs, yslab_owned_line_count, include_physical_ghosts, ny, npy_grid) &
      !$omp shared(yslab_active_first_y_by_rank) &
      !$omp private(src, ilocal, iy, y_first, y_last, rows, p)
      do src = 0, npy_grid - 1
        do ilocal = 1, yslab_owned_line_count
          do iy = -1, ny + 1
            YSLAB_RANGE_FROM_CACHE(src, ny, 0_C_INT, 0_C_INT, include_physical_ghosts, y_first, y_last)
            if (iy < y_first .or. iy > y_last) cycle
            rows = y_last - y_first + 1
            p = yslab_recv_displs(src + 1) + (ilocal - 1)*rows + (iy - y_first + 1)
            slab(iy, ilocal) = recvbuf(p, 1)
          end do
        end do
      end do
      !$omp end target teams distribute parallel do
      call roctxPop("yslab_to_full unpack")
    end subroutine yslab_transpose_to_full

    subroutine yslab_transpose_from_full(slab, field, ny, nz, nlines, nlines_z)
      implicit none
      integer(C_INT), intent(in) :: ny, nz, nlines, nlines_z
      complex(C_DOUBLE_COMPLEX), intent(in) :: slab(-1:, :)
      complex(C_DOUBLE_COMPLEX), intent(inout) :: field(ny0 - 2:nyN + 2, -nz:nz, nx0:nxN)
      integer(C_INT) :: dest, src, first_line, line_count
      integer(C_INT) :: y_first, y_last, rows, local_rows, peer_rows, total_send, total_recv
      integer(C_INT) :: ilocal, iline, ix, iz, iy, p

      if (npy_grid == 1) then
        call roctxPush("yslab_from_full local_copy")
        call yslab_copy_from_full(slab, field, ny, nz, 1_C_INT, nlines, nlines_z)
        call roctxPop("yslab_from_full local_copy")
        return
      end if

      call roctxPush("yslab_from_full setup_counts")
      total_send = 0
      total_recv = 0
      YSLAB_RANGE_FROM_CACHE(ipy, ny, 2_C_INT, 2_C_INT, .true., y_first, y_last)
      local_rows = y_last - y_first + 1
      do dest = 0, npy_grid - 1
        YSLAB_RANGE_FROM_CACHE(dest, ny, 2_C_INT, 2_C_INT, .true., y_first, y_last)
        peer_rows = y_last - y_first + 1
        yslab_send_counts(dest + 1) = yslab_owned_line_count*peer_rows
        yslab_send_displs(dest + 1) = total_send
        total_send = total_send + yslab_send_counts(dest + 1)

        line_count = yslab_line_count_by_rank(dest)
        yslab_recv_counts(dest + 1) = line_count*local_rows
        yslab_recv_displs(dest + 1) = total_recv
        total_recv = total_recv + yslab_recv_counts(dest + 1)
      end do
      call roctxPop("yslab_from_full setup_counts")

      if (total_send > size(sendbuf, 1) .or. total_recv > size(recvbuf, 1)) then
        error stop "yslab_transpose_from_full: persistent transpose buffers too small"
      end if
      !$omp target update to(yslab_send_displs, yslab_recv_displs)

      call roctxPush("yslab_from_full pack")
      !$omp target teams distribute parallel do collapse(3) default(none) &
      !$omp shared(slab, sendbuf, yslab_send_displs, yslab_owned_line_count, ny, npy_grid) &
      !$omp shared(yslab_active_first_y_by_rank) &
      !$omp private(dest, ilocal, iy, y_first, y_last, rows, p)
      do dest = 0, npy_grid - 1
        do ilocal = 1, yslab_owned_line_count
          do iy = -1, ny + 1
            YSLAB_RANGE_FROM_CACHE(dest, ny, 2_C_INT, 2_C_INT, .true., y_first, y_last)
            if (iy < y_first .or. iy > y_last) cycle
            rows = y_last - y_first + 1
            p = yslab_send_displs(dest + 1) + (ilocal - 1)*rows + (iy - y_first + 1)
            sendbuf(p, 1) = slab(iy, ilocal)
          end do
        end do
      end do
      !$omp end target teams distribute parallel do
      call roctxPop("yslab_from_full pack")

      call roctxPush("MPI_Alltoallv yslab_from_full")
#ifndef HAVE_HIP
      !$omp target data use_device_addr(sendbuf, recvbuf)
#endif
      call MPI_Alltoallv(sendbuf(1:total_send, 1), yslab_send_counts, yslab_send_displs, MPI_DOUBLE_COMPLEX, &
                         recvbuf(1:total_recv, 1), yslab_recv_counts, yslab_recv_displs, MPI_DOUBLE_COMPLEX, MPI_COMM_Y, ierr)
#ifndef HAVE_HIP
      !$omp end target data
#endif
      call roctxPop("MPI_Alltoallv yslab_from_full")

      YSLAB_RANGE_FROM_CACHE(ipy, ny, 2_C_INT, 2_C_INT, .true., y_first, y_last)
      rows = y_last - y_first + 1
      call roctxPush("yslab_from_full unpack")
      !$omp target teams distribute parallel do collapse(3) default(none) &
      !$omp shared(field, recvbuf, yslab_recv_displs, nlines_z, rows, y_first, y_last, nz, nx0, nlines, npy_grid) &
      !$omp shared(yslab_first_line_by_rank, yslab_line_count_by_rank) &
      !$omp private(src, ilocal, iy, first_line, line_count, iline, ix, iz, p)
      do src = 0, npy_grid - 1
        do ilocal = 1, nlines
          do iy = y_first, y_last
            first_line = yslab_first_line_by_rank(src)
            line_count = yslab_line_count_by_rank(src)
            if (ilocal > line_count) cycle
            iline = first_line + ilocal - 1
            ix = (iline - 1)/nlines_z + nx0
            iz = mod(iline - 1, nlines_z) - nz
            p = yslab_recv_displs(src + 1) + (ilocal - 1)*rows + (iy - y_first + 1)
            field(iy, iz, ix) = recvbuf(p, 1)
          end do
        end do
      end do
      !$omp end target teams distribute parallel do
      call roctxPop("yslab_from_full unpack")
    end subroutine yslab_transpose_from_full

    subroutine yslab_copy_to_full(field, slab, ny, nz, first_line, line_count, nlines_z)
      implicit none
      integer(C_INT), intent(in) :: ny, nz, first_line, line_count, nlines_z
      complex(C_DOUBLE_COMPLEX), intent(in) :: field(ny0 - 2:nyN + 2, -nz:nz, nx0:nxN)
      complex(C_DOUBLE_COMPLEX), intent(inout) :: slab(-1:, :)
      integer(C_INT) :: ilocal, iline, ix, iz, iy

      !$omp target teams distribute parallel do collapse(2) default(none) &
      !$omp shared(field, slab, first_line, line_count, nlines_z, nz, nx0, ny) &
      !$omp private(ilocal, iline, ix, iz, iy)
      do ilocal = 1, line_count
        do iy = -1, ny + 1
          iline = first_line + ilocal - 1
          ix = (iline - 1)/nlines_z + nx0
          iz = mod(iline - 1, nlines_z) - nz
          slab(iy, ilocal) = field(iy, iz, ix)
        end do
      end do
      !$omp end target teams distribute parallel do
    end subroutine yslab_copy_to_full

    subroutine yslab_copy_from_full(slab, field, ny, nz, first_line, line_count, nlines_z)
      implicit none
      integer(C_INT), intent(in) :: ny, nz, first_line, line_count, nlines_z
      complex(C_DOUBLE_COMPLEX), intent(in) :: slab(-1:, :)
      complex(C_DOUBLE_COMPLEX), intent(inout) :: field(ny0 - 2:nyN + 2, -nz:nz, nx0:nxN)
      integer(C_INT) :: ilocal, iline, ix, iz, iy

      !$omp target teams distribute parallel do collapse(2) default(none) &
      !$omp shared(slab, field, first_line, line_count, nlines_z, nz, nx0, ny) &
      !$omp private(ilocal, iline, ix, iz, iy)
      do ilocal = 1, line_count
        do iy = -1, ny + 1
          iline = first_line + ilocal - 1
          ix = (iline - 1)/nlines_z + nx0
          iz = mod(iline - 1, nlines_z) - nz
          field(iy, iz, ix) = slab(iy, ilocal)
        end do
      end do
      !$omp end target teams distribute parallel do
    end subroutine yslab_copy_from_full

    ! The six xz pack/repack kernels below move the same data between two
    ! pencil layouts: the z-pencil Vz(iz, ix, iy) owns every z line for a
    ! slice of x, the x-pencil Vx(ix, iz, iy) owns every x line for a slice
    ! of z.  When this rank already owns all of z the move is a plain
    ! in-memory transpose (repack_*_local); otherwise it goes through the
    ! alltoall buffer, npxz blocks of sendcount, one per peer.
    !
    ! Two rules hold across all six, and breaking either is silent:
    !
    ! * The innermost loop is the index the *read* runs contiguously in --
    !   iz where the source is a z-pencil or a zTOx buffer, ix where it is an
    !   x-pencil or an xTOz buffer.  Each buffer's in-block layout was chosen
    !   to match the pencil it is packed from, which is why pack_* is the
    !   fully coalesced kernel of its pair and unpack_* pays the stride on
    !   its write -- a transpose has to pay it on one side.  Note this is the
    !   source's fastest index, not the destination's: repack_zTOx_local
    !   writes Vx(ix, ...) and still runs iz innermost.  Reordering a nest
    !   here is a device performance change that no correctness test sees.
    ! * pack_zTOx and unpack_zTOx must spell p identically, and so must
    !   pack_xTOz and unpack_xTOz.  The alltoall permutes whole blocks
    !   between ranks, so a formula that drifts between the two halves of a
    !   pair scrambles the field rather than failing.
    !
    ! They stay written out.  Everything that differs -- the nest order, both
    ! subscript triples, which array carries the rank offset (pack_* on the
    ! source pencil, unpack_* on the destination one) -- is exactly what a
    ! shared body would have to take as text, so the macro's arguments would
    ! *be* the kernel.  Worse for the two rules above: the nest order would
    ! still be spelled per site, and comparing two argument lists is harder
    ! than comparing two formulas, so drift would get less visible, not more.
    SUBROUTINE repack_zTOx_local(Vz, Vx)
      use iso_c_binding, only: C_INT, C_SIZE_T, C_DOUBLE_COMPLEX
      implicit none
      complex(fk), intent(in) :: Vz(1:, 1:, :)
      complex(fk), intent(out) :: Vx(1:, 1:, :)
      integer(C_INT) :: iy, ix, iz, ixb, izb, ixi, izi
      integer(C_INT) :: ny_batch
      ! 4 (z) x 16 (x) tiles per wavefront, z fastest: each instruction reads
      ! full z-lines of Vz and writes full x-lines of Vx (2x faster than z-only).
      integer(C_INT), parameter :: TZ = 4, TX = 16
      ny_batch = size(Vz, 3)
      !$omp target teams distribute parallel do collapse(5) default(none) &
      !$omp shared(Vz, Vx) shared(ny_batch, nxB, nzd) private(iy, ix, iz, ixb, izb, ixi, izi)
      do iy = 1, ny_batch
        do ixb = 0, (nxB - 1)/TX
          do izb = 0, (nzd - 1)/TZ
            do ixi = 0, TX - 1
              do izi = 0, TZ - 1
                iz = izb*TZ + izi + 1
                ix = ixb*TX + ixi + 1
                if (iz > nzd .or. ix > nxB) cycle
                Vx(ix, iz, iy) = Vz(iz, ix, iy)
              end do
            end do
          end do
        end do
      end do
    END SUBROUTINE repack_zTOx_local

    SUBROUTINE repack_xTOz_local(Vx, Vz)
      use iso_c_binding, only: C_INT, C_SIZE_T, C_DOUBLE_COMPLEX
      implicit none
      complex(fk), intent(in) :: Vx(1:, 1:, :)
      complex(fk), intent(out) :: Vz(1:, 1:, :)
      integer(C_INT) :: iy, ix, iz, ixb, izb, ixi, izi
      integer(C_INT) :: ny_batch
      ! 8 x 8 (z, x) tiles per wavefront, x fastest: full x-lines of Vx are read
      ! and full z-lines of Vz written per instruction (2.5x faster than x-only).
      integer(C_INT), parameter :: T = 8
      ny_batch = size(Vx, 3)
      !$omp target teams distribute parallel do collapse(5) default(none) &
      !$omp shared(Vx, Vz) shared(ny_batch, nxB, nzd) private(iy, ix, iz, ixb, izb, ixi, izi)
      do iy = 1, ny_batch
        do izb = 0, (nzd - 1)/T
          do ixb = 0, (nxB - 1)/T
            do izi = 0, T - 1
              do ixi = 0, T - 1
                iz = izb*T + izi + 1
                ix = ixb*T + ixi + 1
                if (iz > nzd .or. ix > nxB) cycle
                Vz(iz, ix, iy) = Vx(ix, iz, iy)
              end do
            end do
          end do
        end do
      end do
    END SUBROUTINE repack_xTOz_local

    SUBROUTINE pack_zTOx(Vz, send)
      use iso_c_binding, only: C_INT, C_SIZE_T, C_DOUBLE_COMPLEX
      implicit none
      complex(fk), intent(in)  :: Vz(1:, 1:, :)
      complex(fk), intent(out) :: send(:)
      integer(C_SIZE_T) :: iy, ix, iz, dest, p
      integer(C_INT) :: ny_batch

      ny_batch = size(Vz, 3)
      !$omp target teams distribute parallel do collapse(4) default(none) &
      !$omp shared(Vz, send) shared(ny_batch, nxB, nzB, npxz, sendcount_t) private(iy, ix, iz, dest, p)
      do dest = 0, npxz - 1
        do iy = 1, ny_batch
          do ix = 1, nxB
            do iz = 1, nzB
              p = dest*sendcount_t + iz + (nzB*(ix - 1)) + (nzB*nxB*(iy - 1))
              send(p) = Vz(dest*nzB + iz, ix, iy)
            end do
          end do
        end do
      end do

    END SUBROUTINE pack_zTOx

    SUBROUTINE unpack_zTOx(recv, Vx)
      use iso_c_binding, only: C_INT, C_SIZE_T, C_DOUBLE_COMPLEX
      implicit none
      complex(fk), intent(in)  :: recv(:)
      complex(fk), intent(out) :: Vx(1:, 1:, :)
      integer(C_SIZE_T) :: p
      integer(C_INT) :: iy, ix, iz, src, ixb, izb, ixi, izi
      integer(C_INT) :: ny_batch
      ! Tiled like repack_zTOx_local (4 z x 16 x per wavefront, z fastest):
      ! the read runs along z in recv, the write along x in Vx.
      integer(C_INT), parameter :: TZ = 4, TX = 16

      ny_batch = size(Vx, 3)
      !$omp target teams distribute parallel do collapse(6) default(none) &
      !$omp shared(Vx, recv) shared(ny_batch, nxB, nzB, npxz, sendcount_t) &
      !$omp private(iy, ix, iz, src, p, ixb, izb, ixi, izi)
      do src = 0, npxz - 1
        do iy = 1, ny_batch
          do ixb = 0, (nxB - 1)/TX
            do izb = 0, (nzB - 1)/TZ
              do ixi = 0, TX - 1
                do izi = 0, TZ - 1
                  iz = izb*TZ + izi + 1
                  ix = ixb*TX + ixi + 1
                  if (iz > nzB .or. ix > nxB) cycle
                  p = int(src, C_SIZE_T)*sendcount_t + iz + (int(nzB, C_SIZE_T)*(ix - 1)) &
                      + (int(nzB, C_SIZE_T)*nxB*(iy - 1))
                  Vx(ix + src*nxB, iz, iy) = recv(p)
                end do
              end do
            end do
          end do
        end do
      end do
    END SUBROUTINE unpack_zTOx

    SUBROUTINE pack_xTOz(Vx, send)
      use iso_c_binding, only: C_INT, C_SIZE_T, C_DOUBLE_COMPLEX
      implicit none
      complex(fk), intent(in)  :: Vx(1:, 1:, :)
      complex(fk), intent(out) :: send(:)
      integer(C_SIZE_T) :: iy, ix, iz, dest, p
      integer(C_INT) :: ny_batch

      ny_batch = size(Vx, 3)
      !$omp target teams distribute parallel do collapse(4) default(none) &
      !$omp shared(Vx, send) shared(ny_batch, nxB, nzB, npxz, sendcount_t) private(iy, ix, iz, dest, p)
      do dest = 0, npxz - 1
        do iy = 1, ny_batch
          do iz = 1, nzB
            do ix = 1, nxB
              p = dest*sendcount_t + ix + (nxB*(iz - 1)) + (nxB*nzB*(iy - 1))
              send(p) = Vx(dest*nxB + ix, iz, iy)
            end do
          end do
        end do
      end do
    END SUBROUTINE pack_xTOz

    SUBROUTINE unpack_xTOz(recv, Vz)
      use iso_c_binding, only: C_INT, C_SIZE_T, C_DOUBLE_COMPLEX
      implicit none
      complex(fk), intent(in)  :: recv(:)
      complex(fk), intent(out) :: Vz(1:, 1:, :)
      integer(C_SIZE_T) :: p
      integer(C_INT) :: iy, ix, iz, src, ixb, izb, ixi, izi
      integer(C_INT) :: ny_batch
      ! Tiled like repack_xTOz_local (8 x 8 per wavefront, x fastest): the
      ! read runs along x in recv, the write along z in Vz.
      integer(C_INT), parameter :: T = 8

      ny_batch = size(Vz, 3)
      !$omp target teams distribute parallel do collapse(6) default(none) &
      !$omp shared(Vz, recv) shared(ny_batch, nxB, nzB, npxz, sendcount_t) &
      !$omp private(iy, ix, iz, src, p, ixb, izb, ixi, izi)
      do src = 0, npxz - 1
        do iy = 1, ny_batch
          do izb = 0, (nzB - 1)/T
            do ixb = 0, (nxB - 1)/T
              do izi = 0, T - 1
                do ixi = 0, T - 1
                  iz = izb*T + izi + 1
                  ix = ixb*T + ixi + 1
                  if (iz > nzB .or. ix > nxB) cycle
                  p = int(src, C_SIZE_T)*sendcount_t + ix + (int(nxB, C_SIZE_T)*(iz - 1)) &
                      + (int(nxB, C_SIZE_T)*nzB*(iy - 1))
                  Vz(iz + src*nzB, ix, iy) = recv(p)
                end do
              end do
            end do
          end do
        end do
      end do
    END SUBROUTINE unpack_xTOz

    ! With `slot` the NCCL backend only enqueues the exchange (MPI: always
    ! nonblocking here); alltoall_wait(request, slot) completes it.
    SUBROUTINE alltoall(send, recv, request, label, slot)
      IMPLICIT NONE
      complex(C_DOUBLE_COMPLEX), intent(out), target :: recv(:)
      complex(C_DOUBLE_COMPLEX), intent(in), target  :: send(:)
      type(MPI_Request), intent(inout) :: request
      character(len=*), intent(in), optional :: label
      integer(C_INT), intent(in), optional :: slot
      character(len=96) :: range_name

      range_name = "channel_comm_alltoall fft_transpose"
      if (present(label)) range_name = "channel_comm_alltoall "//trim(label)
      call roctxPush(range_name)
      call channel_comm_cache_reserve(xcomm_nccl_contexts, npxz)
      call channel_comm_alltoall_complex(send, recv, xz_a2a_count, MPI_COMM_X, xcomm_nccl_contexts%by_size(npxz), &
                                         request, slot, xz=.true.)
      call roctxPop(range_name)

    END SUBROUTINE alltoall

    SUBROUTINE alltoall_wait(request, slot)
      IMPLICIT NONE
      type(MPI_Request), intent(inout) :: request
      integer(C_INT), intent(in) :: slot

      call channel_comm_cache_reserve(xcomm_nccl_contexts, npxz)
      call channel_comm_alltoall_wait(xcomm_nccl_contexts%by_size(npxz), request, slot)
    END SUBROUTINE alltoall_wait

    ! The blocking form of the xz transpose: pack, post, wait, unpack -- or,
    ! when this rank already owns every z line, just repack in place and touch
    ! no buffer at all.  `label` names the caller in the profiler ranges.
    !
    ! transform_to_physical and transform_back_and_build_rhs do not use these:
    ! they have a whole component to work on while the alltoall flies, so they
    ! post it and wait later, and the four steps have to stay apart.  These are
    ! for the callers that transform one field and have nothing to overlap.
    SUBROUTINE transpose_zTOx(Vz, Vx, label)
      IMPLICIT NONE
      complex(fk), intent(in) :: Vz(1:, 1:, :)
      complex(fk), intent(out) :: Vx(1:, 1:, :)
      character(len=*), intent(in) :: label
      type(MPI_Request) :: request
      type(MPI_Status) :: status

      if (fft_transpose_is_local) then
        call repack_zTOx_local(Vz, Vx)
      else
        call pack_zTOx(Vz, sendbuf_t(:, 1))
        call alltoall(sendbuf(:, 1), recvbuf(:, 1), request, "zTOx "//label)
        call roctxPush("MPI_Wait zTOx "//label)
        call MPI_Wait(request, status, ierr)
        call roctxPop("MPI_Wait zTOx "//label)
        call unpack_zTOx(recvbuf_t(:, 1), Vx)
      end if
    END SUBROUTINE transpose_zTOx

    SUBROUTINE transpose_xTOz(Vx, Vz, label)
      IMPLICIT NONE
      complex(fk), intent(in) :: Vx(1:, 1:, :)
      complex(fk), intent(out) :: Vz(1:, 1:, :)
      character(len=*), intent(in) :: label
      type(MPI_Request) :: request
      type(MPI_Status) :: status

      if (fft_transpose_is_local) then
        call repack_xTOz_local(Vx, Vz)
      else
        call pack_xTOz(Vx, sendbuf_t(:, 1))
        call alltoall(sendbuf(:, 1), recvbuf(:, 1), request, "xTOz "//label)
        call roctxPush("MPI_Wait xTOz "//label)
        call MPI_Wait(request, status, ierr)
        call roctxPop("MPI_Wait xTOz "//label)
        call unpack_xTOz(recvbuf_t(:, 1), Vz)
      end if
    END SUBROUTINE transpose_xTOz

    subroutine finalize_xcomm_nccl_contexts()
      implicit none

      call channel_comm_cache_finalize(xcomm_nccl_contexts)
    end subroutine finalize_xcomm_nccl_contexts

    SUBROUTINE gather_full_y_line(ny, local_line, full_line)
      IMPLICIT NONE
      integer(C_INT), intent(in) :: ny
      complex(C_DOUBLE_COMPLEX), intent(in) :: local_line(ny0 - 2:nyN + 2)
      complex(C_DOUBLE_COMPLEX), intent(out) :: full_line(-1:ny + 1)

      complex(C_DOUBLE_COMPLEX) :: send_line(-1:ny + 1)
      integer(C_INT) :: send_start, send_end

      send_start = ny0
      send_end = nyN

      if (ipy == 0) send_start = -1
      if (ipy == npy_grid - 1) send_end = ny + 1

      send_line = (0.0d0, 0.0d0)

      send_line(send_start:send_end) = local_line(send_start:send_end)

      call roctxPush("MPI_Allreduce gather_full_y_line")
      call MPI_Allreduce(send_line, full_line, ny + 3, MPI_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_Y, ierr)
      call roctxPop("MPI_Allreduce gather_full_y_line")
    END SUBROUTINE gather_full_y_line

    SUBROUTINE allgather_y_device_complex_rows(send_rows, recv_rows, nrows, ncols, marker)
      complex(C_DOUBLE_COMPLEX), intent(inout) :: send_rows(:, :)
      complex(C_DOUBLE_COMPLEX), intent(inout) :: recv_rows(:, :, :)
      integer(C_INT), intent(in) :: nrows, ncols
      character(len=*), intent(in) :: marker
      integer(C_INT) :: send_elems, recv_elems, src, dst_col, irow, icol

      send_elems = nrows*ncols
      recv_elems = send_elems*npy_grid
      call ensure_ycomm_buffers(send_elems, recv_elems)
      !$omp target teams distribute parallel do collapse(2) default(none) &
      !$omp shared(send_rows, ycomm_sendbuf, nrows, ncols) private(irow, icol)
      do icol = 1, ncols
        do irow = 1, nrows
          ycomm_sendbuf(irow + (icol - 1)*nrows) = send_rows(irow, icol)
        end do
      end do
      !$omp end target teams distribute parallel do
      call roctxPush(marker)
#ifndef HAVE_HIP
      !$omp target data use_device_addr(ycomm_sendbuf, ycomm_recvbuf)
#endif
      call MPI_Allgather(ycomm_sendbuf(1:send_elems), send_elems, MPI_DOUBLE_COMPLEX, &
                         ycomm_recvbuf(1:recv_elems), send_elems, MPI_DOUBLE_COMPLEX, MPI_COMM_Y, ierr)
#ifndef HAVE_HIP
      !$omp end target data
#endif
      call roctxPop(marker)
      !$omp target teams distribute parallel do collapse(3) default(none) &
      !$omp shared(recv_rows, ycomm_recvbuf, nrows, ncols, npy_grid, send_elems) private(src, dst_col, irow)
      do src = 1, npy_grid
        do dst_col = 1, ncols
          do irow = 1, nrows
            recv_rows(irow, dst_col, src) = ycomm_recvbuf(irow + (dst_col - 1)*nrows + (src - 1)*send_elems)
          end do
        end do
      end do
      !$omp end target teams distribute parallel do
    END SUBROUTINE allgather_y_device_complex_rows

    !------- Divide the problem in pencils ---------!
    !-----------------------------------------------!
    ! y_first_rows (optional): the first interior row of each y rank,
    ! y_first_rows(0:npy) with y_first_rows(npy) = ny, instead of the default split.
    SUBROUTINE init_MPI(nxpp, nz, ny, nzd, nPhi, overlapping, npy_requested, suppress_verbose, y_first_rows)
      integer(C_INT), intent(in)  :: nxpp, nz, ny, nzd, nPhi, npy_requested
      logical, intent(in) :: overlapping
      logical, optional, intent(in) :: suppress_verbose
      integer(C_INT), optional, intent(in) :: y_first_rows(0:)
      integer, parameter :: ndims = 4
      integer :: i, color, key
      integer :: array_of_sizes(ndims), array_of_subsizes(ndims), array_of_starts(ndims), ierror
      integer(C_INT) :: miny_local, maxy_local
      integer(c_size_t) :: sendsize, recvsize, xcomm_size
      logical :: quiet_verbose
      if (mpi_transpose_initialized) call free_MPI()
      quiet_verbose = .false.
      if (present(suppress_verbose)) quiet_verbose = suppress_verbose
      ! Define which process write on screen
      has_terminal = (iproc == 0)
      npy_grid = npy_requested
      if (npy_grid < 1) then
        if (has_terminal) print *, "Error: npy must be >= 1."
        call MPI_Abort(MPI_COMM_WORLD, 1, ierror)
      end if
      if (mod(nproc, npy_grid) /= 0) then
        if (has_terminal) then
          print *, "Error: nproc must be divisible by npy."
          print *, "       Received nproc=", nproc, " npy=", npy_grid
        end if
        call MPI_Abort(MPI_COMM_WORLD, 1, ierror)
      end if
      npxz = nproc/npy_grid
      ipy = iproc/npxz
      ipxz = mod(iproc, npxz)

      color = ipy
      key = ipxz
      call MPI_Comm_split(MPI_COMM_WORLD, color, key, MPI_COMM_X, ierr)
      color = ipxz
      key = ipy
      call MPI_Comm_split(MPI_COMM_WORLD, color, key, MPI_COMM_Y, ierr)
      ! Calculate domain division in wall-normal direction.
      ! ny0:nyN are the only persistent y-partition variables.
      if (present(y_first_rows)) then
        ny0 = y_first_rows(ipy)
        nyN = y_first_rows(ipy + 1) - 1
      else
        ny0 = y_split_first(ipy, ny, npy_grid)
        nyN = y_split_first(ipy + 1, ny, npy_grid) - 1
      end if

      ! Local write extent, including physical ghost rows only on the end ranks.
      miny_local = ny0
      maxy_local = nyN
      if (ipy == 0) miny_local = ny0 - 2
      if (ipy == npy_grid - 1) maxy_local = nyN + 2
      if (npy_grid == 1) then
        miny_local = ny0 - 2
        maxy_local = nyN + 2
      end if

      ! Calculate domain division
      nx0 = ipxz*(nxpp)/npxz
      nxN = (ipxz + 1)*(nxpp)/npxz - 1
      nxB = nxN - nx0 + 1
      nz0 = ipxz*nzd/npxz
      nzN = (ipxz + 1)*nzd/npxz - 1
      nzB = nzN - nz0 + 1
      call setup_y_decomposition(ny, 2*nz + 1, nxB, y_first_rows)
      has_average = (nx0 == 0)
      !$omp target update to(npy_grid, npxz, ipy, ipxz, nx0, nxN, nxB, nz0, nzN, nzB, ny0, nyN)
      fft_transpose_is_local = (nzB == nzd)
#ifdef mpiverbose
      if (.not. quiet_verbose) then
        DO i = 0, nproc - 1
         IF (iproc==i) WRITE(*,*) "iproc=",iproc," ipxz=",ipxz," ipy=",ipy," nx0=",nx0," nxN=",nxN," nxB=",nxB, "nz0=",nz0," nzN=",nzN," nzB=",nzB, "ny0=", ny0, "nyN=", nyN
          CALL MPI_Barrier(MPI_COMM_WORLD)
        END DO
        FLUSH (output_unit)
      end if
#endif
      ! The pairwise all-to-all transpose uses one shared sendcount for every rank,
      ! so both decomposed dimensions must divide evenly across MPI ranks.
      if (mod(nxpp, npxz) /= 0 .or. mod(nzd, npxz) /= 0) then
        if (has_terminal) then
          print *, "Error: FFT transpose requires npxz to divide both nx+1 and nzd."
          print *, "       Received nx+1=", nxpp, " nzd=", nzd, " npxz=", npxz, " npy=", npy_grid
          print *, "       This run would create uneven transpose counts and can fail in MPI_Ialltoall."
        end if
        CALL MPI_Abort(MPI_COMM_WORLD, 1, ierror)
      end if
      if (int(npxz, 8)*int(nxB, 8)*int(nzB, 8)*int(nyN - ny0 + 5, 8) > huge(0_C_INT)) then
        if (has_terminal) then
          print *, "Error: problem too large for MPI transpose (integer overflow). Try to increase the number of processes."
        end if
        CALL MPI_Abort(MPI_COMM_WORLD, 1, ierror)
      end if
      sendcount = nxB*nzB*(nyN - ny0 + 5)
      !$omp target update to(sendcount)
      ! fk elements per 16-byte unit: 1 (double) or 2 (single)
      sendcount_t = sendcount
      if (mod(sendcount_t, 16/(2*fk)) /= 0) sendcount_t = sendcount_t + 16/(2*fk) - mod(sendcount_t, 16/(2*fk))
      xz_a2a_count = sendcount_t/(16/(2*fk))
      !$omp target update to(sendcount_t)
      if (fft_transpose_is_local) then
        xcomm_size = 1_c_size_t
      else
        xcomm_size = int(npxz, c_size_t)*int(sendcount, c_size_t)
      end if
      sendsize = xcomm_size
      recvsize = xcomm_size

      ! Allocate buffers for transposes*int(16, c_size_t)
#if defined(HAVE_HIP)
      ! On HIP with HSA_XNACK=1, the use_device_ptr statements around the MPI calls are ignored.
      ! Hence, MPI does a CPU mpi copy! So we need to allocate it explicity on the device.
      xcomm_sendptr = omp_target_alloc(sendsize*int(16*merge(2, 1, overlapping), c_size_t), omp_get_default_device())
      xcomm_recvptr = omp_target_alloc(recvsize*int(16*merge(2, 1, overlapping), c_size_t), omp_get_default_device())
      call c_f_pointer(xcomm_sendptr, sendbuf, [sendsize, int(merge(2, 1, overlapping), c_size_t)])
      call c_f_pointer(xcomm_recvptr, recvbuf, [recvsize, int(merge(2, 1, overlapping), c_size_t)])
#else
      ALLOCATE (sendbuf(sendsize, merge(2, 1, overlapping))); sendbuf = 0
      ALLOCATE (recvbuf(recvsize, merge(2, 1, overlapping))); recvbuf = 0
      !$omp target enter data map(alloc: sendbuf, recvbuf)
#endif
      ! FFT-precision views of the same buffers (see sendbuf_t); the npxz blocks of sendcount_t elements fit in
      ! a column (sendcount_t*2*fk <= sendcount*16 bytes per block):
      if (.not. fft_transpose_is_local .and. int(npxz, c_size_t)*int(sendcount_t, c_size_t) > &
          sendsize*int(16/(2*fk), c_size_t)) error stop "init_MPI: xz transpose view larger than its buffer"
      call c_f_pointer(c_loc(sendbuf), sendbuf_t, [sendsize*int(16/(2*fk), c_size_t), int(merge(2, 1, overlapping), c_size_t)])
      call c_f_pointer(c_loc(recvbuf), recvbuf_t, [recvsize*int(16/(2*fk), c_size_t), int(merge(2, 1, overlapping), c_size_t)])

      ! For READING VELOCITY, SETTING VIEW: datatype that maps velocity on disk to memory (it differs from writing: halo cells are read twice!)
    CALL MPI_Type_create_subarray(ndims, [ny+3, 2*nz+1, nxpp, 3+nPhi], [nyN-ny0+5, 2*nz+1, nxB, 3+nPhi], [ny0-1,0,nx0,0], MPI_ORDER_FORTRAN, MPI_DOUBLE_COMPLEX, vel_read_type, ierror)
      CALL MPI_Type_commit(vel_read_type, ierror)
      ! For READING VELOCITY, datatype in memory (avoids overflow) - NOTICE THAT THIS ARRAY IS FULL (NOT REALLY SUBARRAY)
    CALL MPI_Type_create_subarray(ndims, [nyN-ny0+5, 2*nz+1, nxB, 3+nPhi], [nyN-ny0+5, 2*nz+1, nxB, 3+nPhi], [0,0,0,0], MPI_ORDER_FORTRAN, MPI_DOUBLE_COMPLEX, vel_field_type, ierror)
      CALL MPI_Type_commit(vel_field_type, ierror)
      ! For WRITING VELOCITY, SETTING VIEW: datatype to map distributed velocity array to file
      array_of_sizes = [ny + 3, 2*nz + 1, nxpp, 3 + nPhi] ! size along each dimension of the WHOLE array ON DISK
      array_of_subsizes = [maxy_local - miny_local + 1, 2*nz + 1, nxB, 3 + nPhi] ! size of the PORTION of array TO BE WRITTEN BY EACH PROCESS
      array_of_starts = [miny_local + 1, 0, nx0, 0] ! starting position of each component; !!! IT'S ZERO BASED !!!
    CALL MPI_Type_create_subarray(ndims, array_of_sizes, array_of_subsizes, array_of_starts, MPI_ORDER_FORTRAN, MPI_DOUBLE_COMPLEX, writeview_type, ierror)
      CALL MPI_Type_commit(writeview_type, ierror)
      ! For WRITING VELOCITY, SKIPPING HALO CELLS: datatype with holes to skip halo cells and select only data to be written
      array_of_sizes = [(nyN + 2) - (ny0 - 2) + 1, 2*nz + 1, nxB, 3 + nPhi] ! size along each dimension of the array IN MEMORY owned by each process
      array_of_subsizes = [maxy_local - miny_local + 1, 2*nz + 1, nxB, 3 + nPhi] ! size of the PORTION of array TO BE WRITTEN BY EACH PROCESS
      array_of_starts = [miny_local - (ny0 - 2), 0, 0, 0] ! starting position of each component; !!! IT'S ZERO BASED AND WRT TO ARRAY IN MEMORY !!!
    CALL MPI_Type_create_subarray(ndims, array_of_sizes, array_of_subsizes, array_of_starts, MPI_ORDER_FORTRAN, MPI_DOUBLE_COMPLEX, owned2write_type, ierror)
      CALL MPI_Type_commit(owned2write_type, ierror)
      mpi_transpose_initialized = .true.
    END SUBROUTINE init_MPI

    subroutine free_MPI()
      implicit none
      integer :: ierror

      if (.not. mpi_transpose_initialized) return

#if defined(HAVE_HIP)
      if (c_associated(xcomm_sendptr)) call omp_target_free(xcomm_sendptr, omp_get_default_device())
      if (c_associated(xcomm_recvptr)) call omp_target_free(xcomm_recvptr, omp_get_default_device())
      xcomm_sendptr = c_null_ptr
      xcomm_recvptr = c_null_ptr
#else
      if (allocated(sendbuf)) then
        !$omp target exit data map(delete: sendbuf, recvbuf)
        deallocate (sendbuf, recvbuf)
      end if
#endif

      nullify (sendbuf_t, recvbuf_t)
      if (allocated(yslab_workspace)) call release_yslab_scratch()
      if (allocated(yslab_first_line_by_rank)) then
        !$omp target exit data map(delete: yslab_first_line_by_rank, yslab_line_count_by_rank, &
        !$omp& yslab_active_first_y_by_rank, yslab_send_counts, yslab_recv_counts, &
        !$omp& yslab_send_displs, yslab_recv_displs)
        deallocate (yslab_first_line_by_rank, yslab_line_count_by_rank, yslab_active_first_y_by_rank, &
                    yslab_send_counts, yslab_recv_counts, yslab_send_displs, yslab_recv_displs)
      end if
#if defined(HAVE_HIP)
      if (c_associated(ycomm_sendptr)) call omp_target_free(ycomm_sendptr, omp_get_default_device())
      if (c_associated(ycomm_recvptr)) call omp_target_free(ycomm_recvptr, omp_get_default_device())
      ycomm_sendptr = c_null_ptr
      ycomm_recvptr = c_null_ptr
#else
      if (allocated(ycomm_sendbuf)) then
        !$omp target exit data map(delete: ycomm_sendbuf, ycomm_recvbuf)
        deallocate (ycomm_sendbuf, ycomm_recvbuf)
      end if
#endif
      ycomm_send_capacity = 0
      ycomm_recv_capacity = 0

      call finalize_xcomm_nccl_contexts()
      call MPI_Type_free(writeview_type, ierror)
      call MPI_Type_free(owned2write_type, ierror)
      call MPI_Type_free(vel_read_type, ierror)
      call MPI_Type_free(vel_field_type, ierror)
      call MPI_Comm_free(MPI_COMM_X, ierror)
      call MPI_Comm_free(MPI_COMM_Y, ierror)
      MPI_COMM_X = MPI_COMM_NULL
      MPI_COMM_Y = MPI_COMM_NULL
      mpi_transpose_initialized = .false.
    end subroutine free_MPI

  END MODULE mpi_transpose
