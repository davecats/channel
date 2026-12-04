#include "build_options.h"

! The implicit solve of one Runge-Kutta substep: per Fourier mode (ix, m), the
! coupled system for p, u, i*v, w on the rows iy0(m)..ny, a faithful port of
! Step1, applybc0, applybcn, LUdecompStep, LeftLUDivStep1/2 and Step2 of
! dns-pipe's primcylsync.cpl / parbmat.cpl, distributed over the y ranks
! (see below).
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
! Distributed in y: each rank holds the rows py_lo..py_hi of every line that
! reaches them (iy0(m) <= py_hi), plus the first node of the rank above (top =
! py_hi + 1; the wall node on the last rank).  The operations are those of the
! serial solve, in two sweeps along the chain of y ranks:
!   wall -> axis: assemble, close, factorise and reduce the own rows; the rank
!     above first sends, per line, its factorised first node (NV rows of the
!     band) and the reduced right-hand side there, and for lines whose axis
!     row iy0 is this rank's last row also the unfactorised equations and the
!     right-hand side of that node, which the axis closure needs;
!   axis -> wall: back substitution; the rank below sends the solution of its
!     last node.  The back substitution through the factorised first node of
!     the rank above gives the upper ghost row with exactly that rank's
!     arithmetic, and the message from below is the lower ghost row.  Only the
!     lines that start on the first row of the rank above (iy0 = py_hi + 1)
!     never reach this rank; their axis row, which the products of the ghost
!     plane need, comes in one more message.  V is then complete on
!     py_lo-1..py_hi+1.
! The lower band fills in only within the next node (the UL elimination takes
! its fill from the rows above), so one node per message is enough.
!
! One GPU thread per line (ix, m), each walking its rows in sequence.  The
! line is the fastest index of the band (LA), the unknowns (LX) and the message
! buffers' sources, so that neighbouring threads touch neighbouring words.  The
! real and imaginary parts of the right-hand side, which dns-pipe solves one
! after the other with the same real band, are one complex unknown here: the
! arithmetic per part is the same.  Messages are packed and unpacked on the
! device; MPI sends host copies.  V and prhs are used where they are: on the
! device when pipe_rhs has mapped them, by implicit mapping otherwise.
module pipe_linsolve

  use, intrinsic :: iso_c_binding
  use channel_grid
  use channel_state
  use pipe_grid
  use pipe_fields, only: prhs
  use mpi_f08
  use mpi_transpose, only: MPI_COMM_Y
  use env_options, only: env_int

  implicit none
  private

  public :: pipe_linsolve_run, pipe_linsolve_free, NV, BW, PP, PU, PV, PW
  public :: ucorrA, ucorrAbc, ucorr_row0, ucorr_top, ldiv_step1, ldiv_step2

  integer, parameter :: NV = 4, BW = 2*NV - 1
  integer, parameter :: PP = 0, PU = 1, PV = 2, PW = 3
  ! message slots: a node of the band (NV rows of 2*BW+1) and its unknowns
  ! (NV complex numbers as 2*NV reals)
  integer, parameter :: NODE = NV*(2*BW + 1), SLOT = NODE + 2*NV
  ! a factorised node travels as its lower halves only
  integer, parameter :: NODEL = NV*BW, SLOTL = NODEL + 2*NV

  ! The factorised system of the mean mode (ix = 0, m = 0) and the rows of its
  ! first interior node before factorisation, kept for the flow-rate correction.
  real(C_DOUBLE), allocatable, save :: ucorrA(:, :)
  ! its device copy, written by factorise_lines (a dummy when not needed)
  real(C_DOUBLE), allocatable, save :: ucw(:, :)
  real(C_DOUBLE), save :: ucorrAbc(0:NV - 1, -BW:BW)
  integer(C_INT), save :: ucorr_row0 = 0, ucorr_top = 0

  integer, parameter :: TAG_DOWN = 711, TAG_UP = 712, TAG_GHOST = 713

  ! The lines reaching this rank (iy0(m) <= py_hi), ix outer and m inner, their
  ! first own node ln0 = max(iy0, py_lo), and the offsets of their slots in
  ! the messages (-1: not in that message):
  !   off_dr  from the rank above, wall -> axis (each line; one more slot for
  !           the axis closure of lines with iy0 = py_hi)
  !   off_ds  to the rank below, wall -> axis (lines with iy0 <= py_lo - 1)
  !   off_ur  from the rank below, axis -> wall (lines with iy0 <= py_lo - 1)
  !   off_gs  to the rank below, the axis rows of lines with iy0 = py_lo
  ! The message to the rank above holds every line, 2*NV reals each; gix/giz
  ! list the lines with iy0 = py_hi + 1, whose axis row the rank above sends.
  logical, save :: have_layout = .false.
  integer(C_INT), save :: lay_lo = -1, lay_hi = -1, lay_nx0 = -1, lay_nxN = -1, lay_nz = -1, lay_ny = -1
  integer(C_INT), save :: nl = 0, ngr = 0, lmean = 0
  integer(C_INT), save :: n_dr = 0, n_ds = 0, n_ur = 0, n_us = 0, n_gs = 0, n_gr = 0
  integer(C_INT), allocatable, save :: lix(:), lm(:), ln0(:), off_dr(:), off_ds(:), off_ur(:), off_gs(:)
  integer(C_INT), allocatable, save :: gix(:), giz(:)
  ! Batches of lines (ranges of ix, the same on every y rank) for the two
  ! sweeps: a rank passes batch b on while its neighbour works on batch b + 1.
  ! bat_l(b) is the first line of batch b (bat_l(nbat) = nl + 1), bo_* the
  ! start of its part of each message.  CHANNEL_PIPE_SOLVE_BATCHES, default 1
  ! on one y rank and 8 otherwise.
  integer(C_INT), save :: nbat = 1
  integer(C_INT), allocatable, save :: bat_l(:), bo_dr(:), bo_ds(:), bo_ur(:), bo_us(:)
  ! LA(q, j, r, ib) and LX(q, r, ib) hold line l = CB*c + q of block c: the
  ! lanes of a wavefront are neighbouring words and walk contiguous memory
  ! row by row (with the line alone as fastest index, each row of a thread
  ! was a megabyte from the next and the kernels ran at TLB-miss speed).
  integer, parameter :: CB = 64
  real(C_DOUBLE), allocatable, save :: LA(:, :, :, :), LABC(:, :, :)
  complex(C_DOUBLE_COMPLEX), allocatable, save :: LX(:, :, :), LXBC(:, :)
  real(C_DOUBLE), allocatable, save :: b_dr(:), b_ds(:), b_ur(:), b_us(:), b_gs(:), b_gr(:)

contains

  subroutine make_layout()
    integer(C_INT) :: ix, iz, l, top, rhi, pos
    if (have_layout) then
      if (lay_lo == py_lo .and. lay_hi == py_hi .and. lay_nx0 == nx0 .and. lay_nxN == nxN .and. &
          lay_nz == nz .and. lay_ny == ny) return
      call free_layout()
    end if
    lay_lo = py_lo; lay_hi = py_hi; lay_nx0 = nx0; lay_nxN = nxN; lay_nz = nz; lay_ny = ny
    top = py_hi + 1
    rhi = NV*top + NV - 1
    nl = 0
    do ix = nx0, nxN
      do iz = -nz, nz
        if (iy0(iz) <= py_hi) nl = nl + 1
      end do
    end do
    allocate (lix(nl), lm(nl), ln0(nl), off_dr(nl), off_ds(nl), off_ur(nl), off_gs(nl))
    l = 0; lmean = 0
    do ix = nx0, nxN
      do iz = -nz, nz
        if (iy0(iz) > py_hi) cycle
        l = l + 1; lix(l) = ix; lm(l) = iz; ln0(l) = max(iy0(iz), py_lo)
        if (ix == 0 .and. iz == 0) lmean = l
      end do
    end do
    off_dr = -1; off_ds = -1; off_ur = -1; off_gs = -1
    n_dr = 0; n_ds = 0; n_ur = 0; n_us = 0; n_gs = 0; n_gr = 0
    if (.not. py_last) then
      do l = 1, nl
        off_dr(l) = n_dr
        n_dr = n_dr + SLOTL
        if (iy0(lm(l)) == py_hi) n_dr = n_dr + SLOT
      end do
      n_us = 2*NV*nl
    end if
    if (.not. py_first) then
      do l = 1, nl
        if (iy0(lm(l)) > py_lo - 1) cycle
        off_ds(l) = n_ds
        n_ds = n_ds + SLOTL
        if (iy0(lm(l)) == py_lo - 1) n_ds = n_ds + SLOT
        off_ur(l) = n_ur
        n_ur = n_ur + 2*NV
      end do
      do l = 1, nl
        if (iy0(lm(l)) /= py_lo) cycle
        off_gs(l) = n_gs
        n_gs = n_gs + 2*NV
      end do
    end if
    ngr = 0
    if (.not. py_last) then
      do ix = nx0, nxN
        do iz = -nz, nz
          if (iy0(iz) == top) ngr = ngr + 1
        end do
      end do
    end if
    allocate (gix(max(1, ngr)), giz(max(1, ngr)))
    pos = 0
    if (.not. py_last) then
      do ix = nx0, nxN
        do iz = -nz, nz
          if (iy0(iz) /= top) cycle
          pos = pos + 1; gix(pos) = ix; giz(pos) = iz
        end do
      end do
    end if
    n_gr = 2*NV*ngr
    call make_batches()
    allocate (LA(CB, -BW:-1, NV*py_lo:rhi, 0:(max(1, nl) - 1)/CB), LX(CB, NV*(py_lo - 1):rhi, 0:(max(1, nl) - 1)/CB))
    allocate (LABC(max(1, nl), 0:NV - 1, -BW:BW), LXBC(max(1, nl), 0:NV - 1))
    allocate (b_dr(max(1, n_dr)), b_ds(max(1, n_ds)), b_ur(max(1, n_ur)), b_us(max(1, n_us)))
    allocate (b_gs(max(1, n_gs)), b_gr(max(1, n_gr)))
    !$omp target enter data map(to: lix, lm, ln0, off_dr, off_ds, off_ur, off_gs, gix, giz, dc, d1n)
    !$omp target enter data map(alloc: LA, LX, LABC, LXBC, b_dr, b_ds, b_ur, b_us, b_gs, b_gr, ucorrAbc)
    if (lmean > 0 .and. abs(meanflowx) > 1.0d-10) then
      ucorr_row0 = NV*ln0(lmean); ucorr_top = top
      allocate (ucorrA(ucorr_row0:rhi, -BW:BW), ucw(ucorr_row0:rhi, -BW:BW))
      ucw = 0.0d0
    else
      allocate (ucw(1, 1))
    end if
    !$omp target enter data map(to: ucw)
    have_layout = .true.
  end subroutine make_layout

  subroutine make_batches()
    integer(C_INT) :: b, l, nxl, ixb, nxt_ds, nxt_ur, env_nb
    integer(C_INT), allocatable :: pre_ds(:), pre_ur(:)
    if (.not. env_int('CHANNEL_PIPE_SOLVE_BATCHES', env_nb)) env_nb = merge(1, 8, npy_grid == 1)
    nxl = nxN - nx0 + 1
    nbat = max(1, min(env_nb, nxl))
    allocate (bat_l(0:nbat), bo_dr(0:nbat), bo_ds(0:nbat), bo_ur(0:nbat), bo_us(0:nbat))
    allocate (pre_ds(nl + 1), pre_ur(nl + 1))
    nxt_ds = n_ds; nxt_ur = n_ur
    pre_ds(nl + 1) = n_ds; pre_ur(nl + 1) = n_ur
    do l = nl, 1, -1
      if (off_ds(l) >= 0) nxt_ds = off_ds(l)
      if (off_ur(l) >= 0) nxt_ur = off_ur(l)
      pre_ds(l) = nxt_ds; pre_ur(l) = nxt_ur
    end do
    do b = 0, nbat
      ixb = nx0 + (b*nxl)/nbat
      bat_l(b) = nl + 1
      do l = 1, nl
        if (lix(l) >= ixb) then
          bat_l(b) = l
          exit
        end if
      end do
      bo_ds(b) = pre_ds(bat_l(b)); bo_ur(b) = pre_ur(bat_l(b))
      bo_dr(b) = n_dr
      if (bat_l(b) <= nl .and. n_dr > 0) bo_dr(b) = off_dr(bat_l(b))
      bo_us(b) = merge(2*NV*(bat_l(b) - 1), 0, n_us > 0)
    end do
  end subroutine make_batches

  subroutine free_layout()
    if (.not. have_layout) return
    !$omp target exit data map(delete: lix, lm, ln0, off_dr, off_ds, off_ur, off_gs, gix, giz, dc, d1n)
    !$omp target exit data map(delete: LA, LX, LABC, LXBC, b_dr, b_ds, b_ur, b_us, b_gs, b_gr, ucorrAbc)
    !$omp target exit data map(delete: ucw)
    deallocate (ucw)
    if (allocated(ucorrA)) deallocate (ucorrA)
    deallocate (lix, lm, ln0, off_dr, off_ds, off_ur, off_gs, gix, giz)
    deallocate (bat_l, bo_dr, bo_ds, bo_ur, bo_us)
    deallocate (LA, LX, LABC, LXBC, b_dr, b_ds, b_ur, b_us, b_gs, b_gr)
    have_layout = .false.
  end subroutine free_layout

  subroutine pipe_linsolve_free()
    call free_layout()
  end subroutine pipe_linsolve_free

  ! linsolve(lambda) of primcylsync.cpl: lambda = (implicit RK coefficient)*deltat.
  subroutine pipe_linsolve_run(lambda)
    real(C_DOUBLE), intent(in) :: lambda
    integer :: ierr, nreq
    integer(C_INT) :: ib, lfirst, llast, n0, n1
    type(MPI_Request), allocatable :: req(:)

    call make_layout()
    allocate (req(2*nbat))

    ! wall -> axis, batch by batch
    nreq = 0
    do ib = 0, nbat - 1
      lfirst = bat_l(ib); llast = bat_l(ib + 1) - 1
      if (.not. py_last) then
        n0 = bo_dr(ib); n1 = bo_dr(ib + 1)
        call MPI_Recv(b_dr(n0 + 1:n1), n1 - n0, MPI_DOUBLE_PRECISION, ipy + 1, TAG_DOWN, MPI_COMM_Y, &
                      MPI_STATUS_IGNORE, ierr)
        !$omp target update to(b_dr(n0 + 1:n1))
      end if
      call factorise_lines(lfirst, llast, lambda)
      if (.not. py_first) then
        n0 = bo_ds(ib); n1 = bo_ds(ib + 1)
        call pack_down(lfirst, llast)
        !$omp target update from(b_ds(n0 + 1:n1))
        nreq = nreq + 1
        call MPI_Isend(b_ds(n0 + 1:n1), n1 - n0, MPI_DOUBLE_PRECISION, ipy - 1, TAG_DOWN, MPI_COMM_Y, &
                       req(nreq), ierr)
      end if
    end do
    if (allocated(ucorrA)) call keep_mean_line()

    ! axis -> wall, batch by batch
    do ib = 0, nbat - 1
      lfirst = bat_l(ib); llast = bat_l(ib + 1) - 1
      if (.not. py_first) then
        n0 = bo_ur(ib); n1 = bo_ur(ib + 1)
        call MPI_Recv(b_ur(n0 + 1:n1), n1 - n0, MPI_DOUBLE_PRECISION, ipy - 1, TAG_UP, MPI_COMM_Y, &
                      MPI_STATUS_IGNORE, ierr)
        !$omp target update to(b_ur(n0 + 1:n1))
      end if
      call backsubstitute_lines(lfirst, llast)
      if (.not. py_last) then
        n0 = bo_us(ib); n1 = bo_us(ib + 1)
        call pack_up(lfirst, llast)
        !$omp target update from(b_us(n0 + 1:n1))
        nreq = nreq + 1
        call MPI_Isend(b_us(n0 + 1:n1), n1 - n0, MPI_DOUBLE_PRECISION, ipy + 1, TAG_UP, MPI_COMM_Y, &
                       req(nreq), ierr)
      end if
    end do
    ! (one y rank: no MPI call at all, the solve tests run without MPI_Init)
    if (nreq > 0) call MPI_Waitall(nreq, req(1:nreq), MPI_STATUSES_IGNORE, ierr)

    ! Lines that start on this rank's first row (iy0 = py_lo) do not reach the
    ! rank below, which still needs their axis row as its upper ghost row: the
    ! products of that plane couple all modes.
    if (.not. py_first) then
      call pack_ghost()
      !$omp target update from(b_gs)
      call MPI_Send(b_gs, n_gs, MPI_DOUBLE_PRECISION, ipy - 1, TAG_GHOST, MPI_COMM_Y, ierr)
    end if
    if (.not. py_last) then
      call MPI_Recv(b_gr, n_gr, MPI_DOUBLE_PRECISION, ipy + 1, TAG_GHOST, MPI_COMM_Y, MPI_STATUS_IGNORE, ierr)
      !$omp target update to(b_gr)
      call unpack_ghost()
    end if

    call store_lines()
  end subroutine pipe_linsolve_run

  ! Per line, from the wall towards the axis, node by node: the node's rows
  ! assembled in registers (the equations d0 r u - lambda Dt(u) etc. of
  ! primcylsync.cpl, coefficient by coefficient, as CPL's symbolic
  ! D(expression, unknown) produces them); applybc0, the axis closure on row
  ! iy0 with f(iy0 + 2) eliminated through the unmodified equations (abc, xbc)
  ! of node iy0 + 1; applybcn, continuity at the wall in place of the v
  ! equation of node ny - 1; then per row LUdecompStep and LeftLUDivStep1,
  ! with the lower halves and unknowns of the BW rows above in registers
  ! (rows beyond the top node are zero, which changes no operation's result).
  ! The top node comes from the rank above (or is the wall).  Stored are the
  ! lower halves (the back substitution and the rank below need nothing
  ! else), the unknowns, the unmodified first node for the rank below, and
  ! the full rows of the mean mode for the flow-rate correction.
  subroutine factorise_lines(lfirst, llast, lambda)
    integer(C_INT), intent(in) :: lfirst, llast
    real(C_DOUBLE), intent(in) :: lambda
    real(C_DOUBLE) :: nd(0:NV - 1, -BW:BW), cur(-BW:BW), wl(BW, -BW:-1)
    real(C_DOUBLE) :: Mm(0:NV - 1, 0:NV - 1), t(0:NV - 1, 0:2*NV - 1), piv, s, dcm
    real(C_DOUBLE) :: alpha, d0, d1, drd, r, ri, lapl, rm, l_lam, l_alfa0, l_ni, tv
    complex(C_DOUBLE_COMPLEX) :: xd(0:NV - 1), xw(BW), tc(0:NV - 1), sc, b
    integer(C_INT) :: l, q, ib, ix, m, n0, k, j, c, i, o, rv, rk, kk, d, iy, ia, sub, row, oj
    integer(C_INT) :: l_a, l_b, l_lo, l_hi, l_ny, l_top, l_mean
    logical :: l_last, closure, keepmean
    l_a = lfirst; l_b = llast; l_lo = py_lo; l_hi = py_hi; l_ny = ny; l_top = py_hi + 1
    l_last = py_last; l_alfa0 = alfa0; l_lam = lambda; l_ni = ni
    l_mean = 0
    if (allocated(ucorrA)) l_mean = lmean
    !$omp target teams distribute parallel do default(none) &
    !$omp shared(LA, LX, LABC, LXBC, lix, lm, ln0, off_dr, b_dr, iy0, dc, d1n, V, y, prhs, pder, rinv, ucorrAbc, ucw, &
    !$omp        l_a, l_b, l_lo, l_hi, l_ny, l_top, l_last, l_alfa0, l_lam, l_ni, l_mean) &
    !$omp private(l, q, ib, ix, m, n0, k, j, c, i, o, rv, rk, kk, d, iy, ia, sub, row, oj, closure, keepmean, &
    !$omp         nd, cur, wl, Mm, t, piv, s, dcm, alpha, d0, d1, drd, r, ri, lapl, rm, tv, xd, xw, tc, sc, b)
    do l = l_a, l_b
      q = mod(l - 1, CB) + 1; ib = (l - 1)/CB
      ix = lix(l); m = lm(l); n0 = ln0(l)
      keepmean = l == l_mean
      alpha = ix*l_alfa0
      rm = real(m, C_DOUBLE)
      ! the top node: the window of the first row, NV*l_top - 1
      do d = 1, BW
        do j = -BW, -1
          wl(d, j) = 0.0d0
        end do
        xw(d) = 0.0d0
      end do
      do k = 0, NV - 1
        do j = -BW, -1
          if (l_last) then
            tv = 0.0d0
          else
            tv = b_dr(off_dr(l) + k*BW + j + BW + 1)
          end if
          wl(k + 1, j) = tv
          LA(q, j, NV*l_top + k, ib) = tv
          if (keepmean) ucw(NV*l_top + k, j) = tv
        end do
        if (l_last) then
          xw(k + 1) = 0.0d0
          if (k /= PP) xw(k + 1) = V(l_ny, m, ix, k)
        else
          xw(k + 1) = dcmplx(b_dr(off_dr(l) + NODEL + 2*k + 1), b_dr(off_dr(l) + NODEL + 2*k + 2))
        end if
        LX(q, NV*l_top + k, ib) = xw(k + 1)
      end do

      do iy = l_top - 1, n0, -1
        closure = iy == iy0(m)
        ! sub 0: the unmodified node iy0 + 1 for the axis closure; sub 1: node iy
        do sub = merge(0, 1, closure), 1
          ia = iy + 1 - sub
          do k = 0, NV - 1
            do j = -BW, BW
              nd(k, j) = 0.0d0
            end do
            xd(k) = 0.0d0
          end do
          if (sub == 0 .and. iy0(m) == l_hi) then
            o = off_dr(l) + SLOTL
            do k = 0, NV - 1
              do j = -BW, BW
                nd(k, j) = b_dr(o + k*(2*BW + 1) + j + BW + 1)
              end do
              xd(k) = dcmplx(b_dr(o + NODE + 2*k + 1), b_dr(o + NODE + 2*k + 2))
            end do
          else
            if (ia >= iy0(m) + 1 .and. ia <= min(l_ny - 1, l_hi)) then
              do j = -1, 1
                d0 = pder(ia, 0, j); d1 = pder(ia, 1, j); drd = pder(ia, 2, j)
                r = y(ia + j); ri = rinv(ia + j)
                lapl = drd - d0*(alpha**2*r + rm**2*ri)
                oj = NV*j
                ! continuity: d0 (alpha r u + m w) - d1 r (i v)
                nd(PP, oj + PU - PP) = d0*alpha*r
                nd(PP, oj + PV - PP) = -(d1*r)
                nd(PP, oj + PW - PP) = d0*rm
                ! x momentum: d0 r u - lambda (ni lapl u - alpha d0 r p)
                nd(PU, oj + PP - PU) = l_lam*(alpha*d0*r)
                nd(PU, oj + PU - PU) = d0*r - l_lam*(l_ni*lapl)
                ! r momentum: d0 r (iv) - lambda (ni [(lapl - d0/r) iv + 2 m d0/r w] - (d1 r - d0) p)
                nd(PV, oj + PP - PV) = l_lam*(d1*r - d0)
                nd(PV, oj + PV - PV) = d0*r - l_lam*(l_ni*(lapl - d0*ri))
                nd(PV, oj + PW - PV) = -(l_lam*(l_ni*(2*rm*d0*ri)))
                ! theta momentum: d0 r w - lambda (ni [(lapl - d0/r) w + 2 m d0/r iv] - m d0 p)
                nd(PW, oj + PP - PW) = l_lam*(rm*d0)
                nd(PW, oj + PV - PW) = -(l_lam*(l_ni*(2*rm*d0*ri)))
                nd(PW, oj + PW - PW) = d0*r - l_lam*(l_ni*(lapl - d0*ri))
              end do
            end if
            if (ia >= n0 .and. ia <= min(l_hi, l_ny - 1)) then
              do k = PU, PW
                xd(k) = prhs(ia, m, ix, k)
              end do
            end if
          end if
          if (sub == 0) then
            if (ix == 0 .and. m == 0) then
              do k = 0, NV - 1
                do j = -BW, BW
                  ucorrAbc(k, j) = nd(k, j)
                end do
              end do
            end if
            do k = 0, NV - 1
              do c = 0, NV - 1
                Mm(k, c) = nd(k, c - k + NV)              ! unknowns of row iy0 + 2
              end do
              do c = 0, 2*NV - 1
                t(k, c) = nd(k, c - k - NV)               ! unknowns of rows iy0, iy0 + 1
              end do
              tc(k) = xd(k)
            end do
            ! LUdecomp of banded_lu
            do i = NV - 1, 1, -1
              piv = 1.0d0/Mm(i, i); Mm(i, i) = piv
              do j = 0, i - 1
                Mm(i, j) = Mm(i, j)*piv
              end do
              do k = 0, i - 1
                piv = Mm(k, i)
                do j = 0, i - 1
                  Mm(k, j) = Mm(k, j) - piv*Mm(i, j)
                end do
              end do
            end do
            Mm(0, 0) = 1.0d0/Mm(0, 0)
            ! Mm .bs. column, for each column of t and for tc (LLUdiv of banded_lu)
            do c = 0, 2*NV - 1
              t(NV - 1, c) = t(NV - 1, c)*Mm(NV - 1, NV - 1)
              do i = NV - 2, 0, -1
                s = 0.0d0
                do j = i + 1, NV - 1
                  s = s + Mm(i, j)*t(j, c)
                end do
                t(i, c) = (t(i, c) - s)*Mm(i, i)
              end do
              do i = 1, NV - 1
                s = 0.0d0
                do j = 0, i - 1
                  s = s + Mm(i, j)*t(j, c)
                end do
                t(i, c) = t(i, c) - s
              end do
            end do
            tc(NV - 1) = tc(NV - 1)*Mm(NV - 1, NV - 1)
            do i = NV - 2, 0, -1
              sc = 0.0d0
              do j = i + 1, NV - 1
                sc = sc + Mm(i, j)*tc(j)
              end do
              tc(i) = (tc(i) - sc)*Mm(i, i)
            end do
            do i = 1, NV - 1
              sc = 0.0d0
              do j = 0, i - 1
                sc = sc + Mm(i, j)*tc(j)
              end do
              tc(i) = tc(i) - sc
            end do
          end if
        end do
        ! the unmodified first node of this rank, for the axis closure below
        if (iy == l_lo .and. iy0(m) == l_lo - 1) then
          do k = 0, NV - 1
            do j = -BW, BW
              LABC(l, k, j) = nd(k, j)
            end do
            LXBC(l, k) = xd(k)
          end do
        end if
        if (closure) then
          do k = 0, NV - 1
            dcm = dc(abs(m), k, 2)
            nd(k, 0) = dc(abs(m), k, 0)
            nd(k, NV) = dc(abs(m), k, 1)
            do c = 0, 2*NV - 1
              nd(k, c - k) = nd(k, c - k) - dcm*t(k, c)
            end do
            xd(k) = -dcm*tc(k)
          end do
        end if
        if (l_last .and. iy == l_ny - 1 .and. .not. (ix == 0 .and. m == 0)) then
          do k = PU, PW, PW - PU
            piv = nd(k, PP - k + NV)/nd(PV, PP - PV + NV)
            do c = -NV, 2*NV - 1
              nd(k, c - k) = nd(k, c - k) - piv*nd(PV, c - PV)
            end do
            xd(k) = xd(k) - piv*xd(PV)
          end do
          do j = -BW, BW
            nd(PV, j) = 0.0d0
          end do
          nd(PV, -NV) = d1n(-1); nd(PV, 0) = d1n(0); nd(PV, NV) = d1n(1)
          b = -dcmplx(0.0d0, ix*l_alfa0)*V(l_ny, m, ix, 1) - dcmplx(0.0d0, rm)*V(l_ny, m, ix, 3)/y(l_ny) &
              - (d1n(1) + 1/y(l_ny))*V(l_ny, m, ix, 2)
          xd(PV) = b
        end if
        ! LUdecompStep and LeftLUDivStep1, row by row
        do k = NV - 1, 0, -1
          row = NV*iy + k
          do j = -BW, BW
            cur(j) = nd(k, j)
          end do
          do kk = BW, 1, -1
            piv = cur(kk)
            do j = -1, -BW, -1
              cur(j + kk) = cur(j + kk) - piv*wl(kk, j)
            end do
          end do
          piv = 1/cur(0)
          cur(0) = piv
          do j = -BW, -1
            cur(j) = cur(j)*piv
          end do
          sc = xd(k)
          do kk = BW, 1, -1
            sc = sc - cur(kk)*xw(kk)
          end do
          sc = sc*cur(0)
          do j = -BW, -1
            LA(q, j, row, ib) = cur(j)
          end do
          LX(q, row, ib) = sc
          if (keepmean) then
            do j = -BW, BW
              ucw(row, j) = cur(j)
            end do
          end if
          do d = BW, 2, -1
            do j = -BW, -1
              wl(d, j) = wl(d - 1, j)
            end do
            xw(d) = xw(d - 1)
          end do
          do j = -BW, -1
            wl(1, j) = cur(j)
          end do
          xw(1) = sc
        end do
      end do
    end do
  end subroutine factorise_lines

  ! The factorised band of the mean mode, for the flow-rate correction.
  subroutine keep_mean_line()
    !$omp target update from(ucw)
    ucorrA = ucw
    if (iy0(0) >= py_lo) then
      !$omp target update from(ucorrAbc)
    end if
  end subroutine keep_mean_line

  ! The factorised first node and its reduced right-hand side, and for lines
  ! whose axis row is the last row of the rank below, the unfactorised first
  ! node (LABC, LXBC).
  subroutine pack_down(lfirst, llast)
    integer(C_INT), intent(in) :: lfirst, llast
    integer(C_INT) :: l, q, ib, k, j, o, l_a, l_b, l_lo
    l_a = lfirst; l_b = llast; l_lo = py_lo
    !$omp target teams distribute parallel do default(none) &
    !$omp shared(LA, LX, LABC, LXBC, lm, iy0, off_ds, b_ds, l_a, l_b, l_lo) private(l, q, ib, k, j, o)
    do l = l_a, l_b
      q = mod(l - 1, CB) + 1; ib = (l - 1)/CB
      o = off_ds(l)
      if (o < 0) cycle
      do k = 0, NV - 1
        do j = -BW, -1
          b_ds(o + k*BW + j + BW + 1) = LA(q, j, NV*l_lo + k, ib)
        end do
        b_ds(o + NODEL + 2*k + 1) = dreal(LX(q, NV*l_lo + k, ib))
        b_ds(o + NODEL + 2*k + 2) = dimag(LX(q, NV*l_lo + k, ib))
      end do
      if (iy0(lm(l)) == l_lo - 1) then
        o = o + SLOTL
        do k = 0, NV - 1
          do j = -BW, BW
            b_ds(o + k*(2*BW + 1) + j + BW + 1) = LABC(l, k, j)
          end do
          b_ds(o + NODE + 2*k + 1) = dreal(LXBC(l, k))
          b_ds(o + NODE + 2*k + 2) = dimag(LXBC(l, k))
        end do
      end if
    end do
  end subroutine pack_down

  ! LeftLUDivStep2 per line, from the last node of the rank below (when the
  ! line reaches it) up to the top node.
  subroutine backsubstitute_lines(lfirst, llast)
    integer(C_INT), intent(in) :: lfirst, llast
    integer(C_INT) :: l, q, ib, k, j, i, o, rlo, xlo, l_a, l_b, l_rhi
    complex(C_DOUBLE_COMPLEX) :: sc
    l_a = lfirst; l_b = llast; l_rhi = NV*(py_hi + 1) + NV - 1
    !$omp target teams distribute parallel do default(none) &
    !$omp shared(LA, LX, ln0, off_ur, b_ur, l_a, l_b, l_rhi) private(l, q, ib, k, j, i, o, rlo, xlo, sc)
    do l = l_a, l_b
      q = mod(l - 1, CB) + 1; ib = (l - 1)/CB
      rlo = NV*ln0(l)
      xlo = rlo
      o = off_ur(l)
      if (o >= 0) then
        do k = 0, NV - 1
          LX(q, rlo - NV + k, ib) = dcmplx(b_ur(o + 2*k + 1), b_ur(o + 2*k + 2))
        end do
        xlo = rlo - NV
      end if
      do i = rlo, l_rhi
        sc = 0.0d0
        do j = max(-BW, xlo - i), -1
          sc = sc + LA(q, j, i, ib)*LX(q, i + j, ib)
        end do
        LX(q, i, ib) = LX(q, i, ib) - sc
      end do
    end do
  end subroutine backsubstitute_lines

  ! The solution on the last own node, every line.
  subroutine pack_up(lfirst, llast)
    integer(C_INT), intent(in) :: lfirst, llast
    integer(C_INT) :: l, q, ib, k, l_a, l_b, l_hi
    l_a = lfirst; l_b = llast; l_hi = py_hi
    !$omp target teams distribute parallel do default(none) shared(LX, b_us, l_a, l_b, l_hi) private(l, q, ib, k)
    do l = l_a, l_b
      q = mod(l - 1, CB) + 1; ib = (l - 1)/CB
      do k = 0, NV - 1
        b_us(2*NV*(l - 1) + 2*k + 1) = dreal(LX(q, NV*l_hi + k, ib))
        b_us(2*NV*(l - 1) + 2*k + 2) = dimag(LX(q, NV*l_hi + k, ib))
      end do
    end do
  end subroutine pack_up

  subroutine pack_ghost()
    integer(C_INT) :: l, q, ib, k, o, l_nl, l_lo
    l_nl = nl; l_lo = py_lo
    !$omp target teams distribute parallel do default(none) shared(LX, off_gs, b_gs, l_nl, l_lo) private(l, q, ib, k, o)
    do l = 1, l_nl
      q = mod(l - 1, CB) + 1; ib = (l - 1)/CB
      o = off_gs(l)
      if (o < 0) cycle
      do k = 0, NV - 1
        b_gs(o + 2*k + 1) = dreal(LX(q, NV*l_lo + k, ib))
        b_gs(o + 2*k + 2) = dimag(LX(q, NV*l_lo + k, ib))
      end do
    end do
  end subroutine pack_ghost

  ! The axis rows of the lines that start on the first row of the rank above.
  subroutine unpack_ghost()
    integer(C_INT) :: g, ix, iz, o, l_ngr, l_top
    complex(C_DOUBLE_COMPLEX) :: c
    l_ngr = ngr; l_top = py_hi + 1
    !$omp target teams distribute parallel do default(none) shared(V, gix, giz, b_gr, l_ngr, l_top) &
    !$omp private(g, ix, iz, o, c)
    do g = 1, l_ngr
      ix = gix(g); iz = giz(g); o = 2*NV*(g - 1)
      V(l_top, iz, ix, 1) = dcmplx(b_gr(o + 2*PU + 1), b_gr(o + 2*PU + 2))
      c = dcmplx(b_gr(o + 2*PV + 1), b_gr(o + 2*PV + 2))
      V(l_top, iz, ix, 2) = dcmplx(dimag(c), -dreal(c))
      V(l_top, iz, ix, 3) = dcmplx(b_gr(o + 2*PW + 1), b_gr(o + 2*PW + 2))
    end do
  end subroutine unpack_ghost

  ! V on py_lo-1 (where the line reaches below)..top.
  subroutine store_lines()
    integer(C_INT) :: l, q, ib, ix, m, n0, iy, l_nl, l_lo, l_top
    complex(C_DOUBLE_COMPLEX) :: c
    l_nl = nl; l_lo = py_lo; l_top = py_hi + 1
    !$omp target teams distribute parallel do default(none) shared(V, LX, lix, lm, ln0, iy0, l_nl, l_lo, l_top) &
    !$omp private(l, q, ib, ix, m, n0, iy, c)
    do l = 1, l_nl
      q = mod(l - 1, CB) + 1; ib = (l - 1)/CB
      ix = lix(l); m = lm(l)
      n0 = ln0(l)
      if (iy0(m) <= l_lo - 1) n0 = l_lo - 1
      do iy = n0, l_top
        V(iy, m, ix, 1) = LX(q, NV*iy + PU, ib)
        c = LX(q, NV*iy + PV, ib)
        V(iy, m, ix, 2) = dcmplx(dimag(c), -dreal(c))       ! -i*c
        V(iy, m, ix, 3) = LX(q, NV*iy + PW, ib)
      end do
    end do
  end subroutine store_lines

  ! LeftLUDivStep1: x(rlo..rhi-NV) from the wall down (x(rhi-NV+1..rhi) known).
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

  ! LeftLUDivStep2: x(rlo..rhi) from the axis up; x below xlo (default rlo) is
  ! not referenced (the solution of the rank below starts at xlo).
  subroutine ldiv_step2(x, A, rlo, rhi, xlo)
    integer(C_INT), intent(in) :: rlo, rhi
    real(C_DOUBLE), intent(inout) :: x(rlo - NV:)
    real(C_DOUBLE), intent(in) :: A(rlo:, -BW:)
    integer(C_INT), intent(in), optional :: xlo
    real(C_DOUBLE) :: s
    integer(C_INT) :: i, j, lo
    lo = rlo
    if (present(xlo)) lo = xlo
    do i = rlo, rhi
      s = 0.0d0
      do j = max(-BW, lo - i), -1
        s = s + A(i, j)*x(i + j)
      end do
      x(i) = x(i) - s
    end do
  end subroutine ldiv_step2

end module pipe_linsolve
