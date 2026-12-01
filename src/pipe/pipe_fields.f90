#include "build_options.h"

! The pipe's fields beyond V (channel_state), in V's layout
! (ny0-2:nyN+2, -nz:nz, nx0:nxN, component), components u, v, w:
!   prhs  the right-hand side of the implicit solve, built by pipe_rhs on the
!         rows iy0+1..ny-1 (zero on and below iy0), read by pipe_linsolve;
!   pold  the explicit terms the next substep subtracts (dns-pipe's oldrhs).
! Declarations only and no `use` (see channel_state).
module pipe_fields

  use, intrinsic :: iso_c_binding

  implicit none

  complex(C_DOUBLE_COMPLEX), allocatable, target, save :: prhs(:, :, :, :), pold(:, :, :, :)

end module pipe_fields
