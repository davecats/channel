#include "build_options.h"

! Direct numerical simulation of pipe flow: dns-pipe's discretisation
! (P. Luchini, M. Quadrio) on channel's spectral machinery.  Reads cyl.in.
program pipe
  use pipe_driver
  implicit none
  call pipe_initialize('cyl.in')
  call pipe_timeloop()
  call pipe_finalize()
end program pipe
