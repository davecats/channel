!============================================!
!                                            !
!              Fast&Fourier (F&F)            !
!     Direct Numerical Simulation (DNS)      !
!    of turbulent channel and pipe flows     !
!                                            !
!============================================!
!
! Authors: Dr.-Ing. Davide Gatti
!          Dr.-Ing. Jonathan Neuhauser
! The code has been developed using Claude Code with the Opus and Fable models.
!
! One program for both geometries.  The geometry is, in order of precedence:
!   1. the first argument:              ff channel | ff pipe
!   2. the name the program runs under: the `channel` and `pipe` links to ff
!   3. the deck in the working directory: dns.in -> channel, cyl.in -> pipe
!      (both or neither: stop and say so).
! The channel reads dns.in (and Dati.cart.out to restart), the pipe cyl.in;
! see README.md.

#include "build_options.h"

program ff
  use channel_driver, only: initialize, timeloop, finalize
#ifdef FF_WITH_PIPE
  use pipe_driver, only: pipe_initialize, pipe_timeloop, pipe_finalize
#endif
  implicit none

  character(len=:), allocatable :: geometry

  geometry = choose_geometry()
  select case (geometry)
  case ('channel')
    call initialize("dns.in", "Dati.cart.out")
    call timeloop()
    call finalize()
  case ('pipe')
#ifdef FF_WITH_PIPE
    call pipe_initialize('cyl.in')
    call pipe_timeloop()
    call pipe_finalize()
#else
    write (*, '(A)') 'ff: this build has no pipe; reconfigure with -DCHANNEL_BUILD_PIPE=ON'
    error stop 2
#endif
  end select

contains

  function choose_geometry() result(g)
    character(len=:), allocatable :: g
    character(len=4096) :: arg
    integer :: n, slash
    logical :: have_dns, have_cyl

    ! 1. an explicit argument
    if (command_argument_count() > 1) call usage('too many arguments')
    if (command_argument_count() == 1) then
      call get_command_argument(1, arg)
      select case (trim(arg))
      case ('channel', 'pipe')
        g = trim(arg)
        return
      case ('-h', '--help')
        call usage('')
      case default
        call usage('unknown geometry "'//trim(arg)//'"')
      end select
    end if

    ! 2. the name of the link it was started through
    call get_command_argument(0, arg, n)
    slash = index(arg(1:n), '/', back=.true.)
    select case (arg(slash + 1:n))
    case ('channel', 'pipe')
      g = arg(slash + 1:n)
      return
    end select

    ! 3. the deck in the working directory
    inquire (file='dns.in', exist=have_dns)
    inquire (file='cyl.in', exist=have_cyl)
    if (have_dns .and. have_cyl) then
      call usage('both dns.in (channel) and cyl.in (pipe) are here; say which')
    else if (have_dns) then
      g = 'channel'
    else if (have_cyl) then
      g = 'pipe'
    else
      call usage('no dns.in (channel) or cyl.in (pipe) in the working directory')
    end if
  end function choose_geometry

  ! Before MPI starts, so every rank prints it; the run has not started yet.
  subroutine usage(why)
    character(len=*), intent(in) :: why
    if (len(why) > 0) write (*, '(A)') 'ff: '//why
    write (*, '(A)') 'usage: ff [channel|pipe]    (default: from the program name, else from'
    write (*, '(A)') '       dns.in -> channel or cyl.in -> pipe in the working directory)'
    if (len(why) > 0) error stop 2
    stop
  end subroutine usage

end program ff
