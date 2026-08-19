! ==============================================================================
! This file is part of GMCORE since 2019.
!
! GMCORE is a dynamical core for atmospheric model.
!
! GMCORE is distributed in the hope that it will be useful, but WITHOUT ANY
! WARRANTY. You may contact authors for helping or cooperation.
! ==============================================================================

module latlon_pgf_mod

  use flogger
  use latlon_process_mod, only: proc
  use latlon_pgf_swm_mod
  use latlon_pgf_lin97_mod
  use latlon_pgf_ptb_mod
  use latlon_pgf_deep_mod
  use namelist_mod, only: deep_atmosphere

  implicit none

  private

  public latlon_pgf_init
  public latlon_pgf_init_after_ic
  public latlon_pgf_final
  public latlon_pgf_run

  interface
    subroutine latlon_pgf_run_interface(block, dstate, dtend)
      import latlon_block_type, latlon_dstate_type, latlon_dtend_type
      type(latlon_block_type), intent(inout) :: block
      type(latlon_dstate_type), intent(inout) :: dstate
      type(latlon_dtend_type), intent(inout) :: dtend
    end subroutine latlon_pgf_run_interface
  end interface

  procedure(latlon_pgf_run_interface), pointer :: latlon_pgf_run

contains

  subroutine latlon_pgf_init()

    if (deep_atmosphere) then
      latlon_pgf_run => latlon_pgf_deep_run
    else if (baroclinic) then
      select case (pgf_scheme)
      case ('lin97')
        latlon_pgf_run => latlon_pgf_lin97_run
      case ('ptb')
        latlon_pgf_run => latlon_pgf_ptb_run
      case default
        if (proc%is_root()) call log_error('Unknown PGF scheme ' // trim(pgf_scheme) // '!')
      end select
    else
      latlon_pgf_run => latlon_pgf_swm_run
    end if

  end subroutine latlon_pgf_init

  subroutine latlon_pgf_init_after_ic()

    if (baroclinic) then
      select case (pgf_scheme)
      case ('ptb')
        call latlon_pgf_ptb_init_after_ic()
      end select
    end if

  end subroutine latlon_pgf_init_after_ic

  subroutine latlon_pgf_final()

    if (baroclinic) then
      select case (pgf_scheme)
      case ('ptb')
        call latlon_pgf_ptb_final()
      end select
    end if

  end subroutine latlon_pgf_final

end module latlon_pgf_mod
