! ==============================================================================
! This file is part of GMCORE since 2019.
!
! GMCORE is a dynamical core for atmospheric model.
!
! GMCORE is distributed in the hope that it will be useful, but WITHOUT ANY
! WARRANTY. You may contact authors for helping or cooperation.
! ==============================================================================

module latlon_damp_mod

  use const_mod
  use namelist_mod
  use latlon_block_mod
  use tracer_mod
  use latlon_div_damp_mod
  use latlon_vor_damp_mod
  use latlon_smag_damp_mod
  use latlon_laplace_damp_mod
  use latlon_parallel_mod

  implicit none

  private

  public latlon_damp_init
  public latlon_damp_final
  public latlon_damp_run

contains

  subroutine latlon_damp_init()

    call latlon_div_damp_init()
    call latlon_vor_damp_init()
    call latlon_smag_damp_init()
    call latlon_laplace_damp_init()

  end subroutine latlon_damp_init

  subroutine latlon_damp_final()

    call latlon_div_damp_final()
    call latlon_vor_damp_final()
    call latlon_smag_damp_final()
    call latlon_laplace_damp_final()

  end subroutine latlon_damp_final

  subroutine latlon_damp_run(block, dstate, dt)

    type(latlon_block_type), intent(inout) :: block
    type(latlon_dstate_type), intent(inout) :: dstate
    real(r8), intent(in) :: dt

    integer j

    if (use_laplace_damp) then
      call latlon_laplace_damp_run(block, dstate, dt)
    end if
    if (use_vor_damp) then
      do j = 1, vor_damp_cycles
        call latlon_vor_damp_run(block, dstate, dt / vor_damp_cycles)
      end do
    end if
    if (use_div_damp) then
      do j = 1, div_damp_cycles
        call latlon_div_damp_run(block, dstate, dt / div_damp_cycles)
      end do
    end if
    if (use_smag_damp) then
      call latlon_smag_damp_run(block, dstate, dt)
    end if

  end subroutine latlon_damp_run

end module latlon_damp_mod
