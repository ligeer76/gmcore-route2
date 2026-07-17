! ==============================================================================
! This file is part of GMCORE since 2019.
!
! GMCORE is a dynamical core for atmospheric model.
!
! GMCORE is distributed in the hope that it will be useful, but WITHOUT ANY
! WARRANTY. You may contact authors for helping or cooperation.
! ==============================================================================

module latlon_vor_damp_mod

  use const_mod
  use math_mod
  use namelist_mod
  use latlon_parallel_mod
  use latlon_block_mod
  use latlon_space_operators_mod
  use filter_mod

  implicit none

  private

  public latlon_vor_damp_init
  public latlon_vor_damp_final
  public latlon_vor_damp_run

  real(r8), allocatable :: cx(:,:), cy(:,:)

contains

  subroutine latlon_vor_damp_init()

    real(r8) r, lat0
    integer j, k

    call latlon_vor_damp_final()

    allocate(cx(global_mesh%full_nlat,global_mesh%full_nlev))
    allocate(cy(global_mesh%half_nlat,global_mesh%full_nlev))

    select case (vor_damp_order)
    case (2)
      r = 1
      lat0 = abs(global_mesh%full_lat_deg(2))
      do k = global_mesh%full_kds, global_mesh%full_kde
        do j = global_mesh%full_jds_no_pole, global_mesh%full_jde_no_pole
          cx(j,k) = vor_damp_coef2 * global_mesh%full_cos_lat(j)**(r - 1) * &
            exp_two_values(1.0_r8, 0.0_r8, lat0, vor_damp_lat0, abs(global_mesh%full_lat_deg(j))) * &
            global_mesh%le_lon(j) * global_mesh%de_lon(j) / dt_dyn
        end do
      end do
      lat0 = abs(global_mesh%half_lat_deg(1))
      do k = global_mesh%full_kds, global_mesh%full_kde
        do j = global_mesh%half_jds, global_mesh%half_jde
          cy(j,k) = vor_damp_coef2 * global_mesh%half_cos_lat(j)**(r - 1) * &
            exp_two_values(1.0_r8, 0.0_r8, lat0, vor_damp_lat0, abs(global_mesh%half_lat_deg(j))) * &
            global_mesh%le_lat(j) * global_mesh%de_lat(j) / dt_dyn
        end do
      end do
    end select

  end subroutine latlon_vor_damp_init

  subroutine latlon_vor_damp_final()

    if (allocated(cx)) deallocate(cx)
    if (allocated(cy)) deallocate(cy)

  end subroutine latlon_vor_damp_final

  subroutine latlon_vor_damp_run(block, dstate, dt)

    type(latlon_block_type), intent(inout) :: block
    type(latlon_dstate_type), intent(inout) :: dstate
    real(8), intent(in) :: dt

    integer i, j, k

    associate (mesh => block%mesh         , &
               vor  => block%aux%vor      , &
               dv   => block%aux%dvdt_damp, &
               u    => dstate%u_lon       , &
               v    => dstate%v_lat       )
    select case (vor_damp_order)
    case (2)
      call calc_vor(block, dstate)
      call filter_run(block%big_filter, vor)
      call fill_halo(vor, east_halo=.false., north_halo=.false.)
      do k = mesh%full_kds, mesh%full_kde
        do j = mesh%full_jds_no_pole, mesh%full_jde_no_pole
          do i = mesh%half_ids, mesh%half_ide
            u%d(i,j,k) = u%d(i,j,k) - dt * cx(j,k) * (vor%d(i,j,k) - vor%d(i,j-1,k)) / mesh%le_lon(j)
          end do
        end do
      end do
      call fill_halo(u, async=.true.)
      do k = mesh%full_kds, mesh%full_kde
        do j = mesh%half_jds, mesh%half_jde
          do i = mesh%full_ids, mesh%full_ide
            v%d(i,j,k) = v%d(i,j,k) + dt * cy(j,k) * (vor%d(i,j,k) - vor%d(i-1,j,k)) / mesh%le_lat(j)
          end do
        end do
      end do
      call fill_halo(v, async=.true.)
    end select
    end associate

  end subroutine latlon_vor_damp_run

end module latlon_vor_damp_mod
