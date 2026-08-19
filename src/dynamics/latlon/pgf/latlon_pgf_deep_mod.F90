! ==============================================================================
! Route 2 horizontal pressure-gradient force.
!
! The geopotential Phi and G*r are deliberately kept distinct.  J participates
! in pi<->Pi conversion, while the terrain/cross term uses the geometric G*r.
! ==============================================================================

module latlon_pgf_deep_mod

  use const_mod
  use latlon_block_mod
  use latlon_parallel_mod, only: wait_halo
  use deep_atmosphere_metrics_mod, only: deep_r_ref_full

  implicit none

  private
  public latlon_pgf_deep_run

contains

  subroutine latlon_pgf_deep_run(block, dstate, dtend)

    type(latlon_block_type), intent(inout) :: block
    type(latlon_dstate_type), intent(inout) :: dstate
    type(latlon_dtend_type), intent(inout) :: dtend

    real(r8) :: alpha_edge, r_edge, dpdx, dgrdx, dpdpi_edge, tmp
    integer :: i, j, k

    call wait_halo(dstate%p)
    call wait_halo(dstate%p_lev)

    associate (mesh  => block%mesh      , &
               p     => dstate%p        , &
               p_lev => dstate%p_lev    , &
               dpi   => dstate%dmg      , &
               r     => block%aux%r     , &
               rhod  => block%aux%rhod  , &
               dudt  => dtend%dudt      , &
               dvdt  => dtend%dvdt      )
    do k = mesh%full_kds, mesh%full_kde
      do j = mesh%full_jds_no_pole, mesh%full_jde_no_pole
        do i = mesh%half_ids, mesh%half_ide
          r_edge = 0.5_r8 * (r%d(i,j,k) + r%d(i+1,j,k))
          alpha_edge = 0.5_r8 * (1.0_r8/rhod%d(i,j,k) + 1.0_r8/rhod%d(i+1,j,k))
          dpdx = (p%d(i+1,j,k) - p%d(i,j,k)) / mesh%de_lon(j)
          dgrdx = g * (r%d(i+1,j,k) - r%d(i,j,k)) / mesh%de_lon(j)
          dpdpi_edge = 0.5_r8 * ( &
            (p_lev%d(i  ,j,k+1) - p_lev%d(i  ,j,k)) / dpi%d(i  ,j,k) + &
            (p_lev%d(i+1,j,k+1) - p_lev%d(i+1,j,k)) / dpi%d(i+1,j,k))
          tmp = -(alpha_edge * radius/deep_r_ref_full(k) * dpdx + &
            deep_r_ref_full(k)/radius * dpdpi_edge * dgrdx)
          dudt%d(i,j,k) = dudt%d(i,j,k) + tmp
#ifdef OUTPUT_H1_DTEND
          dtend%dudt_pgf%d(i,j,k) = tmp
#endif
        end do
      end do
      do j = mesh%half_jds, mesh%half_jde
        do i = mesh%full_ids, mesh%full_ide
          r_edge = 0.5_r8 * (r%d(i,j,k) + r%d(i,j+1,k))
          alpha_edge = 0.5_r8 * (1.0_r8/rhod%d(i,j,k) + 1.0_r8/rhod%d(i,j+1,k))
          dpdx = (p%d(i,j+1,k) - p%d(i,j,k)) / mesh%de_lat(j)
          dgrdx = g * (r%d(i,j+1,k) - r%d(i,j,k)) / mesh%de_lat(j)
          dpdpi_edge = 0.5_r8 * ( &
            (p_lev%d(i,j  ,k+1) - p_lev%d(i,j  ,k)) / dpi%d(i,j  ,k) + &
            (p_lev%d(i,j+1,k+1) - p_lev%d(i,j+1,k)) / dpi%d(i,j+1,k))
          tmp = -(alpha_edge * radius/deep_r_ref_full(k) * dpdx + &
            deep_r_ref_full(k)/radius * dpdpi_edge * dgrdx)
          dvdt%d(i,j,k) = dvdt%d(i,j,k) + tmp
#ifdef OUTPUT_H1_DTEND
          dtend%dvdt_pgf%d(i,j,k) = tmp
#endif
        end do
      end do
    end do
    end associate

  end subroutine latlon_pgf_deep_run

end module latlon_pgf_deep_mod
