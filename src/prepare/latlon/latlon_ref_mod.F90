module latlon_ref_mod

  use const_mod, only: r8, rd
  use namelist_mod
  use latlon_block_mod
  use latlon_parallel_mod
  use latlon_process_mod, only: proc
  use latlon_laplace_damp_mod

  implicit none

  private

  public latlon_ref_calc_ps

contains

  subroutine latlon_ref_calc_ps()

    real(r8) p0, t0, a
    integer i, j, iblk

    if (proc%is_root()) call log_notice('Calculating reference surface pressure and its perturbation.')
    do iblk = 1, size(blocks)
      associate (block       => blocks(iblk)                   , &
                 mesh        => blocks(iblk)%mesh              , &
                 gzs         => blocks(iblk)%static%gzs        , &
                 ref_ps      => blocks(iblk)%static%ref_ps     , &
                 ref_ps_smth => blocks(iblk)%static%ref_ps_smth, &
                 ref_ps_perb => blocks(iblk)%static%ref_ps_perb)
      select case (planet)
      case ('earth')
        p0 = 1.0e5_r8
        t0 = 300.0_r8
        a  = 50.0_r8
        do j = mesh%full_jds, mesh%full_jde
          do i = mesh%full_ids, mesh%full_ide
            ref_ps%d(i,j) = p0 * exp(-t0 / a + sqrt((t0 / a)**2 - 2 * gzs%d(i,j) / a / rd))
          end do
        end do
      case ('mars')
        p0 = 701.0_r8
        t0 = 170.0_r8
        do j = mesh%full_jds, mesh%full_jde
          do i = mesh%full_ids, mesh%full_ide
            ref_ps%d(i,j) = p0 * exp(-gzs%d(i,j) / (rd * t0))
          end do
        end do
      case default
        call log_error('Unknown planet!', __FILE__, __LINE__)
      end select
      call fill_halo(ref_ps)
      ref_ps_smth%d = ref_ps%d
      call fill_halo(ref_ps_smth)
      do i = 1, smooth_ref_ps_cycles
        call latlon_laplace_damp(block, ref_ps_smth, 2, smooth_ref_ps_coef)
      end do
      ref_ps_perb%d = ref_ps%d - ref_ps_smth%d
      call fill_halo(ref_ps_perb)
    end associate
    end do

  end subroutine latlon_ref_calc_ps

end module latlon_ref_mod
