! ==============================================================================
! This file is part of GMCORE since 2019.
!
! GMCORE is a dynamical core for atmospheric model.
!
! GMCORE is distributed in the hope that it will be useful, but WITHOUT ANY
! WARRANTY. You may contact authors for helping or cooperation.
! ==============================================================================

module smooth_coord_mod

  use const_mod
  use math_mod
  use namelist_mod
  use latlon_mesh_mod, only: global_mesh
  use latlon_process_mod

  implicit none

  private

  public smooth_coord_init
  public smooth_coord_final
  public smooth_coord_calc_mg
  public smooth_coord_calc_mg_lev
  public smooth_coord_calc_dmgdt
  public smooth_coord_calc_dmgdt_lev
  public smooth_coord_calc_ddmgdt
  public nlevp

  real(r8), allocatable :: bi(:), ci(:)
  real(r8), allocatable :: bm(:), cm(:)
  integer :: nlevp = 0

contains

  subroutine compute_eta(nlev, ptop, eta_lev)

    integer, intent(in) :: nlev
    real(r8), intent(in) :: ptop
    real(r8), intent(out) :: eta_lev(nlev+1)

    real(r8) ztop, pbot, dz
    real(r8) z_lev(nlev+1), p_lev(nlev+1)
    integer k, k0

    ztop = rd * tiso / g * log(p0 / ptop)
    pbot = p0 * exp(-g * dzbot / (rd * tiso))

    eta_lev(1) = 1.0_r8
    eta_lev(2) = (pbot - ptop) / (p0 - ptop)
    z_lev  (1) = 0.0_r8
    z_lev  (2) = dzbot
    p_lev  (1) = p0
    p_lev  (2) = pbot

    dz = dzbot
    k0 = 0
    do k = 3, nlev + 1
      dz = dz * (dzstretch_u + (dzstretch_s - dzstretch_u) * max((dzmax / 2 - dz) / (dzmax / 2), 0.0_r8))
      if ((ztop - z_lev(k-1)) / (nlev - k + 1) < dz) then
        k0 = k - 1
        exit
      end if
      z_lev(k) = z_lev(k-1) + dz
      p_lev(k) = p0 * exp(-g * z_lev(k) / (rd * tiso))
      eta_lev(k) = (p_lev(k) - ptop) / (p0 - ptop)
      if (k == nlev + 1) then
        ! Stretching consumed all levels; keep bottom layer exactly dzbot.
        ! Adjust top level to ztop and redistribute remaining levels smoothly.
        k0 = 2
        z_lev(nlev+1) = ztop
        p_lev(nlev+1) = p0 * exp(-g * ztop / (rd * tiso))
        eta_lev(nlev+1) = (p_lev(nlev+1) - ptop) / (p0 - ptop)
      end if
    end do

    ! Ensure the bottom layer (z_lev(1:2)) is never overwritten by uniform filling.
    if (k0 < 2) k0 = 2

    dz = (ztop - z_lev(k0)) / (nlev - k0 + 1)
    if (dz > 1.5 * dzmax) then
      call log_error('Upper levels may be too coarse!', __FILE__, __LINE__, pid=proc%id_model)
    end if

    do k = k0 + 1, nlev + 1
      if (k <= 2) cycle  ! Never overwrite bottom layer
      z_lev(k) = z_lev(k-1) + dz
      p_lev(k) = p0 * exp(-g * z_lev(k) / (rd * tiso))
      eta_lev(k) = (p_lev(k) - ptop) / (p0 - ptop)
    end do
    ! Force top level to model top.
    eta_lev(nlev+1) = 0.0_r8

    eta_lev = eta_lev(nlev+1:1:-1)

  end subroutine compute_eta

  pure real(r8) function compute_beta(eta, beta) result(res)

    real(r8), intent(in) :: eta
    real(r8), intent(in) :: beta

    real(r8) denom

    denom = beta * ln_cosh_stable(1.0_r8 / beta)
    res = beta * ln_cosh_stable(eta / beta) / denom

  end function compute_beta

  subroutine smooth_coord_init()

    real(r8) eta
    integer k

    if (allocated(bi)) deallocate(bi)
    if (allocated(ci)) deallocate(ci)
    if (allocated(bm)) deallocate(bm)
    if (allocated(cm)) deallocate(cm)

    allocate(bi(nlev+1)); bi = 0
    allocate(ci(nlev+1)); ci = 0
    allocate(bm(nlev  )); bm = 0
    allocate(cm(nlev  )); cm = 0

    call compute_eta(nlev, ptop, global_mesh%half_lev(1:nlev+1))

    do k = 1, nlev + 1
      eta = global_mesh%half_lev(k)
      bi(k) = compute_beta(eta, smooth_beta_b)
      ci(k) = compute_beta(eta, smooth_beta_c)
    end do

    do k = 1, nlev
      bm(k) = (bi(k) + bi(k+1)) * 0.5_r8
      cm(k) = (ci(k) + ci(k+1)) * 0.5_r8
    end do

    do k = 1, nlev
      global_mesh%full_lev(k) = (global_mesh%half_lev(k) + global_mesh%half_lev(k+1)) * 0.5_r8
    end do

    nlevp = 0
    do k = 1, nlev
      if (bm(k) == 0 .and. cm(k) == 0) nlevp = nlevp + 1
    end do

  end subroutine smooth_coord_init

  subroutine smooth_coord_final()

    if (allocated(bi)) deallocate(bi)
    if (allocated(ci)) deallocate(ci)
    if (allocated(bm)) deallocate(bm)
    if (allocated(cm)) deallocate(cm)

  end subroutine smooth_coord_final

  pure real(r8) function smooth_coord_calc_mg(k, mgs, ref_ps_perb) result(res)

    integer, intent(in) :: k
    real(r8), intent(in) :: mgs
    real(r8), intent(in), optional :: ref_ps_perb
    real(r8) eta

    eta = global_mesh%full_lev(k)
    if (present(ref_ps_perb)) then
      res = bm(k) * (mgs - ref_ps_perb - ptop) + (eta - bm(k)) * (p0 - ptop) + cm(k) * ref_ps_perb + ptop
    else
      res = bm(k) * (mgs - ptop) + (eta - bm(k)) * (p0 - ptop) + ptop
    end if

  end function smooth_coord_calc_mg

  pure real(r8) function smooth_coord_calc_mg_lev(k, mgs, ref_ps_perb) result(res)

    integer, intent(in) :: k
    real(r8), intent(in) :: mgs
    real(r8), intent(in), optional :: ref_ps_perb

    real(r8) eta

    eta = global_mesh%half_lev(k)
    if (present(ref_ps_perb)) then
      res = bi(k) * (mgs - ref_ps_perb - ptop) + (eta - bi(k)) * (p0 - ptop) + ci(k) * ref_ps_perb + ptop
    else
      res = bi(k) * (mgs - ptop) + (eta - bi(k)) * (p0 - ptop) + ptop
    end if

  end function smooth_coord_calc_mg_lev

  pure real(r8) function smooth_coord_calc_dmgdt(k, dmgsdt) result(res)

    integer, intent(in) :: k
    real(r8), intent(in) :: dmgsdt

    res = bm(k) * dmgsdt

  end function smooth_coord_calc_dmgdt

  pure real(r8) function smooth_coord_calc_dmgdt_lev(k, dmgsdt) result(res)

    integer, intent(in) :: k
    real(r8), intent(in) :: dmgsdt

    res = bi(k) * dmgsdt

  end function smooth_coord_calc_dmgdt_lev

  pure real(r8) function smooth_coord_calc_ddmgdt(k, dmgsdt) result(res)

    integer, intent(in) :: k
    real(r8), intent(in) :: dmgsdt

    res = (bi(k+1) - bi(k)) * dmgsdt

  end function smooth_coord_calc_ddmgdt

end module smooth_coord_mod
