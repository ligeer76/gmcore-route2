! ==============================================================================
! This file is part of GMCORE since 2019.
!
! GMCORE is a dynamical core for atmospheric model.
!
! GMCORE is distributed in the hope that it will be useful, but WITHOUT ANY
! WARRANTY. You may contact authors for helping or cooperation.
! ==============================================================================

module hybrid_coord_mod

  use flogger
  use const_mod, only: r8, rd
  use namelist_mod, p0 => hybrid_coord_p0
  use process_mod
  use vert_coord_levels_mod
  use hybrid_coord_test_mod
  use hybrid_coord_ecmwf_mod
  use mars_vert_coord_mod
  use deep_atmosphere_metrics_mod, only: deep_radius_from_geopotential, deep_j_from_radius, &
    deep_set_reference_geopotential

  implicit none

  private

  public hybrid_coord_init
  public hybrid_coord_final
  public hybrid_coord_calc_mg
  public hybrid_coord_calc_mg_lev
  public hybrid_coord_calc_dmgdt
  public hybrid_coord_calc_dmgdt_lev
  public hybrid_coord_calc_ddmgdt
  public hyai, hybi, hyam, hybm
  public amai, bmai, amam, bmam
  public hybrid_coord_set_deep_coefficients
  public hybrid_coord_set_deep_reference

  real(r8), allocatable, target, dimension(:) :: hyai
  real(r8), allocatable, target, dimension(:) :: hybi
  real(r8), allocatable, target, dimension(:) :: hyam
  real(r8), allocatable, target, dimension(:) :: hybm
  ! Effective Route 2 coefficients in Pa form: Pi=A_M+B_M Pi_s.
  real(r8), allocatable, target, dimension(:) :: amai
  real(r8), allocatable, target, dimension(:) :: bmai
  real(r8), allocatable, target, dimension(:) :: amam
  real(r8), allocatable, target, dimension(:) :: bmam

  namelist /hybrid_coord/ &
    hyai, hybi, hyam, hybm

  real(r8) :: local_ptop = 0

contains

  subroutine hybrid_coord_init(namelist_file, template)

    character(*), intent(in), optional :: namelist_file
    character(*), intent(in), optional :: template

    integer k, ierr

    if (allocated(hyai)) deallocate(hyai)
    if (allocated(hybi)) deallocate(hybi)
    if (allocated(hyam)) deallocate(hyam)
    if (allocated(hybm)) deallocate(hybm)
    if (allocated(amai)) deallocate(amai)
    if (allocated(bmai)) deallocate(bmai)
    if (allocated(amam)) deallocate(amam)
    if (allocated(bmam)) deallocate(bmam)

    allocate(hyai(nlev+1)); hyai = 0
    allocate(hybi(nlev+1)); hybi = 0
    allocate(hyam(nlev  )); hyam = 0
    allocate(hybm(nlev  )); hybm = 0
    allocate(amai(nlev+1)); amai = 0
    allocate(bmai(nlev+1)); bmai = 0
    allocate(amam(nlev  )); amam = 0
    allocate(bmam(nlev  )); bmam = 0

    if (present(namelist_file)) then
      open(10, file=namelist_file, status='old')
      read(10, nml=hybrid_coord, iostat=ierr)
      close(10)
    end if

    if (present(template)) then
      select case (template)
      case ('test_l15')
        call hybrid_coord_test_l15(p0, ptop, hyai, hybi)
      case ('test_l15_2')
        call hybrid_coord_test_l15_2(p0, ptop, hyai, hybi)
      case ('test_l26')
        call hybrid_coord_test_l26(p0, ptop, hyai, hybi)
      case ('test_l30')
        call hybrid_coord_test_l30(p0, ptop, hyai, hybi)
      case ('ecmwf_l50')
        call hybrid_coord_ecmwf_l50(p0, ptop, hyai, hybi)
      case ('ecmwf_l90')
        call hybrid_coord_ecmwf_l90(p0, ptop, hyai, hybi)
      case ('supercell_l40')
        call hybrid_coord_supercell_l40(p0, ptop, hyai, hybi)
      case ('schar_l40')
        call hybrid_coord_schar_l40(p0, ptop, hyai, hybi)
      case ('schar_l60')
        call hybrid_coord_schar_l60(p0, ptop, hyai, hybi)
      case ('dcmip21_l60')
        call hybrid_coord_dcmip21_l60(p0, ptop, hyai, hybi)
      case ('dcmip31_l10')
        call hybrid_coord_dcmip31_l10(p0, ptop, hyai, hybi)
      case ('modon_l5')
        call hybrid_coord_modon_l5(p0, ptop, hyai, hybi)
      case ('waccm_l70')
        call hybrid_coord_waccm_l70(p0, ptop, hyai, hybi)
      case ('nasa56')
        call mars_vert_coord_nasa56(p0, ptop, hyai, hybi)
      case ('emars28')
        call mars_vert_coord_emars28(p0, ptop, hyai, hybi)
      case ('dcmip12')
        call hybrid_coord_dcmip12(p0, ptop, hyai, hybi)
      case ('cam_l32')
        call hybrid_coord_cam_l32(p0, ptop, hyai, hybi)
      case ('cam_l30')
        call hybrid_coord_cam_l30(p0, ptop, hyai, hybi)
      case default
        if (baroclinic) then
          call log_error('Hybrid vertical coordinate template "' // trim(template) // '" is invalid!', pid=proc%id_model)
        end if
      end select
    end if

    if ((baroclinic .or. advection) .and. nlev > 1 .and. (all(hyai == 0) .and. all(hybi == 0))) then
      call log_error('Hybrid coordinate parameters are not set!', __FILE__, __LINE__, pid=proc%id_model)
    end if

    if (all(hyam == 0)) then
      do k = 1, nlev
        hyam(k) = 0.5d0 * (hyai(k) + hyai(k+1))
        hybm(k) = 0.5d0 * (hybi(k) + hybi(k+1))
      end do
    end if

    do k = 1, nlev
      full_lev(k) = hyam(k) + hybm(k)
    end do
    do k = 1, nlev + 1
      half_lev(k) = hyai(k) + hybi(k)
    end do

    if (deep_atmosphere) call build_deep_mass_coefficients()

  end subroutine hybrid_coord_init

  subroutine hybrid_coord_final()

    if (allocated(hyai)) deallocate(hyai)
    if (allocated(hybi)) deallocate(hybi)
    if (allocated(hyam)) deallocate(hyam)
    if (allocated(hybm)) deallocate(hybm)
    if (allocated(amai)) deallocate(amai)
    if (allocated(bmai)) deallocate(bmai)
    if (allocated(amam)) deallocate(amam)
    if (allocated(bmam)) deallocate(bmam)

  end subroutine hybrid_coord_final

  pure real(r8) function hybrid_coord_calc_mg(k, mgs, ref_ps_perb) result(res)

    integer, intent(in) :: k
    real(r8), intent(in) :: mgs
    real(r8), intent(in), optional :: ref_ps_perb

    if (deep_atmosphere) then
      res = amam(k) + bmam(k) * mgs
    else
      res = hyam(k) * (p0 - local_ptop) + hybm(k) * (mgs - local_ptop) + local_ptop
    end if

  end function hybrid_coord_calc_mg

  pure real(r8) function hybrid_coord_calc_mg_lev(k, mgs, ref_ps_perb) result(res)

    integer, intent(in) :: k
    real(r8), intent(in) :: mgs
    real(r8), intent(in), optional :: ref_ps_perb

    if (deep_atmosphere) then
      res = amai(k) + bmai(k) * mgs
    else
      res = hyai(k) * (p0 - local_ptop) + hybi(k) * (mgs - local_ptop) + local_ptop
    end if

  end function hybrid_coord_calc_mg_lev

  pure real(r8) function hybrid_coord_calc_dmgdt(k, dmgsdt) result(res)

    integer, intent(in) :: k
    real(r8), intent(in) :: dmgsdt

    if (deep_atmosphere) then
      res = bmam(k) * dmgsdt
    else
      res = hybm(k) * dmgsdt
    end if

  end function hybrid_coord_calc_dmgdt

  pure real(r8) function hybrid_coord_calc_dmgdt_lev(k, dmgsdt) result(res)

    integer, intent(in) :: k
    real(r8), intent(in) :: dmgsdt

    if (deep_atmosphere) then
      res = bmai(k) * dmgsdt
    else
      res = hybi(k) * dmgsdt
    end if

  end function hybrid_coord_calc_dmgdt_lev

  pure real(r8) function hybrid_coord_calc_ddmgdt(k, dmgsdt) result(res)

    integer, intent(in) :: k
    real(r8), intent(in) :: dmgsdt

    if (deep_atmosphere) then
      res = (bmai(k+1) - bmai(k)) * dmgsdt
    else
      res = (hybi(k+1) - hybi(k)) * dmgsdt
    end if

  end function hybrid_coord_calc_ddmgdt

  subroutine build_deep_mass_coefficients()

    real(r8) :: af(nlev+1), bf(nlev+1)
    real(r8) :: pi_ref(nlev+1), pi_mass_ref(nlev+1)
    real(r8) :: phi_ref(nlev+1), jac_ref(nlev+1)
    real(r8) :: phi_ref_full(nlev)
    real(r8) :: ratio, pi_mass_surface
    integer :: k

    ! Preserve the shallow input coefficients as provenance.  The reference
    ! ordinary pressure is constructed from their actual GMCORE formula.
    do k = 1, nlev + 1
      af(k) = hyai(k) * (p0 - local_ptop) + (1.0_r8 - hybi(k)) * local_ptop
      bf(k) = hybi(k)
      pi_ref(k) = af(k) + bf(k) * deep_reference_ps
      ! Isothermal hydrostatic reference geopotential.  Phi, rather than
      ! geometric height, is the invariant input to either gravity branch.
      phi_ref(k) = rd * tiso * log(deep_reference_ps / pi_ref(k))
      jac_ref(k) = deep_j_from_radius(deep_radius_from_geopotential(phi_ref(k)))
    end do

    pi_mass_ref(1) = pi_ref(1)
    do k = 1, nlev
      pi_mass_ref(k+1) = pi_mass_ref(k) + 0.5_r8 * (jac_ref(k) + jac_ref(k+1)) * &
        (pi_ref(k+1) - pi_ref(k))
    end do
    pi_mass_surface = pi_mass_ref(nlev+1)

    do k = 1, nlev + 1
      ratio = pi_mass_ref(k) / pi_ref(k)
      amai(k) = ratio * af(k)
      bmai(k) = ratio * (deep_reference_ps / pi_mass_surface) * bf(k)
    end do
    do k = 1, nlev
      amam(k) = 0.5_r8 * (amai(k) + amai(k+1))
      bmam(k) = 0.5_r8 * (bmai(k) + bmai(k+1))
      phi_ref_full(k) = 0.5_r8 * (phi_ref(k) + phi_ref(k+1))
    end do
    call deep_set_reference_geopotential(phi_ref_full, phi_ref)

  end subroutine build_deep_mass_coefficients

  subroutine hybrid_coord_set_deep_coefficients(a_in, b_in)
    real(r8), intent(in) :: a_in(:), b_in(:)
    integer :: k

    if (size(a_in) /= nlev+1 .or. size(b_in) /= nlev+1) then
      call log_error('Route 2 restart A_M/B_M size mismatch!', pid=proc%id_model)
    end if
    amai = a_in
    bmai = b_in
    do k = 1, nlev
      amam(k) = 0.5_r8 * (amai(k) + amai(k+1))
      bmam(k) = 0.5_r8 * (bmai(k) + bmai(k+1))
    end do
  end subroutine hybrid_coord_set_deep_coefficients

  subroutine hybrid_coord_set_deep_reference(pi_ref, phi_ref)
    real(r8), intent(in) :: pi_ref(:), phi_ref(:)

    real(r8) :: af(nlev+1), bf(nlev+1), pi_mass_ref(nlev+1)
    real(r8) :: jac_ref(nlev+1), phi_ref_full(nlev), ratio
    integer :: k

    if (size(pi_ref) /= nlev+1 .or. size(phi_ref) /= nlev+1) then
      call log_error('Route 2 reference-column size mismatch!', pid=proc%id_model)
    end if
    do k = 1, nlev + 1
      af(k) = hyai(k) * (p0 - local_ptop) + (1.0_r8 - hybi(k)) * local_ptop
      bf(k) = hybi(k)
      jac_ref(k) = deep_j_from_radius(deep_radius_from_geopotential(phi_ref(k)))
    end do
    pi_mass_ref(1) = pi_ref(1)
    do k = 1, nlev
      pi_mass_ref(k+1) = pi_mass_ref(k) + 0.5_r8 * (jac_ref(k) + jac_ref(k+1)) * &
        (pi_ref(k+1) - pi_ref(k))
    end do
    do k = 1, nlev + 1
      ratio = pi_mass_ref(k) / pi_ref(k)
      amai(k) = ratio * af(k)
      bmai(k) = ratio * (deep_reference_ps / pi_mass_ref(nlev+1)) * bf(k)
    end do
    do k = 1, nlev
      amam(k) = 0.5_r8 * (amai(k) + amai(k+1))
      bmam(k) = 0.5_r8 * (bmai(k) + bmai(k+1))
      phi_ref_full(k) = 0.5_r8 * (phi_ref(k) + phi_ref(k+1))
    end do
    call deep_set_reference_geopotential(phi_ref_full, phi_ref)
  end subroutine hybrid_coord_set_deep_reference

end module hybrid_coord_mod
