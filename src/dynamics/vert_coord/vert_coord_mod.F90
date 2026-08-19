! ==============================================================================
! This file is part of GMCORE since 2019.
!
! GMCORE is a dynamical core for atmospheric model.
!
! GMCORE is distributed in the hope that it will be useful, but WITHOUT ANY
! WARRANTY. You may contact authors for helping or cooperation.
! ==============================================================================

module vert_coord_mod

  use flogger
  use const_mod
  use namelist_mod
  use process_mod
  use vert_coord_levels_mod
  use sigma_coord_mod
  use hybrid_coord_mod
  use smooth_coord_mod

  implicit none

  private

  public vert_coord_init
  public vert_coord_final
  public vert_coord_calc_mg
  public vert_coord_calc_mg_lev
  public vert_coord_calc_dmgdt
  public vert_coord_calc_dmgdt_lev
  public vert_coord_calc_ddmgdt
  public hyai, hybi, hyam, hybm, amai, bmai, amam, bmam, nlevp
  public hybrid_coord_set_deep_coefficients
  public hybrid_coord_set_deep_reference

  interface
    pure real(r8) function calc_mg_interface(k, mgs, ref_ps_perb)
      import r8
      integer, intent(in) :: k
      real(r8), intent(in) :: mgs
      real(r8), intent(in), optional :: ref_ps_perb
    end function calc_mg_interface

    pure real(r8) function calc_mg_lev_interface(k, mgs, ref_ps_perb)
      import r8
      integer, intent(in) :: k
      real(r8), intent(in) :: mgs
      real(r8), intent(in), optional :: ref_ps_perb
    end function calc_mg_lev_interface

    pure real(r8) function calc_dmgdt_interface(k, dmgsdt)
      import r8
      integer, intent(in) :: k
      real(r8), intent(in) :: dmgsdt
    end function calc_dmgdt_interface

    pure real(r8) function calc_dmgdt_lev_interface(k, dmgsdt)
      import r8
      integer, intent(in) :: k
      real(r8), intent(in) :: dmgsdt
    end function calc_dmgdt_lev_interface

    pure real(r8) function calc_ddmgdt_interface(k, dmgsdt)
      import r8
      integer, intent(in) :: k
      real(r8), intent(in) :: dmgsdt
    end function calc_ddmgdt_interface
  end interface

  procedure(calc_mg_interface       ), pointer :: vert_coord_calc_mg
  procedure(calc_mg_lev_interface   ), pointer :: vert_coord_calc_mg_lev
  procedure(calc_dmgdt_interface    ), pointer :: vert_coord_calc_dmgdt
  procedure(calc_dmgdt_lev_interface), pointer :: vert_coord_calc_dmgdt_lev
  procedure(calc_ddmgdt_interface   ), pointer :: vert_coord_calc_ddmgdt

contains

  subroutine vert_coord_init(namelist_file, scheme, template)

    character(*), intent(in), optional :: namelist_file
    character(*), intent(in), optional :: scheme
    character(*), intent(in), optional :: template

    integer k

    call vert_coord_final()

    allocate(full_lev (nlev  ))
    allocate(half_lev (nlev+1))
    allocate(full_dlev(nlev  ))
    allocate(half_dlev(nlev+1))

    if (present(scheme)) then
      if (vert_coord_scheme /= scheme .and. proc%is_root()) then
        call log_notice('Change vert_coord_scheme to ' // trim(scheme) // '.')
      end if
      vert_coord_scheme = scheme
    end if
    if (present(template)) then
      if (vert_coord_template /= template .and. proc%is_root()) then
        call log_notice('Change vert_coord_template to ' // trim(template) // '.')
      end if
      vert_coord_template = template
    else if (baroclinic .and. (vert_coord_scheme == 'hybrid' .and. vert_coord_template == 'N/A') .and. proc%is_root()) then
      call log_error('Parameter vert_coord_template is not set!')
    end if

    select case (vert_coord_scheme)
    case ('sigma')
      call sigma_coord_init(namelist_file, vert_coord_template)
      vert_coord_calc_mg        => sigma_coord_calc_mg
      vert_coord_calc_mg_lev    => sigma_coord_calc_mg_lev
      vert_coord_calc_dmgdt     => sigma_coord_calc_dmgdt
      vert_coord_calc_dmgdt_lev => sigma_coord_calc_dmgdt_lev
      vert_coord_calc_ddmgdt    => sigma_coord_calc_ddmgdt
    case ('hybrid')
      call hybrid_coord_init(namelist_file, vert_coord_template)
      vert_coord_calc_mg        => hybrid_coord_calc_mg
      vert_coord_calc_mg_lev    => hybrid_coord_calc_mg_lev
      vert_coord_calc_dmgdt     => hybrid_coord_calc_dmgdt
      vert_coord_calc_dmgdt_lev => hybrid_coord_calc_dmgdt_lev
      vert_coord_calc_ddmgdt    => hybrid_coord_calc_ddmgdt
    case ('smooth')
      call smooth_coord_init()
      vert_coord_calc_mg        => smooth_coord_calc_mg
      vert_coord_calc_mg_lev    => smooth_coord_calc_mg_lev
      vert_coord_calc_dmgdt     => smooth_coord_calc_dmgdt
      vert_coord_calc_dmgdt_lev => smooth_coord_calc_dmgdt_lev
      vert_coord_calc_ddmgdt    => smooth_coord_calc_ddmgdt
    case default
      call log_error('Invalid vert_coord_scheme: ' // trim(vert_coord_scheme) // '!', pid=proc%id_model)
    end select

    ! Set vertical level intervals.
    if (nlev > 1) then
      do k = 1, nlev
        full_dlev(k) = half_lev(k+1) - half_lev(k)
      end do
    else
      full_dlev(1) = 1
    end if
    do k = 2, nlev
      half_dlev(k) = full_lev(k) - full_lev(k-1)
    end do
    k = 1
    half_dlev(k) = full_lev(k) - half_lev(k)
    k = nlev + 1
    half_dlev(k) = half_lev(k) - full_lev(k-1)

  end subroutine vert_coord_init

  subroutine vert_coord_final()

    select case (vert_coord_scheme)
    case ('sigma')
      call sigma_coord_final()
    case ('hybrid')
      call hybrid_coord_final()
    end select

    if (allocated(full_lev )) deallocate(full_lev )
    if (allocated(half_lev )) deallocate(half_lev )
    if (allocated(full_dlev)) deallocate(full_dlev)
    if (allocated(half_dlev)) deallocate(half_dlev)

  end subroutine vert_coord_final

end module vert_coord_mod
