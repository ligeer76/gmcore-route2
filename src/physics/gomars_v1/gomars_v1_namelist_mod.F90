! ==============================================================================
! This file is part of GoMars since 2023.
!
! GoMars is a Martian general circulation model developed in Institute of
! Atmospheric Physics (IAP), Chinese Academy of Sciences (CAS).
!
! GMCORE is a dynamical core for atmospheric model used in GoMars.
!
! GoMars and GMCORE are distributed in the hope that it will be useful, but
! WITHOUT ANY WARRANTY. You may contact authors for helping or cooperation.
! ==============================================================================

module gomars_v1_namelist_mod

  use flogger
  use physics_parallel_mod
  use gomars_v1_const_mod

  implicit none

  real(r8) :: psf              = 701.0_r8  ! Reference surface pressure (Pa)
  real(r8) :: icealb           = 0.4_r8    ! Albedo of surface water ice when albfeed is true.
  real(r8) :: icethresh_depth  = 5.0_r8    ! Ice depth threshold required to change albedo (um)
  integer  :: nsplit           = 1         ! Split number for microphysics
  logical  :: use_mp           = .true.
  logical  :: cloudon          = .false.
  logical  :: active_dust      = .true.
  logical  :: co2scav          = .true.
  logical  :: active_water     = .false.
  logical  :: albfeed          = .false.
  logical  :: latent_heat      = .false.

  character(32) :: zin_file    = 'osu_zin_6x5_2011.nc'
  character(32) :: alb_file    = 'mgs_albedo.nc'
  character(32) :: npcflag_file= 'npcflag_osu_550.nc'
  character(32) :: gnd_ice_file= 'gnd_ice_map.nc'
  character(32) :: zavgtg_file = 'nasa_zavgtg.nc'

  ! Rayleigh damping relaxation time in days
  real(r8) :: trefr            = 0.5_r8

  logical  :: use_ddl          = .true.
  ! Dust devil lifting efficiency
  real(r8) :: alpha_d          = 5.0e-11_r8

  character(8) :: wsl_scheme   = 'newman'  ! newman or kmh
  logical  :: use_wsl          = .true.
  logical  :: use_wsl_newman   = .false.
  logical  :: use_wsl_kmh      = .false.
  ! Effective radius of lifted dust from the surface (um)
  real(r8) :: reff_lift_ddl    = 1.5e-6_r8
  real(r8) :: reff_lift_wsl    = 2.0e-6_r8
  ! Standard deviation of the dust distribution
  real(r8) :: dev_dst_ddl      = 0.63676_r8
  real(r8) :: dev_dst_wsl      = 0.63676_r8
  ! Standard deviation of the water ice distribution
  real(r8) :: dev_ice          = 0.30870_r8
  ! Wind stress threshold for wind stress dust lifting (Pa)
  real(r8) :: tau_thresh       = 0.04_r8
  ! Wind stress lifting efficiency
  real(r8) :: alpha_n          = 5.0e-5_r8

  namelist /gomars_v1_control/ &
    psf                      , &
    icealb                   , &
    icethresh_depth          , &
    nsplit                   , &
    use_mp                   , &
    cloudon                  , &
    active_dust              , &
    co2scav                  , &
    active_water             , &
    albfeed                  , &
    latent_heat              , &
    zin_file                 , &
    alb_file                 , &
    npcflag_file             , &
    gnd_ice_file             , &
    zavgtg_file              , &
    trefr                    , &
    use_ddl                  , &
    alpha_d                  , &
    use_wsl                  , &
    wsl_scheme               , &
    use_wsl_newman           , &
    use_wsl_kmh              , &
    reff_lift_ddl            , &
    reff_lift_wsl            , &
    dev_dst_ddl              , &
    dev_dst_wsl              , &
    dev_ice                  , &
    tau_thresh               , &
    alpha_n

contains

  subroutine gomars_v1_parse_namelist(file_path)

    character(*), intent(in) :: file_path

    integer ierr
    character(256) err_msg

    open(10, file=file_path, status='old')
    read(10, nml=gomars_v1_control, iostat=ierr, iomsg=err_msg)
    if (proc%is_root() .and. (ierr /= 0 .and. ierr /= -1)) then
      call log_error('Failed to read namelist "gomars_v1_control" in ' // trim(file_path) // ' due to ' // trim(err_msg) // '!')
    end if
    close(10)

    psl = psf

    icethresh_kgm2 = icethresh_depth * rho_ice * 1.0e-6_r8

    if (.not. active_dust) then
      use_ddl = .false.
      use_wsl = .false.
    end if

    if (use_wsl) then
      use_wsl_newman = wsl_scheme == 'newman'
      use_wsl_kmh    = wsl_scheme == 'kmh'
    end if

  end subroutine gomars_v1_parse_namelist

end module gomars_v1_namelist_mod
