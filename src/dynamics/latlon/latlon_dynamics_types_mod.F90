! ==============================================================================
! This file is part of GMCORE since 2019.
!
! GMCORE is a dynamical core for atmospheric model.
!
! GMCORE is distributed in the hope that it will be useful, but WITHOUT ANY
! WARRANTY. You may contact authors for helping or cooperation.
! ==============================================================================

module dynamics_types_mod

  use flogger
  use container
  use const_mod
  use namelist_mod
  use latlon_field_types_mod
  use tracer_types_mod

  implicit none

  private

  public latlon_dstate_type
  public latlon_dtend_type
  public latlon_pdtend_type
  public latlon_static_type
  public latlon_aux_array_type

  ! NOTE:
  !   Variables with '_lon', '_lat' and '_lev' are on the half grids on the corresponding direction.
  type latlon_dstate_type
    integer :: id = 0
    type(array_type) fields
    type(latlon_field3d_type) u_lon
    type(latlon_field3d_type) v_lat
    type(latlon_field3d_type) gz
    type(latlon_field3d_type) gz_lev
    type(latlon_field3d_type) dmg
    type(latlon_field3d_type) dmg_lev
    type(latlon_field3d_type) pt
    type(latlon_field3d_type) mg
    type(latlon_field3d_type) mg_lev
    type(latlon_field2d_type) mgs
    ! Ordinary dry hydrostatic pressure pi_h.  In Route 2 this is distinct
    ! from the prognostic deep dry-mass coordinate stored in mg/mg_lev/mgs.
    type(latlon_field3d_type) ph_dry
    type(latlon_field3d_type) ph_dry_lev
    type(latlon_field2d_type) phs_dry
    type(latlon_field3d_type) ph
    type(latlon_field3d_type) ph_lev
    type(latlon_field2d_type) phs
    ! Nonhydrostatic variable
    type(latlon_field3d_type) w
    type(latlon_field3d_type) w_lev
    type(latlon_field3d_type) p
    type(latlon_field3d_type) p_lev
    type(latlon_field2d_type) ps
    ! Total diagnostics
    real(r8) tm
    real(r8) te, te_ke, te_ie, te_pe
    real(r8) tpe
  contains
    procedure :: init  => latlon_dstate_init
    procedure :: clear => latlon_dstate_clear
    final latlon_dstate_final
  end type latlon_dstate_type

  type latlon_dtend_type
    type(array_type) fields
    type(latlon_field3d_type) dudt
    type(latlon_field3d_type) dvdt
    type(latlon_field3d_type) dgzdt
    type(latlon_field3d_type) dptdt
    type(latlon_field2d_type) dmgsdt
#ifdef OUTPUT_H1_DTEND
    type(latlon_field3d_type) dudt_coriolis
    type(latlon_field3d_type) dvdt_coriolis
    type(latlon_field3d_type) dudt_wedudeta
    type(latlon_field3d_type) dvdt_wedvdeta
    type(latlon_field3d_type) dudt_dkedx
    type(latlon_field3d_type) dvdt_dkedy
    type(latlon_field3d_type) dudt_pgf
    type(latlon_field3d_type) dvdt_pgf
#endif
    logical :: update_u   = .false.
    logical :: update_v   = .false.
    logical :: update_gz  = .false.
    logical :: update_pt  = .false.
    logical :: update_mgs = .false.
  contains
    procedure :: init        => latlon_dtend_init
    procedure :: reset_flags => latlon_dtend_reset_flags
    procedure :: clear       => latlon_dtend_clear
    final latlon_dtend_final
  end type latlon_dtend_type

  type latlon_pdtend_type
    integer :: pass = 0
    type(array_type) fields
    logical updated_u
    type(latlon_field3d_type) dudt
    logical updated_v
    type(latlon_field3d_type) dvdt
    logical updated_pt
    type(latlon_field3d_type) dptdt
    logical updated_mgs
    type(latlon_field2d_type) dmgsdt
    logical, allocatable :: updated_q(:)
    type(latlon_field4d_type) dqdt
  contains
    procedure :: init        => latlon_pdtend_init
    procedure :: reset_flags => latlon_pdtend_reset_flags
    procedure :: clear       => latlon_pdtend_clear
    final latlon_pdtend_final
  end type latlon_pdtend_type

  type latlon_static_type
    type(array_type) fields
    type(latlon_field2d_type) landmask
    ! Topography
    type(latlon_field2d_type) gzs
    type(latlon_field2d_type) zs_std
    type(latlon_field2d_type) dzsdx
    type(latlon_field2d_type) dzsdy
    ! Reference surface pressure
    type(latlon_field2d_type) ref_ps
    type(latlon_field2d_type) ref_ps_smth
    type(latlon_field2d_type) ref_ps_perb
  contains
    procedure :: init_stage1 => latlon_static_init_stage1
    procedure :: init_stage2 => latlon_static_init_stage2
    procedure :: clear       => latlon_static_clear
    final latlon_static_final
  end type latlon_static_type

  type latlon_aux_array_type
    type(array_type) fields
    ! Smagorinsky damping variables
    type(latlon_field3d_type) smag_t      ! Tension strain
    type(latlon_field3d_type) smag_s      ! Shear strain on vertex
    type(latlon_field3d_type) dudx, dudy
    type(latlon_field3d_type) dvdx, dvdy
    type(latlon_field3d_type) dptdx, dptdy
    ! Laplacian damping variables
    type(latlon_field2d_type) g_2d
    type(latlon_field2d_type) fx_2d
    type(latlon_field2d_type) fy_2d
    type(latlon_field2d_type) df_2d
    type(latlon_field3d_type) g_3d
    type(latlon_field3d_type) fx_3d
    type(latlon_field3d_type) fy_3d
    type(latlon_field3d_type) g_3d_lon
    type(latlon_field3d_type) fx_3d_lon
    type(latlon_field3d_type) fy_3d_lon
    type(latlon_field3d_type) g_3d_lat
    type(latlon_field3d_type) fx_3d_lat
    type(latlon_field3d_type) fy_3d_lat
    type(latlon_field3d_type) g_3d_lev
    type(latlon_field3d_type) fx_3d_lev
    type(latlon_field3d_type) fy_3d_lev
    ! Other variables
    type(latlon_field3d_type) u           ! Zonal wind speed at cell center (m s-1)
    type(latlon_field3d_type) v           ! Meridional wind speed at cell center (m s-1)
    type(latlon_field3d_type) v_lon       ! Meridional wind speed at lon edge (m s-1)
    type(latlon_field3d_type) u_lat       ! Zonal wind speed at lat edge (m s-1)
    type(latlon_field3d_type) we_lev      ! Vertical coordinate speed (s-1)
    type(latlon_field3d_type) t           ! Temperature (K)
    type(latlon_field3d_type) tv          ! Virtual temperature (K)
    type(latlon_field3d_type) rhod        ! Dry-air density (kg m-3)
    ! Route 2 geometry diagnosed from prognostic geopotential.
    type(latlon_field3d_type) r, r_lev
    type(latlon_field3d_type) chi, chi_lev
    type(latlon_field3d_type) grav, grav_lev
    type(latlon_field3d_type) cap_c, cap_c_lev
    type(latlon_field3d_type) jac, jac_lev
    type(latlon_field3d_type) dchi
    type(latlon_field3d_type) p_solver_residual
    type(latlon_field3d_type) ke          ! Kinetic energy
    type(latlon_field3d_type) pv_lon      ! Potential vorticity on zonal edge
    type(latlon_field3d_type) pv_lat      ! Potential vorticity on merdional edge
    type(latlon_field3d_type) dmg_lon     ! Mass on zonal edge
    type(latlon_field3d_type) dmg_lat     ! Mass on merdional edge
    type(latlon_field3d_type) dmg_vtx     ! Mass on vertex
    type(latlon_field3d_type) pk_lev      ! Exner pressure on half levels
    type(latlon_field3d_type) mfz         ! Vertical mass flux on full levels
    type(latlon_field3d_type) mfz_lev     ! Vertical mass flux on half levels
    type(latlon_field3d_type) mfz_lev_lon ! Vertical coordinate speed multiplied by 𝛛π/𝛛η on zonal edge
    type(latlon_field3d_type) mfz_lev_lat ! Vertical coordinate speed multiplied by 𝛛π/𝛛η on merdional edge
    type(latlon_field3d_type) mfx_lon     ! Normal mass flux on zonal edge
    type(latlon_field3d_type) mfy_lat     ! Normal mass flux on merdional edge
    ! Momentum-form flux view: Delta Pi V = (r/a) F_mass.
    type(latlon_field3d_type) mfx_mom_lon
    type(latlon_field3d_type) mfy_mom_lat
    type(latlon_field3d_type) u_metric_lon ! (a/r)u for trajectories/CFL
    type(latlon_field3d_type) v_metric_lat ! (a/r)v for trajectories/CFL
    type(latlon_field3d_type) vor         ! Vorticity (s-1)
    type(latlon_field3d_type) pv          ! Potential vorticity
    type(latlon_field3d_type) div         ! Divergence (s-1)
    type(latlon_field3d_type) div2        ! Laplacian of divergence (s-1)
    type(latlon_field3d_type) dmf         ! Mass flux divergence on full level (Pa s-1)
    type(latlon_field3d_type) dmf_lev     ! Mass flux divergence on half level (Pa s-1)
    type(latlon_field3d_type) omg         ! Vertical pressure velocity (Pa s-1)
    ! Tendencies from damping processes
    type(latlon_field3d_type) dudt_damp
    type(latlon_field3d_type) dvdt_damp
    type(latlon_field3d_type) dwdt_damp
    type(latlon_field3d_type) dptdt_damp
    ! Perturbed quantities for calculating HPGF
    type(latlon_field3d_type) p_ptb
    type(latlon_field3d_type) gz_ptb
    type(latlon_field3d_type) dp_ptb
    type(latlon_field3d_type) dmg_ptb
    type(latlon_field3d_type) ad_ptb
    ! Nonhydrostatic variables
    type(latlon_field3d_type) u_lev_lon
    type(latlon_field3d_type) v_lev_lat
    type(latlon_field3d_type) mfx_lev_lon
    type(latlon_field3d_type) mfy_lev_lat
    type(latlon_field3d_type) adv_w_lev
    type(latlon_field3d_type) adv_gz_lev
  contains
    procedure :: init  => latlon_aux_array_init
    procedure :: clear => latlon_aux_array_clear
    final latlon_aux_array_final
  end type latlon_aux_array_type

contains

  subroutine latlon_dstate_init(this, filter_mesh, filter_halo, mesh, halo)

    class(latlon_dstate_type), intent(inout), target :: this
    type(latlon_mesh_type), intent(in) :: filter_mesh
    type(latlon_halo_type), intent(in) :: filter_halo(:)
    type(latlon_mesh_type), intent(in) :: mesh
    type(latlon_halo_type), intent(in) :: halo(:)

    character(field_name_len     ) name
    character(field_long_name_len) long_name
    character(field_units_len    ) units

    call this%clear()

    this%fields = array(40)

    call append_field(this%fields                                            , &
      name              ='u_lon'                                             , &
      long_name         ='Zonal wind component'                              , &
      units             ='m s-1'                                             , &
      loc               ='lon'                                               , &
      mesh              =mesh                                                , &
      halo              =halo                                                , &
      halo_diagonal     =.true.                                              , &
      output            ='h1'                                                , &
      restart           =.true.                                              , &
      field             =this%u_lon                                          )
    call append_field(this%fields                                            , &
      name              ='v_lat'                                             , &
      long_name         ='Meridional wind component'                         , &
      units             ='m s-1'                                             , &
      loc               ='lat'                                               , &
      mesh              =mesh                                                , &
      halo              =halo                                                , &
      halo_diagonal     =.true.                                              , &
      output            ='h1'                                                , &
      restart           =.true.                                              , &
      field             =this%v_lat                                          )
    if (nonhydrostatic) then
      call append_field(this%fields                                          , &
        name            ='gz'                                                , &
        long_name       ='Geopotential'                                      , &
        units           ='m2 s-2'                                            , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h0'                                                , &
        restart         =.true.                                              , & ! FIXME: Revise this.
        field           =this%gz                                             )
      call append_field(this%fields                                          , &
        name            ='gz_lev'                                            , &
        long_name       ='Geopotential'                                      , &
        units           ='m2 s-2'                                            , &
        loc             ='lev'                                               , &
        mesh            =filter_mesh                                         , &
        halo            =filter_halo                                         , &
        halo_cross_pole =.true.                                              , &
        output          ='h0'                                                , &
        restart         =.true.                                              , &
        field           =this%gz_lev                                         )
    else
      call append_field(this%fields                                          , &
        name            ='gz'                                                , &
        long_name       ='Geopotential'                                      , &
        units           ='m2 s-2'                                            , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        halo_diagonal   =.not. baroclinic .and. .not. advection              , &
        output          ='h0'                                                , &
        restart         =.false.                                             , &
        field           =this%gz                                             )
      call append_field(this%fields                                          , &
        name            ='gz_lev'                                            , &
        long_name       ='Geopotential'                                      , &
        units           ='m2 s-2'                                            , &
        loc             ='lev'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h0'                                                , &
        restart         =.true.                                              , &
        field           =this%gz_lev                                         )
    end if
    if (advection) then
      call append_field(this%fields                                          , &
        name            ='dmg'                                               , &
        long_name       ='Dry-air weight'                                    , &
        units           ='Pa'                                                , &
        loc             ='cell'                                              , &
        mesh            =filter_mesh                                         , &
        halo            =filter_halo                                         , &
        output          ='h1'                                                , &
        restart         =.false.                                             , &
        field           =this%dmg                                            )
    else
      call append_field(this%fields                                          , &
        name            ='dmg'                                               , &
        long_name       ='Dry-air weight'                                    , &
        units           ='Pa'                                                , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h1'                                                , &
        restart         =.false.                                             , &
        field           =this%dmg                                            )
    end if
    if (baroclinic .or. advection) then
      call append_field(this%fields                                          , &
        name            ='dmg_lev'                                           , &
        long_name       ='Dry-air weight'                                    , &
        units           ='Pa'                                                , &
        loc             ='lev'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%dmg_lev                                        )
    end if
    if (baroclinic .or. advection) then
      call append_field(this%fields                                          , &
        name            ='pt'                                                , &
        long_name       ='Modified potential temperature'                    , &
        units           ='K'                                                 , &
        loc             ='cell'                                              , &
        mesh            =filter_mesh                                         , &
        halo            =filter_halo                                         , &
        halo_cross_pole =.true.                                              , &
        output          ='h0'                                                , &
        restart         =.true.                                              , &
        field           =this%pt                                             )
    end if
    call append_field(this%fields                                            , &
      name              ='mg'                                                , &
      long_name         ='Dry-air weight'                                    , &
      units             ='Pa'                                                , &
      loc               ='cell'                                              , &
      mesh              =mesh                                                , &
      halo              =halo                                                , &
      output            =''                                                  , &
      restart           =.false.                                             , &
      field             =this%mg                                             )
    if (baroclinic .or. advection) then
      call append_field(this%fields                                          , &
        name            ='mg_lev'                                            , &
        long_name       ='Dry-air weight'                                    , &
        units           ='Pa'                                                , &
        loc             ='lev'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%mg_lev                                         )
    end if
    if (baroclinic .or. advection) then
      call append_field(this%fields                                          , &
        name            ='mgs'                                               , &
        long_name       ='Dry-air weight on surface'                         , &
        units           ='Pa'                                                , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        halo_diagonal   =.true.                                              , &
        output          ='h1'                                                , &
        restart         =.true.                                              , &
        field           =this%mgs                                            )
    end if
    if (baroclinic) then
      call append_field(this%fields                                          , &
        name            ='ph_dry'                                            , &
        long_name       ='Ordinary dry hydrostatic pressure'                 , &
        units           ='Pa'                                                , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h0'                                                , &
        restart         =.false.                                             , &
        field           =this%ph_dry                                         )
      call append_field(this%fields                                          , &
        name            ='ph_dry_lev'                                        , &
        long_name       ='Ordinary dry hydrostatic pressure'                 , &
        units           ='Pa'                                                , &
        loc             ='lev'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h1'                                                , &
        restart         =.false.                                             , &
        field           =this%ph_dry_lev                                     )
      call append_field(this%fields                                          , &
        name            ='phs_dry'                                           , &
        long_name       ='Ordinary dry hydrostatic surface pressure'         , &
        units           ='Pa'                                                , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h0'                                                , &
        restart         =.false.                                             , &
        field           =this%phs_dry                                        )
      call this%phs_dry%link(this%ph_dry_lev, mesh%half_nlev)
    end if
    if (baroclinic .or. advection) then
      call append_field(this%fields                                          , &
        name            ='ph'                                                , &
        long_name       ='Hydrostatic pressure'                              , &
        units           ='Pa'                                                , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h0'                                                , &
        restart         =.false.                                             , &
        field           =this%ph                                             )
    end if
    if (baroclinic .or. advection) then
      call append_field(this%fields                                          , &
        name            ='ph_lev'                                            , &
        long_name       ='Hydrostatic pressure'                              , &
        units           ='Pa'                                                , &
        loc             ='lev'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h1'                                                , &
        restart         =.false.                                             , &
        field           =this%ph_lev                                         )
    end if
    if (baroclinic) then
      call append_field(this%fields                                          , &
        name            ='phs'                                               , &
        long_name       ='Hydrostatic pressure on surface'                   , &
        units           ='Pa'                                                , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h0'                                                , &
        restart         =.false.                                             , &
        field           =this%phs                                            )
      call this%phs%link(this%ph_lev, mesh%half_nlev)
    end if
    if (nonhydrostatic) then
      call append_field(this%fields                                          , &
        name            ='w'                                                 , &
        long_name       ='Vertical wind speed'                               , &
        units           ='m s-1'                                             , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%w                                              )
      call append_field(this%fields                                          , &
        name            ='w_lev'                                             , &
        long_name       ='Vertical wind speed'                               , &
        units           ='m s-1'                                             , &
        loc             ='lev'                                               , &
        mesh            =filter_mesh                                         , &
        halo            =filter_halo                                         , &
        halo_cross_pole =.true.                                              , &
        output          ='h0'                                                , &
        restart         =.true.                                              , &
        field           =this%w_lev                                          )
    end if
    if (hydrostatic) then
      call append_field(this%fields                                          , &
        name            ='p'                                                 , &
        long_name       ='Pressure'                                          , &
        units           ='Pa'                                                , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%p                                              , &
        link            =this%ph                                             )
    else if (nonhydrostatic) then
      call append_field(this%fields                                          , &
        name            ='p'                                                 , &
        long_name       ='Pressure'                                          , &
        units           ='Pa'                                                , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h0'                                                , &
        restart         =.true.                                              , &
        field           =this%p                                              )
    end if
    if (hydrostatic) then
      call append_field(this%fields                                          , &
        name            ='p_lev'                                             , &
        long_name       ='Pressure'                                          , &
        units           ='Pa'                                                , &
        loc             ='lev'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%p_lev                                          , &
        link            =this%ph_lev                                         )
    else if (nonhydrostatic) then
      call append_field(this%fields                                          , &
        name            ='p_lev'                                             , &
        long_name       ='Pressure'                                          , &
        units           ='Pa'                                                , &
        loc             ='lev'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h1'                                                , &
        restart         =.false.                                             , &
        field           =this%p_lev                                          )
    end if
    if (hydrostatic) then
      call append_field(this%fields                                          , &
        name            ='ps'                                                , &
        long_name       ='Surface pressure'                                  , &
        units           ='Pa'                                                , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%ps                                             , &
        link            =this%phs                                            )
    else if (nonhydrostatic) then
      call append_field(this%fields                                          , &
        name            ='ps'                                                , &
        long_name       ='Surface pressure'                                  , &
        units           ='Pa'                                                , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%ps                                             )
        call this%ps%link(this%p_lev, mesh%half_nlev)
    end if
    if (deep_atmosphere) then
      this%mgs%long_name    = 'Deep dry-mass surface coordinate Pi_m,s'
      this%mg%long_name     = 'Deep dry-mass coordinate Pi_m'
      this%mg_lev%long_name = 'Deep dry-mass interface coordinate Pi_m'
      this%dmg%long_name    = 'Deep dry-mass layer thickness Delta Pi_m'
      this%dmg_lev%long_name= 'Deep dry-mass full-to-full thickness'
    end if

  end subroutine latlon_dstate_init

  subroutine latlon_dstate_clear(this)

    class(latlon_dstate_type), intent(inout) :: this

    class(*), pointer :: field
    integer i

    do i = 1, this%fields%size
      field => this%fields%value_at(i)
      select type (field)
      type is (latlon_field2d_type)
        call field%clear()
      type is (latlon_field3d_type)
        call field%clear()
      type is (latlon_field4d_type)
        call field%clear()
      end select
    end do
    call this%fields%clear()

  end subroutine latlon_dstate_clear

  subroutine latlon_dstate_final(this)

    type(latlon_dstate_type), intent(inout) :: this

    call this%clear()

  end subroutine latlon_dstate_final

  subroutine latlon_dtend_init(this, filter_mesh, filter_halo, mesh, halo)

    class(latlon_dtend_type), intent(inout) :: this
    type(latlon_mesh_type), intent(in) :: filter_mesh
    type(latlon_halo_type), intent(in) :: filter_halo(:)
    type(latlon_mesh_type), intent(in) :: mesh
    type(latlon_halo_type), intent(in) :: halo(:)

    character(field_name_len     ) name
    character(field_long_name_len) long_name
    character(field_units_len    ) units

    call this%clear()

    this%fields = array(30)

    call append_field(this%fields                                            , &
      name              ='dudt'                                              , &
      long_name         ='Dynamic tendency of u'                             , &
      units             ='m s-2'                                             , &
      loc               ='lon'                                               , &
      mesh              =filter_mesh                                         , &
      halo              =filter_halo                                         , &
      output            ='h1'                                                , &
      restart           =.false.                                             , &
      field             =this%dudt                                           )
    call append_field(this%fields                                            , &
      name              ='dvdt'                                              , &
      long_name         ='Dynamic tendency of v'                             , &
      units             ='m s-2'                                             , &
      loc               ='lat'                                               , &
      mesh              =filter_mesh                                         , &
      halo              =filter_halo                                         , &
      output            ='h1'                                                , &
      restart           =.false.                                             , &
      field             =this%dvdt                                           )
    if (baroclinic) then
      call append_field(this%fields                                          , &
        name            ='dptdt'                                             , &
        long_name       ='Dynamic tendency of pt'                            , &
        units           ='K s-1'                                             , &
        loc             ='cell'                                              , &
        mesh            =filter_mesh                                         , &
        halo            =filter_halo                                         , &
        output          ='h1'                                                , &
        restart         =.false.                                             , &
        field           =this%dptdt                                          )
      call append_field(this%fields                                          , &
        name            ='dmgsdt'                                            , &
        long_name       ='Dynamic tendency of mgs'                           , &
        units           ='Pa s-1'                                            , &
        loc             ='cell'                                              , &
        mesh            =filter_mesh                                         , &
        halo            =filter_halo                                         , &
        output          ='h1'                                                , &
        restart         =.false.                                             , &
        field           =this%dmgsdt                                         )
    end if

    if (.not. baroclinic) then
      call append_field(this%fields                                          , &
        name            ='dgzdt'                                             , &
        long_name       ='Dynamic tendency of gz'                            , &
        units           ='m2 s-2'                                            , &
        loc             ='cell'                                              , &
        mesh            =filter_mesh                                         , &
        halo            =filter_halo                                         , &
        output          ='h1'                                                , &
        restart         =.false.                                             , &
        field           =this%dgzdt                                            )
    end if

#ifdef OUTPUT_H1_DTEND
    call append_field(this%fields                                            , &
      name              ='dudt_coriolis'                                     , &
      long_name         ='Dynamic tendency of u due to Coriolis force'       , &
      units             ='m s-2'                                             , &
      loc               ='lon'                                               , &
      mesh              =mesh                                                , &
      halo              =halo                                                , &
      output            ='h1'                                                , &
      restart           =.false.                                             , &
      field             =this%dudt_coriolis                                  )
    call append_field(this%fields                                            , &
      name              ='dvdt_coriolis'                                     , &
      long_name         ='Dynamic tendency of v due to Coriolis force'       , &
      units             ='m s-2'                                             , &
      loc               ='lat'                                               , &
      mesh              =mesh                                                , &
      halo              =halo                                                , &
      output            ='h1'                                                , &
      restart           =.false.                                             , &
      field             =this%dvdt_coriolis                                  )
    call append_field(this%fields                                            , &
      name              ='dudt_dkedx'                                        , &
      long_name         ='Dynamic tendency of u due to kinetic gradient'     , &
      units             ='m s-2'                                             , &
      loc               ='lon'                                               , &
      mesh              =mesh                                                , &
      halo              =halo                                                , &
      output            ='h1'                                                , &
      restart           =.false.                                             , &
      field             =this%dudt_dkedx                                     )
    call append_field(this%fields                                            , &
      name              ='dvdt_dkedy'                                        , &
      long_name         ='Dynamic tendency of v due to kinetic gradient'     , &
      units             ='m s-2'                                             , &
      loc               ='lat'                                               , &
      mesh              =mesh                                                , &
      halo              =halo                                                , &
      output            ='h1'                                                , &
      restart           =.false.                                             , &
      field             =this%dvdt_dkedy                                     )
    call append_field(this%fields                                            , &
      name              ='dudt_pgf'                                          , &
      long_name         ='Dynamic tendency of u due to PGF'                  , &
      units             ='m s-2'                                             , &
      loc               ='lon'                                               , &
      mesh              =mesh                                                , &
      halo              =halo                                                , &
      output            ='h1'                                                , &
      restart           =.false.                                             , &
      field             =this%dudt_pgf                                       )
    call append_field(this%fields                                            , &
      name              ='dvdt_pgf'                                          , &
      long_name         ='Dynamic tendency of v due to PGF'                  , &
      units             ='m s-2'                                             , &
      loc               ='lat'                                               , &
      mesh              =mesh                                                , &
      halo              =halo                                                , &
      output            ='h1'                                                , &
      restart           =.false.                                             , &
      field             =this%dvdt_pgf                                       )
    if (baroclinic) then
      call append_field(this%fields                                          , &
        name            ='dudt_wedudeta'                                     , &
        long_name       ='Dynamic tendency of u due to vertical advection'   , &
        units           ='m s-2'                                             , &
        loc             ='lon'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h1'                                                , &
        restart         =.false.                                             , &
        field           =this%dudt_wedudeta                                  )
      call append_field(this%fields                                          , &
        name            ='dvdt_wedvdeta'                                     , &
        long_name       ='Dynamic tendency of v due to vertical advection'   , &
        units           ='m s-2'                                             , &
        loc             ='lat'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h1'                                                , &
        restart         =.false.                                             , &
        field           =this%dvdt_wedvdeta                                  )
    end if
#endif

  end subroutine latlon_dtend_init

  subroutine latlon_dtend_reset_flags(this, pass)

    class(latlon_dtend_type), intent(inout) :: this
    integer, intent(in) :: pass

    select case (pass)
    case (forward_pass)
      this%dudt%d = 0
      this%dvdt%d = 0

      this%update_u   = .false.
      this%update_v   = .false.
      this%update_gz  = .false.
      this%update_pt  = .false.
      this%update_mgs = .false.
    case (backward_pass)
      this%update_gz  = .false.
      this%update_pt  = .false.
      this%update_mgs = .false.
    case default
      call log_error('Unsupportted branch!', __FILE__, __LINE__)
    end select

  end subroutine latlon_dtend_reset_flags

  subroutine latlon_dtend_clear(this)

    class(latlon_dtend_type), intent(inout) :: this

    class(*), pointer :: field
    integer i

    do i = 1, this%fields%size
      field => this%fields%value_at(i)
      select type (field)
      type is (latlon_field2d_type)
        call field%clear()
      type is (latlon_field3d_type)
        call field%clear()
      type is (latlon_field4d_type)
        call field%clear()
      end select
    end do
    call this%fields%clear()

  end subroutine latlon_dtend_clear

  subroutine latlon_dtend_final(this)

    type(latlon_dtend_type), intent(inout) :: this

    call this%clear()

  end subroutine latlon_dtend_final

  subroutine latlon_pdtend_init(this, pass, filter_mesh, filter_halo, mesh, halo)

    class(latlon_pdtend_type), intent(inout) :: this
    integer, intent(in) :: pass
    type(latlon_mesh_type), intent(in) :: filter_mesh
    type(latlon_halo_type), intent(in) :: filter_halo(:)
    type(latlon_mesh_type), intent(in) :: mesh
    type(latlon_halo_type), intent(in) :: halo(:)

    call this%clear()

    this%pass = pass
    call append_field(this%fields                                            , &
      name              ='dudt_phys_pass'//to_str(this%pass)                 , &
      long_name         ='Physics tendency of u'                             , &
      units             ='m s-2'                                             , &
      loc               ='cell'                                              , &
      mesh              =mesh                                                , &
      halo              =halo                                                , &
      output            ='h1'                                                , &
      restart           =.true.                                              , &
      field             =this%dudt                                           )
    call append_field(this%fields                                            , &
      name              ='dvdt_phys_pass'//to_str(this%pass)                 , &
      long_name         ='Physics tendency of v'                             , &
      units             ='m s-2'                                             , &
      loc               ='cell'                                              , &
      mesh              =mesh                                                , &
      halo              =halo                                                , &
      output            ='h1'                                                , &
      restart           =.true.                                              , &
      field             =this%dvdt                                           )
    call append_field(this%fields                                            , &
      name              ='dptdt_phys_pass'//to_str(this%pass)                , &
      long_name         ='Physics tendency of pt'                            , &
      units             ='K s-1'                                             , &
      loc               ='cell'                                              , &
      mesh              =mesh                                                , &
      halo              =halo                                                , &
      output            ='h1'                                                , &
      restart           =.true.                                              , &
      field             =this%dptdt                                          )
    call append_field(this%fields                                            , &
      name              ='dmgsdt_phys_pass'//to_str(this%pass)               , &
      long_name         ='Physics tendency of mgs'                           , &
      units             ='Pa s-1'                                            , &
      loc               ='cell'                                              , &
      mesh              =filter_mesh                                         , &
      halo              =filter_halo                                         , &
      output            ='h1'                                                , &
      restart           =.true.                                              , &
      field             =this%dmgsdt                                         )
    call append_field(this%fields                                            , &
      name              ='dqdt_phys_pass'//to_str(this%pass)                 , &
      long_name         ='Physics tendency of q'                             , &
      units             ='kg kg-1 s-1'                                       , &
      loc               ='cell'                                              , &
      mesh              =mesh                                                , &
      halo              =halo                                                , &
      dim4_name         ='tracers'                                           , &
      dim4_size         =ntracers                                            , &
      var4_names        =tracer_names                                        , &
      output            ='h1'                                                , &
      restart           =.true.                                              , &
      field             =this%dqdt                                           )
    if (allocated(this%updated_q)) deallocate(this%updated_q)
    allocate(this%updated_q(ntracers))

  end subroutine latlon_pdtend_init

  subroutine latlon_pdtend_reset_flags(this)

    class(latlon_pdtend_type), intent(inout) :: this

    this%updated_u   = .false.
    this%updated_v   = .false.
    this%updated_pt  = .false.
    this%updated_mgs = .false.
    if (allocated(this%updated_q)) this%updated_q = .false.

  end subroutine latlon_pdtend_reset_flags

  subroutine latlon_pdtend_clear(this)

    class(latlon_pdtend_type), intent(inout) :: this

    class(*), pointer :: field
    integer i

    this%pass        = 0
    do i = 1, this%fields%size
      field => this%fields%value_at(i)
      select type (field)
      type is (latlon_field2d_type)
        call field%clear()
      type is (latlon_field3d_type)
        call field%clear()
      type is (latlon_field4d_type)
        call field%clear()
      end select
    end do
    call this%reset_flags()
    if (allocated(this%updated_q)) deallocate(this%updated_q)
    call this%fields%clear()

  end subroutine latlon_pdtend_clear

  subroutine latlon_pdtend_final(this)

    type(latlon_pdtend_type), intent(inout) :: this

    call this%clear()

  end subroutine latlon_pdtend_final

  subroutine latlon_static_init_stage1(this, filter_mesh, filter_halo, mesh, halo)

    class(latlon_static_type), intent(inout) :: this
    type(latlon_mesh_type), intent(in) :: filter_mesh
    type(latlon_halo_type), intent(in) :: filter_halo(:)
    type(latlon_mesh_type), intent(in) :: mesh
    type(latlon_halo_type), intent(in) :: halo(:)

    call this%clear()

    this%fields = array(30)

    call append_field(this%fields                                            , &
      name              ='gzs'                                               , &
      long_name         ='Surface geopotential'                              , &
      units             ='m2 s-2'                                            , &
      loc               ='cell'                                              , &
      mesh              =filter_mesh                                         , &
      halo              =filter_halo                                         , &
      halo_diagonal     =.true.                                              , &
      output            ='h0'                                                , &
      restart           =.true.                                              , &
      field             =this%gzs                                            )
    if (.not. advection) then
      call append_field(this%fields                                          , &
        name            ='landmask'                                          , &
        long_name       ='Land mask'                                         , &
        units           ='1'                                                 , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h0'                                                , &
        restart         =.true.                                              , &
        field           =this%landmask                                       )
      call append_field(this%fields                                          , &
        name            ='zs_std'                                            , &
        long_name       ='Subgrid variance of zs'                            , &
        units           ='m2 s-2'                                            , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h0'                                                , &
        restart         =.true.                                              , &
        field           =this%zs_std                                         )
      call append_field(this%fields                                          , &
        name            ='dzsdx'                                             , &
        long_name       ='Zonal gradient of zs'                              , &
        units           ='1'                                                 , &
        loc             ='lon'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h0'                                                , &
        restart         =.true.                                              , &
        field           =this%dzsdx)
      call append_field(this%fields                                          , &
        name            ='dzsdy'                                             , &
        long_name       ='Meridional gradient of zs'                         , &
        units           ='1'                                                 , &
        loc             ='lat'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h0'                                                , &
        restart         =.true.                                              , &
        field           =this%dzsdy                                          )
    end if
    call append_field(this%fields                                            , &
      name              ='ref_ps'                                            , &
      long_name         ='Reference surface pressure'                        , &
      units             ='Pa'                                                , &
      loc               ='cell'                                              , &
      mesh              =mesh                                                , &
      halo              =halo                                                , &
      halo_diagonal     =.true.                                              , &
      output            ='h1'                                                , &
      restart           =.true.                                              , &
      field             =this%ref_ps                                         )
    call append_field(this%fields                                            , &
      name              ='ref_ps_smth'                                       , &
      long_name         ='Smoothed reference surface pressure'               , &
      units             ='Pa'                                                , &
      loc               ='cell'                                              , &
      mesh              =mesh                                                , &
      halo              =halo                                                , &
      halo_diagonal     =.true.                                              , &
      output            ='h1'                                                , &
      restart           =.true.                                              , &
      field             =this%ref_ps_smth                                    )
    call append_field(this%fields                                            , &
      name              ='ref_ps_perb'                                       , &
      long_name         ='Perturbation of reference surface pressure'        , &
      units             ='Pa'                                                , &
      loc               ='cell'                                              , &
      mesh              =mesh                                                , &
      halo              =halo                                                , &
      halo_diagonal     =.true.                                              , &
      output            ='h1'                                                , &
      restart           =.true.                                              , &
      field             =this%ref_ps_perb                                    )

  end subroutine latlon_static_init_stage1

  subroutine latlon_static_init_stage2(this, mesh)

    class(latlon_static_type), intent(inout) :: this
    type(latlon_mesh_type), intent(in) :: mesh

  end subroutine latlon_static_init_stage2

  subroutine latlon_static_clear(this)

    class(latlon_static_type), intent(inout) :: this

    class(*), pointer :: field
    integer i

    do i = 1, this%fields%size
      field => this%fields%value_at(i)
      select type (field)
      type is (latlon_field2d_type)
        call field%clear()
      type is (latlon_field3d_type)
        call field%clear()
      type is (latlon_field4d_type)
        call field%clear()
      end select
    end do
    call this%fields%clear()

  end subroutine latlon_static_clear

  subroutine latlon_static_final(this)

    type(latlon_static_type), intent(inout) :: this

    call this%clear()

  end subroutine latlon_static_final

  subroutine latlon_aux_array_init(this, filter_mesh, filter_halo, mesh, halo)

    class(latlon_aux_array_type), intent(inout) :: this
    type(latlon_mesh_type), intent(in) :: filter_mesh
    type(latlon_halo_type), intent(in) :: filter_halo(:)
    type(latlon_mesh_type), intent(in) :: mesh
    type(latlon_halo_type), intent(in) :: halo(:)

    call this%clear()

    this%fields = array(80)

    if (use_smag_damp) then
      call append_field(this%fields                                          , &
        name            ='smag_t'                                            , &
        long_name       ='Tension of horizontal wind for Smagorinsky damping', &
        units           ='s-2'                                               , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        restart         =.false.                                             , &
        field           =this%smag_t                                         )
      call append_field(this%fields                                          , &
        name            ='smag_s'                                            , &
        long_name       ='Shear of horizontal wind for Smagorinsky damping'  , &
        units           ='s-2'                                               , &
        loc             ='vtx'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        restart         =.false.                                             , &
        field           =this%smag_s                                         )
      call append_field(this%fields                                          , &
        name            ='dudx'                                              , &
        long_name       ='dudx'                                              , &
        units           ='s-1'                                               , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h1'                                                , &
        restart         =.false.                                             , &
        field           =this%dudx                                           )
      call append_field(this%fields                                          , &
        name            ='dudy'                                              , &
        long_name       ='dudy'                                              , &
        units           ='s-1'                                               , &
        loc             ='vtx'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h1'                                                , &
        restart         =.false.                                             , &
        field           =this%dudy                                           )
      call append_field(this%fields                                          , &
        name            ='dvdx'                                              , &
        long_name       ='dvdx'                                              , &
        units           ='s-1'                                               , &
        loc             ='vtx'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h1'                                                , &
        restart         =.false.                                             , &
        field           =this%dvdx                                           )
      call append_field(this%fields                                          , &
        name            ='dvdy'                                              , &
        long_name       ='dvdy'                                              , &
        units           ='s-1'                                               , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h1'                                                , &
        restart         =.false.                                             , &
        field           =this%dvdy                                           )
      call append_field(this%fields                                          , &
        name            ='dptdx'                                             , &
        long_name       ='dptdx'                                             , &
        units           ='K m-1'                                             , &
        loc             ='lon'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h1'                                                , &
        restart         =.false.                                             , &
        field           =this%dptdx                                          )
      call append_field(this%fields                                          , &
        name            ='dptdy'                                             , &
        long_name       ='dptdy'                                             , &
        units           ='K m-1'                                             , &
        loc             ='lat'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h1'                                                , &
        restart         =.false.                                             , &
        field           =this%dptdy                                          )
    end if
    call append_field(this%fields                                            , &
      name              ='g_2d'                                              , &
      long_name         ='Temporal array for 2D Laplacian damping'           , &
      units             =''                                                  , &
      loc               ='cell'                                              , &
      mesh              =mesh                                                , &
      halo              =halo                                                , &
      output            =''                                                  , &
      restart           =.false.                                             , &
      field             =this%g_2d                                           )
    call append_field(this%fields                                            , &
      name              ='fx_2d'                                             , &
      long_name         ='Temporal array for 2D Laplacian damping'           , &
      units             =''                                                  , &
      loc               ='lon'                                               , &
      mesh              =mesh                                                , &
      halo              =halo                                                , &
      output            =''                                                  , &
      restart           =.false.                                             , &
      field             =this%fx_2d                                          )
    call append_field(this%fields                                            , &
      name              ='fy_2d'                                             , &
      long_name         ='Temporal array for 2D Laplacian damping'           , &
      units             =''                                                  , &
      loc               ='lat'                                               , &
      mesh              =mesh                                                , &
      halo              =halo                                                , &
      output            =''                                                  , &
      restart           =.false.                                             , &
      field             =this%fy_2d                                          )
    call append_field(this%fields                                            , &
      name              ='df_2d'                                             , &
      long_name         ='Temporal array for 2D Laplacian damping'           , &
      units             =''                                                  , &
      loc               ='cell'                                              , &
      mesh              =filter_mesh                                         , &
      halo              =filter_halo                                         , &
      output            =''                                                  , &
      restart           =.false.                                             , &
      field             =this%df_2d                                          )
    if (use_laplace_damp) then
      call append_field(this%fields                                          , &
        name            ='g_3d'                                              , &
        long_name       ='Temporal array for 3D Laplacian damping'           , &
        units           =''                                                  , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%g_3d                                           )
      call append_field(this%fields                                          , &
        name            ='fx_3d'                                             , &
        long_name       ='Temporal array for 3D Laplacian damping'           , &
        units           =''                                                  , &
        loc             ='lon'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%fx_3d                                          )
      call append_field(this%fields                                          , &
        name            ='fy_3d'                                             , &
        long_name       ='Temporal array for 3D Laplacian damping'           , &
        units           =''                                                  , &
        loc             ='lat'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%fy_3d                                          )
    end if
    if (use_laplace_damp .or. (use_div_damp .and. div_damp_order == 4)) then
      call append_field(this%fields                                          , &
        name            ='g_3d_lon'                                          , &
        long_name       ='Temporal array for 3D Laplacian damping'           , &
        units           =''                                                  , &
        loc             ='lon'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%g_3d_lon                                       )
      call append_field(this%fields                                          , &
        name            ='fx_3d_lon'                                         , &
        long_name       ='Temporal array for 3D Laplacian damping'           , &
        units           =''                                                  , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%fx_3d_lon                                      )
      call append_field(this%fields                                          , &
        name            ='fy_3d_lon'                                         , &
        long_name       ='Temporal array for 3D Laplacian damping'           , &
        units           =''                                                  , &
        loc             ='vtx'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%fy_3d_lon                                      )
      call append_field(this%fields                                          , &
        name            ='g_3d_lat'                                          , &
        long_name       ='Temporal array for 3D Laplacian damping'           , &
        units           =''                                                  , &
        loc             ='lat'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%g_3d_lat                                       )
      call append_field(this%fields                                          , &
        name            ='fx_3d_lat'                                         , &
        long_name       ='Temporal array for 3D Laplacian damping'           , &
        units           =''                                                  , &
        loc             ='vtx'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%fx_3d_lat                                      )
      call append_field(this%fields                                          , &
        name            ='fy_3d_lat'                                         , &
        long_name       ='Temporal array for 3D Laplacian damping'           , &
        units           =''                                                  , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%fy_3d_lat                                      )
      call append_field(this%fields                                          , &
        name            ='g_3d_lev'                                          , &
        long_name       ='Temporal array for 3D Laplacian damping'           , &
        units           =''                                                  , &
        loc             ='lev'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%g_3d_lev                                       )
      call append_field(this%fields                                          , &
        name            ='fx_3d_lev'                                         , &
        long_name       ='Temporal array for 3D Laplacian damping'           , &
        units           =''                                                  , &
        loc             ='lev_lon'                                           , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%fx_3d_lev                                      )
      call append_field(this%fields                                          , &
        name            ='fy_3d_lev'                                         , &
        long_name       ='Temporal array for 3D Laplacian damping'           , &
        units           =''                                                  , &
        loc             ='lev_lat'                                           , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%fy_3d_lev                                      )
    end if
    if (baroclinic .or. advection) then
      call append_field(this%fields                                          , &
        name            ='t'                                                 , &
        long_name       ='Temperature'                                       , &
        units           ='K'                                                 , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h0'                                                , &
        restart         =.false.                                             , &
        field           =this%t                                              )
    end if
    if (baroclinic .or. advection) then
      call append_field(this%fields                                          , &
        name            ='tv'                                                , &
        long_name       ='Virtual temperature'                               , &
        units           ='K'                                                 , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h1'                                                , &
        restart         =.false.                                             , &
        field           =this%tv                                             )
    end if
    if (baroclinic) then
      call append_field(this%fields                                          , &
        name            ='rhod'                                              , &
        long_name       ='Dry-air density'                                   , &
        units           ='kg m-3'                                            , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h1'                                                , &
        restart         =.false.                                             , &
        field           =this%rhod                                           )
    end if
    if (deep_atmosphere) then
      call append_field(this%fields, name='r', long_name='Radius', units='m', &
        loc='cell', mesh=mesh, halo=halo, output='h1', restart=.false., field=this%r)
      call append_field(this%fields, name='r_lev', long_name='Radius', units='m', &
        loc='lev', mesh=mesh, halo=halo, output='h1', restart=.false., field=this%r_lev)
      call append_field(this%fields, name='chi', long_name='Deep vertical geometry coordinate', &
        units='m2 s-2', loc='cell', mesh=mesh, halo=halo, output='h1', restart=.false., field=this%chi)
      call append_field(this%fields, name='chi_lev', long_name='Deep vertical geometry coordinate', &
        units='m2 s-2', loc='lev', mesh=mesh, halo=halo, output='h1', restart=.false., field=this%chi_lev)
      call append_field(this%fields, name='grav', long_name='Local gravitational acceleration', &
        units='m s-2', loc='cell', mesh=mesh, halo=halo, output='h1', restart=.false., field=this%grav)
      call append_field(this%fields, name='grav_lev', long_name='Local gravitational acceleration', &
        units='m s-2', loc='lev', mesh=mesh, halo=halo, output='h1', restart=.false., field=this%grav_lev)
      call append_field(this%fields, name='cap_c', long_name='Deep vertical pressure-gradient metric C', &
        units='m s-2', loc='cell', mesh=mesh, halo=halo, output='h1', restart=.false., field=this%cap_c)
      call append_field(this%fields, name='cap_c_lev', long_name='Deep vertical pressure-gradient metric C', &
        units='m s-2', loc='lev', mesh=mesh, halo=halo, output='h1', restart=.false., field=this%cap_c_lev)
      call append_field(this%fields, name='jac', long_name='Jacobian dchi/dPhi', units='1', &
        loc='cell', mesh=mesh, halo=halo, output='h1', restart=.false., field=this%jac)
      call append_field(this%fields, name='jac_lev', long_name='Jacobian dchi/dPhi', units='1', &
        loc='lev', mesh=mesh, halo=halo, output='h1', restart=.false., field=this%jac_lev)
      call append_field(this%fields, name='dchi', long_name='Deep geometric layer thickness', &
        units='m2 s-2', loc='cell', mesh=mesh, halo=halo, output='h1', restart=.false., field=this%dchi)
      call append_field(this%fields, name='p_solver_residual', &
        long_name='Half-pressure reconstruction minus EOS full pressure', &
        units='Pa', loc='cell', mesh=mesh, halo=halo, output='h1', restart=.false., field=this%p_solver_residual)
    end if
    call append_field(this%fields                                            , &
      name              ='we_lev'                                            , &
      long_name         ='Vertical coordinate speed'                         , &
      units             ='s-1'                                               , &
      loc               ='lev'                                               , &
      mesh              =mesh                                                , &
      halo              =halo                                                , &
      output            =''                                                  , &
      restart           =.false.                                             , &
      field             =this%we_lev                                         )
    if (.not. advection) then
      call append_field(this%fields                                          , &
        name            ='u'                                                 , &
        long_name       ='Zonal wind component'                              , &
        units           ='m s-1'                                             , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h0'                                                , &
        restart         =.false.                                             , &
        field           =this%u                                              )
      call append_field(this%fields                                          , &
        name            ='v'                                                 , &
        long_name       ='Meridional wind component'                         , &
        units           ='m s-1'                                             , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h0'                                                , &
        restart         =.false.                                             , &
        field           =this%v                                              )
      call append_field(this%fields                                          , &
        name            ='v_lon'                                             , &
        long_name       ='Zonal wind component'                              , &
        units           ='m s-1'                                             , &
        loc             ='lon'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%v_lon                                          )
      call append_field(this%fields                                          , &
        name            ='u_lat'                                             , &
        long_name       ='Meridional wind component'                         , &
        units           ='m s-1'                                             , &
        loc             ='lat'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%u_lat                                          )
      call append_field(this%fields                                          , &
        name            ='ke'                                                , &
        long_name       ='Kinetic energy'                                    , &
        units           ='m2 s-2'                                            , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h1'                                                , &
        restart         =.false.                                             , &
        field           =this%ke                                             )
      call append_field(this%fields                                          , &
        name            ='pv_lon'                                            , &
        long_name       ='Potential vorticity'                               , &
        units           ='Pa-1 s-1'                                          , &
        loc             ='lon'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        halo_diagonal   =.true.                                              , &
        output          ='h1'                                                , &
        restart         =.false.                                             , &
        field           =this%pv_lon                                         )
      call append_field(this%fields                                          , &
        name            ='pv_lat'                                            , &
        long_name       ='Potential vorticity'                               , &
        units           ='Pa-1 s-1'                                          , &
        loc             ='lat'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        halo_diagonal   =.true.                                              , &
        output          ='h1'                                                , &
        restart         =.false.                                             , &
        field           =this%pv_lat                                         )
    end if
    call append_field(this%fields                                            , &
      name              ='dmg_lon'                                           , &
      long_name         ='Dry-air weight'                                    , &
      units             ='Pa'                                                , &
      loc               ='lon'                                               , &
      mesh              =mesh                                                , &
      halo              =halo                                                , &
      halo_diagonal     =.true.                                              , &
      output            ='h1'                                                , &
      restart           =.false.                                             , &
      field             =this%dmg_lon                                        )
    call append_field(this%fields                                            , &
      name              ='dmg_lat'                                           , &
      long_name         ='Dry-air weight'                                    , &
      units             ='Pa'                                                , &
      loc               ='lat'                                               , &
      mesh              =mesh                                                , &
      halo              =halo                                                , &
      halo_diagonal     =.true.                                              , &
      output            ='h1'                                                , &
      restart           =.false.                                             , &
      field             =this%dmg_lat                                        )
    call append_field(this%fields                                            , &
      name              ='dmg_vtx'                                           , &
      long_name         ='Dry-air weight'                                    , &
      units             ='Pa'                                                , &
      loc               ='vtx'                                               , &
      mesh              =mesh                                                , &
      halo              =halo                                                , &
      output            =''                                                  , &
      restart           =.false.                                             , &
      field             =this%dmg_vtx                                        )
    if (baroclinic .or. advection) then
      call append_field(this%fields                                          , &
        name            ='mfz_lev'                                           , &
        long_name       ='Vertical mass flux'                                , &
        units           ='Pa s-1'                                            , &
        loc             ='lev'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h1'                                                , &
        restart         =.false.                                             , &
        field           =this%mfz_lev                                        )
    end if
    if (nonhydrostatic) then
      call append_field(this%fields                                          , &
        name            ='mfz'                                               , &
        long_name       ='Vertical mass flux'                                , &
        units           ='Pa s-1'                                            , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%mfz                                            )
    end if
    if (baroclinic) then
      call append_field(this%fields                                          , &
        name            ='pk_lev'                                            , &
        long_name       ='Pressure under Kappa exponent'                     , &
        units           ='Pa'                                                , &
        loc             ='lev'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%pk_lev                                         )
      call append_field(this%fields                                          , &
        name            ='mfz_lev_lon'                                       , &
        long_name       ='Vertical mass flux'                                , &
        units           ='Pa s-1'                                            , &
        loc             ='lev_lon'                                           , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%mfz_lev_lon                                    )
      call append_field(this%fields                                          , &
        name            ='mfz_lev_lat'                                       , &
        long_name       ='Vertical mass flux'                                , &
        units           ='Pa s-1'                                            , &
        loc             ='lev_lat'                                           , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%mfz_lev_lat                                    )
    end if
    call append_field(this%fields                                            , &
      name              ='mfx_lon'                                           , &
      long_name         ='Zonal mass flux'                                   , &
      units             ='Pa m s-1'                                          , &
      loc               ='lon'                                               , &
      mesh              =mesh                                                , &
      halo              =halo                                                , &
      output            ='h1'                                                , &
      restart           =.false.                                             , &
      field             =this%mfx_lon                                        )
    call append_field(this%fields                                            , &
      name              ='mfy_lat'                                           , &
      long_name         ='Meridional mass flux'                              , &
      units             ='Pa m s-1'                                          , &
      loc               ='lat'                                               , &
      mesh              =mesh                                                , &
      halo              =halo                                                , &
      output            ='h1'                                                , &
      restart           =.false.                                             , &
      field             =this%mfy_lat                                        )
    call append_field(this%fields                                            , &
        name            ='mfx_mom_lon'                                       , &
        long_name       ='Zonal momentum-form mass flux'                     , &
        units           ='Pa m s-1'                                          , &
        loc             ='lon'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%mfx_mom_lon                                    )
    call append_field(this%fields                                            , &
        name            ='mfy_mom_lat'                                       , &
        long_name       ='Meridional momentum-form mass flux'                , &
        units           ='Pa m s-1'                                          , &
        loc             ='lat'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%mfy_mom_lat                                    )
    call append_field(this%fields, name='u_metric_lon', long_name='Metric zonal velocity', &
      units='m s-1', loc='lon', mesh=mesh, halo=halo, output='', restart=.false., field=this%u_metric_lon)
    call append_field(this%fields, name='v_metric_lat', long_name='Metric meridional velocity', &
      units='m s-1', loc='lat', mesh=mesh, halo=halo, output='', restart=.false., field=this%v_metric_lat)
    if (.not. advection .and. .not. use_vor_damp) then
      call append_field(this%fields                                          , &
        name            ='vor'                                               , &
        long_name       ='Relative vorticity'                                , &
        units           ='s-1'                                               , &
        loc             ='vtx'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h0'                                                , &
        restart         =.false.                                             , &
        field           =this%vor                                            )
    else if (.not. advection .and. use_vor_damp) then
      call append_field(this%fields                                          , &
        name            ='vor'                                               , &
        long_name       ='Relative vorticity'                                , &
        units           ='s-1'                                               , &
        loc             ='vtx'                                               , &
        mesh            =filter_mesh                                         , &
        halo            =filter_halo                                         , &
        output          ='h0'                                                , &
        restart         =.false.                                             , &
        field           =this%vor                                            )
    end if
    call append_field(this%fields                                            , &
      name              ='pv'                                                , &
      long_name         ='Potential vorticity'                               , &
      units             ='Pa-1 s-1'                                          , &
      loc               ='vtx'                                               , &
      mesh              =mesh                                                , &
      halo              =halo                                                , &
      halo_cross_pole   =.true.                                              , &
      output            =merge('h0', '  ', .not. baroclinic)                 , &
      restart           =.false.                                             , &
      field             =this%pv                                             )
    if (.not. advection) then
      call append_field(this%fields                                          , &
        name            ='div'                                               , &
        long_name       ='Divergence'                                        , &
        units           ='s-1'                                               , &
        loc             ='cell'                                              , &
        mesh            =filter_mesh                                         , &
        halo            =filter_halo                                         , &
        output          ='h0'                                                , &
        restart         =.false.                                             , &
        field           =this%div                                            )
    end if
    if (use_div_damp .and. div_damp_order == 4) then
      call append_field(this%fields                                          , &
        name            ='div2'                                              , &
        long_name       ='Gradient of divergence'                            , &
        units           ='m-1 s-1'                                           , &
        loc             ='cell'                                              , &
        mesh            =filter_mesh                                         , &
        halo            =filter_halo                                         , &
        output          ='h0'                                                , &
        restart         =.false.                                             , &
        field           =this%div2                                           )
    end if
    call append_field(this%fields                                            , &
      name              ='dmf'                                               , &
      long_name         ='Mass flux divergence'                              , &
      units             ='Pa s-1'                                            , &
      loc               ='cell'                                              , &
      mesh              =mesh                                                , &
      halo              =halo                                                , &
      output            ='h1'                                                , &
      restart           =.false.                                             , &
      field             =this%dmf                                            )
    if (nonhydrostatic) then
      call append_field(this%fields                                          , &
        name            ='dmf_lev'                                           , &
        long_name       ='Mass flux divergence'                              , &
        units           ='Pa s-1'                                            , &
        loc             ='lev'                                               , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%dmf_lev                                        )
    end if
    if (baroclinic) then
      call append_field(this%fields                                          , &
        name            ='omg'                                               , &
        long_name       ='Omega'                                             , &
        units           ='Pa s-1'                                            , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          ='h0'                                                , &
        restart         =.false.                                             , &
        field           =this%omg                                            )
    end if
    if (use_laplace_damp .or. use_smag_damp) then
      call append_field(this%fields                                          , &
        name            ='dudt_damp'                                         , &
        long_name       ='Tendency of zonal wind due to damping'             , &
        units           ='m s-2'                                             , &
        loc             ='lon'                                               , &
        mesh            =filter_mesh                                         , &
        halo            =filter_halo                                         , &
        output          ='h1'                                                , &
        restart         =.false.                                             , &
        field           =this%dudt_damp                                      )
    end if
    if (use_laplace_damp .or. use_smag_damp) then
      call append_field(this%fields                                          , &
        name            ='dvdt_damp'                                         , &
        long_name       ='Tendency of meridional wind due to damping'        , &
        units           ='m s-2'                                             , &
        loc             ='lat'                                               , &
        mesh            =filter_mesh                                         , &
        halo            =filter_halo                                         , &
        output          ='h1'                                                , &
        restart         =.false.                                             , &
        field           =this%dvdt_damp                                      )
    end if
    if ((use_laplace_damp .or. use_smag_damp) .and. nonhydrostatic) then
      call append_field(this%fields                                          , &
        name            ='dwdt_damp'                                         , &
        long_name       ='Tendency of vertical wind due to damping'          , &
        units           ='m s-2'                                             , &
        loc             ='lev'                                               , &
        mesh            =filter_mesh                                         , &
        halo            =filter_halo                                         , &
        output          ='h1'                                                , &
        restart         =.false.                                             , &
        field           =this%dwdt_damp                                      )
    end if
    if (use_smag_damp) then
      call append_field(this%fields                                          , &
        name            ='dptdt_damp'                                        , &
        long_name       ='Tendency of temperature due to damping'            , &
        units           ='K s-1'                                             , &
        loc             ='cell'                                              , &
        mesh            =filter_mesh                                         , &
        halo            =filter_halo                                         , &
        output          ='h1'                                                , &
        restart         =.false.                                             , &
        field           =this%dptdt_damp                                     )
    end if
    if (pgf_scheme == 'ptb') then
      call append_field(this%fields                                          , &
        name            ='p_ptb'                                             , &
        long_name       ='Perturbation of pressure'                          , &
        units           ='Pa'                                                , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%p_ptb                                          )
      call append_field(this%fields                                          , &
        name            ='gz_ptb'                                            , &
        long_name       ='Perturbation of geopotential'                      , &
        units           ='m2 s-2'                                            , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%gz_ptb                                         )
      call append_field(this%fields                                          , &
        name            ='dp_ptb'                                            , &
        long_name       ='Perturbation of pressure depth'                    , &
        units           ='Pa'                                                , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%dp_ptb                                         )
      call append_field(this%fields                                          , &
        name            ='dmg_ptb'                                           , &
        long_name       ='Perturbation of dry-air weight'                    , &
        units           ='Pa'                                                , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%dmg_ptb                                        )
      call append_field(this%fields                                          , &
        name            ='ad_ptb'                                            , &
        long_name       ='Perturbation of specific density of dry-air'       , &
        units           ='kg-1 m3'                                           , &
        loc             ='cell'                                              , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%ad_ptb                                         )
    end if
    if (nonhydrostatic) then
      call append_field(this%fields                                          , &
        name            ='u_lev_lon'                                         , &
        long_name       ='Zonal wind component'                              , &
        units           ='m s-1'                                             , &
        loc             ='lev_lon'                                           , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%u_lev_lon                                      )
      call append_field(this%fields                                          , &
        name            ='v_lev_lat'                                         , &
        long_name       ='Meridional wind component'                         , &
        units           ='m s-1'                                             , &
        loc             ='lev_lat'                                           , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%v_lev_lat                                      )
      call append_field(this%fields                                          , &
        name            ='mfx_lev_lon'                                       , &
        long_name       ='Zonal mass flux'                                   , &
        units           ='Pa m s-1'                                          , &
        loc             ='lev_lon'                                           , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%mfx_lev_lon                                    )
      call append_field(this%fields                                          , &
        name            ='mfy_lev_lat'                                       , &
        long_name       ='Meridional mass flux'                              , &
        units           ='Pa m s-1'                                          , &
        loc             ='lev_lat'                                           , &
        mesh            =mesh                                                , &
        halo            =halo                                                , &
        output          =''                                                  , &
        restart         =.false.                                             , &
        field           =this%mfy_lev_lat                                    )
      call append_field(this%fields                                          , &
        name            ='adv_w_lev'                                         , &
        long_name       ='Advection tendency of w_lev'                       , &
        units           ='m s-2'                                             , &
        loc             ='lev'                                               , &
        mesh            =filter_mesh                                         , &
        halo            =filter_halo                                         , &
        output          ='h1'                                                , &
        restart         =.false.                                             , &
        field           =this%adv_w_lev                                      )
      call append_field(this%fields                                          , &
        name            ='adv_gz_lev'                                        , &
        long_name       ='Advection tendency of gz_lev'                      , &
        units           ='m2 s-2'                                            , &
        loc             ='lev'                                               , &
        mesh            =filter_mesh                                         , &
        halo            =filter_halo                                         , &
        output          ='h1'                                                , &
        restart         =.false.                                             , &
        field           =this%adv_gz_lev                                     )
    end if
    if (deep_atmosphere) then
      this%mfx_lon%long_name = 'Route 2 continuity zonal dry-mass flux (a/r) DeltaPi u'
      this%mfy_lat%long_name = 'Route 2 continuity meridional dry-mass flux (a/r) DeltaPi v'
      this%mfz_lev%long_name = 'Deep dry-mass coordinate velocity dot Pi_m'
      this%omg%long_name = 'Ordinary physical pressure velocity d pi_h/dt'
    end if

  end subroutine latlon_aux_array_init

  subroutine latlon_aux_array_clear(this)

    class(latlon_aux_array_type), intent(inout) :: this

    class(*), pointer :: field
    integer i

    do i = 1, this%fields%size
      field => this%fields%value_at(i)
      select type (field)
      type is (latlon_field2d_type)
        call field%clear()
      type is (latlon_field3d_type)
        call field%clear()
      type is (latlon_field4d_type)
        call field%clear()
      end select
    end do
    call this%fields%clear()

  end subroutine latlon_aux_array_clear

  subroutine latlon_aux_array_final(this)

    type(latlon_aux_array_type), intent(inout) :: this

    call this%clear()

  end subroutine latlon_aux_array_final

end module dynamics_types_mod
