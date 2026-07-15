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
!
! Description:
!   Yonsei University (YSU) planetary boundary layer (PBL) parameterization.
!
!   This is a revised vertical diffusion package with a nonlocal turbulent
!   mixing in the PBL. The YSU PBL (Hong et al. 2006) is based on the study
!   of Noh et al. (2003) and the Troen and Mahrt (1986) concept implemented
!   by Hong and Pan (1996). The major ingredient is the inclusion of an
!   explicit treatment of the entrainment processes at the entrainment layer.
!
!   Ported from WRF module_bl_ysu.F and pbl_ysu_mod.F90, with Mars-specific
!   adaptations and GMCORE coding style.
!
! References:
!   Hong, Noh, and Dudhia (2006), Mon. Wea. Rev.
!   Hong and Pan (1996), Mon. Wea. Rev.
!   Noh, Chun, Hong, and Raasch (2003), Boundary Layer Met.
!   Troen and Mahrt (1986), Boundary Layer Met.
! ==============================================================================

module gomars_v1_pbl_ysu_mod

  use const_mod, only: r8, cp => cpd, g, rd, rv, rd_o_rv, rv_o_rd, &
                       rovcp => rd_o_cpd, xlv => lv, karman => ka
  use formula_mod
  use gomars_v1_const_mod
  use gomars_v1_types_mod
  use gomars_v1_tracers_mod

  implicit none

  private

  public gomars_v1_pbl_ysu_init
  public gomars_v1_pbl_ysu_final
  public gomars_v1_pbl_ysu_run

  real(r8), parameter :: rcl        = 1.0_r8
  ! Minimum exchange coefficients (m2 s-1)
  real(r8), parameter :: kzm_min    = 0.1_r8
  real(r8), parameter :: kzh_min    = 0.01_r8
  real(r8), parameter :: kz_min     = 0.01_r8
  real(r8), parameter :: kz_max     = 1000.0_r8
  ! Mars-specific exchange coefficient limits
  real(r8), parameter :: mars_kzmin = 0.0_r8
  real(r8), parameter :: mars_kzmax = 1000.0_r8
  real(r8), parameter :: mars_kzo   = 1.0_r8
  ! Minimum Richardson number
  real(r8), parameter :: ri_min     = -100.0_r8
  ! Maximum asymptotic length scale (m)
  real(r8), parameter :: rlam       = 30.0_r8
  ! Prandtl number range
  real(r8), parameter :: prmin      = 0.25_r8
  real(r8), parameter :: prmax      = 4.0_r8
  ! Critical bulk Richardson number
  real(r8), parameter :: brcr_ub    = 0.0_r8
  real(r8), parameter :: brcr_sb    = 0.25_r8
  ! Coriolis parameter for stable PBL scaling
  real(r8), parameter :: cori       = 1.0e-4_r8
  ! Constant factors
  real(r8), parameter :: afac       = 6.8_r8
  real(r8), parameter :: bfac       = 6.8_r8
  real(r8), parameter :: pfac       = 2.0_r8
  real(r8), parameter :: pfac_q     = 2.0_r8
  real(r8), parameter :: phifac     = 8.0_r8
  real(r8), parameter :: sfcfrac    = 0.1_r8
  ! Entrainment constants
  real(r8), parameter :: d1         = 0.02_r8
  real(r8), parameter :: d2         = 0.05_r8
  real(r8), parameter :: d3         = 0.001_r8
  real(r8), parameter :: h1         = 1.0_r8 / 3.0_r8
  real(r8), parameter :: h2         = 2.0_r8 / 3.0_r8
  ! Minimum stability parameters
  real(r8), parameter :: zf_min     = 1.0e-8_r8
  real(r8), parameter :: aphi5      = 5.0_r8
  real(r8), parameter :: aphi16     = 16.0_r8
  ! Minimum temperature gradient threshold (K)
  real(r8), parameter :: tmin       = 1.0e-2_r8
  ! Counter-gradient term limits
  real(r8), parameter :: gamcrt     = 3.0_r8
  real(r8), parameter :: gamcrq     = 2.0e-3_r8
  ! Background diffusion coefficient (m2 s-1)
  real(r8), parameter :: xka        = 2.4e-5_r8
  ! Background diffusion tuning factor
  real(r8), parameter :: ckz        = 0.001_r8
  ! Number of tracers diffused (u, v, pt: 3 base; + tracers)
  integer , parameter :: ndiff      = 3
  ! Mars reference temperature (K)
  real(r8), parameter :: mars_t0    = 210.0_r8

  ! Surface roughness length (m)
  real(r8), parameter :: z00        = 0.01_r8

  ! Tracer indices for diffusion (set during init)
  integer :: n_pbl_tracers = 0
  integer, allocatable :: pbl_tracer_idx(:)

  ! ---------------------------------------------------------------------------
  ! Lookup tables for unstable psim/psih (Paulson 1970 / Dyer 1974).
  ! Precomputed for z/L in [-10, 0] with step 0.01 (1001 points).
  ! Ported from MarsWRF module_sf_sfclay.F.
  ! ---------------------------------------------------------------------------
  real(r8), save :: psimtb(0:1000), psihtb(0:1000)
  logical , save :: tables_initialized = .false.

  ! Mars: mass diffusivity for water in CO2 at 250 K, 8 mbar (from MarsWRF)
  real(r8), parameter :: xka_mars = 2.0e-3_r8
  ! Turbulent Prandtl number
  real(r8), parameter :: prt      = 1.0_r8

contains

  subroutine gomars_v1_pbl_ysu_init()

    ! Set up tracer indices for PBL diffusion.
    ! Currently diffuses all tracers except CO2 ice.
    ! TODO: Make configurable via namelist.

    integer m, n
    real(r8) zoln, x, y

    ! Initialize lookup tables for unstable psim/psih.
    if (.not. tables_initialized) then
      do n = 0, 1000
        zoln = -real(n, r8) * 0.01_r8
        x = (1.0_r8 - 16.0_r8 * zoln)**0.25_r8
        psimtb(n) = 2.0_r8 * log(0.5_r8 * (1.0_r8 + x)) &
                  + log(0.5_r8 * (1.0_r8 + x * x))       &
                  - 2.0_r8 * atan(x) + 2.0_r8 * atan(1.0_r8)
        y = sqrt(1.0_r8 - 16.0_r8 * zoln)
        psihtb(n) = 2.0_r8 * log(0.5_r8 * (1.0_r8 + y))
      end do
      tables_initialized = .true.
    end if

    n_pbl_tracers = 0
    do m = 1, ntracers
      n_pbl_tracers = n_pbl_tracers + 1
    end do

    if (allocated(pbl_tracer_idx)) deallocate(pbl_tracer_idx)
    allocate(pbl_tracer_idx(n_pbl_tracers))
    n_pbl_tracers = 0
    do m = 1, ntracers
      n_pbl_tracers = n_pbl_tracers + 1
      pbl_tracer_idx(n_pbl_tracers) = m
    end do

  end subroutine gomars_v1_pbl_ysu_init

  subroutine gomars_v1_pbl_ysu_final()

    if (allocated(pbl_tracer_idx)) deallocate(pbl_tracer_idx)

  end subroutine gomars_v1_pbl_ysu_final

  ! ============================================================================
  ! Main YSU PBL driver
  !
  ! Steps:
  !   1. Surface layer diagnosis (drag coefficients, ustar, fluxes, stability)
  !   2. YSU PBL height diagnosis
  !   3. K-profile construction with nonlocal mixing
  !   4. Implicit vertical diffusion for u, v, pt, and tracers
  ! ============================================================================

  subroutine gomars_v1_pbl_ysu_run(state)

    type(gomars_v1_state_type), intent(inout) :: state

    integer  i, k, m, kk
    real(r8) h(nlev), h_lev(nlev+1)
    real(r8) ml2, dudz, dvdz, dptdz, shr
    real(r8) km0, kh0, kmin
    real(r8) lnzz, dpt, wsp, rib, fm_val, fh_val
    real(r8) rhos, alpha, qsat, coef
    real(r8) kdf(nlev+1), rhs(nlev), bnd, var(nlev)

    ! YSU local variables (column level)
    real(r8) th       (nlev  )    ! Potential temperature (K)
    real(r8) thv      (nlev  )    ! Virtual potential temperature (K)
    real(r8) rhox     (nlev  )    ! Air density at full levels (kg m-3)
    real(r8) z_full   (nlev  )    ! Height above ground at full levels (m)
    real(r8) z_half   (nlev+1)    ! Height above ground at half levels (m)
    real(r8) dz_half  (nlev+1)    ! Thickness between half levels (m)
    real(r8) govrth               ! g / theta_v at surface (m s-2 K-1)
    real(r8) ep1, ep2             ! Constants for virtual temperature
    real(r8) hol, hol1            ! Monin-Obukhov length related
    real(r8) zol1                 ! z/L at lowest level
    real(r8) phim, phih           ! Stability functions
    real(r8) bfx0, hfx0, qfx0     ! Surface buoyancy/heat/moisture fluxes
    real(r8) wspd1                ! Wind speed at lowest level
    real(r8) thermal              ! Virtual pot. temp. with thermal excess
    real(r8) thermalli             ! Liquid water pot. temp. with thermal excess (not used for Mars)
    real(r8) wscale               ! Mixed-layer velocity scale (m s-1)
    real(r8) wstar3, wstar3_2     ! Convective velocity scale cubed
    real(r8) ustar3               ! Friction velocity cubed
    real(r8) min_dp                ! Minimum dp for tridiagonal stability
    real(r8) brdn, brup           ! Bulk Richardson numbers
    real(r8) brcr                 ! Critical bulk Richardson number
    real(r8) brcr_sbro            ! Critical Ri for stable ocean
    real(r8) brint                ! Interpolation factor for PBL height
    real(r8) sflux                ! Surface buoyancy flux
    real(r8) hgamt, hgamq         ! Counter-gradient terms for heat/moisture
    real(r8) hgamu, hgamv         ! Counter-gradient terms for momentum
    real(r8) gamfac, vpert        ! Temporary for gamma calculation
    real(r8) prpbl                ! Prandtl number in PBL
    real(r8) we                   ! Entrainment velocity (m s-1)
    real(r8) wm2, wm3             ! Velocity scales for entrainment
    real(r8) bfxpbl               ! Buoyancy flux at PBL top
    real(r8) dthvx                ! Virtual pot. temp. jump at PBL top
    real(r8) dthx, dqx            ! Temperature/moisture jumps at PBL top
    real(r8) dux, dvx             ! Wind jumps at PBL top
    real(r8) delb                 ! Delta buoyancy
    real(r8) delta                ! Entrainment layer thickness (m)
    real(r8) hfxpbl, qfxpbl       ! Heat/moisture fluxes at PBL top
    real(r8) ufxpbl, vfxpbl       ! Momentum fluxes at PBL top
    real(r8) ros                  ! Rossby number
    real(r8) f1(nlev), f2(nlev)   ! Work arrays for u, v
    real(r8) r1(nlev), r2(nlev)   ! Work arrays for u, v
    real(r8) f3(nlev,ndiff)       ! Work arrays for heat/tracers
    real(r8) r3(nlev,ndiff)       ! Work arrays for heat/tracers
    real(r8) ad (nlev), au (nlev) ! Tridiagonal: diagonal, upper
    real(r8) al (nlev), cu (nlev) ! Tridiagonal: lower, upper copy
    real(r8) xkzm (nlev), xkzh (nlev), xkzq (nlev) ! Exchange coefficients
    real(r8) xkzml(nlev), xkzhl(nlev)              ! Background exchange coeffs
    real(r8) wscalek(nlev)        ! Velocity scale at each level
    real(r8) zfac                 ! Height factor for K profile
    real(r8) zfac3                ! (1-zfac)**3
    real(r8) zfacent(nlev)        ! zfac3 at each level
    real(r8) entfac(nlev)         ! Entrainment factor
    real(r8) prnum, prnum0        ! Prandtl numbers
    real(r8) prnumfac, prfac, prfac2
    real(r8) ws1, ws2             ! Velocity scale components
    real(r8) xkzo                 ! Background diffusion
    real(r8) dt2, rdt             ! 2*dt and 1/(2*dt)
    real(r8) cont, conq, conw, conwrc, conpr
    real(r8) dtodsd, dtodsu       ! dt / dp for upward/downward
    real(r8) dsig, rdz, tem1      ! Temporary
    real(r8) dsdz2, dsdzt, dsdzq  ! Flux divergence related
    real(r8) dsdzu, dsdzv         ! Momentum flux divergence
    real(r8) utend, vtend, ttend, qtend ! Tendencies
    real(r8) dusfc, dvsfc, dtsfc, dqsfc ! Surface flux diagnostics
    logical  pblflg               ! PBL flag
    logical  sfcflg               ! Surface layer flag
    logical  stable               ! Stability flag
    real(r8) wspd10               ! 10m wind speed
    integer  kpbl                 ! PBL top index
    real(r8) hpbl                 ! PBL height (m)
    real(r8) gz1oz0               ! log(z1/z0)
    real(r8) z0_col               ! Local roughness length
    real(r8) psim_val, psih_val   ! MOST stability functions
    ! YSU workspace arrays (k=1=surface, reversed from GoMars k=1=top)
    real(r8) u_ysu  (nlev)        ! u-wind (surface to top)
    real(r8) v_ysu  (nlev)        ! v-wind (surface to top)
    real(r8) pt_ysu (nlev)        ! potential temperature (surface to top)
    real(r8) qv_ysu (nlev)        ! water vapor (surface to top)
    real(r8) dz_ysu (nlev)        ! layer thickness (surface to top)
    real(r8) pk_ysu (nlev)        ! Exner function (surface to top)
    real(r8) dp_ysu (nlev)        ! Pressure thickness (surface to top)
    real(r8) p_lev_ysu(nlev+1)    ! Half-level pressure (surface to top)
    real(r8) q_ysu   (nlev)       ! Tracer mixing ratio workspace
    real(r8) zol_val              ! z/L at lowest level
    real(r8) ustar_val, tstar_val ! Friction velocity and temperature scale

    ep1 = rv_o_rd - 1.0_r8
    ep2 = rd_o_rv

    cont   = cp / g
    conq   = xlv / g
    conw   = 1.0_r8 / g
    conwrc = conw * sqrt(rcl)
    conpr  = bfac * karman * sfcfrac

    associate (mesh       => state%mesh      , &
               zs         => state%zs        , &
               ps         => state%ps        , &
               tg         => state%tg        , &
               npcflag    => state%npcflag   , &
               t          => state%t         , &
               pt         => state%pt        , &
               pt_lev     => state%pt_lev    , &
               p          => state%p         , &
               pk         => state%pk        , &
               p_lev      => state%p_lev     , &
               dp         => state%dp        , &
               z          => state%z         , &
               dz         => state%dz        , &
               z_lev      => state%z_lev     , &
               dz_lev     => state%dz_lev    , &
               z0         => state%z0        , &
               u          => state%u         , &
               v          => state%v         , &
               q          => state%q         , &
               qrad       => state%qrad      , &
               co2ice_sfc => state%co2ice_sfc, &
               h2osub_sfc => state%h2osub_sfc, &
               ht_pbl     => state%ht_pbl    , &
               rhouch     => state%rhouch    , &
               cdm        => state%cdm       , &
               cdh        => state%cdh       , &
               ustar      => state%ustar     , &
               tstar      => state%tstar     , &
               taux       => state%taux      , &
               tauy       => state%tauy      , &
               qsfc       => state%qsfc      , &
               pblh       => state%pblh      , &
               pblk       => state%pblk      , &
               psim       => state%psim      , &
               psih       => state%psih      , &
               hflx       => state%hflx      , &
               wstar      => state%wstar     , &
               fm         => state%fm        , &
               fh         => state%fh        , &
               wsp_bot    => state%wsp_bot   , &
               br         => state%br        , &
               km         => state%km        , &
               kh         => state%kh        , &
               ri         => state%ri        , &
               shr2       => state%shr2      )
    do i = 1, mesh%ncol
      ! ------------------------------------------------------------------------
      ! Surface layer diagnosis
      ! Use the same method as current NASA Ames scheme to get drag
      ! coefficients and stability parameters needed by YSU.
      ! ------------------------------------------------------------------------
      h     = z    (i,:) - zs(i)
      h_lev = z_lev(i,:) - zs(i)

      ! Set surface roughness length.
      z0(i) = z00
      if (co2ice_sfc(i) > 0) z0(i) = 1.0e-4_r8
      if (iMa_vap > 0) then
        if (qsfc(i,iMa_vap) > 100 .or. npcflag(i)) z0(i) = 1.0e-4_r8
      end if
      z0_col = z0(i)

      ! ------------------------------------------------------------------------
      ! Surface layer diagnosis using Monin-Obukhov similarity theory (MOST).
      !
      ! Iteratively solve for z/L, then compute integral stability functions
      ! psi_m and psi_h (Paulson 1970, Dyer 1974).
      !
      ! Standard constants:
      !   gamma_m = 16  (unstable momentum)
      !   gamma_h = 16  (unstable heat)
      !   beta_m  = 5   (stable momentum)
      !   beta_h  = 5   (stable heat)
      ! ------------------------------------------------------------------------

      call surface_layer_most( &
        h(nlev), z0_col, pt(i,nlev), tg(i), &
        u(i,nlev), v(i,nlev), &
        psim_val, psih_val, zol_val, &
        ustar_val, tstar_val, fm_val, fh_val)

      lnzz   = log(h(nlev) / z0_col)
      dpt    = pt(i,nlev) - tg(i)
      wsp    = sqrt(u(i,nlev)**2 + v(i,nlev)**2)
      rib    = g * dpt * h(nlev) / (pt(i,nlev) * wsp**2 + 1.0e-9_r8)

      psim(i) = psim_val
      psih(i) = psih_val
      fm(i)   = fm_val
      fh(i)   = fh_val

      ustar(i) = ustar_val
      tstar(i) = tstar_val

      ! Drag coefficients (diagnostic, consistent with MOST)
      cdm(i) = ustar_val / wsp
      cdh(i) = karman / (lnzz - psih_val)

      ! Surface stress and heat fluxes
      rhos      = dry_air_density(tg(i), ps(i))
      taux  (i) =  rhos * ustar(i)**2 * u(i,nlev) / (wsp + 1.0e-16_r8)
      tauy  (i) =  rhos * ustar(i)**2 * v(i,nlev) / (wsp + 1.0e-16_r8)
      ht_pbl(i) = -rhos * cp * ustar(i) * tstar(i)
      rhouch(i) =  rhos * cp * ustar(i) * cdh(i)
      hflx  (i) = -ht_pbl(i)                ! Upward heat flux (W m-2)
      wsp_bot(i)= wsp

      ! gz1oz0 = log(z1/z0) for YSU
      gz1oz0 = lnzz

      ! Bulk Richardson number for YSU
      br(i) = rib

      ! qfx: upward moisture flux (kg m-2 s-1) - for Mars this is near zero
      ! but we calculate it for completeness.
      if (iMa_vap > 0) then
        qsat = water_vapor_saturation_mixing_ratio_mars(tg(i), ps(i))
        coef = merge(0.0_r8, 0.0_r8, qsat > q(i,nlev,iMa_vap))
      end if

      ! ------------------------------------------------------------------------
      ! Prepare column for YSU algorithm
      ! NOTE: GoMars has k=1=model top, k=nlev=surface.
      !       YSU expects k=1=surface, k=nlev=model top.
      !       We build reversed workspace arrays for YSU internally.
      ! ------------------------------------------------------------------------

      do k = 1, mesh%nlev
        kk = mesh%nlev + 1 - k     ! GoMars top→YSU surface mapping
        u_ysu (k) = u (i,kk)
        v_ysu (k) = v (i,kk)
        pt_ysu(k) = pt(i,kk)
        pk_ysu(k) = pk(i,kk)
        dz_ysu(k) = dz(i,kk)
        dp_ysu(k) = dp(i,kk)
        if (iMa_vap > 0) then
          qv_ysu(k) = q(i,kk,iMa_vap)
        else
          qv_ysu(k) = 0.0_r8
        end if
      end do

      ! Potential temperature and virtual potential temperature (YSU ordering)
      do k = 1, mesh%nlev
        th (k) = pt_ysu(k)
        if (iMa_vap > 0) then
          thv(k) = pt_ysu(k) * (1.0_r8 + ep1 * qv_ysu(k))
        else
          thv(k) = pt_ysu(k)
        end if
      end do

      ! Air density at full levels (YSU ordering: surface at k=1)
      do k = 1, mesh%nlev
        if (iMa_vap > 0) then
          rhox(k) = (dp(i,mesh%nlev+1-k) / (dz_ysu(k) * g))   ! rhod from GoMars
        else
          rhox(k) = dp(i,mesh%nlev+1-k) / (dz_ysu(k) * g)
        end if
      end do

      govrth = g / th(1)   ! g / theta_v at surface (YSU k=1)

      ! Height above ground at half levels: accumulate from surface upward
      z_half(1) = 0.0_r8
      do k = 1, mesh%nlev
        z_half(k+1) = dz_ysu(k) + z_half(k)
      end do

      ! Height above ground at full levels
      do k = 1, mesh%nlev
        z_full(k) = 0.5_r8 * (z_half(k) + z_half(k+1))
      end do

      ! Thickness between half levels (dza in WRF)
      dz_half(1) = z_full(1)
      do k = 2, mesh%nlev
        dz_half(k) = z_full(k) - z_full(k-1)
      end do
      dz_half(mesh%nlev+1) = dz_half(mesh%nlev)  ! Guard for out-of-bound access

      ! Wind speed at lowest level (YSU k=1 = GoMars k=nlev = surface)
      wspd1 = sqrt(u_ysu(1)**2 + v_ysu(1)**2) + 1.0e-9_r8

      ! ------------------------------------------------------------------------
      ! Initialize YSU column variables
      ! ------------------------------------------------------------------------

      dt2 = 2.0_r8 * dt
      rdt = 1.0_r8 / dt2
      min_dp = max(ptrop * 1.0e-3_r8, 1.0e-3_r8)  ! safety floor for dp

      hfxpbl = 0.0_r8
      qfxpbl = 0.0_r8
      ufxpbl = 0.0_r8
      vfxpbl = 0.0_r8
      hgamu  = 0.0_r8
      hgamv  = 0.0_r8
      delta  = 0.0_r8
      wstar3_2 = 0.0_r8
      wscalek  = 0.0_r8
      zfacent  = 0.0_r8

      hgamt  = 0.0_r8
      hgamq  = 0.0_r8
      kpbl   = 1
      hpbl   = 0.0_r8
      thermal  = thv(1)
      thermalli = th(1)
      pblflg = .true.
      sfcflg = .true.

      ! Surface buoyancy flux
      sflux = hflx(i) / rhos / cp + 0.0_r8  ! No moisture flux for Mars
      if (br(i) > 0.0_r8) sfcflg = .false.

      ! ------------------------------------------------------------------------
      ! YSU PBL height diagnosis - first guess
      ! ------------------------------------------------------------------------

      stable = .false.
      brup = br(i)
      brcr = brcr_ub

      do k = 2, mesh%nlev
        if (.not. stable) then
          brdn = brup
          brup = (thv(k) - thermal) * (g * z_full(k) / thv(1)) / max(u_ysu(k)**2 + v_ysu(k)**2, 1.0_r8)
          kpbl = k
          stable = (brup > brcr)
        end if
      end do

      k = kpbl
      if (brdn >= brcr) then
        brint = 0.0_r8
      else if (brup <= brcr) then
        brint = 1.0_r8
      else
        brint = (brcr - brdn) / (brup - brdn)
      end if
      hpbl = z_full(k-1) + brint * (z_full(k) - z_full(k-1))
      kpbl = min(kpbl, mesh%nlev)           ! cap at model top
      hpbl = max(hpbl, z_half(2))           ! minimum PBL height = 1st layer
      if (hpbl < z_half(2)) kpbl = 1
      if (kpbl <= 1) pblflg = .false.
      kpbl = min(kpbl, mesh%nlev)           ! cap at model top
      hpbl = max(hpbl, z_half(2))           ! minimum PBL height = 1st layer

      ! ------------------------------------------------------------------------
      ! Compute Monin-Obukhov related variables
      ! ------------------------------------------------------------------------

      if (abs(psih(i)) > 1.0e-6_r8) then
        zol1 = max(br(i) * psim(i)**2 / psih(i), ri_min)
      else
        zol1 = 0.0_r8   ! Neutral case: psim ≈ psih ≈ 0
      end if
      if (sfcflg) then
        zol1 = min(zol1, -zf_min)
      else
        zol1 = max(zol1,  zf_min)
      end if
      hol1 = zol1 * hpbl / z_full(1) * sfcfrac

      if (sfcflg) then
        phim = (1.0_r8 - aphi16 * hol1)**(-0.25_r8)
        phih = (1.0_r8 - aphi16 * hol1)**(-0.5_r8)
        bfx0  = max(sflux, 0.0_r8)
        hfx0  = max(hflx(i) / rhos / cp, 0.0_r8)
        qfx0  = 0.0_r8   ! No moisture for Mars
        wstar3 = (govrth * bfx0 * hpbl)
        wstar(i)= wstar3**h1
      else
        phim = 1.0_r8 + aphi5 * hol1
        phih = phim
        wstar(i) = 0.0_r8
        wstar3   = 0.0_r8
      end if
      ustar3 = ustar(i)**3
      wscale = (ustar3 + phifac * karman * wstar3 * 0.5_r8)**h1
      wscale = min(wscale, ustar(i) * aphi16)
      wscale = max(wscale, ustar(i) / aphi5)

      ! ------------------------------------------------------------------------
      ! Compute surface variables for PBL height under unstable conditions
      ! ------------------------------------------------------------------------

      if (sfcflg .and. sflux > 0.0_r8) then
        gamfac    = bfac / rhos / wscale
        hgamt     = min(gamfac * hflx(i) / cp, gamcrt)
        hgamq     = 0.0_r8   ! No moisture for Mars
        vpert     = hgamt / bfac * afac
        thermal   = thermal + max(vpert, 0.0_r8) * min(z_full(1) / (sfcfrac * hpbl), 1.0_r8)
        hgamt     = max(hgamt, 0.0_r8)
        hgamq     = max(hgamq, 0.0_r8)
        brint     = -15.9_r8 * ustar(i)**2 / wsp * wstar3 / wscale**4
        hgamu     = brint * u_ysu(1)
        hgamv     = brint * v_ysu(1)
      else
        pblflg = .false.
      end if

      ! ------------------------------------------------------------------------
      ! Enhance PBL height by considering the thermal
      ! ------------------------------------------------------------------------

      if (pblflg) then
        kpbl = 1
        hpbl = 0.0_r8
      end if

      if (pblflg) then
        stable = .false.
        brup   = br(i)
        brcr   = brcr_ub
      end if

      do k = 2, mesh%nlev
        if (.not. stable .and. pblflg) then
          brdn = brup
          brup = (thv(k) - thermal) * (g * z_full(k) / thv(1)) / max(u_ysu(k)**2 + v_ysu(k)**2, 1.0_r8)
          kpbl = k
          stable = (brup > brcr)
        end if
      end do

      if (pblflg) then
        k = kpbl
        if (brdn >= brcr) then
          brint = 0.0_r8
        else if (brup <= brcr) then
          brint = 1.0_r8
        else
          brint = (brcr - brdn) / (brup - brdn)
        end if
        hpbl = z_full(k-1) + brint * (z_full(k) - z_full(k-1))
        if (hpbl < z_half(2)) kpbl = 1
        if (kpbl <= 1) pblflg = .false.
      end if

      ! --------------------------------------------------------------------
      ! Stable boundary layer PBL height
      ! --------------------------------------------------------------------

      if ((.not. sfcflg) .and. hpbl < z_half(2)) then
        brup   = br(i)
        stable = .false.
      else
        stable = .true.
      end if

      if (.not. stable) then
        ! Mars: xland is always 1 (land), so use brcr_sb
        brcr = brcr_sb
      end if

      do k = 2, mesh%nlev
        if (.not. stable) then
          brdn = brup
          brup = (thv(k) - thermal) * (g * z_full(k) / thv(1)) / max(u_ysu(k)**2 + v_ysu(k)**2, 1.0_r8)
          kpbl = k
          stable = (brup > brcr)
        end if
      end do

      if ((.not. sfcflg) .and. hpbl < z_half(2)) then
        k = kpbl
        if (brdn >= brcr) then
          brint = 0.0_r8
        else if (brup <= brcr) then
          brint = 1.0_r8
        else
          brint = (brcr - brdn) / (brup - brdn)
        end if
        hpbl = z_full(k-1) + brint * (z_full(k) - z_full(k-1))
        if (hpbl < z_half(2)) kpbl = 1
        if (kpbl <= 1) pblflg = .false.
      end if

      ! --------------------------------------------------------------------
      ! Estimate entrainment parameters
      ! --------------------------------------------------------------------

      if (pblflg) then
        k = kpbl - 1
        prpbl  = 1.0_r8
        wm3    = wstar3 + 5.0_r8 * ustar3
        wm2    = wm3**h2
        bfxpbl = -0.15_r8 * thv(1) / g * wm3 / hpbl
        dthvx  = max(thv(k+1) - thv(k), tmin)
        dthx   = max(th (k+1) - th (k), tmin)
        we     = max(bfxpbl / dthvx, -sqrt(wm2))
        hfxpbl = we * dthx
        qfxpbl = 0.0_r8   ! No moisture for Mars

        dux = u_ysu(k+1) - u_ysu(k)
        dvx = v_ysu(k+1) - v_ysu(k)
        if (dux > tmin) then
          ufxpbl = max(prpbl * we * dux, -ustar(i)**2)
        else if (dux < -tmin) then
          ufxpbl = min(prpbl * we * dux,  ustar(i)**2)
        else
          ufxpbl = 0.0_r8
        end if
        if (dvx > tmin) then
          vfxpbl = max(prpbl * we * dvx, -ustar(i)**2)
        else if (dvx < -tmin) then
          vfxpbl = min(prpbl * we * dvx,  ustar(i)**2)
        else
          vfxpbl = 0.0_r8
        end if
        delb  = govrth * d3 * hpbl
        delta = min(d1 * hpbl + d2 * wm2 / delb, 100.0_r8)
      end if

      do k = 1, mesh%nlev
        if (pblflg .and. k >= kpbl) then
          entfac(k) = ((z_half(k+1) - hpbl) / delta)**2
        else
          entfac(k) = 1.0e30_r8
        end if
      end do

      ! --------------------------------------------------------------------
      ! Compute diffusion coefficients below PBL (K-profile)
      ! --------------------------------------------------------------------

      do k = 1, mesh%nlev
        if (pblflg .and. k < kpbl) then
          zfac = min(max((1.0_r8 - (z_half(k+1) - z_full(1)) / (hpbl - z_full(1))), zf_min), 1.0_r8)
          zfac3  = (1.0_r8 - zfac)**3
          zfacent(k) = zfac3
          ws1 = (ustar3 + phifac * karman * wstar3 * (1.0_r8 - zfac))**h1
          ws2 = 0.0_r8  ! No cloud-top cooling for Mars
          xkzo = mars_kzo * ckz * dz_half(k+1)
          if (sfcflg) then
            prfac    = conpr / phim
            prfac2   = 15.9_r8 * wstar3 / ustar3 / (1.0_r8 + 4.0_r8 * karman * wstar3 / ustar3)
            prnumfac = -3.0_r8 * (max(z_half(k+1) - sfcfrac * hpbl, 0.0_r8))**2 / hpbl**2
          else
            prfac    = 0.0_r8
            prfac2   = 0.0_r8
            prnumfac = 0.0_r8
            ws1 = max(ustar(i) / (1.0_r8 + aphi5 * zol1 * z_half(k+1) / z_full(1)), ustar(i) / aphi5)
            ws1 = max(ws1, 0.001_r8)
          end if
          prnum0 = (phih / phim + prfac)
          prnum0 = min(prnum0, prmax)
          prnum0 = max(prnum0, prmin)
          xkzm(k) = ws1 * karman * z_half(k+1) * zfac**pfac + xkzo
          prnum   = 1.0_r8 + (prnum0 - 1.0_r8) * exp(prnumfac)
          xkzq(k) = xkzm(k) / prnum * zfac**(pfac_q - pfac)
          prnum0  = prnum0 / (1.0_r8 + prfac)
          prnum   = 1.0_r8 + (prnum0 - 1.0_r8) * exp(prnumfac)
          xkzh(k) = xkzm(k) / prnum
          xkzm(k) = min(xkzm(k), mars_kzmax)
          xkzm(k) = max(xkzm(k), mars_kzmin)
          xkzh(k) = min(xkzh(k), mars_kzmax)
          xkzh(k) = max(xkzh(k), mars_kzmin)
          xkzq(k) = min(xkzq(k), mars_kzmax)
          xkzq(k) = max(xkzq(k), mars_kzmin)
          wscalek(k) = (ustar3 + phifac * karman * wstar3 * (1.0_r8 - zfac))**h1
        else
          ! Free atmosphere diffusion
          xkzo = mars_kzo * ckz * dz_half(k+1)
          xkzm(k) = xkzo
          xkzh(k) = xkzo
          xkzq(k) = xkzo
          zfacent(k) = 0.0_r8
          wscalek(k) = 0.0_r8
        end if
      end do

      ! Background diffusion coefficients (kzml, kzhl)
      do k = 1, mesh%nlev
        xkzml(k) = xkzm(k)
        xkzhl(k) = xkzh(k)
      end do

      ! --------------------------------------------------------------------
      ! Compute tridiagonal matrix elements for theta and tracers
      ! --------------------------------------------------------------------

      ! Initialize
      do k = 1, mesh%nlev
        ad  (k) = 0.0_r8
        au  (k) = 0.0_r8
        al  (k) = 0.0_r8
        f1  (k) = 0.0_r8
        f2  (k) = 0.0_r8
        r1  (k) = 0.0_r8
        r2  (k) = 0.0_r8
      end do
      do k = 1, mesh%nlev
        f3(k,:) = 0.0_r8
        r3(k,:) = 0.0_r8
      end do

      ! Lower boundary condition for theta
      ad(1) = 1.0_r8
      f1(1) = th(1)
      r1(1) = th(1)

      do k = 1, mesh%nlev - 1
        dtodsd = dt2 / max(dp_ysu(k  ), min_dp)
        dtodsu = dt2 / max(dp_ysu(k+1), min_dp)
        dsig   = max(dp_ysu(k), min_dp)
        rdz    = 1.0_r8 / dz_half(k+1)
        tem1   = dsig * xkzh(k) * rdz
        if (pblflg .and. k < kpbl) then
          ! Nonlocal mixing by counter-gradient term
          dsdzt = tem1 * (-hgamt / hpbl - hfxpbl * zfacent(k) / xkzh(k))
          f1(k  ) = f1(k  ) + dtodsd * dsdzt
          f1(k+1) = th(k+1) - dtodsu * dsdzt
        else if (pblflg .and. k >= kpbl .and. entfac(k) < 4.6_r8) then
          ! Entrainment at PBL top
          xkzh(k) = -we * dz_half(kpbl) * exp(-entfac(k))
          xkzh(k) = sqrt(xkzh(k) * xkzhl(k))
          xkzh(k) = min(xkzh(k), mars_kzmax)
          xkzh(k) = max(xkzh(k), mars_kzmin)
          f1(k+1) = th(k+1)
        else
          f1(k+1) = th(k+1)
        end if
        tem1     = dsig * xkzh(k) * rdz
        dsdz2    = tem1 * rdz
        au(k  )  = -dtodsd * dsdz2
        al(k  )  = -dtodsu * dsdz2
        ad(k  )  = ad(k  ) - au(k  )
        ad(k+1)  = 1.0_r8 - al(k  )
      end do

      ! Copy for tridiagonal solver
      do k = 1, mesh%nlev
        cu(k) = au(k)
        r1(k) = f1(k)
      end do

      ! Solve tridiagonal for theta
      call tridi1n_col(al, ad, cu, r1, f1, mesh%nlev)

      ! Recover theta tendency and apply to YSU workspace
      do k = mesh%nlev, 1, -1
        ttend = (f1(k) - th(k)) * rdt
        pt_ysu(k) = pt_ysu(k) + ttend * dt2   ! Apply to YSU workspace (sfc→top)
        dtsfc     = dtsfc + ttend * cont * dp_ysu(k)
      end do

      ! --------------------------------------------------------------------
      ! Compute tridiagonal matrix elements for tracers
      ! --------------------------------------------------------------------
      ! Water vapor diffusion (with nonlocal mixing)
      if (iMa_vap > 0) then
        do k = 1, mesh%nlev
          f3(k,1) = 0.0_r8
          r3(k,1) = 0.0_r8
        end do
        f3(1,1) = qv_ysu(1)

        do k = 1, mesh%nlev - 1
          dtodsd = dt2 / max(dp_ysu(k  ), min_dp)
          dtodsu = dt2 / max(dp_ysu(k+1), min_dp)
          dsig   = max(dp_ysu(k), min_dp)
          rdz    = 1.0_r8 / dz_half(k+1)
          tem1   = dsig * xkzq(k) * rdz
          if (pblflg .and. k < kpbl) then
            dsdzq = tem1 * (-qfxpbl * zfacent(k) / xkzq(k))
            f3(k  ,1) = f3(k  ,1) + dtodsd * dsdzq
            f3(k+1,1) = qv_ysu(k+1) - dtodsu * dsdzq
          else if (pblflg .and. k >= kpbl .and. entfac(k) < 4.6_r8) then
            xkzq(k) = -we * dz_half(kpbl) * exp(-entfac(k))
            xkzq(k) = sqrt(xkzq(k) * xkzhl(k))
            xkzq(k) = min(xkzq(k), mars_kzmax)
            xkzq(k) = max(xkzq(k), mars_kzmin)
            f3(k+1,1) = qv_ysu(k+1)
          else
            f3(k+1,1) = qv_ysu(k+1)
          end if
          tem1     = dsig * xkzq(k) * rdz
          dsdz2    = tem1 * rdz
          au(k  )  = -dtodsd * dsdz2
          al(k  )  = -dtodsu * dsdz2
          ad(k  )  = ad(k  ) - au(k  )
          ad(k+1)  = 1.0_r8 - al(k  )
        end do

        ! Copy for tridiagonal solver
        do k = 1, mesh%nlev
          cu(k) = au(k)
          r3(k,1) = f3(k,1)
        end do

        ! Solve tridiagonal for water vapor
        call tridi1n_col(al, ad, cu, r3(:,1), f3(:,1), mesh%nlev)

        ! Apply tendencies to YSU workspace for water vapor
        do k = mesh%nlev, 1, -1
          qtend = (f3(k,1) - qv_ysu(k)) * rdt
          qv_ysu(k) = qv_ysu(k) + qtend * dt2
          dqsfc = dqsfc + qtend * conw * dp_ysu(k)
        end do
      end if

      ! Additional tracers (dust etc.) — simple diffusion without nonlocal
      if (n_pbl_tracers > 0) then
        do m = 1, n_pbl_tracers
          ! Skip water vapor if already diffused above
          if (iMa_vap > 0 .and. pbl_tracer_idx(m) == iMa_vap) cycle
          ! Setup in YSU order (surface-to-top)
          do k = 1, mesh%nlev
            kk = mesh%nlev + 1 - k
            f3(k,1) = q(i,kk,pbl_tracer_idx(m))
            r3(k,1) = f3(k,1)
          end do

          do k = 1, mesh%nlev
            cu(k) = au(k)
          end do

          call tridi1n_col(al, ad, cu, r3(:,1), f3(:,1), mesh%nlev)

          ! Apply tendency back to GoMars state (reverse indexing)
          do k = mesh%nlev, 1, -1
            kk = mesh%nlev + 1 - k
            qtend = (f3(k,1) - q(i,kk,pbl_tracer_idx(m))) * rdt
            q(i,kk,pbl_tracer_idx(m)) = q(i,kk,pbl_tracer_idx(m)) + qtend * dt2
          end do
        end do
      end if

      ! --------------------------------------------------------------------
      ! Compute tridiagonal matrix elements for momentum
      ! --------------------------------------------------------------------

      ! Initialize
      do k = 1, mesh%nlev
        ad(k) = 0.0_r8
        au(k) = 0.0_r8
        al(k) = 0.0_r8
        f1(k) = 0.0_r8
        f2(k) = 0.0_r8
      end do

      ad (1) = 1.0_r8 + ustar(i)**2 / wspd1 * rhos * g / max(dp_ysu(1), min_dp) * dt2 * (wspd1 / wsp)**2
      f1 (1) = u_ysu(1)
      f2 (1) = v_ysu(1)

      do k = 1, mesh%nlev - 1
        dtodsd = dt2 / max(dp_ysu(k  ), min_dp)
        dtodsu = dt2 / max(dp_ysu(k+1), min_dp)
        dsig   = max(dp_ysu(k), min_dp)
        rdz    = 1.0_r8 / dz_half(k+1)
        tem1   = dsig * xkzm(k) * rdz
        if (pblflg .and. k < kpbl) then
          dsdzu = tem1 * (-hgamu / hpbl - ufxpbl * zfacent(k) / xkzm(k))
          dsdzv = tem1 * (-hgamv / hpbl - vfxpbl * zfacent(k) / xkzm(k))
          f1(k  ) = f1(k  ) + dtodsd * dsdzu
          f1(k+1) = u_ysu(k+1) - dtodsu * dsdzu
          f2(k  ) = f2(k  ) + dtodsd * dsdzv
          f2(k+1) = v_ysu(k+1) - dtodsu * dsdzv
        else if (pblflg .and. k >= kpbl .and. entfac(k) < 4.6_r8) then
          xkzm(k) = prpbl * xkzh(k)
          xkzm(k) = sqrt(xkzm(k) * xkzml(k))
          xkzm(k) = min(xkzm(k), mars_kzmax)
          xkzm(k) = max(xkzm(k), mars_kzmin)
          f1(k+1) = u_ysu(k+1)
          f2(k+1) = v_ysu(k+1)
        else
          f1(k+1) = u_ysu(k+1)
          f2(k+1) = v_ysu(k+1)
        end if
        tem1     = dsig * xkzm(k) * rdz
        dsdz2    = tem1 * rdz
        au(k  )  = -dtodsd * dsdz2
        al(k  )  = -dtodsu * dsdz2
        ad(k  )  = ad(k  ) - au(k  )
        ad(k+1)  = 1.0_r8 - al(k  )
      end do

      do k = 1, mesh%nlev
        cu(k) = au(k)
        r1(k) = f1(k)
        r2(k) = f2(k)
      end do

      ! Solve tridiagonal for momentum
      call tridi2n_col(al, ad, cu, r1, r2, f1, f2, mesh%nlev)

      ! Recover momentum tendencies and apply to YSU workspace
      do k = mesh%nlev, 1, -1
        utend = (f1(k) - u_ysu(k)) * rdt
        vtend = (f2(k) - v_ysu(k)) * rdt
        u_ysu(k) = u_ysu(k) + utend * dt2
        v_ysu(k) = v_ysu(k) + vtend * dt2
        dusfc = dusfc + utend * conwrc * dp_ysu(k)
        dvsfc = dvsfc + vtend * conwrc * dp_ysu(k)
      end do

      ! --------------------------------------------------------------------
      ! Save output diagnostics
      ! --------------------------------------------------------------------

      ! Exchange coefficients at half levels (needed by microphysics)
      do k = 1, mesh%nlev
        km(i,k) = xkzm(k)
        kh(i,k) = xkzh(k)
        ! Diagnostic gradient Richardson number at half levels
        if (k > 1 .and. k <= mesh%nlev) then
          ri  (i,k) = g / pt_lev(i,k) * (pt(i,k-1) - pt(i,k)) / dz_lev(i,k) &
                    / (max((u(i,k-1)-u(i,k))**2 + (v(i,k-1)-v(i,k))**2, 1.0e-9_r8) / dz_lev(i,k)**2)
          shr2(i,k) = max((u(i,k-1)-u(i,k))**2 + (v(i,k-1)-v(i,k))**2, 1.0e-9_r8) / dz_lev(i,k)**2
        end if
      end do
      km(i,mesh%nlev+1) = km(i,mesh%nlev)
      kh(i,mesh%nlev+1) = kh(i,mesh%nlev)
      ri (i,1) = ri (i,2)
      shr2(i,1) = shr2(i,2)

      pblh(i) = hpbl
      pblk(i) = kpbl

      ! Reverse YSU workspace (surface-to-top) back to GoMars state (top-to-surface)
      do k = 1, mesh%nlev
        kk = mesh%nlev + 1 - k
        pt(i,kk) = pt_ysu(k)
        u (i,kk) = u_ysu (k)
        v (i,kk) = v_ysu (k)
        if (iMa_vap > 0) q(i,kk,iMa_vap) = qv_ysu(k)
      end do

      ! Update temperature from potential temperature
      do k = 1, mesh%nlev
        t(i,k) = pt(i,k) * pk(i,k)
      end do

    end do
    end associate

  end subroutine gomars_v1_pbl_ysu_run

  ! ============================================================================
  ! Surface layer diagnosis using Monin-Obukhov similarity theory.
  !
  ! Iteratively solves for z/L (Monin-Obukhov stability parameter), then
  ! computes integral stability functions psi_m and psi_h using Paulson (1970)
  ! and Dyer (1974) formulas.
  !
  !   z1     : height of lowest model level above ground (m)
  !   z0     : surface roughness length (m)
  !   pt1    : potential temperature at z1 (K)
  !   tg     : ground temperature (K)
  !   u1, v1 : wind components at z1 (m s-1)
  !   psim   : integral stability function for momentum (output)
  !   psih   : integral stability function for heat (output)
  !   zol    : z1/L stability parameter (output)
  !   ustar  : friction velocity (m s-1) (output)
  !   tstar  : temperature scale (K) (output)
  !   fm     : MOST flux-profile relationship for momentum (output)
  !   fh     : MOST flux-profile relationship for heat (output)
  ! ============================================================================

  subroutine surface_layer_most(z1, z0, pt1, tg, u1, v1, &
                                 psim, psih, zol, ustar, tstar, fm, fh)

    real(r8), intent(in ) :: z1      ! Height of lowest level (m)
    real(r8), intent(in ) :: z0      ! Roughness length (m)
    real(r8), intent(in ) :: pt1     ! Potential temperature at z1 (K)
    real(r8), intent(in ) :: tg      ! Ground temperature (K)
    real(r8), intent(in ) :: u1, v1  ! Wind at lowest level (m s-1)
    real(r8), intent(out) :: psim    ! psi_m
    real(r8), intent(out) :: psih    ! psi_h
    real(r8), intent(out) :: zol     ! z1/L
    real(r8), intent(out) :: ustar   ! Friction velocity (m s-1)
    real(r8), intent(out) :: tstar   ! Temperature scale (K)
    real(r8), intent(out) :: fm      ! phi_m for drag coefficient
    real(r8), intent(out) :: fh      ! phi_h for drag coefficient

    ! MarsWRF: XKA is mass diffusivity for water in CO2 at 250 K, 8 mbar
    ! Turbulent Prandtl number = 1.0

    real(r8) :: lnz, wspd, rib, dth, govrth, psix, psit
    real(r8) :: psi_m, psi_h, fm_val, fh_val
    real(r8) :: zol_loc, zolzz
    integer  :: nzol
    real(r8) :: rzol

    lnz  = log(z1 / z0)
    wspd = max(sqrt(u1**2 + v1**2), 0.1_r8)
    dth  = pt1 - tg
    govrth = g / pt1

    ! Bulk Richardson number
    rib  = govrth * z1 * dth / (wspd * wspd + 1.0e-9_r8)

    ! --------------------------------------------------------------------
    ! Regime-based stability classification (from MarsWRF module_sf_sfclay.F):
    !
    !   Regime 1: BR >= 0.2    → very stable (nighttime)
    !   Regime 2: 0 < BR < 0.2 → damped mechanical turbulence
    !   Regime 3: BR == 0      → forced convection (neutral)
    !   Regime 4: BR < 0       → free convection (unstable)
    ! --------------------------------------------------------------------

    if (rib >= 0.2_r8) then
      ! ---- Regime 1: Very stable ----
      psi_m = max(-10.0_r8 * lnz, -10.0_r8)
      psi_h = psi_m
      zol_loc = 0.0_r8  ! Not used in this regime

    else if (rib > 0.0_r8) then
      ! ---- Regime 2: Damped mechanical turbulence ----
      psi_m = -5.0_r8 * rib * lnz / (1.1_r8 - 5.0_r8 * rib)
      psi_m = max(psi_m, -10.0_r8)
      psi_h = psi_m

      ! Blackadar (1976) linear form for z/L
      zol_loc = rib * lnz / (1.00001_r8 - 5.0_r8 * rib)
      ! Holtslag and de Bruin (1988) correction for large z/L
      if (zol_loc > 0.5_r8) then
        zol_loc = (1.89_r8 * lnz + 44.2_r8) * rib * rib &
                + (1.18_r8 * lnz - 1.37_r8) * rib
        zol_loc = min(zol_loc, 9.999_r8)
      end if

    else if (rib == 0.0_r8) then
      ! ---- Regime 3: Forced convection (neutral) ----
      psi_m   = 0.0_r8
      psi_h   = 0.0_r8
      zol_loc = 0.0_r8

    else
      ! ---- Regime 4: Free convection (unstable) ----
      ! Use precomputed lookup tables (Paulson 1970 / Dyer 1974)
      zol_loc = rib * lnz                        ! First guess
      zol_loc = max(min(zol_loc, 0.0_r8), -9.9999_r8)

      zolzz = -zol_loc * 100.0_r8
      nzol  = int(zolzz)
      rzol  = zolzz - real(nzol, r8)

      ! Linear interpolation in lookup table
      psi_m = psimtb(nzol) + rzol * (psimtb(nzol+1) - psimtb(nzol))
      psi_h = psihtb(nzol) + rzol * (psihtb(nzol+1) - psihtb(nzol))
    end if

    ! Finalize MOST flux-profile relationships
    fm_val = lnz - psi_m
    fh_val = lnz - psi_h

    ! Ensure lower limit on psit to prevent large FLHC in thin layers
    psit = max(fh_val, 2.0_r8)

    ! Friction velocity and temperature scale from MOST
    ustar = karman * wspd / fm_val
    tstar = karman * dth  / psit

    ! Output
    psim  = psi_m
    psih  = psi_h
    zol   = zol_loc
    fm    = fm_val
    fh    = psit

  end subroutine surface_layer_most

  ! ============================================================================
  ! Tridiagonal solver for a single variable (column version)
  ! ============================================================================

  subroutine tridi1n_col(cl, cm, cu, r1, f1, n)

    integer , intent(in   ) :: n
    real(r8), intent(in   ) :: cl(n)
    real(r8), intent(in   ) :: cm(n)
    real(r8), intent(in   ) :: cu(n)
    real(r8), intent(in   ) :: r1(n)
    real(r8), intent(inout) :: f1(n)

    real(r8) fk
    real(r8) cup(n)   ! Modified upper diagonal (workspace)
    integer  k

    fk = 1.0_r8 / cm(1)
    cup(1) = fk * cu(1)
    f1 (1) = fk * r1(1)
    do k = 2, n - 1
      fk = 1.0_r8 / (cm(k) - cl(k) * cup(k-1))
      cup(k) = fk * cu(k)
      f1 (k) = fk * (r1(k) - cl(k) * f1(k-1))
    end do
    fk = 1.0_r8 / (cm(n) - cl(n) * cup(n-1))
    f1(n) = fk * (r1(n) - cl(n) * f1(n-1))
    do k = n - 1, 1, -1
      f1(k) = f1(k) - cup(k) * f1(k+1)
    end do

  end subroutine tridi1n_col

  ! ============================================================================
  ! Tridiagonal solver for two variables simultaneously (column version)
  ! ============================================================================

  subroutine tridi2n_col(cl, cm, cu, r1, r2, f1, f2, n)

    integer , intent(in   ) :: n
    real(r8), intent(in   ) :: cl(n)
    real(r8), intent(in   ) :: cm(n)
    real(r8), intent(in   ) :: cu(n)
    real(r8), intent(in   ) :: r1(n)
    real(r8), intent(in   ) :: r2(n)
    real(r8), intent(inout) :: f1(n)
    real(r8), intent(inout) :: f2(n)

    real(r8) fk
    real(r8) cup(n)   ! Modified upper diagonal (workspace)
    integer  k

    fk = 1.0_r8 / cm(1)
    cup(1) = fk * cu(1)
    f1 (1) = fk * r1(1)
    f2 (1) = fk * r2(1)
    do k = 2, n - 1
      fk = 1.0_r8 / (cm(k) - cl(k) * cup(k-1))
      cup(k) = fk * cu(k)
      f1 (k) = fk * (r1(k) - cl(k) * f1(k-1))
      f2 (k) = fk * (r2(k) - cl(k) * f2(k-1))
    end do
    fk = 1.0_r8 / (cm(n) - cl(n) * cup(n-1))
    f1(n) = fk * (r1(n) - cl(n) * f1(n-1))
    f2(n) = fk * (r2(n) - cl(n) * f2(n-1))
    do k = n - 1, 1, -1
      f1(k) = f1(k) - cup(k) * f1(k+1)
      f2(k) = f2(k) - cup(k) * f2(k+1)
    end do

  end subroutine tridi2n_col

end module gomars_v1_pbl_ysu_mod
