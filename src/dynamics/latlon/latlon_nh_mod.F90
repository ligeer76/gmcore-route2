! ==============================================================================
! This file is part of GMCORE since 2019.
!
! GMCORE is a dynamical core for atmospheric model.
!
! GMCORE is distributed in the hope that it will be useful, but WITHOUT ANY
! WARRANTY. You may contact authors for helping or cooperation.
! ==============================================================================
! Description:
!
!   This module implements the semi-implicit solver for the nonhydrostatic
!   dynamical core.
!
! History:
!
!   20240303: Change calculation method of half level pressure from w equation.
!
! Authors:
!
!   - Li Dong (Institute of Atmospheric Physics, Chinese Academy of Sciences)
! ==============================================================================

module latlon_nh_mod

  use const_mod
  use namelist_mod
  use latlon_block_mod
  use latlon_field_types_mod
  use latlon_operators_mod
  use latlon_interp_mod
  use latlon_parallel_mod
  use latlon_process_mod
  use perf_mod
  use math_mod
  use latlon_adv_mod
  use tracer_mod
  use latlon_space_operators_mod
  use filter_mod
  use deep_atmosphere_metrics_mod

  implicit none

  private

  public nh_solve

contains

  subroutine nh_solve(block, old_dstate, star_dstate, new_dstate, dt)

    type(latlon_block_type), intent(inout) :: block
    type(latlon_dstate_type), intent(in   ) :: old_dstate
    type(latlon_dstate_type), intent(inout) :: star_dstate
    type(latlon_dstate_type), intent(inout) :: new_dstate
    real(r8), intent(in) :: dt

    call interp_wind(block, star_dstate, dt)
    call calc_adv_lev(block, star_dstate%w_lev , block%aux%adv_w_lev , dt)
    call calc_adv_lev(block, star_dstate%gz_lev, block%aux%adv_gz_lev, dt)
    call implicit_w_solver(block, old_dstate, star_dstate, new_dstate, dt)
    call calc_p(block, old_dstate, new_dstate, dt)
    call latlon_average(new_dstate%gz_lev, new_dstate%gz)
    call fill_halo(new_dstate%gz, west_halo=.false., south_halo=.false.)

  end subroutine nh_solve

  subroutine interp_wind(block, dstate, dt)

    type(latlon_block_type), intent(inout) :: block
    type(latlon_dstate_type), intent(inout) :: dstate
    real(r8), intent(in) :: dt

    associate (mfx_lon     => block%aux%mfx_lon    , & ! in
               mfy_lat     => block%aux%mfy_lat    , & ! in
               mfz_lev     => block%aux%mfz_lev    , & ! in
               dmg_lev     => dstate%dmg_lev       , & ! in
               mfx_lev_lon => block%aux%mfx_lev_lon, & ! out
               mfy_lev_lat => block%aux%mfy_lev_lat, & ! out
               u_lev_lon   => block%aux%u_lev_lon  , & ! out
               v_lev_lat   => block%aux%v_lev_lat  , & ! out
               mfz         => block%aux%mfz        , & ! out
               dmf_lev     => block%aux%dmf_lev    )   ! out
    call latlon_interp(mfx_lon, mfx_lev_lon, extrap=.true., extrap_type=2)
    call fill_halo(mfx_lev_lon, async=.true.)
    call latlon_interp(mfy_lat, mfy_lev_lat, extrap=.true., extrap_type=2)
    call fill_halo(mfy_lev_lat, async=.true.)
    call latlon_interp(dmg_lev, u_lev_lon)
    call u_lev_lon%div(mfx_lev_lon, u_lev_lon)
    call fill_halo(u_lev_lon, async=.true.)
    call latlon_interp(dmg_lev, v_lev_lat)
    call v_lev_lat%div(mfy_lev_lat, v_lev_lat)
    call fill_halo(v_lev_lat, async=.true.)

    call latlon_interp(mfz_lev, mfz)
    call wait_halo(mfx_lev_lon)
    call wait_halo(mfy_lev_lat)
    call wait_halo(u_lev_lon)
    call wait_halo(v_lev_lat)
    call block%adv_batch_nh%set_wind( &
      u                 =u_lev_lon  , &
      v                 =v_lev_lat  , &
      mfx               =mfx_lev_lon, &
      mfy               =mfy_lev_lat, &
      mfz               =mfz        , &
      m                 =dmg_lev    , &
      dt                =dt         )
    call swift_prepare(block%adv_batch_nh, dt)
    call div_operator(mfx_lev_lon, mfy_lev_lat, dmf_lev)
    end associate

  end subroutine interp_wind

  subroutine calc_adv_lev(block, q_lev, dqdt_lev, dt)

    type(latlon_block_type), intent(inout) :: block
    type(latlon_field3d_type), intent(inout) :: q_lev
    type(latlon_field3d_type), intent(inout) :: dqdt_lev
    real(r8), intent(in) :: dt

    integer i, j, k

    call wait_halo(q_lev)

    associate (mesh     => block%mesh             , &
               dmf_lev  => block%aux%dmf_lev      , & ! in
               m        => block%adv_batch_nh%m   , & ! in
               mfz      => block%adv_batch_nh%mfz , & ! in
               qmfx     => block%adv_batch_nh%qmfx, &
               qmfy     => block%adv_batch_nh%qmfy, &
               qmfz     => block%adv_batch_nh%qmfz)
    call latlon_adv_calc_tracer_hflx(block%adv_batch_nh, q_lev, qmfx, qmfy, dt)
    call div_operator(qmfx, qmfy, dqdt_lev)
    ! Remove horizontal mass flux divergence part.
    do k = mesh%half_kds, mesh%half_kde
      do j = mesh%full_jds, mesh%full_jde
        do i = mesh%full_ids, mesh%full_ide
          dqdt_lev%d(i,j,k) = -dqdt_lev%d(i,j,k) + q_lev%d(i,j,k) * dmf_lev%d(i,j,k)
        end do
      end do
    end do
    call latlon_adv_fill_vhalo(q_lev, no_negvals=q_lev%name=='gz_lev')
    call latlon_adv_calc_tracer_vflx(block%adv_batch_nh, q_lev, qmfz, dt)
    ! Remove vertical mass flux divergence part.
    do k = mesh%half_kds + 1, mesh%half_kde - 1
      do j = mesh%full_jds, mesh%full_jde
        do i = mesh%full_ids, mesh%full_ide
          dqdt_lev%d(i,j,k) = dqdt_lev%d(i,j,k) - ( &
            qmfz%d(i,j,k) - qmfz%d(i,j,k-1) -       &
            q_lev%d(i,j,k) * (mfz%d(i,j,k) - mfz%d(i,j,k-1)))
        end do
      end do
    end do
    do k = mesh%half_kds, mesh%half_kde
      do j = mesh%full_jds, mesh%full_jde
        do i = mesh%full_ids, mesh%full_ide
          dqdt_lev%d(i,j,k) = dqdt_lev%d(i,j,k) / m%d(i,j,k)
        end do
      end do
    end do
    call filter_run(block%big_filter, dqdt_lev)
    end associate

  end subroutine calc_adv_lev

  subroutine apply_bc_w_lev(block, dstate)

    type(latlon_block_type), intent(inout) :: block
    type(latlon_dstate_type), intent(inout) :: dstate

    integer i, j, k

    associate (mesh       => block%mesh          , &
               adv_gz_lev => block%aux%adv_gz_lev, & ! in
               w_lev      => dstate%w_lev        )   ! out
    k = mesh%half_kde
    do j = mesh%full_jds, mesh%full_jde
      do i = mesh%full_ids, mesh%full_ide
        if (deep_atmosphere) then
          w_lev%d(i,j,k) = -adv_gz_lev%d(i,j,k) / block%aux%grav_lev%d(i,j,k)
        else
          w_lev%d(i,j,k) = -adv_gz_lev%d(i,j,k) / g
        end if
      end do
    end do
    end associate

  end subroutine apply_bc_w_lev

  subroutine implicit_w_solver(block, old_dstate, star_dstate, new_dstate, dt)

    type(latlon_block_type), intent(inout) :: block
    type(latlon_dstate_type), intent(in   ) :: old_dstate
    type(latlon_dstate_type), intent(in   ) :: star_dstate
    type(latlon_dstate_type), intent(inout) :: new_dstate
    real(r8), intent(in) :: dt

    real(r8) dp1, gdtbeta, gdt1mbeta, gdtbeta2gam
    real(r8) w1 (block%mesh%half_kms+1:block%mesh%half_kme-1)
    real(r8) gz1(block%mesh%half_kms  :block%mesh%half_kme  )
    real(r8) a  (block%mesh%half_kds  :block%mesh%half_kde  )
    real(r8) b  (block%mesh%half_kds  :block%mesh%half_kde  )
    real(r8) c  (block%mesh%half_kds  :block%mesh%half_kde  )
    real(r8) d  (block%mesh%half_kds  :block%mesh%half_kde  )
    integer i, j, k

    if (deep_atmosphere) then
      call implicit_w_solver_deep(block, old_dstate, star_dstate, new_dstate, dt)
      return
    end if

    call apply_bc_w_lev(block, new_dstate)

    associate (mesh         => block%mesh              , &
               beta         => implicit_w_wgt          , &
               adv_gz_lev   => block%aux%adv_gz_lev    , & ! in
               adv_w_lev    => block%aux%adv_w_lev     , & ! in
               old_p        => old_dstate%p            , & ! in
               star_p       => star_dstate%p           , & ! in
               old_w_lev    => old_dstate%w_lev        , & ! in
               star_w_lev   => star_dstate%w_lev       , & ! in
               new_w_lev    => new_dstate%w_lev        , & ! out
               star_dmg_lev => star_dstate%dmg_lev     , & ! in
               new_dmg_lev  => new_dstate%dmg_lev      , & ! in
               old_gz_lev   => old_dstate%gz_lev       , & ! in
               star_gz_lev  => star_dstate%gz_lev      , & ! in
               new_gz_lev   => new_dstate%gz_lev       , & ! out
               old_dmg      => old_dstate%dmg          , & ! in
               new_dmg      => new_dstate%dmg          , & ! in
               old_pt       => old_dstate%pt           , & ! in
               new_pt       => new_dstate%pt           , & ! in
               qm_lev       => tracers(block%id)%qm_lev)   ! in
    ! last: n, old: *, new: n + 1
    gdtbeta     = g * dt * beta
    gdt1mbeta   = g * dt * (1 - beta)
    gdtbeta2gam = (g * dt * beta)**2 * cpd_o_cvd
    ! FIXME: Two Poles may skip the duplicate calculation?
    do j = mesh%full_jds, mesh%full_jde
      do i = mesh%full_ids, mesh%full_ide
        !
        ! ϕ¹ = ϕⁿ + Δt adv_ϕ* + g Δt (1 - β) w*
        !
        do k = mesh%half_kds, mesh%half_kde - 1
          gz1(k) = old_gz_lev%d(i,j,k) + dt * adv_gz_lev%d(i,j,k) + gdt1mbeta * star_w_lev%d(i,j,k)
        end do
        gz1(mesh%half_kde) = old_gz_lev%d(i,j,mesh%half_kde)
        !
        ! w¹ = wⁿ + Δt adv_w* - g Δt + L g Δt (1 - β) 𝜹p* / 𝜹𝜋*
        !
        do k = mesh%half_kds + 1, mesh%half_kde - 1
          w1(k) = old_w_lev %d(i,j,k) + dt * adv_w_lev %d(i,j,k) - g * dt + &
            gdt1mbeta * (star_p%d(i,j,k) - star_p%d(i,j,k-1)) / star_dmg_lev%d(i,j,k) / (1 + qm_lev%d(i,j,k))
        end do
        ! Use linearized dstate of ideal gas to calculate the first part of 𝜹pⁿ⁺¹ (i.e. dp1).
        !
        ! 𝜹pⁿ⁺¹ ≈ 𝜹pⁿ + 𝜸 𝜹(pⁿ (𝜹𝜋 θₘ)ⁿ⁺¹ / (𝜹𝜋 θₘ)ⁿ) - 𝜸 𝜹(pⁿ 𝜹ϕ¹ / 𝜹ϕⁿ) - β Δt g 𝜸 𝜹(pⁿ 𝜹wⁿ⁺¹ / 𝜹φⁿ)
        !         -----------------------------------------------------
        !                                dp1
        do k = mesh%half_kds + 1, mesh%half_kde - 1
          dp1 = (old_p%d(i,j,k) - old_p%d(i,j,k-1)) + cpd_o_cvd * ((                                             &
            old_p%d(i,j,k  ) * new_dmg%d(i,j,k  ) * new_pt%d(i,j,k  ) / old_dmg%d(i,j,k  ) / old_pt%d(i,j,k  ) - &
            old_p%d(i,j,k-1) * new_dmg%d(i,j,k-1) * new_pt%d(i,j,k-1) / old_dmg%d(i,j,k-1) / old_pt%d(i,j,k-1)   &
          ) - (                                                                                                  &
            old_p%d(i,j,k  ) * (gz1(k+1) - gz1(k  )) / (old_gz_lev%d(i,j,k+1) - old_gz_lev%d(i,j,k  )) -         &
            old_p%d(i,j,k-1) * (gz1(k  ) - gz1(k-1)) / (old_gz_lev%d(i,j,k  ) - old_gz_lev%d(i,j,k-1))           &
          ))
          w1(k) = w1(k) + gdtbeta * dp1 / new_dmg_lev%d(i,j,k) / (1 + qm_lev%d(i,j,k))
        end do

        ! Set coefficients for implicit solver and solve for w on the half levels.
        ! a(mesh%half_kds) = 0.0_r8
        ! b(mesh%half_kds) = 1.0_r8
        ! c(mesh%half_kds) = 0.0_r8
        ! d(mesh%half_kds) = 0.0_r8 ! Top w is set to zero.
        ! do k = mesh%half_kds + 1, mesh%half_kde - 1
        !   a(k) = gdtbeta2gam * old_p%d(i,j,k-1) / (old_gz_lev%d(i,j,k  ) - old_gz_lev%d(i,j,k-1)) / (1 + qm_lev%d(i,j,k-1))
        !   c(k) = gdtbeta2gam * old_p%d(i,j,k  ) / (old_gz_lev%d(i,j,k+1) - old_gz_lev%d(i,j,k  )) / (1 + qm_lev%d(i,j,k  ))
        !   b(k) = new_dmg_lev%d(i,j,k) - a(k) - c(k)
        !   d(k) = new_dmg_lev%d(i,j,k) * w1(k)
        ! end do
        ! a(mesh%half_kde) = 0.0_r8
        ! b(mesh%half_kde) = 1.0_r8
        ! c(mesh%half_kde) = 0.0_r8
        ! d(mesh%half_kde) = new_w_lev%d(i,j,mesh%half_kde)
        ! call tridiag_thomas(a, b, c, d, new_w_lev%d(i,j,mesh%half_kds:mesh%half_kde))
        ! -----------------------------------------------------------------------
        do k = mesh%half_kds + 1, mesh%half_kde - 1
          a(k) = gdtbeta2gam * old_p%d(i,j,k-1) / (old_gz_lev%d(i,j,k  ) - old_gz_lev%d(i,j,k-1)) / (1 + qm_lev%d(i,j,k))
        end do
        do k = mesh%half_kds + 1, mesh%half_kde - 1
          c(k) = gdtbeta2gam * old_p%d(i,j,k  ) / (old_gz_lev%d(i,j,k+1) - old_gz_lev%d(i,j,k  )) / (1 + qm_lev%d(i,j,k))
        end do
        do k = mesh%half_kds + 1, mesh%half_kde - 1
          b(k) = new_dmg_lev%d(i,j,k) - a(k) - c(k)
          d(k) = new_dmg_lev%d(i,j,k) * w1(k)
        end do
        a(mesh%half_kds+1) = 0
        c(mesh%half_kde-1) = 0
        call tridiag_thomas(a(mesh%half_kds+1:mesh%half_kde-1), &
                            b(mesh%half_kds+1:mesh%half_kde-1), &
                            c(mesh%half_kds+1:mesh%half_kde-1), &
                            d(mesh%half_kds+1:mesh%half_kde-1), &
                            new_w_lev%d(i,j,mesh%half_kds+1:mesh%half_kde-1))

        if (use_rayleigh_damp_w) then
          call rayleigh_damp_w(dt, star_gz_lev%d(i,j,mesh%half_kds:mesh%half_kde), &
                                     new_w_lev%d(i,j,mesh%half_kds:mesh%half_kde))
        end if

        ! Update gz after w is solved.
        do k = mesh%half_kds, mesh%half_kde - 1
          new_gz_lev%d(i,j,k) = gz1(k) + gdtbeta * new_w_lev%d(i,j,k)
        end do
      end do
    end do
    call fill_halo(new_w_lev )
    call fill_halo(new_gz_lev)
    end associate

  end subroutine implicit_w_solver

  subroutine implicit_w_solver_deep(block, old_dstate, star_dstate, new_dstate, dt)

    type(latlon_block_type), intent(inout) :: block
    type(latlon_dstate_type), intent(in) :: old_dstate
    type(latlon_dstate_type), intent(in) :: star_dstate
    type(latlon_dstate_type), intent(inout) :: new_dstate
    real(r8), intent(in) :: dt

    real(r8) :: phi_dag(block%mesh%half_kds:block%mesh%half_kde)
    real(r8) :: chi_dag(block%mesh%half_kds:block%mesh%half_kde)
    real(r8) :: grav_dag(block%mesh%half_kds:block%mesh%half_kde)
    real(r8) :: cap_c_dag(block%mesh%half_kds:block%mesh%half_kde)
    real(r8) :: r_dag(block%mesh%half_kds:block%mesh%half_kde)
    real(r8) :: jac_dummy(block%mesh%half_kds:block%mesh%half_kde)
    real(r8) :: chi_old(block%mesh%half_kds:block%mesh%half_kde)
    real(r8) :: dchi_old(block%mesh%full_kds:block%mesh%full_kde)
    real(r8) :: dchi_dag(block%mesh%full_kds:block%mesh%full_kde)
    real(r8) :: p_dag(block%mesh%full_kds:block%mesh%full_kde)
    real(r8) :: hcoef(block%mesh%full_kds:block%mesh%full_kde)
    real(r8) :: w_dag(block%mesh%half_kds+1:block%mesh%half_kde-1)
    real(r8) :: aa(block%mesh%half_kds+1:block%mesh%half_kde-1)
    real(r8) :: bb(block%mesh%half_kds+1:block%mesh%half_kde-1)
    real(r8) :: cc(block%mesh%half_kds+1:block%mesh%half_kde-1)
    real(r8) :: dd(block%mesh%half_kds+1:block%mesh%half_kde-1)
    real(r8) :: beta, cap_l, grav_l, ll, ss, u_l, v_l, tw
    integer :: i, j, k, kt, kb

    beta = implicit_w_wgt
    kt = block%mesh%half_kds
    kb = block%mesh%half_kde
    call apply_bc_w_lev(block, new_dstate)
    new_dstate%w_lev%d(:,:,kt) = 0.0_r8

    associate (mesh       => block%mesh              , &
               adv_phi    => block%aux%adv_gz_lev    , &
               adv_w      => block%aux%adv_w_lev     , &
               old_p      => old_dstate%p            , &
               old_w      => old_dstate%w_lev        , &
               star_w     => star_dstate%w_lev       , &
               new_w      => new_dstate%w_lev        , &
               old_phi    => old_dstate%gz_lev       , &
               new_phi    => new_dstate%gz_lev       , &
               old_dpi    => old_dstate%dmg          , &
               new_dpi    => new_dstate%dmg          , &
               new_dpi_lev=> new_dstate%dmg_lev      , &
               old_pt     => old_dstate%pt           , &
               new_pt     => new_dstate%pt           , &
               u_lev      => block%aux%u_lev_lon     , &
               v_lev      => block%aux%v_lev_lat     , &
               qm_lev     => tracers(block%id)%qm_lev)
    do j = mesh%full_jds, mesh%full_jde
      do i = mesh%full_ids, mesh%full_ide
        do k = kt, kb
          call deep_metrics_from_geopotential(old_phi%d(i,j,k), r_dag(k), chi_old(k), &
            grav_l, cap_l, jac_dummy(k))
          phi_dag(k) = old_phi%d(i,j,k) + dt * adv_phi%d(i,j,k) + &
            (1.0_r8 - beta) * dt * grav_l * star_w%d(i,j,k)
          call deep_metrics_from_geopotential(phi_dag(k), r_dag(k), chi_dag(k), &
            grav_dag(k), cap_c_dag(k), jac_dummy(k))
        end do
        do k = mesh%full_kds, mesh%full_kde
          dchi_old(k) = chi_old(k) - chi_old(k+1)
          dchi_dag(k) = chi_dag(k) - chi_dag(k+1)
          p_dag(k) = old_p%d(i,j,k) + cpd_o_cvd * old_p%d(i,j,k) * ( &
            new_dpi%d(i,j,k) * new_pt%d(i,j,k) / (old_dpi%d(i,j,k) * old_pt%d(i,j,k)) - &
            dchi_dag(k) / dchi_old(k))
          hcoef(k) = cpd_o_cvd * old_p%d(i,j,k) * beta * dt / dchi_old(k)
        end do

        do k = kt + 1, kb - 1
          u_l = 0.5_r8 * (u_lev%d(i-1,j,k) + u_lev%d(i,j,k))
          v_l = 0.5_r8 * (v_lev%d(i,j-1,k) + v_lev%d(i,j,k))
          tw = (u_l*u_l + v_l*v_l) / r_dag(k) + 2.0_r8 * omega * u_l * cos(mesh%full_lat(j))
          ll = 1.0_r8 / (1.0_r8 + qm_lev%d(i,j,k))
          w_dag(k) = old_w%d(i,j,k) + dt * adv_w%d(i,j,k) + dt * (tw - grav_dag(k)) + &
            (1.0_r8 - beta) * dt * ll * cap_c_dag(k) * &
            (p_dag(k) - p_dag(k-1)) / new_dpi_lev%d(i,j,k)

          ss = beta * dt * ll * cap_c_dag(k) / new_dpi_lev%d(i,j,k)
          aa(k) = -ss * hcoef(k-1) * cap_c_dag(k-1)
          bb(k) = 1.0_r8 + ss * cap_c_dag(k) * (hcoef(k-1) + hcoef(k))
          cc(k) = -ss * hcoef(k) * cap_c_dag(k+1)
          dd(k) = w_dag(k) + ss * (p_dag(k) - p_dag(k-1))
          if (aa(k) > 0.0_r8 .or. cc(k) > 0.0_r8 .or. bb(k) <= 0.0_r8 .or. &
              bb(k) < abs(aa(k)) + abs(cc(k))) then
            write(*,*) 'Route2 matrix failure:', i, j, k, new_dpi_lev%d(i,j,k), &
              dchi_old(k-1), dchi_old(k), cap_c_dag(k), ll, old_p%d(i,j,k)
            call log_error('Route 2 vertical matrix lost its M-matrix/diagonal-dominance property.', &
              __FILE__, __LINE__, pid=proc%id_model)
          end if
        end do
        dd(kt+1) = dd(kt+1) - aa(kt+1) * new_w%d(i,j,kt)
        aa(kt+1) = 0.0_r8
        dd(kb-1) = dd(kb-1) - cc(kb-1) * new_w%d(i,j,kb)
        cc(kb-1) = 0.0_r8
        call tridiag_thomas(aa, bb, cc, dd, new_w%d(i,j,kt+1:kb-1))

        if (use_rayleigh_damp_w) then
          call rayleigh_damp_w(dt, phi_dag, new_w%d(i,j,kt:kb))
        end if
        do k = kt, kb - 1
          new_phi%d(i,j,k) = phi_dag(k) + beta * dt * grav_dag(k) * new_w%d(i,j,k)
        end do
        ! The lower material boundary is the fixed physical surface.
        new_phi%d(i,j,kb) = old_phi%d(i,j,kb)
      end do
    end do
    end associate

    call fill_halo(new_dstate%w_lev)
    call fill_halo(new_dstate%gz_lev)
    call calc_deep_metrics(block, new_dstate)

  end subroutine implicit_w_solver_deep

  subroutine rayleigh_damp_w(dt, gz, w)

    real(r8), intent(in   ) :: dt
    real(r8), intent(in   ) :: gz(:)
    real(r8), intent(inout) :: w (:)

    real(r8) gzd, c
    integer k

    if (deep_atmosphere) then
      gzd = rayleigh_damp_top
    else
      gzd = rayleigh_damp_top * g
    end if
    do k = 2, size(w) - 1
      if (deep_atmosphere) then
        if (deep_radius_from_geopotential(gz(k)) - radius <= &
            deep_radius_from_geopotential(gz(1)) - radius - gzd) return
        c = rayleigh_damp_w_coef * sin(pi05 * (1.0_r8 - &
          (deep_radius_from_geopotential(gz(1)) - deep_radius_from_geopotential(gz(k))) / gzd))**2
        w(k) = w(k) / (1 + c * dt)
      else if (gz(k) > gz(1) - gzd) then
        c = rayleigh_damp_w_coef * sin(pi05 * (1 - (gz(1) - gz(k)) / gzd))**2
        w(k) = w(k) / (1 + c * dt)
      else
        return
      end if
    end do

  end subroutine rayleigh_damp_w

  subroutine calc_p(block, old_dstate, new_dstate, dt)

    type(latlon_block_type), intent(inout) :: block
    type(latlon_dstate_type), intent(in) :: old_dstate
    type(latlon_dstate_type), intent(inout) :: new_dstate
    real(r8), intent(in) :: dt

    integer i, j, k

    if (deep_atmosphere) then
      call calc_p_deep(block, old_dstate, new_dstate, dt)
      return
    end if

    call perf_start('calc_p')

    associate (mesh       => block%mesh              , & ! in
               old_p      => old_dstate%p            , & ! in
               new_p      => new_dstate%p            , & ! out
               new_p_lev  => new_dstate%p_lev        , & ! out
               old_pt     => old_dstate%pt           , & ! in
               new_pt     => new_dstate%pt           , & ! in
               old_dmg    => old_dstate%dmg          , & ! in
               new_dmg    => new_dstate%dmg          , & ! in
               old_gz_lev => old_dstate%gz_lev       , & ! in
               new_gz_lev => new_dstate%gz_lev       , & ! in
               old_w_lev  => old_dstate%w_lev        , & ! in
               new_w_lev  => new_dstate%w_lev        , & ! in
               adv_w_lev  => block%aux%adv_w_lev     , & ! in
               qm_lev     => tracers(block%id)%qm_lev)   ! in
    ! Use linearized ideal gas equation to calculate pressure on full levels.
    do k = mesh%full_kds, mesh%full_kde
      do j = mesh%full_jds, mesh%full_jde + merge(0, 1, mesh%has_north_pole())
        do i = mesh%full_ids, mesh%full_ide + 1
          new_p%d(i,j,k) = old_p%d(i,j,k) + cpd_o_cvd * old_p%d(i,j,k) * (                                &
            (new_dmg%d(i,j,k) * new_pt%d(i,j,k)) / (old_dmg%d(i,j,k) * old_pt%d(i,j,k)) -                 &
            (new_gz_lev%d(i,j,k) - new_gz_lev%d(i,j,k+1)) / (old_gz_lev%d(i,j,k) - old_gz_lev%d(i,j,k+1)) &
          )
        end do
      end do
    end do
    if (use_p_damp) then
      do k = mesh%full_kds, mesh%full_kde
        do j = mesh%full_jds, mesh%full_jde + merge(0, 1, mesh%has_north_pole())
          do i = mesh%full_ids, mesh%full_ide + 1
            new_p%d(i,j,k) = new_p%d(i,j,k) - p_damp_coef * (new_p%d(i,j,k) - old_p%d(i,j,k))
          end do
        end do
      end do
    end if
    ! Calculate half level pressure from w equation.
    call latlon_interp(new_p, new_p_lev, lagrange=.true., lagrange_order=5)
    do j = mesh%full_jds, mesh%full_jde
      do i = mesh%full_ids, mesh%full_ide
        new_p_lev%d(i,j,mesh%half_kds) = new_p%d(i,j,mesh%full_kds) - 0.5_r8 * new_dmg%d(i,j,mesh%full_kds)
        new_p_lev%d(i,j,mesh%half_kde) = new_p%d(i,j,mesh%full_kde) + 0.5_r8 * new_dmg%d(i,j,mesh%full_kde)
      end do
    end do
    call fill_halo(new_p_lev, west_halo=.false., south_halo=.false., async=.true.)
    end associate

    call perf_stop('calc_p')

  end subroutine calc_p

  subroutine calc_p_deep(block, old_dstate, new_dstate, dt)

    type(latlon_block_type), intent(inout) :: block
    type(latlon_dstate_type), intent(in) :: old_dstate
    type(latlon_dstate_type), intent(inout) :: new_dstate
    real(r8), intent(in) :: dt

    real(r8) :: residual(block%mesh%half_kds:block%mesh%half_kde)
    real(r8) :: u_l, v_l, tw, ll
    integer :: i, j, k, kt, kb

    call perf_start('calc_p_deep')
    kt = block%mesh%half_kds
    kb = block%mesh%half_kde

    associate (mesh      => block%mesh              , &
               old_p     => old_dstate%p            , &
               new_p     => new_dstate%p            , &
               new_p_lev => new_dstate%p_lev        , &
               old_pt    => old_dstate%pt           , &
               new_pt    => new_dstate%pt           , &
               old_dpi   => old_dstate%dmg          , &
               new_dpi   => new_dstate%dmg          , &
               old_w     => old_dstate%w_lev        , &
               new_w     => new_dstate%w_lev        , &
               adv_w     => block%aux%adv_w_lev     , &
               dchi_new  => block%aux%dchi          , &
               r_lev     => block%aux%r_lev         , &
               grav_lev  => block%aux%grav_lev      , &
               cap_c_lev => block%aux%cap_c_lev     , &
               p_residual=> block%aux%p_solver_residual, &
               u_lev     => block%aux%u_lev_lon     , &
               v_lev     => block%aux%v_lev_lat     , &
               qm_lev    => tracers(block%id)%qm_lev)
    do j = mesh%full_jds, mesh%full_jde
      do i = mesh%full_ids, mesh%full_ide
        do k = mesh%full_kds, mesh%full_kde
          new_p%d(i,j,k) = old_p%d(i,j,k) + cpd_o_cvd * old_p%d(i,j,k) * ( &
            new_dpi%d(i,j,k) * new_pt%d(i,j,k) / (old_dpi%d(i,j,k) * old_pt%d(i,j,k)) - &
            dchi_new%d(i,j,k) / (deep_chi_from_radius(deep_radius_from_geopotential( &
              old_dstate%gz_lev%d(i,j,k))) - deep_chi_from_radius(deep_radius_from_geopotential( &
              old_dstate%gz_lev%d(i,j,k+1)))))
        end do

        do k = kt + 1, kb - 1
          u_l = 0.5_r8 * (u_lev%d(i-1,j,k) + u_lev%d(i,j,k))
          v_l = 0.5_r8 * (v_lev%d(i,j-1,k) + v_lev%d(i,j,k))
          tw = (u_l*u_l + v_l*v_l) / r_lev%d(i,j,k) + &
            2.0_r8 * omega * u_l * cos(mesh%full_lat(j))
          ll = 1.0_r8 / (1.0_r8 + qm_lev%d(i,j,k))
          residual(k) = ((new_w%d(i,j,k) - old_w%d(i,j,k)) / dt - adv_w%d(i,j,k) - &
            tw + grav_lev%d(i,j,k)) / (ll * cap_c_lev%d(i,j,k))
        end do
        residual(kt) = residual(kt+1)
        residual(kb) = residual(kb-1)
        new_p_lev%d(i,j,kt) = ptop
        do k = mesh%full_kds, mesh%full_kde
          new_p_lev%d(i,j,k+1) = new_p_lev%d(i,j,k) + 0.5_r8 * new_dpi%d(i,j,k) * &
            (residual(k) + residual(k+1))
          if (new_p_lev%d(i,j,k+1) <= new_p_lev%d(i,j,k) .or. new_p_lev%d(i,j,k+1) <= 0.0_r8) then
            write(*,*) 'Route2 half-pressure failure:', i, j, k, new_p_lev%d(i,j,k), new_p_lev%d(i,j,k+1)
            call log_error('Route 2 reconstructed half pressure is not positive and monotone.', &
              __FILE__, __LINE__, pid=proc%id_model)
          end if
          p_residual%d(i,j,k) = 0.5_r8 * (new_p_lev%d(i,j,k) + new_p_lev%d(i,j,k+1)) - new_p%d(i,j,k)
        end do
      end do
    end do
    end associate
    call fill_halo(new_dstate%p)
    call fill_halo(new_dstate%p_lev, west_halo=.false., south_halo=.false., async=.true.)
    call perf_stop('calc_p_deep')

  end subroutine calc_p_deep

end module latlon_nh_mod
