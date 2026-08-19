! ==============================================================================
! This file is part of GMCORE since 2019.
!
! GMCORE is a dynamical core for atmospheric model.
!
! GMCORE is distributed in the hope that it will be useful, but WITHOUT ANY
! WARRANTY. You may contact authors for helping or cooperation.
! ==============================================================================

module latlon_dp_coupling_mod

  use const_mod
  use namelist_mod
  use latlon_block_mod
  use physics_types_mod
  use formula_mod
  use vert_coord_mod
  use latlon_parallel_mod
  use tracer_mod
  use simple_physics_driver_mod, only: simple_objects => objects
#ifdef HAS_CAM
  use cam_physics_driver_mod, only: cam_physics_d2p, cam_physics_p2d, &
                                    cam_objects => objects
#endif
  use gomars_v1_driver_mod, only: gomars_v1_d2p, gomars_v1_p2d, &
                                  gomars_v1_objects => objects
  use filter_mod
  use perf_mod

  implicit none

  private

  public latlon_dp_coupling_d2p
  public latlon_dp_coupling_p2d

contains

  subroutine latlon_dp_coupling_d2p(block, dstate)

    type(latlon_block_type), intent(inout) :: block
    type(latlon_dstate_type), intent(in) :: dstate

    if (physics_suite == 'N/A') return

    call perf_start('latlon_dp_coupling_d2p')

    select case (physics_suite)
    case ('simple_physics:v6', 'simple_physics:kessler')
      call common_d2p(block, dstate, tracers(block%id), simple_objects(block%id)%state)
#ifdef HAS_CAM
    case ('cam')
      call common_d2p(block, dstate, tracers(block%id), cam_objects(block%id)%state)
      call cam_physics_d2p()
#endif
    case ('gomars_v1')
      call common_d2p(block, dstate, tracers(block%id), gomars_v1_objects(block%id)%state)
      call gomars_v1_d2p()
    case default
      if (proc%is_root()) call log_error('Unknown physics suite ' // trim(physics_suite) // '!', __FILE__, __LINE__)
    end select

    call perf_stop('latlon_dp_coupling_d2p')

  contains

    subroutine common_d2p(block, dstate, tracers, pstate)

      type(latlon_block_type), intent(in) :: block
      type(latlon_dstate_type), intent(in) :: dstate
      type(tracers_type), intent(in) :: tracers
      class(physics_state_type), intent(inout) :: pstate

      integer i, j, k, m, icol
      real(r8) a, b, x1, x2

      associate (mesh   => block%mesh         , &
                 aux    => block%aux          )
      ! Full levels
      do k = mesh%full_kds, mesh%full_kde
        icol = 1
        do j = mesh%full_jds, mesh%full_jde
          do i = mesh%full_ids, mesh%full_ide
            pstate%u_old  (icol,k) = aux    %u     %d(i,j,k)
            pstate%u      (icol,k) = aux    %u     %d(i,j,k)
            pstate%v_old  (icol,k) = aux    %v     %d(i,j,k)
            pstate%v      (icol,k) = aux    %v     %d(i,j,k)
            pstate%t_old  (icol,k) = aux    %t     %d(i,j,k)
            pstate%t      (icol,k) = aux    %t     %d(i,j,k)
            pstate%pt_old (icol,k) = dry_potential_temperature(aux%t%d(i,j,k), dstate%ph%d(i,j,k))
            pstate%pt     (icol,k) = pstate %pt_old (icol,k)
            pstate%p      (icol,k) = dstate %ph    %d(i,j,k)
            pstate%pk     (icol,k) = dstate %ph    %d(i,j,k)**rd_o_cpd / pk0
            pstate%lnp    (icol,k) = log(dstate%ph %d(i,j,k))
            pstate%dp     (icol,k) = dstate %ph_lev%d(i,j,k+1) - dstate%ph_lev%d(i,j,k)
            if (deep_atmosphere) then
              pstate%dp_dry(icol,k) = dstate%ph_dry_lev%d(i,j,k+1) - &
                                      dstate%ph_dry_lev%d(i,j,k)
            else
              pstate%dp_dry(icol,k) = dstate%dmg%d(i,j,k)
            end if
            pstate%omg    (icol,k) = aux    %omg   %d(i,j,k)
            if (deep_atmosphere) then
              pstate%z   (icol,k) = aux%r%d(i,j,k) - radius
              pstate%dz  (icol,k) = aux%r_lev%d(i,j,k) - aux%r_lev%d(i,j,k+1)
              pstate%rhod(icol,k) = aux%rhod%d(i,j,k)
            else
              pstate%z   (icol,k) = dstate%gz%d(i,j,k) / g
              pstate%dz  (icol,k) = (dstate%gz_lev%d(i,j,k) - dstate%gz_lev%d(i,j,k+1)) / g
              pstate%rhod(icol,k) = pstate%dp_dry(icol,k) / pstate%dz(icol,k) / g
            end if
            icol = icol + 1
          end do
        end do
      end do
      ! Tracers
      do m = 1, ntracers
        if (physics_use_wet_tracers(m)) then
          do k = mesh%full_kds, mesh%full_kde
            icol = 1
            do j = mesh%full_jds, mesh%full_jde
              do i = mesh%full_ids, mesh%full_ide
                pstate%q    (icol,k,m) = pstate%dp_dry(icol,k) / pstate%dp(icol,k) * tracers%q%d(i,j,k,m)
                pstate%q_old(icol,k,m) = pstate%q(icol,k,m)
                icol = icol + 1
              end do
            end do
          end do
        else
          do k = mesh%full_kds, mesh%full_kde
            icol = 1
            do j = mesh%full_jds, mesh%full_jde
              do i = mesh%full_ids, mesh%full_ide
                pstate%q    (icol,k,m) = tracers%q%d(i,j,k,m)
                pstate%q_old(icol,k,m) = pstate%q(icol,k,m)
                icol = icol + 1
              end do
            end do
          end do
        end if
      end do
      ! Half levels
      do k = mesh%half_kds, mesh%half_kde
        icol = 1
        do j = mesh%full_jds, mesh%full_jde
          do i = mesh%full_ids, mesh%full_ide
            pstate%p_lev  (icol,k) = dstate%ph_lev%d(i,j,k)
            pstate%pk_lev (icol,k) = dstate%ph_lev%d(i,j,k)**rd_o_cpd / pk0
            pstate%lnp_lev(icol,k) = log(dstate%ph_lev%d(i,j,k))
            pstate%z_lev  (icol,k) = dstate%gz_lev%d(i,j,k) / g
            icol = icol + 1
          end do
        end do
      end do
      ! Interpolate from full levels.
      do k = mesh%half_kds + 1, mesh%half_kde - 1
        icol = 1
        a = mesh%full_dlev(k-1) / (2 * mesh%half_dlev(k))
        b = mesh%full_dlev(k  ) / (2 * mesh%half_dlev(k))
        do j = mesh%full_jds, mesh%full_jde
          do i = mesh%full_ids, mesh%full_ide
            pstate%rhod_lev(icol,k) = a * pstate%rhod(icol,k-1) + b * pstate%rhod(icol,k)
            icol = icol + 1
          end do
        end do
      end do
      k = mesh%half_kds
      x1 = mesh%full_lev(k  ) - mesh%half_lev(k)
      x2 = mesh%full_lev(k+1) - mesh%half_lev(k)
      a =  x2 / (x2 - x1)
      b = -x1 / (x2 - x1)
      icol = 1
      do j = mesh%full_jds, mesh%full_jde
        do i = mesh%full_ids, mesh%full_ide
          pstate%rhod_lev(icol,k) = a * pstate%rhod(icol,k) + b * pstate%rhod(icol,k+1)
          icol = icol + 1
        end do
      end do
      k = mesh%half_kde
      x1 = mesh%half_lev(k) - mesh%full_lev(k-1)
      x2 = mesh%half_lev(k) - mesh%full_lev(k-2)
      a =  x2 / (x2 - x1)
      b = -x1 / (x2 - x1)
      icol = 1
      do j = mesh%full_jds, mesh%full_jde
        do i = mesh%full_ids, mesh%full_ide
          pstate%rhod_lev(icol,k) = a * pstate%rhod(icol,k-1) + b * pstate%rhod(icol,k-2)
          icol = icol + 1
        end do
      end do
      do k = mesh%half_kds + 1, mesh%half_kde - 1
        icol = 1
        do j = mesh%full_jds, mesh%full_jde
          do i = mesh%full_ids, mesh%full_ide
            pstate%dz_lev(icol,k) = pstate%z(icol,k-1) - pstate%z(icol,k)
            icol = icol + 1
          end do
        end do
      end do
      ! Surface
      icol = 1
      do j = mesh%full_jds, mesh%full_jde
        do i = mesh%full_ids, mesh%full_ide
          pstate%ps     (icol) = dstate%phs%d(i,j)
          pstate%ts     (icol) = aux%t%d(i,j,mesh%full_kde)
          pstate%zs     (icol) = block%static%gzs%d(i,j) / g
          pstate%wsp_bot(icol) = sqrt(aux%u%d(i,j,mesh%full_kde)**2 + aux%v%d(i,j,mesh%full_kde)**2)
          icol = icol + 1
        end do
      end do
      end associate

    end subroutine common_d2p

  end subroutine latlon_dp_coupling_d2p

  subroutine latlon_dp_coupling_p2d(block, dstate, pdtend, dt)

    type(latlon_block_type), intent(inout) :: block
    type(latlon_dstate_type), intent(in) :: dstate
    type(latlon_pdtend_type), intent(inout) :: pdtend
    real(r8), intent(in) :: dt

    integer iblk

    call perf_start('dp_coupling_p2d')

    iblk = block%id
    call pdtend%reset_flags()

    select case (physics_suite)
    case ('simple_physics:v6', 'simple_physics:kessler')
      call common_p2d(block, dstate, tracers(iblk), simple_objects(iblk)%state, simple_objects(iblk)%tend, pdtend)
#ifdef HAS_CAM
    case ('cam')
      call cam_physics_p2d()
      call common_p2d(block, dstate, tracers(iblk), cam_objects(iblk)%state, cam_objects(iblk)%tend, pdtend)
#endif
    case ('gomars_v1')
      call gomars_v1_p2d(dt)
      call common_p2d(block, dstate, tracers(iblk), gomars_v1_objects(iblk)%state, gomars_v1_objects(iblk)%tend, pdtend)
    case default
      if (proc%is_root()) call log_error('Unknown physics suite ' // trim(physics_suite) // '!', __FILE__, __LINE__)
    end select

    call perf_stop('dp_coupling_p2d')

  contains

    subroutine common_p2d(block, dstate, tracers, pstate, ptend, pdtend)

      type(latlon_block_type), intent(inout) :: block
      type(latlon_dstate_type), intent(in) :: dstate
      type(tracers_type), intent(in) :: tracers
      class(physics_state_type), intent(in) :: pstate
      class(physics_tend_type), intent(inout) :: ptend
      type(latlon_pdtend_type), intent(inout) :: pdtend

      integer i, j, k, m, icol
      real(r8) t, pt, p, pk, dp, qv, dtdt, dqvdt, ddmgdt, dmgdt

      associate (mesh   => block%mesh          , &
                 q_old  => tracers%q           , & ! in
                 qm_old => tracers%qm          )   ! in
      ! ------------------------------------------------------------------------
      ! Surface pressure tendency
      pdtend%updated_mgs = ptend%updated_ps
      if (ptend%updated_ps) then
        icol = 1
        do j = mesh%full_jds, mesh%full_jde
          do i = mesh%full_ids, mesh%full_ide
            if (deep_atmosphere) then
              pdtend%dmgsdt%d(i,j) = block%aux%jac_lev%d(i,j,mesh%half_kde) * ptend%dpsdt(icol)
            else
              pdtend%dmgsdt%d(i,j) = ptend%dpsdt(icol)
            end if
            icol = icol + 1
          end do
        end do
        call filter_run(block%big_filter, pdtend%dmgsdt)
        if (ptend_pole_avg) call pole_avg(pdtend%dmgsdt)
      end if
      ! ------------------------------------------------------------------------
      ! Wind component tendencies
      pdtend%updated_u = ptend%updated_u
      pdtend%updated_v = ptend%updated_v
      if (ptend%updated_u .and. ptend%updated_v) then
        do k = mesh%full_kds, mesh%full_kde
          icol = 1
          do j = mesh%full_jds, mesh%full_jde
            do i = mesh%full_ids, mesh%full_ide
              pdtend%dudt%d(i,j,k) = ptend%dudt(icol,k)
              pdtend%dvdt%d(i,j,k) = ptend%dvdt(icol,k)
              icol = icol + 1
            end do
          end do
        end do
        if (ptend_pole_avg) call pole_avg(pdtend%dudt)
        if (ptend_pole_avg) call pole_avg(pdtend%dvdt)
        call fill_halo(pdtend%dudt, west_halo=.false., south_halo=.false., north_halo=.false., async=.true.)
        call fill_halo(pdtend%dvdt, west_halo=.false., east_halo=.false., south_halo=.false. , async=.true.)
      end if
      ! ------------------------------------------------------------------------
      ! Tracer mixing ratio tendencies
      do m = 1, ntracers
        pdtend%updated_q(m) = ptend%updated_q(m)
        if (ptend%updated_q(m)) then
          if (physics_use_wet_tracers(m)) then
            do k = mesh%full_kds, mesh%full_kde
              icol = 1
              do j = mesh%full_jds, mesh%full_jde
                do i = mesh%full_ids, mesh%full_ide
                  ! NOTE: Here we make an approximation on (1 + qm).
                  pdtend%dqdt%d(i,j,k,m) = pstate%dp(icol,k) * ptend%dqdt(icol,k,m)
                  icol = icol + 1
                end do
              end do
            end do
          else
            do k = mesh%full_kds, mesh%full_kde
              icol = 1
              do j = mesh%full_jds, mesh%full_jde
                do i = mesh%full_ids, mesh%full_ide
                  pdtend%dqdt%d(i,j,k,m) = dstate%dmg%d(i,j,k) * ptend%dqdt(icol,k,m)
                  icol = icol + 1
                end do
              end do
            end do
          end if
          if (ptend_pole_avg) call pole_avg(pdtend%dqdt, m)
        end if
      end do
      ! ------------------------------------------------------------------------
      ! Potential temperature tendency
      if (ptend%updated_t) then
        pdtend%updated_pt = .true.
        if (ptend%updated_ps) then ! Mars
          do k = mesh%full_kds, mesh%full_kde
            icol = 1
            do j = mesh%full_jds, mesh%full_jde
              do i = mesh%full_ids, mesh%full_ide
                t      = block%aux%t%d(i,j,k)
                p      = dstate%mg%d(i,j,k)
                dp     = dstate%dmg%d(i,j,k)
                pk     = (p / p0)**rd_o_cpd
                pt     = dstate%pt%d(i,j,k)
                dtdt   = ptend%dtdt(icol,k)
                ddmgdt = vert_coord_calc_ddmgdt(k, ptend%dpsdt(icol))
                dmgdt  = vert_coord_calc_dmgdt (k, ptend%dpsdt(icol))
                pdtend%dptdt%d(i,j,k) = pt * ddmgdt + dp * (dtdt / pk - rd_o_cpd * pt / p * dmgdt)
                icol = icol + 1
              end do
            end do
          end do
        else if (idx_qv > 0 .and. ptend%updated_q(idx_qv)) then
          do k = mesh%full_kds, mesh%full_kde
            icol = 1
            do j = mesh%full_jds, mesh%full_jde
              do i = mesh%full_ids, mesh%full_ide
                t     = block%aux%t%d(i,j,k)
                p     = dstate%ph%d(i,j,k)
                dp    = dstate%dmg%d(i,j,k)
                pk    = (p / p0)**rd_o_cpd
                qv    = pstate%q(icol,k,idx_qv)
                dtdt  = ptend%dtdt(icol,k)
                dqvdt = ptend%dqdt(icol,k,idx_qv)
                pdtend%dptdt%d(i,j,k) = dp / pk * ((1 + rv_o_rd * qv) * dtdt + rv_o_rd * t * dqvdt)
                icol = icol + 1
              end do
            end do
          end do
        end if
        if (ptend_pole_avg) call pole_avg(pdtend%dptdt)
      else if (ptend%updated_pt) then
        pdtend%updated_pt = .true.
        do k = mesh%full_kds, mesh%full_kde
          icol = 1
          do j = mesh%full_jds, mesh%full_jde
            do i = mesh%full_ids, mesh%full_ide
              pdtend%dptdt%d(i,j,k) = dstate%dmg%d(i,j,k) * ptend%dptdt(icol,k)
              icol = icol + 1
            end do
          end do
        end do
        if (ptend_pole_avg) call pole_avg(pdtend%dptdt)
      end if
      end associate

    end subroutine common_p2d

  end subroutine latlon_dp_coupling_p2d

end module latlon_dp_coupling_mod
