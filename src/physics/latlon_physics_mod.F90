! ==============================================================================
! This file is part of GMCORE since 2019.
!
! GMCORE is a dynamical core for atmospheric model.
!
! GMCORE is distributed in the hope that it will be useful, but WITHOUT ANY
! WARRANTY. You may contact authors for helping or cooperation.
! ==============================================================================

module latlon_physics_mod

  use const_mod
  use namelist_mod
  use time_mod
  use physics_mesh_mod
  use tracer_mod
  use latlon_operators_mod
  use latlon_space_operators_mod
  use latlon_block_mod
  use latlon_parallel_mod, only: wait_halo, fill_halo
  use latlon_dp_coupling_mod
  use simple_physics_driver_mod, only: simple_physics_run
#ifdef HAS_CAM
  use cam_physics_driver_mod, only: cam_physics_run_stage1, cam_physics_run_stage2, &
                                    cam_physics_sfc_flux
#endif
  use gomars_v1_driver_mod, only: gomars_v1_run
  use perf_mod

  implicit none

  private

  public latlon_physics_init_stage2
  public latlon_physics_init_stage3
  public latlon_physics_prepare
  public latlon_physics_run
  public latlon_physics_add_tend_in_rk_substep
  public latlon_physics_update_after_dynamics
  public latlon_physics_update_after_physics

contains

  subroutine latlon_physics_init_stage2()

    integer nblk, iblk, icol, i, j
    integer , allocatable :: ncol(:)
    integer , allocatable :: gid (:,:)
    real(r8), allocatable :: lon (:,:)
    real(r8), allocatable :: lat (:,:)
    real(r8), allocatable :: area(:,:)

    nblk = size(blocks)
    allocate(ncol(nblk))
    ncol = blocks(:)%mesh%full_nlon * blocks(:)%mesh%full_nlat
    allocate(gid (maxval(ncol),nblk))
    allocate(lon (maxval(ncol),nblk))
    allocate(lat (maxval(ncol),nblk))
    allocate(area(maxval(ncol),nblk))
    do iblk = 1, nblk
      ! This is specific to lat-lon mesh. Maybe it should be put into mesh type.
      associate (dmesh => blocks(iblk)%mesh)
      icol = 1
      do j = dmesh%full_jds, dmesh%full_jde
        do i = dmesh%full_ids, dmesh%full_ide
          lon (icol,iblk) = dmesh%full_lon      (i)
          lat (icol,iblk) = dmesh%full_lat      (j)
          area(icol,iblk) = dmesh%area_cell     (j)
          gid (icol,iblk) = (j - 1) * global_mesh%full_nlon + i
          icol = icol + 1
        end do
      end do
      ncol(iblk) = icol - 1
      end associate
    end do
    ! Create mesh objects.
    allocate(mesh(nblk))
    do iblk = 1, nblk
      associate (dmesh => blocks(iblk)%mesh)
      call mesh(iblk)%init(ncol(iblk), nlev, gid(:,iblk), lon(:,iblk), lat(:,iblk), &
                           dmesh%full_lev (1:nlev  ), &
                           dmesh%half_lev (1:nlev+1), &
                           dmesh%full_dlev(1:nlev  ), &
                           area(:,iblk), ptop=ptop)
      ! For output dimensions
      mesh(iblk)%cell_start_2d     = [dmesh%full_ids ,dmesh%full_jds ]
      mesh(iblk)%cell_count_2d     = [dmesh%full_nlon,dmesh%full_nlat]
      mesh(iblk)%cell_start_3d     = [dmesh%full_ids ,dmesh%full_jds ,dmesh%full_kds ]
      mesh(iblk)%cell_count_3d     = [dmesh%full_nlon,dmesh%full_nlat,dmesh%full_nlev]
      mesh(iblk)%cell_start_3d_lev = [dmesh%full_ids ,dmesh%full_jds ,dmesh%half_kds ]
      mesh(iblk)%cell_count_3d_lev = [dmesh%full_nlon,dmesh%full_nlat,dmesh%half_nlev]
      mesh(iblk)%lev_start         = [dmesh%full_ids ,dmesh%full_jds ,dmesh%half_kds ]
      mesh(iblk)%lev_count         = [dmesh%full_nlon,dmesh%full_nlat,dmesh%half_nlev]
      end associate
    end do
    deallocate(ncol, gid, lon, lat, area)

  end subroutine latlon_physics_init_stage2

  subroutine latlon_physics_init_stage3()

    integer iblk

    do iblk = 1, size(blocks)
      call latlon_dp_coupling_d2p(blocks(iblk), blocks(iblk)%dstate(1))
    end do

  end subroutine latlon_physics_init_stage3

  subroutine latlon_physics_prepare(block, dstate)

    type(latlon_block_type), intent(inout) :: block
    type(latlon_dstate_type), intent(inout) :: dstate

    call calc_grad_mf(block, dstate)
    call calc_div    (block, dstate)
    call calc_omg    (block, dstate)
    call wind_c2a_operator(dstate%u_lon, dstate%v_lat, block%aux%u, block%aux%v)

  end subroutine latlon_physics_prepare

  subroutine latlon_physics_run(block, dstate, dt)

    type(latlon_block_type), intent(inout) :: block
    type(latlon_dstate_type), intent(inout) :: dstate
    real(r8), intent(in) :: dt

    call latlon_physics_prepare(block, dstate)

    if (.not. time_is_alerted('phys')) return

    call perf_start('latlon_physics_run')

    call latlon_dp_coupling_d2p(block, dstate)

    select case (physics_suite)
    case ('simple_physics:v6', 'simple_physics:kessler')
      call simple_physics_run(dt)
#ifdef HAS_CAM
    case ('cam')
      call cam_physics_run_stage1()
      call cam_physics_sfc_flux()
      call cam_physics_run_stage2()
#endif
    case ('gomars_v1')
      call gomars_v1_run(curr_time, dt)
    end select

    call latlon_dp_coupling_p2d(block, dstate, block%pdtend, dt)

    call perf_stop('latlon_physics_run')

  end subroutine latlon_physics_run

  subroutine latlon_physics_update_uv(block, pdtend, dstate, dt)

    type(latlon_block_type), intent(inout) :: block
    type(latlon_pdtend_type), intent(inout) :: pdtend
    type(latlon_dstate_type), intent(inout) :: dstate
    real(r8), intent(in) :: dt

    integer i, j, k

    associate (mesh  => block%mesh  , &
               dudt  => pdtend%dudt , & ! in
               dvdt  => pdtend%dvdt , & ! in
               u_lon => dstate%u_lon, & ! inout
               v_lat => dstate%v_lat)   ! inout
    call wait_halo(dudt)
    call wait_halo(u_lon)
    do k = mesh%full_kds, mesh%full_kde
      do j = mesh%full_jds_no_pole, mesh%full_jde_no_pole
        do i = mesh%half_ids, mesh%half_ide
          u_lon%d(i,j,k) = u_lon%d(i,j,k) + dt * 0.5_r8 * (dudt%d(i,j,k) + dudt%d(i+1,j,k))
        end do
      end do
    end do
    call fill_halo(u_lon, async=.true.)
    call wait_halo(dvdt)
    call wait_halo(v_lat)
    do k = mesh%full_kds, mesh%full_kde
      do j = mesh%half_jds, mesh%half_jde
        do i = mesh%full_ids, mesh%full_ide
          v_lat%d(i,j,k) = v_lat%d(i,j,k) + dt * 0.5_r8 * (dvdt%d(i,j,k) + dvdt%d(i,j+1,k))
        end do
      end do
    end do
    call fill_halo(v_lat, async=.true.)
    end associate

  end subroutine latlon_physics_update_uv

  subroutine latlon_physics_add_tend_uv(block, pdtend, dtend)

    type(latlon_block_type), intent(inout) :: block
    type(latlon_pdtend_type), intent(inout) :: pdtend
    type(latlon_dtend_type), intent(inout) :: dtend

    integer i, j, k

    associate (mesh => block%mesh , &
               dudt => pdtend%dudt, & ! in
               dvdt => pdtend%dvdt)   ! in
    call wait_halo(dudt)
    do k = mesh%full_kds, mesh%full_kde
      do j = mesh%full_jds_no_pole, mesh%full_jde_no_pole
        do i = mesh%half_ids, mesh%half_ide
          dtend%dudt%d(i,j,k) = dtend%dudt%d(i,j,k) + 0.5_r8 * (dudt%d(i,j,k) + dudt%d(i+1,j,k))
        end do
      end do
    end do
    call wait_halo(dvdt)
    do k = mesh%full_kds, mesh%full_kde
      do j = mesh%half_jds, mesh%half_jde
        do i = mesh%full_ids, mesh%full_ide
          dtend%dvdt%d(i,j,k) = dtend%dvdt%d(i,j,k) + 0.5_r8 * (dvdt%d(i,j,k) + dvdt%d(i,j+1,k))
        end do
      end do
    end do
    end associate

  end subroutine latlon_physics_add_tend_uv

  subroutine latlon_physics_update_mgs(block, pdtend, dstate, dt)

    type(latlon_block_type), intent(inout) :: block
    type(latlon_pdtend_type), intent(in) :: pdtend
    type(latlon_dstate_type), intent(inout) :: dstate
    real(r8), intent(in) :: dt

    integer i, j

    if (.not. block%pdtend%updated_mgs) return

    associate (mesh   => block%mesh   , &
               dmgsdt => pdtend%dmgsdt, & ! in
               mgs    => dstate%mgs   )   ! inout
    call wait_halo(mgs)
    do j = mesh%full_jds, mesh%full_jde
      do i = mesh%full_ids, mesh%full_ide
        mgs%d(i,j) = mgs%d(i,j) + dt * dmgsdt%d(i,j)
      end do
    end do
    call fill_halo(mgs)
    call calc_mg (block, dstate)
    call calc_dmg(block, dstate)
    if (deep_atmosphere) call calc_deep_metrics(block, dstate)
    call calc_ph (block, dstate)
    end associate

  end subroutine latlon_physics_update_mgs

  subroutine latlon_physics_update_pt(block, pdtend, dstate, dt)

    type(latlon_block_type), intent(inout) :: block
    type(latlon_pdtend_type), intent(in) :: pdtend
    type(latlon_dstate_type), intent(inout) :: dstate
    real(r8), intent(in) :: dt

    integer i, j, k

    associate (mesh  => block%mesh  , &
               dptdt => pdtend%dptdt, & ! in
               dmg   => dstate%dmg  , & ! in
               pt    => dstate%pt   )   ! inout
    call wait_halo(pt)
    if (block%pdtend%updated_pt) then
      do k = mesh%full_kds, mesh%full_kde
        do j = mesh%full_jds, mesh%full_jde
          do i = mesh%full_ids, mesh%full_ide
            pt%d(i,j,k) = pt%d(i,j,k) + dt * dptdt%d(i,j,k) / dmg%d(i,j,k)
          end do
        end do
      end do
    end if
    call fill_halo(pt, async=.true.)
    call calc_t(block, dstate)
    end associate

  end subroutine latlon_physics_update_pt

  subroutine latlon_physics_add_tend_pt(block, pdtend, dtend)

    type(latlon_block_type), intent(in) :: block
    type(latlon_pdtend_type), intent(in) :: pdtend
    type(latlon_dtend_type), intent(inout) :: dtend

    integer i, j, k

    associate (mesh  => block%mesh  , &
               dptdt => pdtend%dptdt)   ! in
    if (block%pdtend%updated_pt) then
      do k = mesh%full_kds, mesh%full_kde
        do j = mesh%full_jds, mesh%full_jde
          do i = mesh%full_ids, mesh%full_ide
            dtend%dptdt%d(i,j,k) = dtend%dptdt%d(i,j,k) + dptdt%d(i,j,k)
          end do
        end do
      end do
    end if
    end associate

  end subroutine latlon_physics_add_tend_pt

  subroutine latlon_physics_update_q(block, pdtend, dstate, dt)

    type(latlon_block_type), intent(in) :: block
    type(latlon_pdtend_type), intent(in) :: pdtend
    type(latlon_dstate_type), intent(in) :: dstate
    real(r8), intent(in) :: dt

    integer i, j, k, m

    associate (mesh => block%mesh         , &
               dqdt => pdtend%dqdt        , & ! in
               dmg  => dstate%dmg         , & ! in
               q    => tracers(block%id)%q)   ! inout
    do m = 1, ntracers
      if (.not. pdtend%updated_q(m)) cycle
      call wait_halo(q, m)
      do k = mesh%full_kds, mesh%full_kde
        do j = mesh%full_jds, mesh%full_jde
          do i = mesh%full_ids, mesh%full_ide
            q%d(i,j,k,m) = q%d(i,j,k,m) + dt * dqdt%d(i,j,k,m) / dmg%d(i,j,k)
#ifdef CHECK_TRACER
            if (q%d(i,j,k,m) < 0) then
              if (abs(q%d(i,j,k,m)) > 1.0e-16) then
                call log_error('Mixing ratio of ' // trim(tracer_names(m) // &
                  ' is negative after physics update at grid (' // &
                  to_str(i) // ', ' // to_str(j) // ', ' // to_str(k) // ')!', __FILE__, __LINE__)
              else
                q%d(i,j,k,m) = 0
              end if
            end if
#endif
          end do
        end do
      end do
      call fill_halo(q, m, async=.true.)
    end do
    call tracer_calc_qm(block)
    end associate

  end subroutine latlon_physics_update_q

  subroutine latlon_physics_update_after_dynamics(block, dstate, dt)

    type(latlon_block_type), intent(inout) :: block
    type(latlon_dstate_type), intent(inout) :: dstate
    real(r8), intent(in) :: dt

    if (physics_suite == 'N/A') return

    call perf_start('latlon_physics_update_after_dynamics')

    select case (pdc_type)
    case (1)
      call latlon_physics_update_uv (block, block%pdtend, dstate, dt)
      call latlon_physics_update_mgs(block, block%pdtend, dstate, dt)
      call latlon_physics_update_pt (block, block%pdtend, dstate, dt)
      call latlon_physics_update_q  (block, block%pdtend, dstate, dt)
    case (12)
      call latlon_physics_update_uv (block, block%pdtend, dstate, dt)
      call latlon_physics_update_mgs(block, block%pdtend, dstate, dt)
      call latlon_physics_update_q  (block, block%pdtend, dstate, dt)
    case (31)
      call latlon_physics_update_uv (block, block%pdtend, dstate, dt)
      call latlon_physics_update_pt (block, block%pdtend, dstate, dt)
    end select

    call perf_stop('latlon_physics_update_after_dynamics')

  end subroutine latlon_physics_update_after_dynamics

  subroutine latlon_physics_add_tend_in_rk_substep(block, dtend, pass)

    type(latlon_block_type), intent(inout) :: block
    type(latlon_dtend_type), intent(inout) :: dtend
    integer, intent(in) :: pass

    if (physics_suite == 'N/A') return

    call perf_start('latlon_physics_add_tend_in_rk_substep')

    select case (pass)
    case (forward_pass)
      call latlon_physics_add_tend_pt(block, block%pdtend, dtend)
    case (backward_pass)
      call latlon_physics_add_tend_uv(block, block%pdtend, dtend)
    end select

    call perf_stop('latlon_physics_add_tend_in_rk_substep')

  end subroutine latlon_physics_add_tend_in_rk_substep

  subroutine latlon_physics_update_after_physics(block, dstate, dt)

    type(latlon_block_type), intent(inout) :: block
    type(latlon_dstate_type), intent(inout) :: dstate
    real(r8), intent(in) :: dt

    if (physics_suite == 'N/A') return

    if (.not. time_is_alerted('phys')) return

    call perf_start('latlon_physics_update_after_physics')

    select case (pdc_type)
    case (3)
      call latlon_physics_update_uv (block, block%pdtend, dstate, dt)
      call latlon_physics_update_mgs(block, block%pdtend, dstate, dt)
      call latlon_physics_update_pt (block, block%pdtend, dstate, dt)
      call latlon_physics_update_q  (block, block%pdtend, dstate, dt)
    case (31, 32)
      call latlon_physics_update_mgs(block, block%pdtend, dstate, dt)
      call latlon_physics_update_q  (block, block%pdtend, dstate, dt)
      block%pdtend%updated_mgs = .false.
      block%pdtend%updated_q   = .false.
    end select

    call perf_stop('latlon_physics_update_after_physics')

  end subroutine latlon_physics_update_after_physics

end module latlon_physics_mod
