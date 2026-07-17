! ==============================================================================
! This file is part of GMCORE since 2019.
!
! GMCORE is a dynamical core for atmospheric model.
!
! GMCORE is distributed in the hope that it will be useful, but WITHOUT ANY
! WARRANTY. You may contact authors for helping or cooperation.
! ==============================================================================

module physics_mod

  use fiona
  use const_mod
  use namelist_mod
  use time_mod
  use formula_mod
  use vert_coord_mod
  use tracer_mod
  use physics_mesh_mod
  use physics_types_mod
  use physics_parallel_mod
  use latlon_physics_mod
  use latlon_dp_coupling_mod
  use simple_physics_driver_mod, simple_objects => objects
#ifdef HAS_CAM
  use cam_physics_driver_mod, cam_objects => objects
#endif
  use gomars_v1_driver_mod
  use perf_mod

  implicit none

  private

  public physics_init_stage1
  public physics_init_stage2
  public physics_init_stage3
  public physics_final
  public physics_add_output
  public physics_output
  public physics_add_restart
  public physics_write_restart
  public physics_read_restart

  public latlon_physics_run
  public latlon_physics_update_after_dynamics
  public latlon_physics_update_after_physics
  public latlon_physics_add_tend_in_rk_substep

contains

  subroutine physics_init_stage1(namelist_path)

    character(*), intent(in) :: namelist_path

    select case (physics_suite)
    case ('simple_physics:v6', 'simple_physics:kessler')
      call simple_physics_init_stage1(namelist_path, dt_adv, dt_phys)
    end select

  end subroutine physics_init_stage1

  subroutine physics_init_stage2(namelist_path, comm)

    character(*), intent(in) :: namelist_path
    integer, intent(in) :: comm

    if (physics_suite /= 'N/A') then
      call time_add_alert('phys', seconds=dt_phys/time_scale)
    else
      return
    end if

    select case (mesh_type)
    case ('latlon')
      call latlon_physics_init_stage2()
    case ('scvt')

    end select

    call physics_parallel_init(comm, mesh(1))

    select case (physics_suite)
    case ('simple_physics:v6', 'simple_physics:kessler')
      call simple_physics_init_stage2(mesh)
    case ('cam')
#ifdef HAS_CAM
      call cam_physics_init_stage2(namelist_path, mesh, dt_adv, dt_phys)
#else
      if (proc%is_root()) call log_error('CAM physics is not compiled!')
#endif
    case ('gomars_v1')
      call gomars_v1_init_stage2(namelist_path, mesh, dt_adv, dt_phys, input_ngroups, gmcore_root)
    end select

  end subroutine physics_init_stage2

  subroutine physics_init_stage3()

    select case (mesh_type)
    case ('latlon')
      call latlon_physics_init_stage3()
    case ('scvt')

    end select

    select case (physics_suite)
    case ('gomars_v1')
      call gomars_v1_init_stage3()
    end select

  end subroutine physics_init_stage3

  subroutine physics_final()

    if (allocated(mesh)) deallocate(mesh)

    select case (physics_suite)
    case ('simple_physics:v6', 'simple_physics:kessler')
      call simple_physics_final()
#ifdef HAS_CAM
    case ('cam')
      call cam_physics_final()
#endif
    case ('gomars_v1')
      call gomars_v1_final()
    end select

    if (allocated(physics_use_wet_tracers)) deallocate(physics_use_wet_tracers)

  end subroutine physics_final

  subroutine physics_add_output(tag)

    character(*), intent(in) :: tag

    if (physics_suite == 'N/A') return

    select case (physics_suite)
    case ('simple_physics:v6', 'simple_physics:kessler')
      call simple_physics_add_output(tag, output_h0_dtype)
#ifdef HAS_CAM
    case ('cam')
      call cam_physics_add_output(tag, output_h0_dtype)
#endif
    case ('gomars_v1')
      call gomars_v1_add_output(tag, output_h0_dtype)
    end select

  end subroutine physics_add_output

  subroutine physics_output(tag, iblk)

    character(*), intent(in) :: tag
    integer, intent(in) :: iblk

    if (physics_suite == 'N/A') return

    select case (physics_suite)
    case ('simple_physics:v6', 'simple_physics:kessler')
      call simple_physics_output(tag, iblk)
#ifdef HAS_CAM
    case ('cam')
      call cam_physics_output(tag, iblk)
#endif
    case ('gomars_v1')
      call gomars_v1_output(tag, iblk)
    end select

  end subroutine physics_output

  subroutine physics_add_restart(tag)

    character(*), intent(in) :: tag

    select case (physics_suite)
    case ('gomars_v1')
      call gomars_v1_add_restart(tag)
    end select

  end subroutine physics_add_restart

  subroutine physics_write_restart(tag, iblk)

    character(*), intent(in) :: tag
    integer, intent(in) :: iblk

    select case (physics_suite)
    case ('gomars_v1')
      call gomars_v1_write_restart(tag, iblk)
    end select

  end subroutine physics_write_restart

  subroutine physics_read_restart(tag, iblk)

    character(*), intent(in) :: tag
    integer, intent(in) :: iblk

    select case (physics_suite)
    case ('gomars_v1')
      call gomars_v1_read_restart(tag, iblk)
    end select

  end subroutine physics_read_restart

end module physics_mod
