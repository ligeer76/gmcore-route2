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

module gomars_v1_restart_mod

  use fiona
  use gomars_v1_const_mod
  use gomars_v1_objects_mod
  use gomars_v1_tracers_mod

  implicit none

  private

  public gomars_v1_add_restart
  public gomars_v1_write_restart
  public gomars_v1_read_restart

contains

  subroutine gomars_v1_add_restart(tag)

    character(*), intent(in) :: tag

    character(4) :: dims_2d    (3) = ['lon ', 'lat ', 'time']
    character(4) :: dims_3d    (4) = ['lon ', 'lat ', 'lev ', 'time']
    character(4) :: soil_dims  (4) = ['lon ', 'lat ', 'soil', 'time']

    integer m

    call fiona_add_dim(tag, 'soil', size=nsoil)

    call fiona_add_var(tag, 'local_time'  , long_name='', units='', dim_names=dims_2d  (1:3), dtype='r8')
    call fiona_add_var(tag, 'als'         , long_name='', units='', dim_names=dims_2d  (1:3), dtype='r8')
    call fiona_add_var(tag, 'tg'          , long_name='', units='', dim_names=dims_2d  (1:3), dtype='r8')
    call fiona_add_var(tag, 'tstrat'      , long_name='', units='', dim_names=dims_2d  (1:3), dtype='r8')
    call fiona_add_var(tag, 'stemp'       , long_name='', units='', dim_names=soil_dims(1:4), dtype='r8')
    call fiona_add_var(tag, 'scond'       , long_name='', units='', dim_names=soil_dims(1:4), dtype='r8')
    call fiona_add_var(tag, 'pcon'        , long_name='', units='', dim_names=dims_2d  (1:3), dtype='r8')
    call fiona_add_var(tag, 'ptcon'       , long_name='', units='', dim_names=dims_2d  (1:3), dtype='r8')
    call fiona_add_var(tag, 'co2ice_sfc'  , long_name='', units='', dim_names=dims_2d  (1:3), dtype='r8')
    do m = 1, ntracers
      call fiona_add_var(tag, 'qsfc_' // trim(tracer_names(m)), long_name='', units='', dim_names=dims_2d(1:3), dtype='r8')
    end do

  end subroutine gomars_v1_add_restart

  subroutine gomars_v1_write_restart(tag, iblk)

    character(*), intent(in) :: tag
    integer, intent(in) :: iblk

    integer soil_start(3), soil_count(3)
    integer m

    associate (mesh => objects(iblk)%mesh, state => objects(iblk)%state)
    soil_start = [mesh%cell_start_2d(1), mesh%cell_start_2d(2), 1    ]
    soil_count = [mesh%cell_count_2d(1), mesh%cell_count_2d(2), nsoil]
    call fiona_output(tag, 'local_time'  , reshape(state%local_time   , mesh%cell_count_2d), start=mesh%cell_start_2d, count=mesh%cell_count_2d)
    call fiona_output(tag, 'als'         , reshape(state%als          , mesh%cell_count_2d), start=mesh%cell_start_2d, count=mesh%cell_count_2d)
    call fiona_output(tag, 'tg'          , reshape(state%tg           , mesh%cell_count_2d), start=mesh%cell_start_2d, count=mesh%cell_count_2d)
    call fiona_output(tag, 'tstrat'      , reshape(state%tstrat       , mesh%cell_count_2d), start=mesh%cell_start_2d, count=mesh%cell_count_2d)
    call fiona_output(tag, 'stemp'       , reshape(state%stemp        , soil_count        ), start=soil_start        , count=soil_count        )
    call fiona_output(tag, 'scond'       , reshape(state%scond        , soil_count        ), start=soil_start        , count=soil_count        )
    call fiona_output(tag, 'pcon'        , reshape(state%pcon         , mesh%cell_count_2d), start=mesh%cell_start_2d, count=mesh%cell_count_2d)
    call fiona_output(tag, 'ptcon'       , reshape(state%ptcon        , mesh%cell_count_2d), start=mesh%cell_start_2d, count=mesh%cell_count_2d)
    call fiona_output(tag, 'co2ice_sfc'  , reshape(state%co2ice_sfc   , mesh%cell_count_2d), start=mesh%cell_start_2d, count=mesh%cell_count_2d)
    do m = 1, ntracers
      call fiona_output(tag, 'qsfc_' // trim(tracer_names(m)), reshape(state%q(:,:,m), mesh%cell_count_3d), start=mesh%cell_start_3d, count=mesh%cell_count_3d)
    end do
  end associate

  end subroutine gomars_v1_write_restart

  subroutine gomars_v1_read_restart(tag, iblk)

    character(*), intent(in) :: tag
    integer, intent(in) :: iblk

    real(r8), allocatable :: tmp(:,:,:)

    associate (mesh => objects(iblk)%mesh, state => objects(iblk)%state)

    deallocate(tmp)
    end associate

  end subroutine gomars_v1_read_restart

end module gomars_v1_restart_mod
