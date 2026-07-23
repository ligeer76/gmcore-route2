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

  character(5), parameter ::     dims_2d(3) = ['lon  ', 'lat  ',          'time ']
  character(5), parameter ::     dims_3d(4) = ['lon  ', 'lat  ', 'lev  ', 'time ']
  character(5), parameter ::   soil_dims(4) = ['lon  ', 'lat  ', 'soil ', 'time ']
  character(5), parameter ::  isoil_dims(4) = ['lon  ', 'lat  ', 'isoil', 'time ']
  character(5), parameter ::   ilev_dims(4) = ['lon  ', 'lat  ', 'ilev ', 'time ']
  character(5), parameter ::  detau_dims(5) = ['lon  ', 'lat  ', 'specv', 'gauss', 'time ']

contains

  subroutine gomars_v1_add_restart(tag)

    character(*), intent(in) :: tag

    integer m

    call fiona_add_dim(tag, 'soil' , size=nsoil  )
    call fiona_add_dim(tag, 'isoil', size=nsoil+1)
    call fiona_add_dim(tag, 'specv', size=nspectv)
    call fiona_add_dim(tag, 'gauss', size=ngauss )

    call fiona_add_var(tag, 'local_time'  , long_name='', units='', dim_names=   dims_2d(1:3), dtype='r8')
    call fiona_add_var(tag, 'tstrat'      , long_name='', units='', dim_names=   dims_2d(1:3), dtype='r8')
    call fiona_add_var(tag, 'pcon'        , long_name='', units='', dim_names=   dims_2d(1:3), dtype='r8')
    call fiona_add_var(tag, 'ptcon'       , long_name='', units='', dim_names=   dims_2d(1:3), dtype='r8')
    call fiona_add_var(tag, 'co2ice_sfc'  , long_name='', units='', dim_names=   dims_2d(1:3), dtype='r8')
    call fiona_add_var(tag, 'vsdif_sfc_dn', long_name='', units='', dim_names=   dims_2d(1:3), dtype='r8')
    call fiona_add_var(tag, 'irflx_sfc_dn', long_name='', units='', dim_names=   dims_2d(1:3), dtype='r8')
    call fiona_add_var(tag, 'rhouch'      , long_name='', units='', dim_names=   dims_2d(1:3), dtype='r8')
    call fiona_add_var(tag, 'ht_pbl'      , long_name='', units='', dim_names=   dims_2d(1:3), dtype='r8')
    call fiona_add_var(tag, 'stemp'       , long_name='', units='', dim_names= soil_dims(1:4), dtype='r8')
    call fiona_add_var(tag, 'shr2'        , long_name='', units='', dim_names= ilev_dims(1:4), dtype='r8')

    do m = 1, ntracers
      call fiona_add_var(tag, 'qsfc_' // trim(tracer_names(m)), long_name='', units='', dim_names=dims_2d(1:3), dtype='r8')
    end do

    call fiona_add_var(tag, 'detau'       , long_name='', units='', dim_names=detau_dims(1:5), dtype='r8')

  end subroutine gomars_v1_add_restart

  subroutine gomars_v1_write_restart(tag, iblk)

    character(*), intent(in) :: tag
    integer, intent(in) :: iblk

    integer start(5), count(5)
    integer m

    associate (mesh => objects(iblk)%mesh, state => objects(iblk)%state)
    call fiona_output(tag, 'local_time'  , reshape(state%local_time   , mesh%cell_count_2d), start=mesh%cell_start_2d, count=mesh%cell_count_2d)
    call fiona_output(tag, 'tstrat'      , reshape(state%tstrat       , mesh%cell_count_2d), start=mesh%cell_start_2d, count=mesh%cell_count_2d)
    call fiona_output(tag, 'pcon'        , reshape(state%pcon         , mesh%cell_count_2d), start=mesh%cell_start_2d, count=mesh%cell_count_2d)
    call fiona_output(tag, 'ptcon'       , reshape(state%ptcon        , mesh%cell_count_2d), start=mesh%cell_start_2d, count=mesh%cell_count_2d)
    call fiona_output(tag, 'co2ice_sfc'  , reshape(state%co2ice_sfc   , mesh%cell_count_2d), start=mesh%cell_start_2d, count=mesh%cell_count_2d)
    call fiona_output(tag, 'vsdif_sfc_dn', reshape(state%vsdif_sfc_dn , mesh%cell_count_2d), start=mesh%cell_start_2d, count=mesh%cell_count_2d)
    call fiona_output(tag, 'irflx_sfc_dn', reshape(state%irflx_sfc_dn , mesh%cell_count_2d), start=mesh%cell_start_2d, count=mesh%cell_count_2d)
    call fiona_output(tag, 'rhouch'      , reshape(state%rhouch       , mesh%cell_count_2d), start=mesh%cell_start_2d, count=mesh%cell_count_2d)
    call fiona_output(tag, 'ht_pbl'      , reshape(state%ht_pbl       , mesh%cell_count_2d), start=mesh%cell_start_2d, count=mesh%cell_count_2d)

    start(1:3) = [mesh%cell_start_2d(1), mesh%cell_start_2d(2), 1    ]
    count(1:3) = [mesh%cell_count_2d(1), mesh%cell_count_2d(2), nsoil]
    call fiona_output(tag, 'stemp', reshape(state%stemp, count(1:3)), start=start(1:3), count=count(1:3))

    start(1:3) = [mesh%cell_start_2d(1), mesh%cell_start_2d(2), 1     ]
    count(1:3) = [mesh%cell_count_2d(1), mesh%cell_count_2d(2), nlev+1]
    call fiona_output(tag, 'shr2', reshape(state%shr2, count(1:3)), start=start(1:3), count=count(1:3))

    do m = 1, ntracers
      call fiona_output(tag, 'qsfc_' // trim(tracer_names(m)), &
        reshape(state%qsfc(:,m), mesh%cell_count_2d), start=mesh%cell_start_2d, count=mesh%cell_count_2d)
    end do

    start(1:5) = [mesh%cell_start_2d(1), mesh%cell_start_2d(2), 1      , 1      , 1]
    count(1:5) = [mesh%cell_count_2d(1), mesh%cell_count_2d(2), nspectv, ngauss , 1]
    call fiona_output(tag, 'detau', reshape(state%detau, count(1:5)), start=start(1:5), count=count(1:5))
    end associate

  end subroutine gomars_v1_write_restart

  subroutine gomars_v1_read_restart(tag, iblk)

    character(*), intent(in) :: tag
    integer, intent(in) :: iblk

    real(r8), allocatable :: tmp2d(:,:)
    real(r8), allocatable :: tmp3d(:,:,:)
    real(r8), allocatable :: tmp4d(:,:,:,:)
    integer m

    associate (mesh => objects(iblk)%mesh, state => objects(iblk)%state)
    allocate(tmp2d(mesh%cell_count_2d(1), mesh%cell_count_2d(2)))
    call fiona_input(tag, 'local_time'  , tmp2d, start=mesh%cell_start_2d, count=mesh%cell_count_2d); state%local_time   = reshape(tmp2d, [mesh%ncol])
    call fiona_input(tag, 'tstrat'      , tmp2d, start=mesh%cell_start_2d, count=mesh%cell_count_2d); state%tstrat       = reshape(tmp2d, [mesh%ncol])
    call fiona_input(tag, 'pcon'        , tmp2d, start=mesh%cell_start_2d, count=mesh%cell_count_2d); state%pcon         = reshape(tmp2d, [mesh%ncol])
    call fiona_input(tag, 'ptcon'       , tmp2d, start=mesh%cell_start_2d, count=mesh%cell_count_2d); state%ptcon        = reshape(tmp2d, [mesh%ncol])
    call fiona_input(tag, 'co2ice_sfc'  , tmp2d, start=mesh%cell_start_2d, count=mesh%cell_count_2d); state%co2ice_sfc   = reshape(tmp2d, [mesh%ncol])
    call fiona_input(tag, 'vsdif_sfc_dn', tmp2d, start=mesh%cell_start_2d, count=mesh%cell_count_2d); state%vsdif_sfc_dn = reshape(tmp2d, [mesh%ncol])
    call fiona_input(tag, 'irflx_sfc_dn', tmp2d, start=mesh%cell_start_2d, count=mesh%cell_count_2d); state%irflx_sfc_dn = reshape(tmp2d, [mesh%ncol])
    call fiona_input(tag, 'rhouch'      , tmp2d, start=mesh%cell_start_2d, count=mesh%cell_count_2d); state%rhouch       = reshape(tmp2d, [mesh%ncol])
    call fiona_input(tag, 'ht_pbl'      , tmp2d, start=mesh%cell_start_2d, count=mesh%cell_count_2d); state%ht_pbl       = reshape(tmp2d, [mesh%ncol])
    deallocate(tmp2d)

    allocate(tmp3d(mesh%cell_count_2d(1), mesh%cell_count_2d(2), nsoil))
    call fiona_input(tag, 'stemp', tmp3d, start=[mesh%cell_start_2d(1), mesh%cell_start_2d(2), 1], count=[mesh%cell_count_2d(1), mesh%cell_count_2d(2), nsoil])
    state%stemp = reshape(tmp3d, [mesh%ncol, nsoil])
    deallocate(tmp3d)

    allocate(tmp3d(mesh%cell_count_2d(1), mesh%cell_count_2d(2), nlev+1))
    call fiona_input(tag, 'shr2', tmp3d, start=[mesh%cell_start_2d(1), mesh%cell_start_2d(2), 1], count=[mesh%cell_count_2d(1), mesh%cell_count_2d(2), nlev+1])
    state%shr2 = reshape(tmp3d, [mesh%ncol, nlev+1])
    deallocate(tmp3d)

    allocate(tmp2d(mesh%cell_count_2d(1), mesh%cell_count_2d(2)))
    do m = 1, ntracers
      call fiona_input(tag, 'qsfc_' // trim(tracer_names(m)), tmp2d, start=mesh%cell_start_2d, count=mesh%cell_count_2d)
      state%qsfc(:,m) = reshape(tmp2d, [mesh%ncol])
    end do
    deallocate(tmp2d)

    allocate(tmp4d(mesh%cell_count_2d(1), mesh%cell_count_2d(2), nspectv, ngauss))
    call fiona_input(tag, 'detau', tmp4d, start=[mesh%cell_start_2d(1), mesh%cell_start_2d(2), 1, 1], count=[mesh%cell_count_2d(1), mesh%cell_count_2d(2), nspectv, ngauss])
    state%detau = reshape(tmp4d, [mesh%ncol, nspectv, ngauss])
    deallocate(tmp4d)
    end associate

  end subroutine gomars_v1_read_restart

end module gomars_v1_restart_mod
