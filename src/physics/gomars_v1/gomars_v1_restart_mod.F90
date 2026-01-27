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

    call fiona_add_dim(tag, 'soil', size=nsoil)

    call fiona_add_var(tag, 'local_time'  , long_name='Local time (hour)'                            , units=''          , dim_names=dims_2d  (1:3), dtype='r8')
    call fiona_add_var(tag, 'als'         , long_name='Surface albedo'                               , units=''          , dim_names=dims_2d  (1:3), dtype='r8')
    call fiona_add_var(tag, 'tg'          , long_name='Ground temperature'                           , units='K'         , dim_names=dims_2d  (1:3), dtype='r8')
    call fiona_add_var(tag, 'tstrat'      , long_name='Stratospheric temperature'                    , units='K'         , dim_names=dims_2d  (1:3), dtype='r8')

  end subroutine gomars_v1_add_restart

  subroutine gomars_v1_write_restart(tag)

    character(*), intent(in) :: tag

  end subroutine gomars_v1_write_restart

  subroutine gomars_v1_read_restart(tag)

    character(*), intent(in) :: tag

  end subroutine gomars_v1_read_restart

end module gomars_v1_restart_mod
