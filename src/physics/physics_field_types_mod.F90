! ==============================================================================
! This file is part of GMCORE since 2019.
!
! GMCORE is a dynamical core for atmospheric model.
!
! GMCORE is distributed in the hope that it will be useful, but WITHOUT ANY
! WARRANTY. You may contact authors for helping or cooperation.
! ==============================================================================

module physics_field_types_mod

  use const_mod
  use physics_mesh_mod

  implicit none

  private

  public physics_field_2d_type
  public physics_field_3d_type

  integer, public, parameter :: field_name_len      = 32
  integer, public, parameter :: field_long_name_len = 128
  integer, public, parameter :: field_units_len     = 32
  integer, public, parameter :: field_loc_len       = 10

  integer :: field_unique_id = 0

  type, abstract :: physics_field_meta_type
    character(field_name_len     ) :: name      = 'N/A'
    character(field_long_name_len) :: long_name = 'N/A'
    character(field_units_len    ) :: units     = 'N/A'
    character(5)                   :: output    = 'N/A'
    integer :: id               = 0
    logical :: initialized      = .false.
    logical :: initial          = .false.
    logical :: restart          = .false.
    type(physics_mesh_type), pointer :: mesh => null()
  contains
    procedure physics_field_meta_init
    procedure physics_field_meta_clear
  end type physics_field_meta_type

  type, extends(physics_field_meta_type) :: physics_field_2d_type
    real(r8), pointer :: d(:) => null()
  contains
    procedure :: init  => physics_field_2d_init
    procedure :: clear => physics_field_2d_clear
    final physics_field_2d_final
  end type physics_field_2d_type

  type, extends(physics_field_meta_type) :: physics_field_3d_type
    real(r8), pointer :: d(:,:) => null()
  contains
    procedure :: init  => physics_field_3d_init
    procedure :: clear => physics_field_3d_clear
    final physics_field_3d_final
  end type physics_field_3d_type

  type, extends(physics_field_meta_type) :: physics_field_4d_type
    character(30) :: dim4_name = ''
    character(30), allocatable :: var4_names(:)
    integer :: dim4_size = 0
    real(r8), pointer :: d(:,:,:) => null()
  contains
    procedure :: init  => physics_field_4d_init
    procedure :: clear => physics_field_4d_clear
    final physics_field_4d_final
  end type physics_field_4d_type

contains

  subroutine physics_field_meta_init(this, name, long_name, units, mesh, output, initial, restart)

    class(physics_field_meta_type), intent(inout) :: this
    character(*), intent(in) :: name
    character(*), intent(in) :: long_name
    character(*), intent(in) :: units
    type(physics_mesh_type), intent(in), target :: mesh
    character(*), intent(in), optional :: output
    logical, intent(in), optional :: initial
    logical, intent(in), optional :: restart

    this%name       = name
    this%long_name  = long_name
    this%units      = units
    if (present(output )) this%output     = output
    if (present(initial)) this%initial    = initial
    if (present(restart)) this%restart    = restart
    this%initialized = .true.

    field_unique_id = field_unique_id + 1
    this%id         = field_unique_id

  end subroutine physics_field_meta_init

  subroutine physics_field_meta_clear(this)

    class(physics_field_meta_type), intent(inout) :: this

    this%mesh => null()
    this%name        = 'N/A'
    this%long_name   = 'N/A'
    this%units       = 'N/A'
    this%output      = 'N/A'
    this%initial     = .false.
    this%restart     = .false.
    this%initialized = .false.

  end subroutine physics_field_meta_clear

  subroutine physics_field_2d_init(this, name, long_name, units, mesh, output, initial, restart)

    class(physics_field_2d_type), intent(inout) :: this
    character(*), intent(in) :: name
    character(*), intent(in) :: long_name
    character(*), intent(in) :: units
    type(physics_mesh_type), intent(in) :: mesh
    character(*), intent(in), optional :: output
    logical, intent(in), optional :: initial
    logical, intent(in), optional :: restart

    call this%clear()

    call this%physics_field_meta_init(name, long_name, units, mesh, output, initial, restart)

    allocate(this%d(this%mesh%ncol))
    this%d = 0

  end subroutine physics_field_2d_init

  subroutine physics_field_2d_clear(this)

    class(physics_field_2d_type), intent(inout) :: this

    if (associated(this%d)) then
      deallocate(this%d)
    end if

    call this%physics_field_meta_clear()

  end subroutine physics_field_2d_clear

  subroutine physics_field_2d_final(this)

    type(physics_field_2d_type), intent(inout) :: this

    call this%clear()

  end subroutine physics_field_2d_final

  subroutine physics_field_3d_init(this, name, long_name, units, mesh, output, initial, restart)

    class(physics_field_3d_type), intent(inout) :: this
    character(*), intent(in) :: name
    character(*), intent(in) :: long_name
    character(*), intent(in) :: units
    type(physics_mesh_type), intent(in) :: mesh
    character(*), intent(in), optional :: output
    logical, intent(in), optional :: initial
    logical, intent(in), optional :: restart

    call this%clear()

    call this%physics_field_meta_init(name, long_name, units, mesh, output, initial, restart)

    allocate(this%d(this%mesh%ncol,this%mesh%nlev))
    this%d = 0

  end subroutine physics_field_3d_init

  subroutine physics_field_3d_clear(this)

    class(physics_field_3d_type), intent(inout) :: this

    if (associated(this%d)) then
      deallocate(this%d)
    end if

    call this%physics_field_meta_clear()

  end subroutine physics_field_3d_clear

  subroutine physics_field_3d_final(this)

    type(physics_field_3d_type), intent(inout) :: this

    call this%clear()

  end subroutine physics_field_3d_final

  subroutine physics_field_4d_init(this, name, long_name, units, mesh, dim4_name, dim4_size, var4_names, output, initial, restart)

    class(physics_field_4d_type), intent(inout) :: this
    character(*), intent(in) :: name
    character(*), intent(in) :: long_name
    character(*), intent(in) :: units
    type(physics_mesh_type), intent(in) :: mesh
    character(*), intent(in) :: dim4_name
    integer, intent(in) :: dim4_size
    character(*), intent(in) :: var4_names(:)
    character(*), intent(in), optional :: output
    logical, intent(in), optional :: initial
    logical, intent(in), optional :: restart

    call this%clear()

    call this%physics_field_meta_init(name, long_name, units, mesh, output, initial, restart)

    this%dim4_name = dim4_name
    this%dim4_size = dim4_size
    allocate(this%var4_names(dim4_size)); this%var4_names = var4_names

    allocate(this%d(this%mesh%ncol,this%mesh%nlev,dim4_size))
    this%d = 0

  end subroutine physics_field_4d_init

  subroutine physics_field_4d_clear(this)

    class(physics_field_4d_type), intent(inout) :: this

    if (associated(this%d)) then
      deallocate(this%d)
    end if

    call this%physics_field_meta_clear()

  end subroutine physics_field_4d_clear

  subroutine physics_field_4d_final(this)

    type(physics_field_4d_type), intent(inout) :: this

    call this%clear()

  end subroutine physics_field_4d_final

end module physics_field_types_mod
