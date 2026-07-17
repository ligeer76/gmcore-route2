module parallel_types_mod

  use mpi

  implicit none

  private

  public proc_type

  integer, public, parameter :: proc_type_model = 1
  integer, public, parameter :: proc_type_io    = 2

  type proc_type
    integer :: comm           = MPI_COMM_NULL          ! Top MPI communicator
    integer :: comm_model     = MPI_COMM_NULL          ! MPI communicator for model computation
    integer :: comm_io        = MPI_COMM_NULL          ! MPI communicator for IO
    integer :: group          = MPI_GROUP_NULL
    integer :: id_model       = MPI_PROC_NULL          ! MPI process ID for model computation
    integer :: id_io          = MPI_PROC_NULL          ! MPI process ID for IO
    integer :: np_model       = 0                      ! Number of model processes
    integer :: np_io          = 0                      ! Number of IO processes
    integer :: type           = proc_type_model        ! Process type (model, io, etc.)
    integer idom                                       ! Nest domain index (root domain is 1)
    character(30) :: hostname = ''
  contains
    procedure :: is_root  => proc_is_root
    procedure :: is_model => proc_is_model
    procedure :: is_io    => proc_is_io
  end type proc_type

contains

  pure logical function proc_is_root(this) result(res)

    class(proc_type), intent(in) :: this

    res = this%id_model == 0

  end function proc_is_root

  pure logical function proc_is_model(this) result(res)

    class(proc_type), intent(in) :: this

    res = this%type == proc_type_model

  end function proc_is_model

  pure logical function proc_is_io(this) result(res)

    class(proc_type), intent(in) :: this

    res = this%type == proc_type_io

  end function proc_is_io

end module parallel_types_mod
