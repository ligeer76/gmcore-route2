module process_mod

  use mpi
  use flogger
  use namelist_mod
  use parallel_types_mod
  use perf_mod
  use latlon_process_mod, latlon_proc => proc

  implicit none

  private

  public process_init_stage0
  public process_init_stage1
  public process_final
  public process_barrier
  public process_stop
  public proc

  class(proc_type), pointer :: proc => null()

contains

  subroutine process_init_stage0(comm)

    integer, intent(in), optional :: comm

    integer thread, ierr, color, key, new_comm, n

    select case (mesh_type)
    case ('latlon')
      proc => latlon_proc
    case ('scvt')
    end select

    if (present(comm)) then
      proc%comm = comm
    else
      call MPI_INIT_THREAD(MPI_THREAD_SERIALIZED, thread, ierr)
      proc%comm = MPI_COMM_WORLD
      call perf_init()
    end if

    if (use_async_io) then
      ! Use one process per proc_io_stride processes for IO.
      call MPI_COMM_RANK(proc%comm, key, ierr)
      color = merge(0, 1, mod(key, proc_io_stride) == 0)
      call MPI_COMM_SPLIT(proc%comm, color, key, new_comm, ierr)
      proc%comm_io = proc%comm
      if (color == 0) then
        proc%type = proc_type_io
      else
        proc%comm_model = new_comm
        proc%type = proc_type_model
      end if
    else
      proc%comm_model = proc%comm
      proc%comm_io = proc%comm
      proc%type = proc_type_model
    end if

    if (proc%type == proc_type_model) then
      call MPI_COMM_GROUP(proc%comm_model, proc%group, ierr)
      call MPI_COMM_SIZE(proc%comm_model, proc%np_model, ierr)
      call MPI_COMM_RANK(proc%comm_model, proc%id_model, ierr)
      call MPI_GET_PROCESSOR_NAME(proc%hostname, n, ierr)
    end if

    call MPI_COMM_SIZE(proc%comm_io, proc%np_io, ierr)
    call MPI_COMM_RANK(proc%comm_io, proc%id_io, ierr)

    select case (mesh_type)
    case ('latlon')
      call latlon_process_init_stage0(comm)
    case ('scvt')
    end select

  end subroutine process_init_stage0

  subroutine process_init_stage1()

    select case (mesh_type)
    case ('latlon')
      call latlon_process_init_stage1()
    case ('scvt')
    end select

  end subroutine process_init_stage1

  subroutine process_final()

    integer ierr

    select case (mesh_type)
    case ('latlon')
      call latlon_process_final()
    case ('scvt')
    end select

    call MPI_FINALIZE(ierr)

  end subroutine process_final

  subroutine process_barrier()

    integer ierr

    call MPI_BARRIER(proc%comm, ierr)

  end subroutine process_barrier

  subroutine process_stop(code, msg)

    integer, intent(in) :: code
    character(*), intent(in), optional :: msg

    integer ierr

    if (present(msg)) then
      call log_warning(msg, pid=proc%id_model)
    end if
    call MPI_ABORT(proc%comm, code, ierr)

  end subroutine process_stop

end module process_mod
