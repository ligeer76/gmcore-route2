! ==============================================================================
! This file is part of GMCORE since 2019.
!
! GMCORE is a dynamical core for atmospheric model.
!
! GMCORE is distributed in the hope that it will be useful, but WITHOUT ANY
! WARRANTY. You may contact authors for helping or cooperation.
! ==============================================================================

module physics_parallel_mod

  use mpi
  use const_mod
  use physics_mesh_mod

  implicit none

  private

  public physics_parallel_init
  public physics_parallel_final
  public proc
  public physics_pole_avg
  public physics_sum

  interface physics_pole_avg
    module procedure physics_pole_avg_0d
    module procedure physics_pole_avg_1d
  end interface physics_pole_avg

  interface physics_sum
    module procedure physics_sum_0d_r8
    module procedure physics_sum_1d_r8
  end interface physics_sum

  type physics_process_type
    integer :: id              = MPI_PROC_NULL
    integer :: id_south_pole   = MPI_PROC_NULL
    integer :: id_north_pole   = MPI_PROC_NULL
    integer :: np_south_pole   = 0
    integer :: np_north_pole   = 0
    integer :: comm            = MPI_COMM_NULL
    integer :: comm_south_pole = MPI_COMM_NULL
    integer :: comm_north_pole = MPI_COMM_NULL
  contains
    procedure :: init    => physics_process_init
    procedure :: clear   => physics_process_clear
    procedure :: is_root => physics_process_is_root
    final physics_process_final
  end type physics_process_type

  type(physics_process_type) proc

contains

  subroutine physics_parallel_init(comm, mesh)

    integer, intent(in) :: comm
    type(physics_mesh_type), intent(inout) :: mesh

    integer ierr

    call physics_parallel_final()

    call proc%init(comm, mesh)

    if (proc%comm_south_pole /= MPI_COMM_NULL) then
      call MPI_ALLREDUCE(count(mesh%is_south_pole), mesh%ncol_south_pole, 1, MPI_INT, MPI_SUM, proc%comm_south_pole, ierr)
    end if
    if (proc%comm_north_pole /= MPI_COMM_NULL) then
      call MPI_ALLREDUCE(count(mesh%is_north_pole), mesh%ncol_north_pole, 1, MPI_INT, MPI_SUM, proc%comm_north_pole, ierr)
    end if

  end subroutine physics_parallel_init

  subroutine physics_parallel_final()

    call proc%clear()

  end subroutine physics_parallel_final

  subroutine physics_pole_avg_0d(mesh, x)

    type(physics_mesh_type), intent(in) :: mesh
    real(r8), intent(inout) :: x(:)

    integer ierr
    real(r8) pole
    real(r8), allocatable :: send_buf(:)
    real(r8), allocatable :: recv_buf(:)

    if (proc%comm_south_pole /= MPI_COMM_NULL) then
#ifdef CHECK_PARALLEL
      allocate(send_buf(count(mesh%is_south_pole)))
      allocate(recv_buf(mesh%ncol_south_pole))
      send_buf = pack(x, mesh%is_south_pole)
      call MPI_GATHER(send_buf, size(send_buf), MPI_DOUBLE, &
                      recv_buf, size(send_buf), MPI_DOUBLE, &
                      0, proc%comm_south_pole, ierr)
      deallocate(send_buf)
      if (proc%id_south_pole == 0) then
        pole = sum(recv_buf)
      end if
      deallocate(recv_buf)
      call MPI_BCAST(pole, 1, MPI_DOUBLE, 0, proc%comm_south_pole, ierr)
#else
      call MPI_ALLREDUCE(sum(x, mask=mesh%is_south_pole), pole, 1, MPI_DOUBLE, &
                         MPI_SUM, proc%comm_south_pole, ierr)
#endif
      pole = pole / mesh%ncol_south_pole
      where (mesh%is_south_pole) x(:) = pole
    end if
    if (proc%comm_north_pole /= MPI_COMM_NULL) then
#ifdef CHECK_PARALLEL
      allocate(send_buf(count(mesh%is_north_pole)))
      allocate(recv_buf(mesh%ncol_north_pole))
      send_buf = pack(x, mesh%is_north_pole)
      call MPI_GATHER(send_buf, size(send_buf), MPI_DOUBLE, &
                      recv_buf, size(send_buf), MPI_DOUBLE, &
                      0, proc%comm_north_pole, ierr)
      deallocate(send_buf)
      if (proc%id_north_pole == 0) then
        pole = sum(recv_buf)
      end if
      deallocate(recv_buf)
      call MPI_BCAST(pole, 1, MPI_DOUBLE, 0, proc%comm_north_pole, ierr)
#else
      call MPI_ALLREDUCE(sum(x, mask=mesh%is_north_pole), pole, 1, MPI_DOUBLE, &
                         MPI_SUM, proc%comm_north_pole, ierr)
#endif
      pole = pole / mesh%ncol_north_pole
      where (mesh%is_north_pole) x(:) = pole
    end if

  end subroutine physics_pole_avg_0d

  subroutine physics_pole_avg_1d(mesh, x)

    type(physics_mesh_type), intent(in) :: mesh
    real(r8), intent(inout) :: x(:,:)

    integer k, ierr
    real(r8) send_pole(size(x, 2)), pole(size(x, 2))
    real(r8), allocatable :: send_buf(:,:)
    real(r8), allocatable :: recv_buf(:,:)

    if (proc%comm_south_pole /= MPI_COMM_NULL) then
#ifdef CHECK_PARALLEL
      allocate(send_buf(size(pole),count(mesh%is_south_pole)))
      allocate(recv_buf(size(pole),mesh%ncol_south_pole     ))
      do k = 1, size(pole)
        send_buf(k,:) = pack(x(:,k), mesh%is_south_pole)
      end do
      call MPI_GATHER(send_buf, size(send_buf), MPI_DOUBLE, &
                      recv_buf, size(send_buf), MPI_DOUBLE, &
                      0, proc%comm_south_pole, ierr)
      deallocate(send_buf)
      if (proc%id_south_pole == 0) then
        pole = sum(recv_buf, dim=2)
      end if
      deallocate(recv_buf)
      call MPI_BCAST(pole, size(pole), MPI_DOUBLE, 0, proc%comm_south_pole, ierr)
#else
      do k = 1, size(pole)
        send_pole(k) = sum(x(:,k), mask=mesh%is_south_pole)
      end do
      call MPI_ALLREDUCE(send_pole, pole, size(pole), MPI_DOUBLE, MPI_SUM, proc%comm_south_pole, ierr)
#endif
      pole = pole / mesh%ncol_south_pole
      do k = 1, size(pole)
        where (mesh%is_south_pole) x(:,k) = pole(k)
      end do
    end if
    if (proc%comm_north_pole /= MPI_COMM_NULL) then
#ifdef CHECK_PARALLEL
      allocate(send_buf(size(pole),count(mesh%is_north_pole)))
      allocate(recv_buf(size(pole),mesh%ncol_north_pole     ))
      do k = 1, size(pole)
        send_buf(k,:) = pack(x(:,k), mesh%is_north_pole)
      end do
      call MPI_GATHER(send_buf, size(send_buf), MPI_DOUBLE, &
                      recv_buf, size(send_buf), MPI_DOUBLE, &
                      0, proc%comm_north_pole, ierr)
      deallocate(send_buf)
      if (proc%id_north_pole == 0) then
        pole = sum(recv_buf, dim=2)
      end if
      deallocate(recv_buf)
      call MPI_BCAST(pole, size(pole), MPI_DOUBLE, 0, proc%comm_north_pole, ierr)
#else
      do k = 1, size(pole)
        send_pole(k) = sum(x(:,k), mask=mesh%is_north_pole)
      end do
      call MPI_ALLREDUCE(send_pole, pole, size(pole), MPI_DOUBLE, MPI_SUM, proc%comm_north_pole, ierr)
#endif
      pole = pole / mesh%ncol_north_pole
      do k = 1, size(pole)
        where (mesh%is_north_pole) x(:,k) = pole(k)
      end do
    end if

  end subroutine physics_pole_avg_1d

  real(8) function physics_sum_0d_r8(x) result(res)

    real(8), intent(in) :: x

    integer ierr

    call MPI_ALLREDUCE(x, res, 1, MPI_DOUBLE, MPI_SUM, proc%comm, ierr)

  end function physics_sum_0d_r8

  real(8) function physics_sum_1d_r8(x)

    real(8), intent(in) :: x(:)
    real(8) res(size(x))

    integer k, ierr

    call MPI_ALLREDUCE(x, res, size(x), MPI_DOUBLE, MPI_SUM, proc%comm, ierr)

  end function physics_sum_1d_r8

  subroutine physics_process_init(this, comm, mesh)

    class(physics_process_type), intent(inout) :: this
    integer, intent(in) :: comm
    type(physics_mesh_type), intent(in) :: mesh

    integer ierr

    call this%clear()

    this%comm = comm
    call MPI_COMM_RANK(comm, this%id, ierr)
    call MPI_COMM_SPLIT(comm, merge(1, MPI_UNDEFINED, any(mesh%is_south_pole)), &
      this%id, this%comm_south_pole, ierr)
    if (this%comm_south_pole /= MPI_COMM_NULL) then
      call MPI_COMM_RANK(this%comm_south_pole, this%id_south_pole, ierr)
      call MPI_COMM_SIZE(this%comm_south_pole, this%np_south_pole, ierr)
    end if
    call MPI_COMM_SPLIT(comm, merge(1, MPI_UNDEFINED, any(mesh%is_north_pole)), &
      this%id, this%comm_north_pole, ierr)
    if (this%comm_north_pole /= MPI_COMM_NULL) then
      call MPI_COMM_RANK(this%comm_north_pole, this%id_north_pole, ierr)
      call MPI_COMM_SIZE(this%comm_north_pole, this%np_north_pole, ierr)
    end if

  end subroutine physics_process_init

  subroutine physics_process_clear(this)

    class(physics_process_type), intent(inout) :: this

    integer ierr

    this%id = MPI_PROC_NULL
    this%comm = MPI_COMM_NULL
    if (this%comm_south_pole /= MPI_COMM_NULL) call MPI_COMM_FREE(this%comm_south_pole, ierr)
    if (this%comm_north_pole /= MPI_COMM_NULL) call MPI_COMM_FREE(this%comm_north_pole, ierr)

  end subroutine physics_process_clear

  pure logical function physics_process_is_root(this) result(res)

    class(physics_process_type), intent(in) :: this

    res = this%id == 0

  end function physics_process_is_root

  subroutine physics_process_final(this)

    type(physics_process_type), intent(inout) :: this

    call this%clear()

  end subroutine physics_process_final

end module physics_parallel_mod
