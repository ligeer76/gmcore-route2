module latlon_block_mod

  use mpi
  use container
  use flogger
  use namelist_mod
  use latlon_mesh_mod
  use latlon_halo_mod
  use dynamics_types_mod
  use physics_types_mod
  use latlon_adv_batch_mod
  use filter_types_mod

  implicit none

  private

  public latlon_block_type
  public blocks
  public global_mesh
  public latlon_mesh_type
  public latlon_halo_type
  public latlon_static_type
  public latlon_dstate_type
  public latlon_dtend_type
  public latlon_pdtend_type

  type latlon_block_type
    integer id
    type(latlon_mesh_type) filter_mesh
    type(latlon_mesh_type) mesh
    type(latlon_static_type) static
    type(latlon_dstate_type), allocatable :: dstate(:)
    type(latlon_dtend_type) dtend
    type(latlon_pdtend_type) pdtend
    type(latlon_aux_array_type) aux
    type(latlon_adv_batch_type) adv_batch_bg
    type(latlon_adv_batch_type) adv_batch_pt
    type(latlon_adv_batch_type) adv_batch_nh
    type(latlon_adv_batch_type), allocatable :: adv_batches(:)
    type(filter_type) big_filter
    type(filter_type) small_filter
    type(latlon_halo_type), allocatable :: filter_halo(:)
    type(latlon_halo_type), allocatable :: halo(:)
  contains
    procedure :: init_stage1 => latlon_block_init_stage1
    procedure :: init_stage2 => latlon_block_init_stage2
    procedure :: clear => latlon_block_clear
    final :: latlon_block_final
  end type latlon_block_type

  type(latlon_block_type), allocatable, target :: blocks(:)

contains

  subroutine latlon_block_init_stage1(this, id, ids, ide, jds, jde)

    class(latlon_block_type), intent(inout) :: this
    integer, intent(in) :: id
    integer, intent(in) :: ids
    integer, intent(in) :: ide
    integer, intent(in) :: jds
    integer, intent(in) :: jde

    this%id = id

    call this%filter_mesh%init_from_parent(global_mesh, this%id, ids, ide, jds, jde)
    call this%mesh%init_from_parent(global_mesh, this%id, ids, ide, jds, jde)
    call this%big_filter%init(this%filter_mesh, 'big_filter')
    call this%small_filter%init(this%filter_mesh, 'small_filter')

  end subroutine latlon_block_init_stage1

  subroutine latlon_block_init_stage2(this)

    class(latlon_block_type), intent(inout) :: this

    integer i

    call this%filter_mesh%reinit()

    if (.not. allocated(this%dstate)) then
      select case (trim(time_scheme))
      case ('euler', 'rk2')
        allocate(this%dstate(2))
      case ('pc2', 'wrfrk3')
        allocate(this%dstate(3))
      case ('N/A')
        allocate(this%dstate(1))
      case default
        if (this%id == 0) call log_error('Unknown time scheme ' // trim(time_scheme))
      end select
      if (allocated(this%dstate)) then
        do i = 1, size(this%dstate)
          call this%dstate(i)%init(this%filter_mesh, this%filter_halo, this%mesh, this%halo)
        end do
      end if
      call this%dtend%init(this%filter_mesh, this%filter_halo, this%mesh, this%halo)
      call this%aux%init(this%filter_mesh, this%filter_halo, this%mesh, this%halo)
      call this%static%init_stage1(this%filter_mesh, this%filter_halo, this%mesh, this%halo)
    end if

  end subroutine latlon_block_init_stage2

  subroutine latlon_block_clear(this)

    class(latlon_block_type), intent(inout) :: this

    integer i

    call this%filter_mesh %clear()
    call this%mesh        %clear()
    call this%big_filter  %clear()
    call this%small_filter%clear()
    call this%dtend       %clear()
    call this%pdtend      %clear()
    call this%static      %clear()
    call this%aux         %clear()
    call this%adv_batch_bg%clear()
    call this%adv_batch_pt%clear()
    call this%adv_batch_nh%clear()
    if (allocated(this%dstate     )) then
      do i = 1, size(this%dstate)
        call this%dstate(i)     %clear()
      end do
      deallocate(this%dstate)
    end if
    if (allocated(this%adv_batches)) then
      do i = 1, size(this%adv_batches)
        call this%adv_batches(i)%clear()
      end do
      deallocate(this%adv_batches)
    end if
    if (allocated(this%filter_halo)) then
      do i = 1, size(this%filter_halo)
        call this%filter_halo(i)%clear()
      end do
      deallocate(this%filter_halo)
    end if
    if (allocated(this%halo       )) then
      do i = 1, size(this%halo)
        call this%halo(i)       %clear()
      end do
      deallocate(this%halo)
    end if

  end subroutine latlon_block_clear

  subroutine latlon_block_final(this)

    type(latlon_block_type), intent(inout) :: this

    call this%clear()

  end subroutine latlon_block_final

end module latlon_block_mod
