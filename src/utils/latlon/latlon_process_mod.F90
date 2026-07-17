module latlon_process_mod

  use mpi
  use flogger
  use string
  use namelist_mod
  use latlon_block_mod
  use latlon_mesh_mod
  use latlon_parallel_types_mod
  use latlon_decomp_mod

  implicit none

  private

  public latlon_process_init_stage0
  public latlon_process_init_stage1
  public latlon_process_final
  public proc
  public zonal_circle_type

contains

  subroutine latlon_process_init_stage0(comm)

    integer, intent(in), optional :: comm

    integer ierr

    if (proc%type == proc_type_model) then
      call latlon_decomp_run(proc_layout, nproc_x, nproc_y, ierr)
      if (ierr /= 0) then
        call log_error('Failed to decompose global domain!', __FILE__, __LINE__, pid=proc%id_model)
      end if
    end if

  end subroutine latlon_process_init_stage0

  subroutine latlon_process_init_stage1()

    integer lon_hw, i, j, dtype
    integer ierr, status(MPI_STATUS_SIZE)

    if (.not. allocated(blocks)) allocate(blocks(1))

    call blocks(1)%init_stage1(1, proc%ids, proc%ide, proc%jds, proc%jde)

    ! Each process calculate lon_hw from its big_filter%ngrid_lat(:) and big_filter%ngrid_lon(:).
    lon_hw = global_mesh%lon_hw
    do j = blocks(1)%mesh%half_jds, blocks(1)%mesh%half_jde
      lon_hw = max(lon_hw, (blocks(1)%big_filter%ngrid_lat(j) - 1) / 2)
    end do
    do j = blocks(1)%mesh%full_jds, blocks(1)%mesh%full_jde
      lon_hw = max(lon_hw, (blocks(1)%big_filter%ngrid_lon(j) - 1) / 2)
    end do
    lon_hw = max(lon_hw, global_mesh%lon_hw)

    if (proc%is_model()) then
      ! Get lon_hw from southern and northern neighbors.
      if (proc%ngb(south)%id /= MPI_PROC_NULL) then
        call MPI_SENDRECV(lon_hw, 1, MPI_INT, proc%ngb(south)%id, 100, &
                          proc%ngb(south)%lon_hw, 1, MPI_INT, proc%ngb(south)%id, 100, &
                          proc%comm_model, status, ierr)
      else
        proc%ngb(south)%lon_hw = 0
      end if
      if (proc%ngb(north)%id /= MPI_PROC_NULL) then
        call MPI_SENDRECV(lon_hw, 1, MPI_INT, proc%ngb(north)%id, 100, &
                          proc%ngb(north)%lon_hw, 1, MPI_INT, proc%ngb(north)%id, 100, &
                          proc%comm_model, status, ierr)
      else
        proc%ngb(north)%lon_hw = 0
      end if
    end if

    ! To avoid array out-of-bounds in FFSL, set minimal zonal halo width to 5.
    lon_hw = max(5, lon_hw)

    if (lon_hw > blocks(1)%mesh%full_nlon .and. proc%is_model()) then
      call log_error('Too large zonal halo width ' // to_str(lon_hw) // '!', __FILE__, __LINE__)
    end if

    if (proc%is_root()) then
      call log_notice('Maximum zonal halo width is ' // to_str(lon_hw) // '.')
    end if
    call global_mesh%reinit(lon_hw)

    if (proc%is_model()) then
      allocate(blocks(1)%filter_halo(size(proc%ngb)))
      allocate(blocks(1)%       halo(size(proc%ngb)))
    else
      allocate(blocks(1)%filter_halo(1))
      allocate(blocks(1)%       halo(1))
    end if
    call blocks(1)%init_stage2()

    ! Setup halos (only normal halos for the time being).
    select case (r8)
    case (4)
      dtype = MPI_REAL
    case (8)
      dtype = MPI_DOUBLE
    case (16)
      dtype = MPI_REAL16
    case default
      call log_error('Unsupported parameter r8!')
    end select
    if (proc%is_model()) then
      do i = 1, size(proc%ngb)
        proc%ngb(i)%orient = i
        select case (proc%ngb(i)%orient)
        case (west, east, south, north)
          call blocks(1)%filter_halo(i)%init(blocks(1)%filter_mesh, proc%ngb(i)%orient, dtype, &
                                      host_id=proc%id_model, ngb_id=proc%ngb(i)%id)
          call blocks(1)%halo(i)%init(blocks(1)%mesh, proc%ngb(i)%orient, dtype, &
                                      host_id=proc%id_model, ngb_id=proc%ngb(i)%id)
        case (south_west, south_east, north_west, north_east)
          lon_hw = 2
          call blocks(1)%filter_halo(i)%init(blocks(1)%filter_mesh, proc%ngb(i)%orient, dtype, &
                                      host_id=proc%id_model, ngb_id=proc%ngb(i)%id, lon_hw=lon_hw)
          call blocks(1)%halo(i)%init(blocks(1)%mesh, proc%ngb(i)%orient, dtype,               &
                                      host_id=proc%id_model, ngb_id=proc%ngb(i)%id, lon_hw=lon_hw)
        end select
      end do
    end if

  end subroutine latlon_process_init_stage1

  subroutine latlon_process_final()

    integer i

    if (allocated(blocks)) then
      do i = 1, size(blocks)
        call blocks(i)%clear()
      end do
      deallocate(blocks)
    end if

    call proc%clear()

  end subroutine latlon_process_final

end module latlon_process_mod
