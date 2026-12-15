! Copyright (c) 2026, The Neko Authors
! All rights reserved.
!
! Redistribution and use in source and binary forms, with or without
! modification, are permitted provided that the following conditions
! are met:
!
!   * Redistributions of source code must retain the above copyright
!     notice, this list of conditions and the following disclaimer.
!
!   * Redistributions in binary form must reproduce the above
!     copyright notice, this list of conditions and the following
!     disclaimer in the documentation and/or other materials provided
!     with the distribution.
!
!   * Neither the name of the authors nor the names of its
!     contributors may be used to endorse or promote products derived
!     from this software without specific prior written permission.
!
! THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
! "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
! LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
! FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
! COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
! INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
! BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
! LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
! CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
! LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN
! ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
! POSSIBILITY OF SUCH DAMAGE.
!
!> VTKHDF file format
module vtkhdf_file
  use num_types, only : rp, sp, dp, qp, i8
  use generic_file, only : generic_file_t
  use checkpoint, only : chkp_t
  use utils, only : neko_error, neko_warning, filename_split, &
       nonlinear_index, linear_index, mkdir
  use mesh, only : mesh_t
  use field, only : field_t
  use field_list, only : field_list_t
  use field_series, only : field_series_t, field_series_ptr_t
  use dofmap, only : dofmap_t
  use space, only : space_t, GLL
  use interpolation, only : interpolator_t
  use logger, only : neko_log
  use comm, only : pe_rank, pe_size, NEKO_COMM
  use device, only : DEVICE_TO_HOST, HOST_TO_DEVICE
  use mpi_f08, only : MPI_INFO_NULL, MPI_Allreduce, MPI_Allgather, &
       MPI_IN_PLACE, MPI_INTEGER8, MPI_SUM, MPI_MAX, MPI_Comm_size, &
       MPI_Exscan, MPI_Barrier, MPI_Bcast, MPI_LOGICAL, MPI_LAND
  use vtk, only : vtk_ordering
  use hdf5_session, only : hdf5_session_init, hdf5_session_finalize
#ifdef HAVE_HDF5
  use hdf5, only : &
       hid_t, hsize_t, size_t, &
       h5fcreate_f, h5fopen_f, h5fclose_f, h5fflush_f, h5fget_obj_count_f, &
       H5F_OBJ_ALL_F, H5F_SCOPE_GLOBAL_F, &
       h5gcreate_f, h5gopen_f, h5gclose_f, &
       h5acreate_f, h5aopen_f, h5awrite_f, h5aread_f, h5aclose_f, h5aexists_f, &
       h5aopen_by_name_f, &
       h5dcreate_f, h5dopen_f, h5dwrite_f, h5dread_f, h5dclose_f, &
       h5dget_create_plist_f, h5dget_type_f, h5tequal_f, &
       h5tcopy_f, h5tclose_f, h5tset_strpad_f, h5tset_size_f, &
       h5screate_f, h5screate_simple_f, h5sclose_f, &
       h5sselect_hyperslab_f, h5sselect_all_f, h5sget_simple_extent_dims_f, &
       h5sget_simple_extent_ndims_f, &
       h5dget_space_f, h5dset_extent_f, &
       h5pcreate_f, h5pclose_f, h5pset_fapl_mpio_f, h5pset_dxpl_mpio_f, &
       h5pget_virtual_count_f, h5pget_virtual_filename_f, h5pget_layout_f, &
       h5lexists_f, h5ldelete_f, &
       H5P_FILE_ACCESS_F, H5P_DATASET_XFER_F, H5P_DATASET_CREATE_F, &
       H5F_ACC_TRUNC_F, H5F_ACC_RDWR_F, H5F_ACC_RDONLY_F, h5pset_chunk_f, &
       H5T_STD_U8LE, H5T_NATIVE_INTEGER, H5T_FORTRAN_S1, H5T_STR_NULLTERM_F, &
       h5kind_to_type, H5_REAL_KIND, H5_INTEGER_KIND, h5pset_virtual_f, &
       H5S_SCALAR_F, H5S_SELECT_SET_F, H5FD_MPIO_COLLECTIVE_F, h5p_default_f, &
       H5S_UNLIMITED_F, H5D_VIRTUAL_F
#endif
  implicit none
  private

  !> Interface for HDF5 files
  type, public, extends(generic_file_t) :: vtkhdf_file_t
     logical :: amr_enabled = .false.
     logical :: subdivide = .false.
     logical :: enable_VDS = .false.
     integer :: precision = -1
   contains
     procedure :: get_vtkhdf_fname => vtkhdf_file_get_fname
     procedure :: get_next_output_fname => vtkhdf_file_get_next_output_fname
     procedure :: read => vtkhdf_file_read
     procedure :: write => vtkhdf_file_write
     procedure :: set_overwrite => vtkhdf_file_set_overwrite
     procedure :: enable_amr => vtkhdf_file_enable_amr
     procedure :: set_precision => vtkhdf_file_set_precision
     procedure :: set_subdivide => vtkhdf_file_set_subdivide
  end type vtkhdf_file_t

  integer, dimension(2), parameter :: vtkhdf_version = [2, 6]

contains

  ! -------------------------------------------------------------------------- !
  ! Well defined subroutines

  !> Set the overwrite flag for HDF5 files
  subroutine vtkhdf_file_set_overwrite(this, overwrite)
    class(vtkhdf_file_t), intent(inout) :: this
    logical, intent(in) :: overwrite
    this%overwrite = overwrite
  end subroutine vtkhdf_file_set_overwrite

  !> Enable support for Adaptive Mesh Refinement
  subroutine vtkhdf_file_enable_amr(this)
    class(vtkhdf_file_t), intent(inout) :: this
    this%amr_enabled = .false.
  end subroutine vtkhdf_file_enable_amr

  !> Set the precision for VTKHDF output (single or double)
  subroutine vtkhdf_file_set_precision(this, precision)
    class(vtkhdf_file_t), intent(inout) :: this
    integer, intent(in) :: precision
    this%precision = precision
  end subroutine vtkhdf_file_set_precision

  !> Return the file name with the start counter.
  function vtkhdf_file_get_fname(this) result(base_fname)
    class(vtkhdf_file_t), intent(in) :: this
    character(len=1024) :: base_fname
    character(len=1024) :: fname
    character(len=1024) :: path, name, suffix

    fname = trim(this%get_base_fname())
    call filename_split(fname, path, name, suffix)

    write(base_fname, '(A,A,"_",I0,A)') &
         trim(path), trim(name), this%get_start_counter(), trim(suffix)

  end function vtkhdf_file_get_fname

  !> Get the physical file name generated by the next write.
  function vtkhdf_file_get_next_output_fname(this) result(fname)
    class(vtkhdf_file_t), intent(in) :: this
    character(len=1024) :: fname

    fname = this%get_vtkhdf_fname()

  end function vtkhdf_file_get_next_output_fname

  !> Enable or disable subdivision of spectral elements into linear sub-cells.
  !! When subdivision is enabled, each spectral element is written as multiple
  !! linear VTK cells (VTK_HEXAHEDRON in 3D, VTK_QUAD in 2D) with connectivity
  !! corresponding to the tensor-product grid of the spectral element.
  !! @param subdivide Whether to subdivide into linear sub-cells.
  subroutine vtkhdf_file_set_subdivide(this, subdivide)
    class(vtkhdf_file_t), intent(inout) :: this
    logical, intent(in) :: subdivide
    this%subdivide = subdivide
  end subroutine vtkhdf_file_set_subdivide

#ifdef HAVE_HDF5
  ! -------------------------------------------------------------------------- !
  ! HDF5 Required subroutines

  !> Write data in HDF5 format following official VTKHDF UnstructuredGrid
  !! specification
  subroutine vtkhdf_file_write(this, data, t)
    class(vtkhdf_file_t), intent(inout) :: this
    class(*), target, intent(in) :: data
    real(kind=dp), intent(in), optional :: t
    type(mesh_t), pointer :: msh
    type(dofmap_t), pointer :: dof
    type(field_list_t) :: fields
    integer :: ierr, mpi_info, mpi_comm, i, n_fields
    integer(hid_t) :: plist_id, file_id, attr_id, vtkhdf_grp
    integer(hid_t) :: filespace, H5T_NEKO_STRING
    integer(hsize_t), dimension(1) :: vdims
    integer(size_t) :: type_len
    integer :: lx, ly, lz
    integer :: local_points, local_cells, local_conn
    integer, allocatable :: part_points(:), part_cells(:), part_conns(:)
    character(len=1024) :: fname
    character(len=16) :: type_str
    logical :: exists
    integer :: counter

    ! Determine mesh and field data
    select type(data)
    type is (field_t)
       msh => data%msh
       dof => data%dof
       n_fields = 1
       call fields%init(1)
       ! Call the specific bindings; resolving the assign generic here
       ! requires matching a TARGET actual to a POINTER, INTENT(IN) dummy
       ! (F2008), which the Fujitsu compiler rejects
       call fields%assign_to_field(1, data)
    type is (field_list_t)
       msh => data%msh(1)
       dof => data%dof(1)
       call fields%assign_to_list(data)
    class default
       call neko_error('Invalid data type for vtkhdf_file_write')
    end select

    ! Check conditions to ensure the input data is supported.
    if (.not. associated(msh)) then
       call neko_error('Mesh must be associated for vtkhdf_file_write')
    end if
    if (dof%Xh%lx .lt. 2 .or. dof%Xh%ly .lt. 2) then
       call neko_error('VTKHDF linear output requires lx, ly >= 2')
    end if
    if (msh%gdim .eq. 3 .and. dof%Xh%lz .lt. 2) then
       call neko_error('VTKHDF linear output requires lz >= 2 in 3D')
    end if
    if (msh%gdim .lt. 2 .or. msh%gdim .gt. 3) then
       call neko_error('VTKHDF output only supports 2D and 3D meshes')
    end if

    ! Ensure precision is set and are valid.
    if (this%precision .gt. rp) then
       this%precision = rp
       call neko_warning('Requested precision is higher than working precision')
    else if (this%precision .eq. -1) then
       this%precision = rp
    end if

    call this%increment_counter()
    fname = trim(this%get_vtkhdf_fname())
    counter = this%get_counter() - this%get_start_counter()

    mpi_info = MPI_INFO_NULL%mpi_val
    mpi_comm = NEKO_COMM%mpi_val

    call hdf5_session_init()
    call h5pcreate_f(H5P_FILE_ACCESS_F, plist_id, ierr)
    call h5pset_fapl_mpio_f(plist_id, mpi_comm, mpi_info, ierr)

    if (counter .eq. 0) then
       ! First write: always create a fresh file to avoid stale data
       call h5fcreate_f(fname, H5F_ACC_TRUNC_F, &
            file_id, ierr, access_prp = plist_id)
    else
       call h5fopen_f(fname, H5F_ACC_RDWR_F, file_id, ierr, &
            access_prp = plist_id)
    end if

    ! Create/open VTKHDF root group with vtkhdf_version and type attributes
    call h5lexists_f(file_id, "VTKHDF", exists, ierr)
    if (exists) then
       call h5gopen_f(file_id, "VTKHDF", vtkhdf_grp, ierr)
    else
       call h5gcreate_f(file_id, "VTKHDF", vtkhdf_grp, ierr)

       ! Write Version attribute
       vdims = 2_hsize_t
       call h5screate_simple_f(1, vdims, filespace, ierr)
       call h5acreate_f(vtkhdf_grp, "Version", H5T_NATIVE_INTEGER, filespace, &
            attr_id, ierr)
       call h5awrite_f(attr_id, H5T_NATIVE_INTEGER, vtkhdf_version, vdims, ierr)
       call h5aclose_f(attr_id, ierr)
       call h5sclose_f(filespace, ierr)

       ! Write Type attribute "UnstructuredGrid" as a fixed-length string
       type_str = "UnstructuredGrid"
       type_len = int(len_trim(type_str), kind=size_t)
       vdims = 1_hsize_t
       call h5screate_f(H5S_SCALAR_F, filespace, ierr)

       call h5tcopy_f(H5T_FORTRAN_S1, H5T_NEKO_STRING, ierr)
       call h5tset_size_f(H5T_NEKO_STRING, type_len, ierr)
       call h5tset_strpad_f(H5T_NEKO_STRING, H5T_STR_NULLTERM_F, ierr)

       call h5acreate_f(vtkhdf_grp, "Type", H5T_NEKO_STRING, filespace, &
            attr_id, ierr)
       call h5awrite_f(attr_id, H5T_NEKO_STRING, [type_str], vdims, ierr)
       call h5aclose_f(attr_id, ierr)

       call h5tclose_f(H5T_NEKO_STRING, ierr)
       call h5sclose_f(filespace, ierr)
    end if

    if (present(t)) then
       call vtkhdf_write_steps(vtkhdf_grp, counter, t)
    end if

    if (associated(msh)) then
       call vtkhdf_write_mesh(vtkhdf_grp, dof, msh, &
            this%amr_enabled, counter, this%subdivide, t)
    end if

    ! Write field data in PointData group
    if (fields%size() .gt. 0) then
       call vtkhdf_write_pointdata(vtkhdf_grp, fields, this%precision, &
            counter, fname, t)
    end if

    call h5gclose_f(vtkhdf_grp, ierr)
    call h5pclose_f(plist_id, ierr)

    ! A leaked id defers the real (weak) close indefinitely, so the
    ! metadata cache would never reach disk; flush explicitly and warn
    ! if anything besides the file itself is still open.
    block
      integer(size_t) :: obj_count
      character(len=80) :: wrn_buf
      call h5fget_obj_count_f(file_id, H5F_OBJ_ALL_F, obj_count, ierr)
      if (obj_count .gt. 1_size_t .and. pe_rank .eq. 0) then
         write(wrn_buf, '(A,I0,A)') 'VTKHDF: ', obj_count - 1, &
              ' HDF5 id(s) still open at file close'
         call neko_warning(trim(wrn_buf))
      end if
    end block
    call h5fflush_f(file_id, H5F_SCOPE_GLOBAL_F, ierr)
    call h5fclose_f(file_id, ierr)
    call hdf5_session_finalize()

    call fields%free()

  end subroutine vtkhdf_file_write

  ! -------------------------------------------------------------------------- !
  ! Internal helper subroutines for VTKHDF writing

  !> Write mesh geometry datasets to the VTKHDF group.
  !! Writes NumberOfPoints, NumberOfCells, NumberOfConnectivityIds,
  !! Points, Connectivity, Offsets, and Types datasets.
  !! @param vtkhdf_grp HDF5 group ID for VTKHDF root group
  !! @param dof Dofmap for coordinate data
  !! @param msh Mesh object
  !! @param amr AMR flag to determine if mesh should be rewritten at every time
  !!            step
  !! @param t Optional time value for time-dependent mesh output (e.g. for AMR)
  subroutine vtkhdf_write_mesh(vtkhdf_grp, dof, msh, amr, counter, subdivide, t)
    type(dofmap_t), intent(in) :: dof
    type(mesh_t), intent(in) :: msh
    integer(hid_t), intent(in) :: vtkhdf_grp
    logical, intent(in) :: amr
    integer, intent(in) :: counter
    logical, intent(in) :: subdivide
    real(kind=dp), intent(in), optional :: t

    integer(kind=1) :: VTK_cell_type
    integer :: ierr, i, ii, jj, kk, el, local_idx
    integer :: lx, ly, lz, npts_per_cell, nodes_per_cell, cells_per_element
    integer :: local_points, local_cells, local_conn
    integer(kind=i8) :: total_points, total_cells, total_conn
    integer(kind=i8) :: point_offset, max_local_points
    integer(kind=i8) :: total_offsets, cell_offset, conn_offset, offsets_offset
    integer(kind=i8) :: max_local_cells, max_local_conn
    integer(hid_t) :: xf_id, dset_id, dcpl_id, grp_id, attr_id
    integer(hid_t) :: filespace, memspace, H5T_NEKO_DOUBLE
    integer(hsize_t), dimension(1) :: dcount, vdims, maxdims, doffset, chunkdims
    integer(hsize_t), dimension(2) :: dcount2, vdims2, maxdims2, doffset2
    integer(kind=i8) :: i8_value
    logical :: exists, write_points
    integer(kind=i8), dimension(3) :: component_sizes
    integer(kind=i8), dimension(3) :: component_offsets
    integer(kind=i8), dimension(3) :: component_max_sizes

    lx = dof%Xh%lx
    ly = dof%Xh%ly
    lz = dof%Xh%lz

    if (subdivide .and. msh%gdim .eq. 3) then
       VTK_cell_type = int(12, kind=1) ! VTK_HEXAHEDRON
       cells_per_element = (lx - 1) * (ly - 1) * (lz - 1)
       nodes_per_cell = 8
    else if (subdivide .and. msh%gdim .eq. 2) then
       VTK_cell_type = int(9, kind=1) ! VTK_QUAD
       cells_per_element = (lx - 1) * (ly - 1)
       nodes_per_cell = 4
    else if (msh%gdim .eq. 3) then
       VTK_cell_type = int(72, kind=1) ! VTK_LAGRANGE_HEXAHEDRON
       cells_per_element = 1
       nodes_per_cell = lx * ly * lz
    else if (msh%gdim .eq. 2) then
       VTK_cell_type = int(70, kind=1) ! VTK_LAGRANGE_QUADRILATERAL
       cells_per_element = 1
       nodes_per_cell = lx * ly
    end if

    ! --- Build the number of cells and the connectivity
    local_points = dof%size()
    local_cells = msh%nelv * cells_per_element

    ! Connectivity and Offsets hold part-local values, stored as default
    ! integers, so unlike the global totals these must fit one on each rank.
    if (int(local_cells, i8) * int(nodes_per_cell, i8) .gt. &
         int(huge(local_conn), i8)) then
       call neko_error('VTKHDF: connectivity of a rank exceeds the range ' // &
            'of a default integer')
    end if
    local_conn = local_cells * nodes_per_cell

    total_points = dof%global_size()
    total_cells = int(msh%glb_nelv, i8) * int(cells_per_element, i8)
    total_conn = total_cells * int(nodes_per_cell, i8)

    component_sizes = [int(local_points, i8), int(local_cells, i8), &
         int(local_conn, i8)]
    component_offsets = 0_i8
    component_max_sizes = 0_i8

    call MPI_Exscan(component_sizes, component_offsets, 3, MPI_INTEGER8, &
         MPI_SUM, NEKO_COMM, ierr)
    call MPI_Allreduce(component_sizes, component_max_sizes, 3, MPI_INTEGER8, &
         MPI_MAX, NEKO_COMM, ierr)

    point_offset = component_offsets(1)
    cell_offset = component_offsets(2)
    conn_offset = component_offsets(3)
    max_local_points = component_max_sizes(1)
    max_local_cells = component_max_sizes(2)
    max_local_conn = component_max_sizes(3)

    offsets_offset = cell_offset + pe_rank
    total_offsets = total_cells + pe_size

    ! Create collective transfer property list
    call h5pcreate_f(H5P_DATASET_XFER_F, xf_id, ierr)
    call h5pset_dxpl_mpio_f(xf_id, H5FD_MPIO_COLLECTIVE_F, ierr)

    ! --- NumberOfPoints, NumberOfCells, NumberOfConnectivityIds ---
    ! These datasets must accumulate nPieces entries per timestep,
    ! giving a total size of nSteps * nPieces. VTK's reader computes
    ! numberOfPieces = dims[0] / nSteps, so missing entries cause
    ! garbage reads. A file without time steps holds a single step, which
    ! a later write without a time overwrites.
    block
      integer(hsize_t), dimension(1) :: nof_dims, nof_maxdims
      integer(hsize_t), dimension(1) :: nof_count, nof_offset, nof_chunk
      integer(hid_t) :: nof_filespace, nof_memspace, nof_dcpl
      integer(kind=i8) :: nof_values(3)
      integer :: nof_step

      nof_step = 0
      if (present(t)) nof_step = counter
      nof_count(1) = 1_hsize_t
      nof_offset(1) = int(nof_step, hsize_t) * int(pe_size, hsize_t) &
           + int(pe_rank, hsize_t)
      nof_chunk(1) = max(1_hsize_t, int(pe_size, hsize_t))
      nof_values = [int(local_points, kind=i8), int(local_cells, kind=i8), &
           int(local_conn, kind=i8)]

      call h5pcreate_f(H5P_DATASET_CREATE_F, nof_dcpl, ierr)
      call h5pset_chunk_f(nof_dcpl, 1, nof_chunk, ierr)

      call vtkhdf_write_numberof(vtkhdf_grp, "NumberOfPoints", &
           nof_values(1), nof_offset, nof_count, nof_dcpl, &
           nof_step, xf_id, ierr)
      call vtkhdf_write_numberof(vtkhdf_grp, "NumberOfCells", &
           nof_values(2), nof_offset, nof_count, nof_dcpl, &
           nof_step, xf_id, ierr)
      call vtkhdf_write_numberof(vtkhdf_grp, "NumberOfConnectivityIds", &
           nof_values(3), nof_offset, nof_count, nof_dcpl, &
           nof_step, xf_id, ierr)

      call h5pclose_f(nof_dcpl, ierr)
    end block

    ! --- Points dataset (global coordinates) ---
    ! A temporal file keeps the points of its first step. A file without
    ! time steps is rewritten, and its points with it, in place if their
    ! number is unchanged.
    vdims2 = [3_hsize_t, int(total_points, hsize_t)]
    H5T_NEKO_DOUBLE = h5kind_to_type(dp, H5_REAL_KIND)
    if (present(t)) then
       call h5lexists_f(vtkhdf_grp, "Points", exists, ierr)
       write_points = .not. exists
    else
       call vtkhdf_prepare_rewrite(vtkhdf_grp, "Points", vdims2, &
            H5T_NEKO_DOUBLE, exists)
       write_points = .true.
    end if

    if (write_points) then

       maxdims2 = [3_hsize_t, H5S_UNLIMITED_F]
       chunkdims(1) = vtkhdf_chunk_extent(max_local_points, total_points, &
            3 * storage_size(1.0_dp) / 8)
       dcount2 = [3_hsize_t, int(local_points, hsize_t)]
       doffset2 = [0_hsize_t, int(point_offset, hsize_t)]

       call h5pcreate_f(H5P_DATASET_CREATE_F, dcpl_id, ierr)
       call h5screate_simple_f(2, dcount2, memspace, ierr)
       call h5screate_simple_f(2, vdims2, filespace, ierr, maxdims2)

       if (exists) then
          call h5dopen_f(vtkhdf_grp, "Points", dset_id, ierr)
       else
          call h5pset_chunk_f(dcpl_id, 2, [3_hsize_t, chunkdims(1)], ierr)
          call h5dcreate_f(vtkhdf_grp, "Points", H5T_NEKO_DOUBLE, &
               filespace, dset_id, ierr, dcpl_id = dcpl_id)
       end if
       call h5sselect_hyperslab_f(filespace, H5S_SELECT_SET_F, &
            doffset2, dcount2, ierr)

       block
         real(kind=dp), allocatable :: coords(:,:)

         allocate(coords(3, local_points))
         do concurrent (local_idx = 1:local_points)
            block
              integer :: idx(4)
              real(kind=dp) :: x, y, z
              idx = nonlinear_index(local_idx, lx, ly, lz)

              x = real(dof%x%x(idx(1), idx(2), idx(3), idx(4)), dp)
              y = real(dof%y%x(idx(1), idx(2), idx(3), idx(4)), dp)
              z = real(dof%z%x(idx(1), idx(2), idx(3), idx(4)), dp)

              coords(1, local_idx) = x
              coords(2, local_idx) = y
              coords(3, local_idx) = z
            end block
         end do
         call h5dwrite_f(dset_id, H5T_NEKO_DOUBLE, coords, dcount2, ierr, &
              file_space_id = filespace, mem_space_id = memspace, &
              xfer_prp = xf_id)
         deallocate(coords)
       end block

       call h5dclose_f(dset_id, ierr)
       call h5sclose_f(filespace, ierr)
       call h5sclose_f(memspace, ierr)
       call h5pclose_f(dcpl_id, ierr)
    end if

    ! --- Connectivity dataset ---
    call h5lexists_f(vtkhdf_grp, "Connectivity", exists, ierr)
    if (exists) call h5ldelete_f(vtkhdf_grp, "Connectivity", ierr)

    vdims = int(total_conn, hsize_t)
    maxdims = H5S_UNLIMITED_F
    chunkdims = vtkhdf_chunk_extent(max_local_conn, total_conn, &
         storage_size(local_conn) / 8)
    dcount = int(local_conn, hsize_t)
    doffset = int(conn_offset, hsize_t)

    call h5pcreate_f(H5P_DATASET_CREATE_F, dcpl_id, ierr)
    call h5screate_simple_f(1, dcount, memspace, ierr)
    call h5screate_simple_f(1, vdims, filespace, ierr, maxdims)

    call h5pset_chunk_f(dcpl_id, 1, chunkdims, ierr)
    call h5dcreate_f(vtkhdf_grp, "Connectivity", H5T_NATIVE_INTEGER, &
         filespace, dset_id, ierr, dcpl_id = dcpl_id)
    call h5sselect_hyperslab_f(filespace, H5S_SELECT_SET_F, &
         doffset, dcount, ierr)

    block
      integer, allocatable :: connectivity(:)

      allocate(connectivity(local_conn))
      call vtkhdf_build_connectivity(connectivity, VTK_cell_type, msh, dof, &
           subdivide)
      call h5dwrite_f(dset_id, H5T_NATIVE_INTEGER, connectivity, dcount, &
           ierr, file_space_id = filespace, mem_space_id = memspace, &
           xfer_prp = xf_id)
      deallocate(connectivity)
    end block

    call h5dclose_f(dset_id, ierr)
    call h5sclose_f(filespace, ierr)
    call h5sclose_f(memspace, ierr)
    call h5pclose_f(dcpl_id, ierr)

    ! --- Offsets dataset ---
    call h5lexists_f(vtkhdf_grp, "Offsets", exists, ierr)
    if (exists) call h5ldelete_f(vtkhdf_grp, "Offsets", ierr)

    vdims = int(total_offsets, hsize_t)
    maxdims = H5S_UNLIMITED_F
    chunkdims = vtkhdf_chunk_extent(max_local_cells + 1_i8, total_offsets, &
         storage_size(local_conn) / 8)
    dcount = int(local_cells + 1, hsize_t)
    doffset = int(offsets_offset, hsize_t)

    call h5pcreate_f(H5P_DATASET_CREATE_F, dcpl_id, ierr)
    call h5screate_simple_f(1, dcount, memspace, ierr)
    call h5screate_simple_f(1, vdims, filespace, ierr, maxdims)

    call h5pset_chunk_f(dcpl_id, 1, chunkdims, ierr)
    call h5dcreate_f(vtkhdf_grp, "Offsets", H5T_NATIVE_INTEGER, &
         filespace, dset_id, ierr, dcpl_id = dcpl_id)
    call h5sselect_hyperslab_f(filespace, H5S_SELECT_SET_F, &
         doffset, dcount, ierr)

    block
      integer, allocatable :: offsets(:)

      allocate(offsets(local_cells + 1))
      do concurrent (i = 1:local_cells)
         offsets(i) = (i - 1) * nodes_per_cell
      end do
      offsets(local_cells + 1) = local_conn
      call h5dwrite_f(dset_id, H5T_NATIVE_INTEGER, offsets, dcount, ierr, &
           file_space_id = filespace, mem_space_id = memspace, xfer_prp = xf_id)
      deallocate(offsets)
    end block

    call h5dclose_f(dset_id, ierr)
    call h5sclose_f(filespace, ierr)
    call h5sclose_f(memspace, ierr)
    call h5pclose_f(dcpl_id, ierr)

    ! --- Types dataset (VTK cell types) ---
    call h5lexists_f(vtkhdf_grp, "Types", exists, ierr)
    if (exists) call h5ldelete_f(vtkhdf_grp, "Types", ierr)

    vdims = int(total_cells, hsize_t)
    maxdims = H5S_UNLIMITED_F
    chunkdims = vtkhdf_chunk_extent(max_local_cells, total_cells, &
         storage_size(VTK_cell_type) / 8)
    dcount = int(local_cells, hsize_t)
    doffset = int(cell_offset, hsize_t)

    call h5pcreate_f(H5P_DATASET_CREATE_F, dcpl_id, ierr)
    call h5screate_simple_f(1, dcount, memspace, ierr)
    call h5screate_simple_f(1, vdims, filespace, ierr, maxdims)

    call h5pset_chunk_f(dcpl_id, 1, chunkdims, ierr)
    call h5dcreate_f(vtkhdf_grp, "Types", H5T_STD_U8LE, &
         filespace, dset_id, ierr, dcpl_id = dcpl_id)
    call h5sselect_hyperslab_f(filespace, H5S_SELECT_SET_F, &
         doffset, dcount, ierr)

    block
      integer(kind=1), allocatable :: cell_types(:)
      allocate(cell_types(local_cells), source=VTK_cell_type)
      call h5dwrite_f(dset_id, H5T_STD_U8LE, cell_types, dcount, ierr, &
           file_space_id = filespace, mem_space_id = memspace, xfer_prp = xf_id)
      deallocate(cell_types)
    end block

    call h5dclose_f(dset_id, ierr)
    call h5sclose_f(filespace, ierr)
    call h5sclose_f(memspace, ierr)
    call h5pclose_f(dcpl_id, ierr)

    if (present(t)) then
       ! Open Steps group
       call h5gopen_f(vtkhdf_grp, "Steps", grp_id, ierr)

       ! --- NumberOfParts ---
       call vtkhdf_write_i8_at(grp_id, "NumberOfParts", int(pe_size, kind=i8), &
            counter)

       ! --- PartOffsets ---
       i8_value = 0_i8
       if (amr) then
          i8_value = int(counter - 1, kind=i8) * int(pe_size, kind=i8)
          call vtkhdf_write_i8_at(grp_id, "PartOffsets", i8_value, counter)

          i8_value = int(counter - 1, kind=i8) * int(total_points, kind=i8)
          call vtkhdf_write_i8_at(grp_id, "PointOffsets", i8_value, counter)

          i8_value = int(counter - 1, kind=i8) * int(total_cells, kind=i8)
          call vtkhdf_write_i8_at(grp_id, "CellOffsets", i8_value, counter)

          i8_value = int(counter - 1, kind=i8) * int(total_conn, kind=i8)
          call vtkhdf_write_i8_at(grp_id, "ConnectivityIdOffsets", i8_value, &
               counter)

       else
          i8_value = 0_i8
          call vtkhdf_write_i8_at(grp_id, "PartOffsets", i8_value, counter)
          call vtkhdf_write_i8_at(grp_id, "PointOffsets", i8_value, counter)
          call vtkhdf_write_i8_at(grp_id, "CellOffsets", i8_value, counter)
          call vtkhdf_write_i8_at(grp_id, "ConnectivityIdOffsets", i8_value, &
               counter)
       end if

       call h5gclose_f(grp_id, ierr)
    end if

    call h5pclose_f(xf_id, ierr)

  end subroutine vtkhdf_write_mesh

  !> Write temporal Steps group metadata to the VTKHDF group.
  !! Writes Values, NumberOfParts, PartOffsets, PointOffsets,
  !! CellOffsets, ConnectivityIdOffsets datasets, and NSteps attribute.
  !! @param vtkhdf_grp HDF5 group ID for VTKHDF root group
  !! @param t Current simulation time
  !! @param counter Current counter for how many steps have been written.
  subroutine vtkhdf_write_steps(vtkhdf_grp, counter, t)
    integer(hid_t), intent(in) :: vtkhdf_grp
    integer, intent(in) :: counter
    real(kind=dp), intent(in) :: t

    integer(hid_t) :: xf_id, H5T_NEKO_DOUBLE
    integer :: ierr
    integer(hid_t) :: grp_id, dset_id, dcpl_id, filespace, memspace, attr_id
    integer(hsize_t), dimension(1) :: step_dims, step_maxdims
    integer(hsize_t), dimension(1) :: step_count, step_offset, chunkdims, ddim
    real(kind=dp), dimension(1) :: time_value
    integer(kind=i8) :: i8_value
    logical :: exists, attr_exists

    ! Create collective transfer property list
    call h5pcreate_f(H5P_DATASET_XFER_F, xf_id, ierr)
    call h5pset_dxpl_mpio_f(xf_id, H5FD_MPIO_COLLECTIVE_F, ierr)
    H5T_NEKO_DOUBLE = h5kind_to_type(dp, H5_REAL_KIND)

    ! Create or open Steps group
    call h5lexists_f(vtkhdf_grp, "Steps", exists, ierr)
    if (exists) then
       call h5gopen_f(vtkhdf_grp, "Steps", grp_id, ierr)
    else
       call h5gcreate_f(vtkhdf_grp, "Steps", grp_id, ierr)
    end if

    ! --- Values dataset (time values, real type) ---
    call h5lexists_f(grp_id, "Values", exists, ierr)
    if (exists) then
       call h5dopen_f(grp_id, "Values", dset_id, ierr)
       call h5dget_space_f(dset_id, filespace, ierr)
       call h5sget_simple_extent_dims_f(filespace, step_dims, step_maxdims, &
            ierr)
       call h5sclose_f(filespace, ierr)

       ! We have not written this timestep yet, expand the array
       if (step_dims(1) .eq. int(counter, hsize_t)) then
          step_dims(1) = int(counter + 1, hsize_t)
          call h5dset_extent_f(dset_id, step_dims, ierr)
       else if (step_dims(1) .lt. int(counter, hsize_t)) then
          call neko_error("VTKHDF: Time steps written out of order.")
       end if
    else
       step_dims(1) = 1_hsize_t
       step_maxdims(1) = H5S_UNLIMITED_F
       chunkdims(1) = 1_hsize_t

       call h5screate_simple_f(1, step_dims, filespace, ierr, step_maxdims)
       call h5pcreate_f(H5P_DATASET_CREATE_F, dcpl_id, ierr)
       call h5pset_chunk_f(dcpl_id, 1, chunkdims, ierr)
       call h5dcreate_f(grp_id, "Values", H5T_NEKO_DOUBLE, &
            filespace, dset_id, ierr, dcpl_id = dcpl_id)
       call h5sclose_f(filespace, ierr)
       call h5pclose_f(dcpl_id, ierr)
    end if

    step_count(1) = 1_hsize_t
    step_offset(1) = int(counter, hsize_t)

    call h5dget_space_f(dset_id, filespace, ierr)
    call h5screate_simple_f(1, step_count, memspace, ierr)
    call h5sselect_hyperslab_f(filespace, H5S_SELECT_SET_F, &
         step_offset, step_count, ierr)

    time_value(1) = t
    call h5dwrite_f(dset_id, H5T_NEKO_DOUBLE, time_value, step_count, ierr, &
         file_space_id = filespace, mem_space_id = memspace, xfer_prp = xf_id)

    call h5sclose_f(memspace, ierr)
    call h5sclose_f(filespace, ierr)
    call h5dclose_f(dset_id, ierr)

    ! --- NSteps attribute ---
    ddim(1) = 1_hsize_t
    call h5aexists_f(grp_id, "NSteps", attr_exists, ierr)
    if (attr_exists) then
       call h5aopen_f(grp_id, "NSteps", attr_id, ierr)
    else
       call h5screate_f(H5S_SCALAR_F, filespace, ierr)
       call h5acreate_f(grp_id, "NSteps", H5T_NATIVE_INTEGER, filespace, &
            attr_id, ierr, h5p_default_f, h5p_default_f)
       call h5sclose_f(filespace, ierr)
    end if

    call h5awrite_f(attr_id, H5T_NATIVE_INTEGER, counter + 1, ddim, ierr)

    call h5aclose_f(attr_id, ierr)
    call h5gclose_f(grp_id, ierr)
    call h5pclose_f(xf_id, ierr)

  end subroutine vtkhdf_write_steps

  !> Write field data into the VTKHDF PointData group.
  !! Groups u, v, w fields into a 3-component Velocity vector dataset.
  !! All other fields are written as scalar datasets.
  !! For temporal output (when t is present), each timestep's data is stored
  !! in a separate external HDF5 file and the main file uses HDF5 Virtual
  !! Datasets (VDS) with printf-style source file patterns to map them.
  !! For non-temporal output (when t is absent), fields are written directly
  !! into the main file's PointData group as regular datasets.
  !! @param vtkhdf_grp Root VTKHDF group
  !! @param fields Field list containing the fields to write.
  !! @param precision Output precision
  !! @param counter Current timestep counter
  !! @param fname Main VTKHDF file path (used to derive external file names)
  !! @param t Current simulation time (optional, for temporal output)
  subroutine vtkhdf_write_pointdata(vtkhdf_grp, fields, precision, counter, &
       fname, t)
    integer(hid_t), intent(in) :: vtkhdf_grp
    type(field_list_t), intent(inout) :: fields
    integer, intent(in) :: precision
    integer, intent(in) :: counter
    character(len=*), intent(in) :: fname
    real(kind=dp), intent(in), optional :: t

    integer(kind=i8) :: time_offset, point_offset, total_points
    integer :: local_points
    integer(hid_t) :: precision_hdf
    integer :: ierr, i, j
    integer :: n_fields
    integer(hid_t) :: pointdata_grp, grp_id, step_grp_id
    integer(hid_t) :: dset_id, dcpl_id, filespace
    integer(hsize_t), dimension(1) :: pd_dims1, pd_maxdims1
    integer(hsize_t), dimension(2) :: pd_dims2, pd_maxdims2
    type(field_t), pointer :: u, v, w
    character(len=128) :: field_name
    logical :: exists, is_vector

    ! VDS and per-timestep external file variables
    character(len=1024) :: ext_fname, ext_path, src_pattern
    character(len=1024) :: main_path, main_name, main_suffix
    integer(hid_t) :: ext_file_id, ext_plist_id, vds_src_space
    integer(hid_t) :: write_target, attr_id, H5T_NEKO_STRING
    integer :: mpi_info, mpi_comm

    ! Collected field info for VDS phase
    integer :: fields_written
    character(len=128), allocatable :: name_list(:)
    logical, allocatable :: vector_list(:)

    mpi_info = MPI_INFO_NULL%mpi_val
    mpi_comm = NEKO_COMM%mpi_val

    n_fields = fields%size()

    ! Compute local/global point counts and MPI offsets
    local_points = fields%item_size(1)
    total_points = fields%items(1)%ptr%dof%global_size()
    point_offset = vtkhdf_rank_offset(local_points)

    ! Sync all the fields
    do i = 1, n_fields
       if (associated(fields%items(i)%ptr)) then
          call fields%items(i)%ptr%copy_from(DEVICE_TO_HOST, sync = i .eq. n_fields)
       end if
    end do

    fields_written = 0
    allocate(name_list(n_fields))
    allocate(vector_list(n_fields))

    ! Create PointData group if missing
    call h5lexists_f(vtkhdf_grp, "PointData", exists, ierr)
    if (.not. exists) then
       call h5gcreate_f(vtkhdf_grp, "PointData", pointdata_grp, ierr)
       call h5gclose_f(pointdata_grp, ierr)
    end if

    ! ------------------------------------------------------------------------ !
    ! Construct the target where data is written

    if (present(t)) then

       ! Derive base path from main filename for external files
       call filename_split(fname, main_path, main_name, main_suffix)
       write(ext_path, '(A,A,".data/")') trim(main_path), trim(main_name)
       write(ext_fname, '(A,I0,".h5")') trim(ext_path), counter
       write(src_pattern, '(A,".data/%b.h5")') trim(main_name)

       if (pe_rank .eq. 0) then
          call mkdir(trim(ext_path))
       end if
       call MPI_Barrier(NEKO_COMM, ierr)

       call h5pcreate_f(H5P_FILE_ACCESS_F, ext_plist_id, ierr)
       call h5pset_fapl_mpio_f(ext_plist_id, mpi_comm, mpi_info, ierr)
       call h5fcreate_f(trim(ext_fname), H5F_ACC_TRUNC_F, write_target, ierr, &
            access_prp = ext_plist_id)
       if (ierr .ne. 0) then
          call neko_error('VTKHDF: Cannot create step file: ' // &
               trim(ext_fname))
       end if
       call h5pclose_f(ext_plist_id, ierr)

       ! Readers find the step files through the VDS printf pattern and
       ! probe the next index themselves. Flush now so the superblock is on
       ! disk before any field data: an interrupted write then leaves a
       ! valid file without datasets, which readers skip, rather than a
       ! headerless file that breaks every read through the VDS (bar the
       ! brief window before this flush completes).
       call h5fflush_f(write_target, H5F_SCOPE_GLOBAL_F, ierr)
       if (ierr .ne. 0) then
          call neko_error('VTKHDF: Cannot flush step file: ' // &
               trim(ext_fname))
       end if

    else
       ! Non-temporal: write directly into the main file's PointData group
       call h5gopen_f(vtkhdf_grp, "PointData", write_target, ierr)
    end if

    ! ------------------------------------------------------------------------ !
    ! Write field data

    do i = 1, n_fields
       field_name = fields%name(i)
       if (field_name .eq. 'p') field_name = 'Pressure'

       ! Determine if this is a velocity component to group as a vector
       is_vector = .false.
       if (field_name .eq. 'u' .or. field_name .eq. 'v' .or. &
            field_name .eq. 'w') then
          u => null()
          v => null()
          w => null()
          do j = 1, n_fields
             select case (trim(fields%name(j)))
             case ('u')
                u => fields%get(j)
             case ('v')
                v => fields%get(j)
             case ('w')
                w => fields%get(j)
             end select
          end do

          if (associated(u) .and. associated(v) .and. associated(w)) then
             is_vector = .true.
             field_name = 'Velocity'
          end if
       end if

       ! Skip duplicate fields (e.g. fluid_rho added by both fluid output
       ! and field_writer when sharing the same output file)
       exists = .false.
       do j = 1, fields_written
          if (trim(name_list(j)) .eq. trim(field_name)) then
             exists = .true.
             exit
          end if
       end do

       ! Skip duplicate fields
       if (exists) cycle

       ! Track unique field names for VDS phase
       fields_written = fields_written + 1
       name_list(fields_written) = field_name
       vector_list(fields_written) = is_vector

       ! Write field data to the target
       if (is_vector) then
          call write_vector_field(write_target, field_name, u%x, v%x, w%x, &
               local_points, precision, total_points, point_offset)
       else
          call write_scalar_field(write_target, field_name, fields%x(i), &
               local_points, precision, total_points, point_offset)
       end if
    end do

    ! Close write target
    if (present(t)) then
       call h5fclose_f(write_target, ierr)
    else
       call h5gclose_f(write_target, ierr)
    end if

    ! ------------------------------------------------------------------------ !
    ! Manage temporal datasets through VDS

    if (present(t)) then

       ! Temporal: record where this step's PointData starts
       call h5gopen_f(vtkhdf_grp, "Steps", step_grp_id, ierr)
       time_offset = int(counter, kind=i8) * int(total_points, kind=i8)

       ! Write PointDataOffsets under Steps for each unique field
       call h5lexists_f(step_grp_id, "PointDataOffsets", exists, ierr)
       if (exists) then
          call h5gopen_f(step_grp_id, "PointDataOffsets", grp_id, ierr)
       else
          call h5gcreate_f(step_grp_id, "PointDataOffsets", grp_id, ierr)
       end if
       do i = 1, fields_written
          call vtkhdf_write_i8_at(grp_id, trim(name_list(i)), &
               time_offset, counter)
       end do
       call h5gclose_f(grp_id, ierr)
       call h5gclose_f(step_grp_id, ierr)

       ! ===== Create the VDS in the main file on the first write =====
       ! The VDS extent is never extended on later steps: with the %b
       ! pattern and an unlimited dimension, HDF5 derives the extent from
       ! the step files present when a reader asks for it. Extending it
       ! explicitly made HDF5 open every existing step file at each write.
       if (counter .eq. 0) then
          call h5gopen_f(vtkhdf_grp, "PointData", pointdata_grp, ierr)

          do i = 1, fields_written
             field_name = name_list(i)
             is_vector = vector_list(i)

             call h5pcreate_f(H5P_DATASET_CREATE_F, dcpl_id, ierr)
             precision_hdf = h5kind_to_type(precision, H5_REAL_KIND)

             if (is_vector) then
                pd_dims2 = [3_hsize_t, int(total_points, hsize_t)]
                call h5screate_simple_f(2, pd_dims2, vds_src_space, ierr)
                call h5sselect_all_f(vds_src_space, ierr)

                pd_maxdims2 = [3_hsize_t, H5S_UNLIMITED_F]
                call h5screate_simple_f(2, pd_dims2, filespace, ierr, &
                     pd_maxdims2)

                call h5sselect_hyperslab_f(filespace, H5S_SELECT_SET_F, &
                     [0_hsize_t, 0_hsize_t], &
                     [1_hsize_t, H5S_UNLIMITED_F], &
                     ierr, &
                     stride = [3_hsize_t, int(total_points, hsize_t)], &
                     block = [3_hsize_t, int(total_points, hsize_t)])

                call h5pset_virtual_f(dcpl_id, filespace, trim(src_pattern), &
                     trim(field_name), vds_src_space, ierr)
                call h5sclose_f(vds_src_space, ierr)

                call h5dcreate_f(pointdata_grp, trim(field_name), &
                     precision_hdf, filespace, dset_id, ierr, &
                     dcpl_id = dcpl_id)
                call h5sclose_f(filespace, ierr)
             else
                pd_dims1 = int(total_points, hsize_t)
                call h5screate_simple_f(1, pd_dims1, vds_src_space, ierr)
                call h5sselect_all_f(vds_src_space, ierr)

                pd_maxdims1(1) = H5S_UNLIMITED_F
                call h5screate_simple_f(1, pd_dims1, filespace, ierr, &
                     pd_maxdims1)

                call h5sselect_hyperslab_f(filespace, H5S_SELECT_SET_F, &
                     [0_hsize_t], &
                     [H5S_UNLIMITED_F], &
                     ierr, &
                     stride = [int(total_points, hsize_t)], &
                     block = [int(total_points, hsize_t)])

                call h5pset_virtual_f(dcpl_id, filespace, trim(src_pattern), &
                     trim(field_name), vds_src_space, ierr)
                call h5sclose_f(vds_src_space, ierr)

                call h5dcreate_f(pointdata_grp, trim(field_name), &
                     precision_hdf, filespace, dset_id, ierr, &
                     dcpl_id = dcpl_id)
                call h5sclose_f(filespace, ierr)
             end if

             call h5pclose_f(dcpl_id, ierr)
             call h5dclose_f(dset_id, ierr)
          end do

          call h5gclose_f(pointdata_grp, ierr)
       end if
    end if

    ! ------------------------------------------------------------------------ !
    ! Cleanup before returning

    deallocate(name_list)
    deallocate(vector_list)

  end subroutine vtkhdf_write_pointdata

  ! -------------------------------------------------------------------------- !
  ! Helper functions and routines

  !> Offset of this rank's entries in a dataset decomposed by rank.
  !! @param n_local Number of entries on this rank
  function vtkhdf_rank_offset(n_local) result(offset)
    integer, intent(in) :: n_local
    integer(kind=i8) :: offset, n_local_i8
    integer :: ierr

    n_local_i8 = int(n_local, i8)
    offset = 0_i8
    call MPI_Exscan(n_local_i8, offset, 1, MPI_INTEGER8, MPI_SUM, NEKO_COMM, &
         ierr)
  end function vtkhdf_rank_offset

  !> Chunk extent along the rank-decomposed dimension of a dataset.
  !! @details The extent is the largest local block, limited by the size of
  !! the dataset and by HDF5, which refuses to create a dataset with a chunk of
  !! 2^32 bytes or more.
  !! @param max_local Largest number of entries on any rank
  !! @param total Number of entries in the dataset
  !! @param entry_bytes Size of one entry in the file, in bytes
  pure function vtkhdf_chunk_extent(max_local, total, entry_bytes) &
       result(extent)
    integer(kind=i8), intent(in) :: max_local, total
    integer, intent(in) :: entry_bytes
    integer(hsize_t) :: extent
    integer(kind=i8), parameter :: max_chunk_bytes = 4294967295_i8

    extent = int(max(1_i8, min(max_local, total, &
         max_chunk_bytes / int(entry_bytes, i8))), hsize_t)
  end function vtkhdf_chunk_extent

  !> Prepare an existing dataset of a file without time steps for a rewrite.
  !! @details The dataset is kept only if it has the extent and type of the
  !! data about to be written, so that the data can overwrite it in place.
  !! Otherwise it is deleted, since a write selected on the new extent would
  !! run past the end of the old one, into the storage of the next dataset,
  !! or leave stale values behind it. Collective, like the HDF5 calls in it.
  !! @param grp Group holding the dataset
  !! @param name Dataset name
  !! @param dims Extent of the data about to be written
  !! @param dtype HDF5 type of the data about to be written
  !! @param reuse True if the dataset is left to be opened and overwritten,
  !! false if it must be created
  subroutine vtkhdf_prepare_rewrite(grp, name, dims, dtype, reuse)
    integer(hid_t), intent(in) :: grp
    character(len=*), intent(in) :: name
    integer(hsize_t), intent(in) :: dims(:)
    integer(hid_t), intent(in) :: dtype
    logical, intent(out) :: reuse
    integer(hsize_t) :: old_dims(size(dims)), old_maxdims(size(dims))
    integer(hid_t) :: dset_id, space_id, type_id
    integer :: ndims, ierr
    logical :: exists

    reuse = .false.
    call h5lexists_f(grp, name, exists, ierr)
    if (.not. exists) return

    call h5dopen_f(grp, name, dset_id, ierr)
    call h5dget_space_f(dset_id, space_id, ierr)
    call h5sget_simple_extent_ndims_f(space_id, ndims, ierr)
    if (ndims .eq. size(dims)) then
       call h5sget_simple_extent_dims_f(space_id, old_dims, old_maxdims, ierr)
       reuse = all(old_dims .eq. dims)
    end if
    call h5sclose_f(space_id, ierr)
    if (reuse) then
       call h5dget_type_f(dset_id, type_id, ierr)
       call h5tequal_f(type_id, dtype, reuse, ierr)
       call h5tclose_f(type_id, ierr)
    end if
    call h5dclose_f(dset_id, ierr)

    if (.not. reuse) call h5ldelete_f(grp, name, ierr)
  end subroutine vtkhdf_prepare_rewrite

  !> Build local connectivity for VTK cells from a spectral element
  !! tensor-product grid. For linear types (12, 9) subdivides each spectral
  !! element into linear sub-cells. For Lagrange types (72, 70) writes one
  !! high-order cell per element with VTK node ordering.
  !! @param conn Output connectivity array (pre-allocated)
  !! @param vtk_type VTK cell type: 12 = VTK_HEXAHEDRON, 9 = VTK_QUAD,
  !!        72 = VTK_LAGRANGE_HEXAHEDRON, 70 = VTK_LAGRANGE_QUADRILATERAL
  !! @param msh Mesh object containing element information
  !! @param dof Dofmap containing the lx, ly, lz dimensions of the spectral
  !!            element grid
  !! @param subdivide Logical flag indicating whether to subdivide to linear
  !!        elements
  subroutine vtkhdf_build_connectivity(conn, vtk_type, msh, dof, subdivide)
    integer, intent(inout) :: conn(:)
    integer(kind=1), intent(in) :: vtk_type
    type(mesh_t), intent(in) :: msh
    type(dofmap_t), intent(in) :: dof
    logical, intent(in) :: subdivide
    integer :: lx, ly, lz, nelv
    integer :: ie, ii, n_pts_per_elem, n_conn_per_elem
    integer, allocatable :: node_order(:)

    nelv = msh%nelv
    lx = dof%Xh%lx
    ly = dof%Xh%ly
    lz = dof%Xh%lz
    n_pts_per_elem = lx * ly * lz

    if (subdivide .and. vtk_type .eq. int(12, kind=1)) then
       node_order = subdivide_to_hex_ordering(lx, ly, lz)
    else if (subdivide .and. vtk_type .eq. int(9, kind=1)) then
       node_order = subdivide_to_quad_ordering(lx, ly)
    else
       node_order = vtk_ordering(vtk_type, lx, ly, lz)
    end if

    n_conn_per_elem = size(node_order)

    do concurrent (ie = 1:nelv, ii = 1:n_conn_per_elem)
       block
         integer :: idx, base
         idx = (ie - 1) * n_conn_per_elem
         base = (ie - 1) * n_pts_per_elem
         conn(idx + ii) = base + node_order(ii)
       end block
    end do

    deallocate(node_order)

  end subroutine vtkhdf_build_connectivity

  !> Create-or-extend a 1D NumberOf* dataset, then write one entry.
  !! On step 0 the dataset is created with unlimited max extent.
  !! On subsequent steps it is extended to (counter+1)*nPieces.
  !! @param grp        Parent HDF5 group (VTKHDF root)
  !! @param dset_name  Dataset name, e.g. "NumberOfPoints"
  !! @param value      The integer value to write for this rank
  !! @param offset     1-element array: index*pe_size + pe_rank
  !! @param cnt        1-element array, always [1]
  !! @param dcpl       Dataset creation property list (chunked)
  !! @param index      Current timestep index (0-based)
  !! @param xf_id      Collective transfer property list
  !! @param ierr       HDF5 error code (output)
  subroutine vtkhdf_write_numberof(grp, dset_name, value, offset, cnt, &
       dcpl, index, xf_id, ierr)
    integer(hid_t), intent(in) :: grp, dcpl, xf_id
    character(len=*), intent(in) :: dset_name
    integer(kind=i8), intent(in) :: value
    integer, intent(in):: index
    integer(hsize_t), dimension(1), intent(in) :: offset, cnt
    integer, intent(out) :: ierr

    integer(hid_t) :: dset_id, fspace, mspace
    integer(hsize_t), dimension(1) :: dims, maxdims
    integer(hid_t) :: H5T_NEKO_INTEGER
    logical :: exists

    H5T_NEKO_INTEGER = h5kind_to_type(i8, H5_INTEGER_KIND)

    call h5lexists_f(grp, dset_name, exists, ierr)
    if (exists) then
       call h5dopen_f(grp, dset_name, dset_id, ierr)
       dims(1) = int(index + 1, hsize_t) * int(pe_size, hsize_t)
       call h5dset_extent_f(dset_id, dims, ierr)
    else
       dims(1) = int(pe_size, hsize_t)
       maxdims(1) = H5S_UNLIMITED_F
       call h5screate_simple_f(1, dims, fspace, ierr, maxdims)
       call h5dcreate_f(grp, dset_name, H5T_NEKO_INTEGER, &
            fspace, dset_id, ierr, dcpl_id = dcpl)
       call h5sclose_f(fspace, ierr)
    end if

    call h5dget_space_f(dset_id, fspace, ierr)
    call h5screate_simple_f(1, cnt, mspace, ierr)
    call h5sselect_hyperslab_f(fspace, H5S_SELECT_SET_F, offset, cnt, ierr)

    call h5dwrite_f(dset_id, H5T_NEKO_INTEGER, value, cnt, ierr, &
         file_space_id = fspace, mem_space_id = mspace, xfer_prp = xf_id)

    call h5sclose_f(mspace, ierr)
    call h5sclose_f(fspace, ierr)
    call h5dclose_f(dset_id, ierr)
  end subroutine vtkhdf_write_numberof

  !> Append an integer scalar to a 1D chunked HDF5 dataset.
  !! Opens the dataset if it exists, or creates a new empty chunked dataset.
  !! Extends by 1 element and writes the value at the end.
  !! @param grp_id HDF5 group containing the dataset
  !! @param name Dataset name
  !! @param value Value to append
  !! @param index Position to write to
  subroutine vtkhdf_write_i8_at(grp_id, name, value, index)
    integer(hid_t), intent(in) :: grp_id
    character(len=*), intent(in) :: name
    integer(kind=i8), intent(in) :: value
    integer, intent(in) :: index

    integer :: ierr
    integer(hid_t) :: dset_id, dcpl_id, xf_id, filespace, memspace
    integer(hsize_t), dimension(1) :: dims, maxdims, count, offset, chunkdims
    integer(hid_t) :: H5T_NEKO_INTEGER
    logical :: exists

    H5T_NEKO_INTEGER = h5kind_to_type(i8, H5_INTEGER_KIND)

    ! Create collective transfer property list
    call h5pcreate_f(H5P_DATASET_XFER_F, xf_id, ierr)
    call h5pset_dxpl_mpio_f(xf_id, H5FD_MPIO_COLLECTIVE_F, ierr)

    call h5lexists_f(grp_id, name, exists, ierr)
    if (exists) then
       call h5dopen_f(grp_id, name, dset_id, ierr)
       call h5dget_space_f(dset_id, filespace, ierr)
       call h5sget_simple_extent_dims_f(filespace, dims, maxdims, ierr)
       call h5sclose_f(filespace, ierr)

       if (int(index, hsize_t) .eq. dims(1)) then
          dims(1) = int(index + 1, hsize_t)
          call h5dset_extent_f(dset_id, dims, ierr)
       else if (int(index, hsize_t) .gt. dims(1)) then
          call neko_error("VTKHDF: Values written out of order.")
       end if
    else
       dims = 1_hsize_t
       maxdims = H5S_UNLIMITED_F
       chunkdims = 1_hsize_t

       call h5screate_simple_f(1, dims, filespace, ierr, maxdims)
       call h5pcreate_f(H5P_DATASET_CREATE_F, dcpl_id, ierr)
       call h5pset_chunk_f(dcpl_id, 1, chunkdims, ierr)
       call h5dcreate_f(grp_id, name, H5T_NEKO_INTEGER, &
            filespace, dset_id, ierr, dcpl_id = dcpl_id)
       call h5sclose_f(filespace, ierr)
       call h5pclose_f(dcpl_id, ierr)
    end if

    count = 1_hsize_t
    offset = int(index, hsize_t)

    call h5dget_space_f(dset_id, filespace, ierr)
    call h5screate_simple_f(1, count, memspace, ierr)
    call h5sselect_hyperslab_f(filespace, H5S_SELECT_SET_F, offset, count, ierr)
    call h5dwrite_f(dset_id, H5T_NEKO_INTEGER, value, count, ierr, &
         file_space_id = filespace, mem_space_id = memspace, xfer_prp = xf_id)

    call h5sclose_f(memspace, ierr)
    call h5sclose_f(filespace, ierr)
    call h5dclose_f(dset_id, ierr)
    call h5pclose_f(xf_id, ierr)

  end subroutine vtkhdf_write_i8_at

  !> @brief Write a scalar field as a 1D dataset.
  !! @details
  !! This function simplifies the interfacing with HDF5 for the purpose of
  !! writing an array.
  !! @param hdf_root HDF5 group or file identifier to write under
  !! @param name Dataset name
  !! @param x Local array of field data to write
  !! @param n_local Number of local points in x
  !! @param precision Desired output precision (sp, dp, or rp)
  !! @param n_total Total number of points across all MPI ranks (optional)
  !! @param offset Starting index offset for this rank (optional)
  subroutine write_scalar_field(hdf_root, name, x, n_local, &
       precision, n_total, offset)
    integer, intent(in) :: n_local
    integer(hid_t), intent(in) :: hdf_root
    character(len=*), intent(in) :: name
    real(kind=rp), dimension(n_local), intent(in) :: x
    integer, intent(in), optional :: precision
    integer(kind=i8), intent(in), optional :: n_total, offset

    integer(hsize_t), dimension(1) :: dims, dcount, doffset
    integer(hid_t) :: xf_id, dset_id, filespace, memspace, precision_hdf
    integer :: i, ierr, precision_local
    logical :: exists

    ! Setup data sizes, offsets and precision
    dcount = int(n_local, hsize_t)

    if (present(n_total)) then
       dims = int(n_total, hsize_t)
    else
       dims = int(n_local, hsize_t)
       call MPI_Allreduce(MPI_IN_PLACE, dims(1), 1, MPI_INTEGER8, MPI_SUM, &
            NEKO_COMM, ierr)
    end if

    if (present(offset)) then
       doffset = int(offset, hsize_t)
    else
       doffset = int(vtkhdf_rank_offset(n_local), hsize_t)
    end if

    if (present(precision)) then
       precision_local = precision
    else
       precision_local = rp
    end if
    precision_hdf = h5kind_to_type(precision_local, H5_REAL_KIND)

    ! Prepare memory and filespaces
    call h5pcreate_f(H5P_DATASET_XFER_F, xf_id, ierr)
    call h5pset_dxpl_mpio_f(xf_id, H5FD_MPIO_COLLECTIVE_F, ierr)

    call h5screate_simple_f(1, dims, filespace, ierr)
    call h5screate_simple_f(1, dcount, memspace, ierr)
    call h5sselect_hyperslab_f(filespace, H5S_SELECT_SET_F, &
         doffset, dcount, ierr)

    ! A file without time steps is rewritten in place
    call vtkhdf_prepare_rewrite(hdf_root, trim(name), dims, precision_hdf, &
         exists)
    if (exists) then
       call h5dopen_f(hdf_root, trim(name), dset_id, ierr)
    else
       call h5dcreate_f(hdf_root, trim(name), precision_hdf, &
            filespace, dset_id, ierr)
    end if

    if (precision_local .eq. rp) then
       call h5dwrite_f(dset_id, precision_hdf, x, dcount, ierr, &
            file_space_id = filespace, mem_space_id = memspace, &
            xfer_prp = xf_id)

    else if (precision_local .eq. sp) then
       block
         real(kind=sp), allocatable :: x_sp(:)

         allocate(x_sp(n_local))
         do concurrent (i = 1:n_local)
            x_sp(i) = real(x(i), sp)
         end do

         call h5dwrite_f(dset_id, precision_hdf, x_sp, dcount, ierr, &
              file_space_id = filespace, mem_space_id = memspace, &
              xfer_prp = xf_id)
         deallocate(x_sp)
       end block

    else if (precision_local .eq. dp) then
       block
         real(kind=dp), allocatable :: x_dp(:)

         allocate(x_dp(n_local))
         do concurrent (i = 1:n_local)
            x_dp(i) = real(x(i), dp)
         end do

         call h5dwrite_f(dset_id, precision_hdf, x_dp, dcount, ierr, &
              file_space_id = filespace, mem_space_id = memspace, &
              xfer_prp = xf_id)
         deallocate(x_dp)
       end block

    else if (precision_local .eq. qp) then
       block
         real(kind=qp), allocatable :: x_qp(:)

         allocate(x_qp(n_local))
         do concurrent (i = 1:n_local)
            x_qp(i) = real(x(i), qp)
         end do

         call h5dwrite_f(dset_id, precision_hdf, x_qp, dcount, ierr, &
              file_space_id = filespace, mem_space_id = memspace, &
              xfer_prp = xf_id)
         deallocate(x_qp)
       end block

    else
       call neko_error("Unsupported precision in HDF5 write_scalar_field")
    end if

    call h5sclose_f(filespace, ierr)
    call h5sclose_f(memspace, ierr)
    call h5dclose_f(dset_id, ierr)
    call h5pclose_f(xf_id, ierr)
  end subroutine write_scalar_field

  !> @brief Write 3 vector components as a single 2D dataset with shape (3, n_local).
  !! @details
  !! This function simplifies the interfacing with HDF5 for the purpose of
  !! writing an array.
  !! @param hdf_root HDF5 group or file identifier to write under
  !! @param name Dataset name
  !! @param u Local array of u component to write
  !! @param v Local array of v component to write
  !! @param w Local array of w component to write
  !! @param n_local Number of entries in each component
  !! @param precision Desired output precision (sp, dp, or rp)
  !! @param n_total Total number of points across all MPI ranks (optional)
  !! @param offset Starting index offset for this rank (optional)
  subroutine write_vector_field(hdf_root, name, u, v, w, n_local, &
       precision, n_total, offset)
    integer, intent(in) :: n_local
    integer(hid_t), intent(in) :: hdf_root
    character(len=*), intent(in) :: name
    real(kind=rp), dimension(n_local), intent(in) :: u, v, w
    integer, intent(in), optional :: precision
    integer(kind=i8), intent(in), optional :: n_total, offset

    integer(hsize_t), dimension(2) :: dims, dcount, doffset
    integer(hid_t) :: xf_id, dset_id, filespace, memspace, precision_hdf
    integer :: i, ierr, precision_local
    logical :: exists

    ! Setup data sizes, offsets and precision
    dcount = [3_hsize_t, int(n_local, hsize_t)]

    if (present(n_total)) then
       dims = [3_hsize_t, int(n_total, hsize_t)]
    else
       dims = [3_hsize_t, int(n_local, hsize_t)]
       call MPI_Allreduce(MPI_IN_PLACE, dims(2), 1, MPI_INTEGER8, MPI_SUM, &
            NEKO_COMM, ierr)
    end if

    if (present(offset)) then
       doffset = [0_hsize_t, int(offset, hsize_t)]
    else
       doffset = [0_hsize_t, int(vtkhdf_rank_offset(n_local), hsize_t)]
    end if

    if (present(precision)) then
       precision_local = precision
    else
       precision_local = rp
    end if
    precision_hdf = h5kind_to_type(precision_local, H5_REAL_KIND)

    ! Prepare memory and filespaces
    call h5pcreate_f(H5P_DATASET_XFER_F, xf_id, ierr)
    call h5pset_dxpl_mpio_f(xf_id, H5FD_MPIO_COLLECTIVE_F, ierr)

    call h5screate_simple_f(2, dims, filespace, ierr)
    call h5screate_simple_f(2, dcount, memspace, ierr)
    call h5sselect_hyperslab_f(filespace, H5S_SELECT_SET_F, &
         doffset, dcount, ierr)

    ! A file without time steps is rewritten in place
    call vtkhdf_prepare_rewrite(hdf_root, trim(name), dims, precision_hdf, &
         exists)
    if (exists) then
       call h5dopen_f(hdf_root, trim(name), dset_id, ierr)
    else
       call h5dcreate_f(hdf_root, trim(name), precision_hdf, filespace, &
            dset_id, ierr)
    end if

    if (precision_local .eq. rp) then
       ! Perform direct write for each component separately to avoid extra
       ! memory allocation: the n_local values of one component go into one
       ! row of the file hyperslab, so the memory space is 1D
       call h5sclose_f(memspace, ierr)
       call h5screate_simple_f(1, dcount(2:2), memspace, ierr)

       call h5sselect_hyperslab_f(filespace, H5S_SELECT_SET_F, &
            [0_hsize_t, doffset(2)], [1_hsize_t, dcount(2)], ierr)
       call h5dwrite_f(dset_id, precision_hdf, u, dcount(2:2), ierr, &
            file_space_id = filespace, mem_space_id = memspace, &
            xfer_prp = xf_id)
       if (ierr .ne. 0) then
          call neko_error('VTKHDF: Cannot write vector field: ' // &
               trim(name))
       end if

       call h5sselect_hyperslab_f(filespace, H5S_SELECT_SET_F, &
            [1_hsize_t, doffset(2)], [1_hsize_t, dcount(2)], ierr)
       call h5dwrite_f(dset_id, precision_hdf, v, dcount(2:2), ierr, &
            file_space_id = filespace, mem_space_id = memspace, &
            xfer_prp = xf_id)
       if (ierr .ne. 0) then
          call neko_error('VTKHDF: Cannot write vector field: ' // &
               trim(name))
       end if

       call h5sselect_hyperslab_f(filespace, H5S_SELECT_SET_F, &
            [2_hsize_t, doffset(2)], [1_hsize_t, dcount(2)], ierr)
       call h5dwrite_f(dset_id, precision_hdf, w, dcount(2:2), ierr, &
            file_space_id = filespace, mem_space_id = memspace, &
            xfer_prp = xf_id)
       if (ierr .ne. 0) then
          call neko_error('VTKHDF: Cannot write vector field: ' // &
               trim(name))
       end if
    else if (precision_local .eq. sp) then
       block
         real(kind=sp), allocatable :: f(:,:)

         allocate(f(3, n_local))
         do concurrent (i = 1:n_local)
            f(1, i) = real(u(i), sp)
            f(2, i) = real(v(i), sp)
            f(3, i) = real(w(i), sp)
         end do

         call h5dwrite_f(dset_id, precision_hdf, f, dcount, ierr, &
              file_space_id = filespace, mem_space_id = memspace, &
              xfer_prp = xf_id)
         deallocate(f)
       end block

    else if (precision_local .eq. dp) then
       block
         real(kind=dp), allocatable :: f(:,:)

         allocate(f(3, n_local))
         do concurrent (i = 1:n_local)
            f(1, i) = real(u(i), dp)
            f(2, i) = real(v(i), dp)
            f(3, i) = real(w(i), dp)
         end do

         call h5dwrite_f(dset_id, precision_hdf, f, dcount, ierr, &
              file_space_id = filespace, mem_space_id = memspace, &
              xfer_prp = xf_id)
         deallocate(f)
       end block

    else if (precision_local .eq. qp) then
       block
         real(kind=qp), allocatable :: f(:,:)

         allocate(f(3, n_local))
         do concurrent (i = 1:n_local)
            f(1, i) = real(u(i), qp)
            f(2, i) = real(v(i), qp)
            f(3, i) = real(w(i), qp)
         end do

         call h5dwrite_f(dset_id, precision_hdf, f, dcount, ierr, &
              file_space_id = filespace, mem_space_id = memspace, &
              xfer_prp = xf_id)
         deallocate(f)
       end block

    else
       call neko_error("Unsupported precision in HDF5 write_vector_field")
    end if

    call h5sclose_f(filespace, ierr)
    call h5sclose_f(memspace, ierr)
    call h5dclose_f(dset_id, ierr)
    call h5pclose_f(xf_id, ierr)
  end subroutine write_vector_field

  ! -------------------------------------------------------------------------- !
  ! Reader functions and routines

  !> Read data in HDF5 format following official VTKHDF specification
  subroutine vtkhdf_file_read(this, data)
    class(vtkhdf_file_t) :: this
    class(*), target, intent(inout) :: data
    character(len=1024) :: fname
    integer(hid_t) :: plist_id, file_id, vtkhdf_grp
    integer :: mpi_info, mpi_comm, counter, ierr
    type(field_list_t) :: fields
    integer :: i

    ! Open the file
    fname = trim(this%get_base_fname())
    counter = this%get_counter() - this%get_start_counter()
    if (counter .lt. 0) counter = 0

    mpi_info = MPI_INFO_NULL%mpi_val
    mpi_comm = NEKO_COMM%mpi_val

    call hdf5_session_init()
    call h5pcreate_f(H5P_FILE_ACCESS_F, plist_id, ierr)
    call h5pset_fapl_mpio_f(plist_id, mpi_comm, mpi_info, ierr)

    call h5fopen_f(fname, H5F_ACC_RDONLY_F, file_id, ierr, &
         access_prp = plist_id)
    if (ierr .ne. 0) then
       call neko_error('Error opening VTKHDF file: ' // trim(fname))
    end if

    call h5gopen_f(file_id, "VTKHDF", vtkhdf_grp, ierr)
    if (ierr .ne. 0) then
       call h5fclose_f(file_id, ierr)
       call h5pclose_f(plist_id, ierr)
       call neko_error('VTKHDF group not found in file: ' // trim(fname))
    end if

    select type (data)
    type is (field_t)
       call fields%init(1)
       ! Specific bindings instead of the assign generic (see
       ! vtkhdf_file_write); Fujitsu frt cannot resolve the generic
       call fields%assign_to_field(1, data)
    type is (field_list_t)
       call fields%assign_to_list(data)
    class default
       call neko_error("Unsupported data type in vtkhdf_file_read")
    end select

    do i = 1, fields%size()
       call vtkhdf_read_field(vtkhdf_grp, fname, counter, fields%get(i))
    end do
    call fields%copy_from(HOST_TO_DEVICE, .true.)

    call h5gclose_f(vtkhdf_grp, ierr)
    call h5fclose_f(file_id, ierr)
    call h5pclose_f(plist_id, ierr)
    call hdf5_session_finalize()

    call fields%free()

  end subroutine vtkhdf_file_read

  !> Read one field from VTKHDF/PointData.
  !! The PointData dataset name is expected to match @a field_name.
  !! For compatibility with the writer, this routine also supports:
  !! - p -> Pressure
  !! - u/v/w -> Velocity component 1/2/3
  !!
  !! If the dataset is a Virtual Dataset (VDS), HDF5 does not support parallel
  !! reads on VDS. We detect this from the dataset's storage layout and read
  !! directly from the external source file instead.
  !!
  !! A temporal file whose PointData is not virtual holds every step in one
  !! dataset. The rows of step @a counter then start at
  !! Steps/PointDataOffsets/<dataset>(@a counter). As in the VTKHDF
  !! specification, a dataset without such offsets starts at the geometry
  !! offset of the step, Steps/PointOffsets(@a counter).
  !!
  !! The file must hold the elements of the field's mesh, in the same order.
  !! The element count and the polynomial order of the file are found from
  !! the point and cell counts of the step. A file of another polynomial
  !! order is interpolated to the field's order element by element, as for
  !! fld files; this needs a 3D mesh.
  !! @param vtkhdf_grp HDF5 group ID for the VTKHDF root group
  !! @param fname Name of the VTKHDF file, for messages and VDS sources
  !! @param counter Step to read (0-based)
  !! @param fld Field to read into, on the host
  subroutine vtkhdf_read_field(vtkhdf_grp, fname, counter, fld)
    integer(hid_t), intent(in) :: vtkhdf_grp
    character(len=*), intent(in) :: fname
    integer, intent(in) :: counter
    type(field_t), intent(inout) :: fld

    character(len=:), allocatable :: field_name
    integer :: ierr, local_points, component
    integer(kind=i8) :: point_offset, npts_f, ncells_f
    integer(hid_t) :: pointdata_grp, dset_id, filespace, memspace, xf_id
    integer(hid_t) :: dcpl_id, ext_file_id, ext_plist_id, attr_id
    integer(hid_t) :: offsets_id, offsets_space, step_space
    integer(hid_t) :: H5T_NEKO_REAL
    integer(hsize_t), dimension(1) :: dcount1, doffset1
    integer(hsize_t), dimension(2) :: dcount2, doffset2

    integer(size_t) :: vds_count
    integer(kind=i8) :: step_offset
    character(len=128) :: dset_name
    character(len=1024) :: vds_src_file, ext_fname, main_path, main_name, main_suffix
    logical :: exists, is_vds, is_temporal
    real(kind=rp), allocatable :: vec_component(:,:), read_buf(:)
    integer :: mpi_info, mpi_comm, pct_pos, nsteps, layout
    integer :: lx_f, cell_type, ndims
    integer(hsize_t), dimension(2) :: dims, maxdims
    logical :: same_order, layout_ok, selected, read_ok
    type(space_t), target :: file_Xh
    type(interpolator_t) :: space_interp
    character(len=256) :: error_message

    field_name = trim(fld%name)

    ! Validate counter against file's NSteps if temporal data exists
    call h5lexists_f(vtkhdf_grp, "Steps", is_temporal, ierr)
    if (is_temporal) then
       call h5aopen_by_name_f(vtkhdf_grp, "Steps", "NSteps", attr_id, ierr)
       call h5aread_f(attr_id, H5T_NATIVE_INTEGER, nsteps, [1_hsize_t], ierr)
       call h5aclose_f(attr_id, ierr)

       if (counter .ge. nsteps) then
          write(error_message, '(A,I0,A,I0)') &
               'VTKHDF read: counter ', counter, ' >= NSteps ', nsteps
          call neko_error(trim(error_message))
          return
       end if
    else if (counter .gt. 0) then
       ! A file without time steps holds step 0 only
       write(error_message, '(A,I0,A)') 'VTKHDF read: counter ', counter, &
            ' > 0, but the file holds one step only:'
       call neko_error(trim(error_message) // ' ' // trim(fname))
       return
    end if

    ! Find the element count and order of the file from the layout of the
    ! step. Rank 0 reads the layout and broadcasts it, so all ranks agree on
    ! any error and return together.
    call vtkhdf_step_layout(vtkhdf_grp, counter, is_temporal, npts_f, &
         ncells_f, cell_type, layout_ok)
    if (.not. layout_ok) then
       write(error_message, '(A,I0)') 'VTKHDF: No mesh layout for step ', &
            counter
       call neko_error(trim(error_message) // ' in ' // trim(fname))
       return
    end if
    lx_f = vtkhdf_file_lx(fld%msh, npts_f, ncells_f, cell_type, fname)
    if (lx_f .lt. 0) return

    same_order = lx_f .eq. fld%Xh%lx
    if (.not. same_order .and. fld%msh%gdim .ne. 3) then
       error_message = 'VTKHDF: A 2D file must have the order of the case:'
       call neko_error(trim(error_message) // ' ' // trim(fname))
       return
    end if

    mpi_info = MPI_INFO_NULL%mpi_val
    mpi_comm = NEKO_COMM%mpi_val

    ! Points of the local elements in the file, which has lx_f points in
    ! each direction of an element
    local_points = fld%msh%nelv * lx_f**fld%msh%gdim
    point_offset = vtkhdf_rank_offset(local_points)

    H5T_NEKO_REAL = h5kind_to_type(rp, H5_REAL_KIND)

    ! Open PointData group
    call h5gopen_f(vtkhdf_grp, "PointData", pointdata_grp, ierr)

    ! Determine dataset name with standard mappings
    dset_name = trim(field_name)
    if (trim(dset_name) .eq. 'p') dset_name = 'Pressure'

    component = -1
    call h5lexists_f(pointdata_grp, trim(dset_name), exists, ierr)

    if (.not. exists) then
       if (trim(field_name) .eq. 'u' .or. trim(field_name) .eq. 'v' .or. &
            trim(field_name) .eq. 'w') then
          call h5lexists_f(pointdata_grp, "Velocity", exists, ierr)
          if (exists) then
             dset_name = 'Velocity'
             select case (trim(field_name))
             case ('u')
                component = 0
             case ('v')
                component = 1
             case ('w')
                component = 2
             end select
          end if
       end if
    end if

    if (.not. exists) then
       call h5gclose_f(pointdata_grp, ierr)
       call neko_error('VTKHDF PointData field not found: ' // trim(dset_name))
    end if

    ! Open the dataset and check if it's a VDS. Only a virtual layout may be
    ! queried for its mappings; h5pget_virtual_count_f fails on any other.
    call h5dopen_f(pointdata_grp, trim(dset_name), dset_id, ierr)
    call h5dget_create_plist_f(dset_id, dcpl_id, ierr)
    call h5pget_layout_f(dcpl_id, layout, ierr)
    if (ierr .ne. 0) then
       call neko_error('VTKHDF: Cannot get the storage layout of: ' // &
            trim(dset_name))
    end if
    is_vds = (layout .eq. H5D_VIRTUAL_F)

    vds_count = 0_size_t
    step_offset = 0_i8
    if (is_vds) then
       call h5pget_virtual_count_f(dcpl_id, vds_count, ierr)
       if (ierr .ne. 0) then
          call neko_error('VTKHDF: Cannot get the VDS mappings of: ' // &
               trim(dset_name))
       end if

       call filename_split(fname, main_path, main_name, main_suffix)

       ! Query mapping 0 to detect whether this is a printf-style pattern VDS
       ! (Neko's own format uses a single mapping with %b as a block counter
       ! placeholder) or a multi-mapping VDS where each timestep has its own
       ! literal source file.
       call h5pget_virtual_filename_f(dcpl_id, 0_size_t, vds_src_file, ierr)
       if (ierr .ne. 0) then
          call neko_error('VTKHDF: Cannot get the VDS source file of: ' // &
               trim(dset_name))
       end if
       pct_pos = index(vds_src_file, '%b')

       if (pct_pos .gt. 0) then
          ! Pattern-based VDS: replace %b with the timestep counter.
          ! If the stored path is absolute, use it as-is; otherwise prepend the
          ! main file's directory so the path is resolved correctly regardless
          ! of the process working directory.
          if (vds_src_file(1:1) .eq. '/') then
             write(ext_fname, '(A,I0,A)') &
                  vds_src_file(1:pct_pos-1), counter, &
                  trim(vds_src_file(pct_pos+2:))
          else
             write(ext_fname, '(A,A,I0,A)') &
                  trim(main_path), vds_src_file(1:pct_pos-1), counter, &
                  trim(vds_src_file(pct_pos+2:))
          end if
       else
          ! Multi-mapping VDS: one mapping per timestep. Query the mapping
          ! that corresponds directly to the requested counter instead of
          ! always using mapping 0, which would silently read the wrong file.
          if (int(counter, size_t) .ge. vds_count) then
             call h5pclose_f(dcpl_id, ierr)
             call h5dclose_f(dset_id, ierr)
             call h5gclose_f(pointdata_grp, ierr)
             write(error_message, '(A,I0,A,I0)') &
                  'VTKHDF: VDS counter ', counter, &
                  ' is out of range, number of mappings: ', int(vds_count)
             call neko_error(trim(error_message))
          end if
          call h5pget_virtual_filename_f(dcpl_id, int(counter, size_t), &
               vds_src_file, ierr)
          if (ierr .ne. 0) then
             call neko_error('VTKHDF: Cannot get the VDS source file of: ' // &
                  trim(dset_name))
          end if
          if (vds_src_file(1:1) .eq. '/') then
             ext_fname = trim(vds_src_file)
          else
             write(ext_fname, '(A,A)') trim(main_path), trim(vds_src_file)
          end if
       end if

       call h5pclose_f(dcpl_id, ierr)
       call h5dclose_f(dset_id, ierr)
       call h5gclose_f(pointdata_grp, ierr)

       call h5pcreate_f(H5P_FILE_ACCESS_F, ext_plist_id, ierr)
       call h5pset_fapl_mpio_f(ext_plist_id, mpi_comm, mpi_info, ierr)
       call h5fopen_f(trim(ext_fname), H5F_ACC_RDONLY_F, ext_file_id, ierr, &
            access_prp = ext_plist_id)

       if (ierr .ne. 0) then
          call neko_error('VTKHDF: Cannot open VDS source file: ' // &
               trim(ext_fname))
       end if

       ! Open the dataset from the external file
       call h5dopen_f(ext_file_id, trim(dset_name), dset_id, ierr)
       if (ierr .ne. 0) then
          call neko_error('VTKHDF: PointData field ' // trim(dset_name) // &
               ' not found in VDS source file: ' // trim(ext_fname))
       end if

       call h5pclose_f(ext_plist_id, ierr)
    else
       call h5pclose_f(dcpl_id, ierr)
       ext_file_id = -1

       ! Inline temporal data: find where the rows of this step start,
       ! falling back to the geometry offset without data offsets
       if (is_temporal) then
          call h5lexists_f(vtkhdf_grp, "Steps/PointDataOffsets", exists, ierr)
          if (exists) then
             call h5lexists_f(vtkhdf_grp, "Steps/PointDataOffsets/" // &
                  trim(dset_name), exists, ierr)
          end if
          if (exists) then
             call h5dopen_f(vtkhdf_grp, "Steps/PointDataOffsets/" // &
                  trim(dset_name), offsets_id, ierr)
          else
             call h5lexists_f(vtkhdf_grp, "Steps/PointOffsets", exists, ierr)
             if (.not. exists) then
                call neko_error('VTKHDF: Neither Steps/PointDataOffsets/' // &
                     trim(dset_name) // ' nor Steps/PointOffsets found ' // &
                     'in temporal file: ' // &
                     trim(fname))
             end if
             call h5dopen_f(vtkhdf_grp, "Steps/PointOffsets", offsets_id, ierr)
          end if
          call h5dget_space_f(offsets_id, offsets_space, ierr)
          call h5sselect_hyperslab_f(offsets_space, H5S_SELECT_SET_F, &
               [int(counter, hsize_t)], [1_hsize_t], ierr)
          call h5screate_simple_f(1, [1_hsize_t], step_space, ierr)
          call h5dread_f(offsets_id, h5kind_to_type(i8, H5_INTEGER_KIND), &
               step_offset, [1_hsize_t], ierr, &
               file_space_id = offsets_space, mem_space_id = step_space)
          if (ierr .ne. 0) then
             write(error_message, '(A,A,A,I0)') &
                  'VTKHDF: Cannot read the step offset of ', &
                  trim(dset_name), ' at step ', counter
             call neko_error(trim(error_message))
          end if
          call h5sclose_f(step_space, ierr)
          call h5sclose_f(offsets_space, ierr)
          call h5dclose_f(offsets_id, ierr)
       end if
    end if

    ! Now read from the dataset (either original or from external file)
    call h5pcreate_f(H5P_DATASET_XFER_F, xf_id, ierr)
    call h5pset_dxpl_mpio_f(xf_id, H5FD_MPIO_COLLECTIVE_F, ierr)
    call h5dget_space_f(dset_id, filespace, ierr)

    ! The points are the last dimension of the dataset, and the step must
    ! fit inside it
    call h5sget_simple_extent_ndims_f(filespace, ndims, ierr)
    dims = 0_hsize_t
    if (ndims .ge. 1 .and. ndims .le. 2) then
       call h5sget_simple_extent_dims_f(filespace, dims(1:ndims), &
            maxdims(1:ndims), ierr)
    end if
    if (ndims .lt. 1 .or. ndims .gt. 2) then
       layout_ok = .false.
    else
       layout_ok = int(dims(ndims), i8) .ge. step_offset + npts_f
    end if
    if (.not. layout_ok) then
       call h5sclose_f(filespace, ierr)
       call h5dclose_f(dset_id, ierr)
       call h5pclose_f(xf_id, ierr)
       if (is_vds) then
          call h5fclose_f(ext_file_id, ierr)
       else
          call h5gclose_f(pointdata_grp, ierr)
       end if
       write(error_message, '(A,I0)') 'VTKHDF: Too few values for step ', &
            counter
       error_message = trim(error_message) // ' of ' // trim(dset_name)
       call neko_error(trim(error_message) // ' in ' // trim(fname))
       return
    end if

    if (.not. same_order) then
       allocate(read_buf(lx_f**3 * fld%msh%nelv))
    end if

    read_ok = .false.
    if (trim(dset_name) .eq. 'Velocity' .and. component .ge. 0) then
       ! Velocity is stored as (3, n_points), read one component
       dcount2 = [1_hsize_t, int(local_points, hsize_t)]
       doffset2 = [int(component, hsize_t), &
            int(point_offset, hsize_t) + int(step_offset, hsize_t)]

       call h5screate_simple_f(2, dcount2, memspace, ierr)
       call h5sselect_hyperslab_f(filespace, H5S_SELECT_SET_F, &
            doffset2, dcount2, ierr)
       selected = ierr .eq. 0
       call MPI_Allreduce(MPI_IN_PLACE, selected, 1, MPI_LOGICAL, MPI_LAND, &
            NEKO_COMM, ierr)

       if (selected) then
          allocate(vec_component(1, local_points))
          call h5dread_f(dset_id, H5T_NEKO_REAL, vec_component, dcount2, &
               ierr, file_space_id = filespace, mem_space_id = memspace, &
               xfer_prp = xf_id)
          read_ok = ierr .eq. 0
          if (read_ok .and. same_order) then
             fld%x = reshape(vec_component, shape(fld%x))
          else if (read_ok) then
             read_buf(1:local_points) = vec_component(1, :)
          end if
          deallocate(vec_component)
       end if
    else
       ! Scalar field: 1D array
       dcount1 = int(local_points, hsize_t)
       doffset1 = int(point_offset, hsize_t) + int(step_offset, hsize_t)

       call h5screate_simple_f(1, dcount1, memspace, ierr)
       call h5sselect_hyperslab_f(filespace, H5S_SELECT_SET_F, &
            doffset1, dcount1, ierr)
       selected = ierr .eq. 0
       call MPI_Allreduce(MPI_IN_PLACE, selected, 1, MPI_LOGICAL, MPI_LAND, &
            NEKO_COMM, ierr)

       if (selected .and. same_order) then
          call h5dread_f(dset_id, H5T_NEKO_REAL, fld%x(1,1,1,1), dcount1, &
               ierr, file_space_id = filespace, mem_space_id = memspace, &
               xfer_prp = xf_id)
       else if (selected) then
          call h5dread_f(dset_id, H5T_NEKO_REAL, read_buf, dcount1, &
               ierr, file_space_id = filespace, mem_space_id = memspace, &
               xfer_prp = xf_id)
       end if
       read_ok = selected .and. ierr .eq. 0
    end if

    call h5sclose_f(memspace, ierr)
    call h5sclose_f(filespace, ierr)
    call h5dclose_f(dset_id, ierr)
    call h5pclose_f(xf_id, ierr)

    if (is_vds) then
       call h5fclose_f(ext_file_id, ierr)
    else
       call h5gclose_f(pointdata_grp, ierr)
    end if

    ! The read is collective, so every rank skips it if the values of any
    ! rank cannot be selected
    if (.not. selected) then
       if (allocated(read_buf)) deallocate(read_buf)
       call neko_error('VTKHDF: Cannot select the values to read of ' // &
            'PointData field: ' // trim(dset_name))
       return
    end if

    ! A failed read leaves nothing to interpolate. Nothing after this point
    ! is collective, so a rank whose read failed can stop on its own.
    if (.not. read_ok) then
       if (allocated(read_buf)) deallocate(read_buf)
       call neko_error('VTKHDF: Cannot read PointData field: ' // &
            trim(dset_name))
       return
    end if

    ! Interpolate a file of another order to the field's order, element by
    ! element, as for fld files and checkpoints
    if (.not. same_order) then
       call file_Xh%init(GLL, lx_f, lx_f, lx_f)
       call space_interp%init(fld%Xh, file_Xh)
       call space_interp%map_host(fld%x, read_buf, fld%msh%nelv, fld%Xh)
       call space_interp%free()
       call file_Xh%free()
       deallocate(read_buf)
    end if

  end subroutine vtkhdf_read_field

  !> Read the mesh layout of a step of a VTKHDF file: its point and cell
  !! counts, summed over the parts of the step, and the VTK type of its
  !! first cell.
  !! @details A temporal file lists the parts of step @a step in
  !! Steps/NumberOfParts and Steps/PartOffsets, and the offset of its cells
  !! in Steps/CellOffsets. A non-temporal file holds one step, made of all
  !! the parts listed in NumberOfPoints.
  !! @param grp HDF5 group ID for the VTKHDF root group
  !! @param step Step to read (0-based)
  !! @param temporal Whether the file holds a Steps group
  !! @param npts Number of points of the step
  !! @param ncells Number of cells of the step
  !! @param ctype VTK type of the first cell of the step
  !! @param ok Whether every dataset needed could be read
  subroutine vtkhdf_step_layout(grp, step, temporal, npts, ncells, ctype, ok)
    integer(hid_t), intent(in) :: grp
    integer, intent(in) :: step
    logical, intent(in) :: temporal
    integer(kind=i8), intent(out) :: npts, ncells
    integer, intent(out) :: ctype
    logical, intent(out) :: ok
    integer(kind=i8), allocatable :: values(:)
    integer(kind=i8) :: nparts, part_offset, cell_offset

    npts = 0_i8
    ncells = 0_i8
    ctype = -1

    if (temporal) then
       call vtkhdf_read_i8_range(grp, "Steps/NumberOfParts", &
            int(step, i8), 1_i8, values, ok)
       if (.not. ok) return
       nparts = values(1)
       call vtkhdf_read_i8_range(grp, "Steps/PartOffsets", &
            int(step, i8), 1_i8, values, ok)
       if (.not. ok) return
       part_offset = values(1)
       call vtkhdf_read_i8_range(grp, "Steps/CellOffsets", &
            int(step, i8), 1_i8, values, ok)
       if (.not. ok) return
       cell_offset = values(1)

       call vtkhdf_read_i8_range(grp, "NumberOfPoints", part_offset, &
            nparts, values, ok)
       if (.not. ok) return
    else
       part_offset = 0_i8
       cell_offset = 0_i8
       call vtkhdf_read_i8_range(grp, "NumberOfPoints", 0_i8, -1_i8, &
            values, ok)
       if (.not. ok) return
       nparts = size(values, kind=i8)
    end if
    npts = sum(values)

    call vtkhdf_read_i8_range(grp, "NumberOfCells", part_offset, nparts, &
         values, ok)
    if (.not. ok) return
    ncells = sum(values)

    call vtkhdf_read_i8_range(grp, "Types", cell_offset, 1_i8, values, ok)
    if (.not. ok) return
    ctype = int(values(1))

  end subroutine vtkhdf_step_layout

  !> Read consecutive entries of a one-dimensional integer dataset.
  !! @details Every rank opens the dataset, rank 0 reads the entries and
  !! broadcasts them, so all ranks return the same entries and @a ok.
  !! @param grp HDF5 group holding the dataset
  !! @param name Path of the dataset relative to @a grp
  !! @param offset Index of the first entry to read (0-based)
  !! @param n Number of entries to read, or a negative value to read every
  !! entry from @a offset on
  !! @param values The entries read
  !! @param ok Whether the dataset exists and holds the requested entries
  subroutine vtkhdf_read_i8_range(grp, name, offset, n, values, ok)
    integer(hid_t), intent(in) :: grp
    character(len=*), intent(in) :: name
    integer(kind=i8), intent(in) :: offset, n
    integer(kind=i8), allocatable, intent(inout) :: values(:)
    logical, intent(out) :: ok
    integer(hid_t) :: dset_id, filespace, memspace
    integer(hsize_t), dimension(1) :: dims, maxdims, dcount
    integer(kind=i8) :: count, extent, nread
    integer :: ierr, ndims
    logical :: exists

    if (allocated(values)) deallocate(values)

    ! Number of entries read on rank 0, or -1 if they cannot be read
    nread = -1_i8
    call h5lexists_f(grp, name, exists, ierr)
    if (ierr .ne. 0) exists = .false.
    if (exists) then
       call h5dopen_f(grp, name, dset_id, ierr)
       exists = ierr .eq. 0
    end if
    if (exists) then
       call h5dget_space_f(dset_id, filespace, ierr)
       call h5sget_simple_extent_ndims_f(filespace, ndims, ierr)
       if (ndims .eq. 1 .and. pe_rank .eq. 0) then
          call h5sget_simple_extent_dims_f(filespace, dims, maxdims, ierr)
          extent = int(dims(1), i8)
          count = n
          if (count .lt. 0_i8) count = extent - offset
          if (offset .ge. 0_i8 .and. count .ge. 1_i8 .and. &
               offset + count .le. extent) then
             dcount = int(count, hsize_t)
             call h5sselect_hyperslab_f(filespace, H5S_SELECT_SET_F, &
                  [int(offset, hsize_t)], dcount, ierr)
             if (ierr .eq. 0) then
                allocate(values(count))
                call h5screate_simple_f(1, dcount, memspace, ierr)
                call h5dread_f(dset_id, h5kind_to_type(i8, H5_INTEGER_KIND), &
                     values, dcount, ierr, file_space_id = filespace, &
                     mem_space_id = memspace)
                if (ierr .eq. 0) nread = count
                call h5sclose_f(memspace, ierr)
             end if
          end if
       end if
       call h5sclose_f(filespace, ierr)
       call h5dclose_f(dset_id, ierr)
    end if

    call MPI_Bcast(nread, 1, MPI_INTEGER8, 0, NEKO_COMM, ierr)
    ok = nread .ge. 1_i8
    if (.not. ok) then
       if (allocated(values)) deallocate(values)
       return
    end if
    if (pe_rank .ne. 0) allocate(values(nread))
    call MPI_Bcast(values, int(nread), MPI_INTEGER8, 0, NEKO_COMM, ierr)

  end subroutine vtkhdf_read_i8_range

  !> Find the number of points in each direction of the elements of a
  !! VTKHDF step, and check that the step holds the elements of a mesh.
  !! @details In 3D an element has lx**3 points and is written as one
  !! Lagrange hexahedron (VTK type 72) or as (lx-1)**3 linear hexahedra
  !! (type 12); in 2D, lx**2 points and one Lagrange quadrilateral (type 70)
  !! or (lx-1)**2 quadrilaterals (type 9). The point and cell counts of the
  !! step thus give its element count and lx. On a mismatch with @a msh,
  !! this raises an error and returns -1.
  !! @param msh Mesh of the field to read into
  !! @param npts Number of points of the step
  !! @param ncells Number of cells of the step
  !! @param cell_type VTK type of the cells of the step
  !! @param fname Name of the file, for messages
  function vtkhdf_file_lx(msh, npts, ncells, cell_type, fname) result(lx_f)
    type(mesh_t), intent(in) :: msh
    integer(kind=i8), intent(in) :: npts, ncells
    integer, intent(in) :: cell_type
    character(len=*), intent(in) :: fname
    integer :: lx_f
    integer(kind=i8) :: nel_f, lx, nodes
    logical :: lagrange
    character(len=256) :: error_message
    character(len=64) :: detail

    lx_f = -1

    select case (cell_type)
    case (72, 12)
       lagrange = cell_type .eq. 72
       if (msh%gdim .ne. 3) then
          call neko_error('VTKHDF: The file holds 3D cells, the case is ' // &
               '2D: ' // trim(fname))
          return
       end if
    case (70, 9)
       lagrange = cell_type .eq. 70
       if (msh%gdim .ne. 2) then
          call neko_error('VTKHDF: The file holds 2D cells, the case is ' // &
               '3D: ' // trim(fname))
          return
       end if
    case default
       write(error_message, '(A,I0)') 'VTKHDF: Unsupported VTK cell type ', &
            cell_type
       call neko_error(trim(error_message) // ' in ' // trim(fname))
       return
    end select

    ! Find the element count, and the points in each direction
    nel_f = 0_i8
    lx = 0_i8
    if (lagrange) then
       if (ncells .gt. 0_i8) then
          if (mod(npts, ncells) .eq. 0_i8) then
             nodes = npts / ncells
             lx = nint(real(nodes, dp)**(1.0_dp / real(msh%gdim, dp)), i8)
             if (lx**msh%gdim .eq. nodes) nel_f = ncells
          end if
       end if
    else
       lx = 2_i8
       do while (lx**msh%gdim .le. npts)
          nodes = lx**msh%gdim
          if (mod(npts, nodes) .eq. 0_i8) then
             if (ncells .eq. (npts / nodes) * (lx - 1_i8)**msh%gdim) then
                nel_f = npts / nodes
                exit
             end if
          end if
          lx = lx + 1_i8
       end do
    end if

    if (nel_f .le. 0_i8 .or. lx .lt. 2_i8) then
       write(detail, '(2(I0,A))') npts, ' points and ', ncells, ' cells'
       error_message = 'VTKHDF: The ' // trim(detail) // ' of the step'
       error_message = trim(error_message) // ' are not spectral elements in'
       call neko_error(trim(error_message) // ' ' // trim(fname))
       return
    end if

    if (nel_f .ne. int(msh%glb_nelv, i8)) then
       write(detail, '(I0,A,I0)') nel_f, ' elements of order ', lx - 1_i8
       error_message = 'VTKHDF: The file holds ' // trim(detail)
       write(detail, '(I0,A)') msh%glb_nelv, ' elements'
       error_message = trim(error_message) // ', the case ' // trim(detail)
       error_message = trim(error_message) // '; use a file of the same mesh:'
       call neko_error(trim(error_message) // ' ' // trim(fname))
       return
    end if

    lx_f = int(lx)

  end function vtkhdf_file_lx

#else
  ! -------------------------------------------------------------------------- !
  ! Dummy functions and subroutines

  !> Write data in HDF5 format (no HDF5 support)
  subroutine vtkhdf_file_write(this, data, t)
    class(vtkhdf_file_t), intent(inout) :: this
    class(*), target, intent(in) :: data
    real(kind=dp), intent(in), optional :: t
    call neko_error('Neko needs to be built with HDF5 support')
  end subroutine vtkhdf_file_write

  !> Read data in HDF5 format (no HDF5 support)
  subroutine vtkhdf_file_read(this, data)
    class(vtkhdf_file_t) :: this
    class(*), target, intent(inout) :: data
    call neko_error('Neko needs to be built with HDF5 support')
  end subroutine vtkhdf_file_read

#endif

  ! -------------------------------------------------------------------------- !
  ! Sub-cell node ordering functions for VTK compatibility

  !> Build linear hexahedron sub-cell node ordering for a spectral element.
  !! Returns an array of 0-based tensor-product indices that subdivides
  !! the lx*ly*lz grid into (lx-1)*(ly-1)*(lz-1) linear hexahedra
  !! (VTK_HEXAHEDRON, type 12), with 8 nodes per sub-cell.
  !! @param lx Number of points in x-direction
  !! @param ly Number of points in y-direction
  !! @param lz Number of points in z-direction
  !! @return Array of size 8*(lx-1)*(ly-1)*(lz-1) with 0-based indices
  pure function subdivide_to_hex_ordering(lx, ly, lz) result(node_order)
    integer, intent(in) :: lx, ly, lz
    integer :: node_order(8 * (lx - 1) * (ly - 1) * (lz - 1))
    integer :: ii, jj, kk, idx

    idx = 0

    do ii = 1, lx - 1
       do jj = 1, ly - 1
          do kk = 1, lz - 1
             node_order(idx + 1) = (kk - 1) * lx * ly + (jj - 1) * lx + ii - 1
             node_order(idx + 2) = (kk - 1) * lx * ly + (jj - 1) * lx + ii
             node_order(idx + 3) = (kk - 1) * lx * ly + jj * lx + ii
             node_order(idx + 4) = (kk - 1) * lx * ly + jj * lx + ii - 1
             node_order(idx + 5) = kk * lx * ly + (jj - 1) * lx + ii - 1
             node_order(idx + 6) = kk * lx * ly + (jj - 1) * lx + ii
             node_order(idx + 7) = kk * lx * ly + jj * lx + ii
             node_order(idx + 8) = kk * lx * ly + jj * lx + ii - 1
             idx = idx + 8
          end do
       end do
    end do

  end function subdivide_to_hex_ordering

  !> Build linear quadrilateral sub-cell node ordering for a spectral element.
  !! Returns an array of 0-based tensor-product indices that subdivides
  !! the lx*ly grid into (lx-1)*(ly-1) linear quadrilaterals
  !! (VTK_QUAD, type 9), with 4 nodes per sub-cell.
  !! @param lx Number of points in x-direction
  !! @param ly Number of points in y-direction
  !! @return Array of size 4*(lx-1)*(ly-1) with 0-based indices
  pure function subdivide_to_quad_ordering(lx, ly) result(node_order)
    integer, intent(in) :: lx, ly
    integer :: node_order(4 * (lx - 1) * (ly - 1))
    integer :: ii, jj, idx

    idx = 0

    do jj = 1, ly - 1
       do ii = 1, lx - 1
          node_order(idx + 1) = (jj - 1) * lx + ii - 1
          node_order(idx + 2) = (jj - 1) * lx + ii
          node_order(idx + 3) = jj * lx + ii
          node_order(idx + 4) = jj * lx + ii - 1
          idx = idx + 4
       end do
    end do

  end function subdivide_to_quad_ordering

end module vtkhdf_file
