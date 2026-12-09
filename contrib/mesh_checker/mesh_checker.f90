! Copyright (c) 2024-2026, The Neko Authors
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
! Mesh diagnostics tool
program mesh_checker
  use neko
  use non_normal_aligned, only : non_normal_aligned_t
  implicit none

  character(len=NEKO_FNAME_LEN) :: inputchar, mesh_fname
  character(len=4) :: normal_alignment
  type(file_t) :: mesh_file
  type(mesh_t) :: msh
  integer :: argc, i, j, k, n_labeled, ierr, n
  character(len=LOG_SIZE) :: log_buf
  integer :: total_size, inlet_size, wall_size, periodic_size
  integer :: outlet_size, symmetry_size, outlet_normal_size
  integer :: e, f, n_unlabeled_local, n_unlabeled_global
  integer :: n_axis_aligned, axis_alignment_local(4), axis_alignment(4)
  type(dirichlet_t) :: bdry_mask
  type(non_normal_aligned_t) :: normal_alignment_probe
  type(field_t) :: bdry_field
  type(file_t) :: bdry_file
  type(space_t) :: Xh
  type(gs_t) :: gs
  type(coef_t) :: coef
  type(dofmap_t) :: dofmap
  logical :: write_zone_ids
  logical, allocatable :: is_periodic(:,:)
  real(kind=rp) :: xmin, xmax, ymin, ymax, zmin, zmax
  real(kind=rp) :: sx, sy, sz
  real(kind=rp), parameter :: axis_alignment_tol = 1e-3_rp
  logical :: failed

  argc = command_argument_count()

  if (argc .lt. 1) then
     if (pe_rank .eq. 0) then
        write(*,*) 'Usage: ./mesh_checker mesh.nmsh [--write_zone_indices]'
        write(*,*) '--write_zone_indices : write a field file with boundaries &
        & marked by zone index.'
     end if
     stop
  end if

  call neko_init

  call get_command_argument(1, inputchar)
  read(inputchar, *) mesh_fname

  write_zone_ids = .false.

  do i = 2, argc
     call get_command_argument(i, inputchar)
     if (trim(inputchar) == "--write_zone_indices") then
        write_zone_ids = .true.
     end if
  end do

  failed = .false.

  call mesh_file%init(trim(mesh_fname))
  call mesh_file%read(msh)

  if (msh%gdim .eq. 2) then
     call Xh%init(1, 3, 3)
  else
     call Xh%init(1, 3, 3, 3)
  end if
  call dofmap%init(msh, Xh)
  call gs%init(dofmap)
  call coef%init(gs)
  call normal_alignment_probe%init_from_components(coef, [0.0_rp, 0.0_rp, &
       0.0_rp])

  call MPI_Allreduce(msh%periodic%size, periodic_size, 1, &
       MPI_INTEGER, MPI_SUM, NEKO_COMM, ierr)

  xmin = glmin(dofmap%x%x, dofmap%size())
  ymin = glmin(dofmap%y%x, dofmap%size())
  zmin = glmin(dofmap%z%x, dofmap%size())
  xmax = glmax(dofmap%x%x, dofmap%size())
  ymax = glmax(dofmap%y%x, dofmap%size())
  zmax = glmax(dofmap%z%x, dofmap%size())

  if (pe_rank .eq. 0) then
     write(*,*) ''
     write(*,*) '--------------Size-------------'
     write(*,*) 'Number of elements: ', msh%glb_nelv
     write(*,*) 'Number of points:   ', msh%glb_mpts
     write(*,*) 'Number of faces:    ', msh%glb_mfcs
     write(*,*) 'Number of edges:    ', msh%glb_meds
     write(*,*) 'Bounding box:'
     write(*,'(A,2(g10.3,1X))') '    x', xmin, xmax
     write(*,'(A,2(g10.3,1X))') '    y', ymin, ymax
     write(*,'(A,2(g10.3,1X))') '    z', zmin, zmax
     write(*,*) ''
     write(*,*) '--------------Zones------------'
     write(*,'(A, I0)') ' Number of periodic faces: ', periodic_size
     write(*,*) ''
     write(*,*) 'Labeled zones: '
  end if

  !
  ! Identify unlabeled external faces
  !

  ! First, mark periodic faces in the mesh
  allocate(is_periodic(2 * msh%gdim, msh%nelv))
  is_periodic = .false.
  do i = 1, msh%periodic%size
     f = msh%periodic%facet_el(i)%x(1)
     e = msh%periodic%facet_el(i)%x(2)
     is_periodic(f, e) = .true.
  end do

  ! Loop through faces and check
  ! - Not periodic.
  ! - facet_neigh = 0, so external face.
  ! - face_type = 0, so not a labeled zone.
  ! This combo should never occur in a valid mesh.
  n_unlabeled_local = 0
  do e = 1, msh%nelv
     do f = 1, 2 * msh%gdim
        if (msh%facet_neigh(f, e) == 0 .and. &
             msh%facet_type(f, e) == 0 .and. &
             .not. is_periodic(f, e)) then
           n_unlabeled_local = n_unlabeled_local + 1
        end if
     end do
  end do

  call MPI_Allreduce(n_unlabeled_local, n_unlabeled_global, 1, &
       MPI_INTEGER, MPI_SUM, NEKO_COMM, ierr)

  if (n_unlabeled_global .gt. 0) then
     failed = .true.
     if (pe_rank .eq. 0) then
        write(*,*) 'Error: Found ', n_unlabeled_global, &
             ' unlabeled external faces.'
     end if
  end if

  !
  ! Report labeled zones
  !

  do i = 1, size(msh%labeled_zones)

     call MPI_Allreduce(msh%labeled_zones(i)%size, total_size, 1, &
          MPI_INTEGER, MPI_SUM, NEKO_COMM, ierr)

     axis_alignment_local = 0
     do j = 1, msh%labeled_zones(i)%size
        f = msh%labeled_zones(i)%facet_el(j)%x(1)
        e = msh%labeled_zones(i)%facet_el(j)%x(2)
        call normal_alignment_probe%get_normal_axis(sx, sy, sz, f, e)

        n_axis_aligned = count([sx, sy, sz] .lt. axis_alignment_tol)
        if (n_axis_aligned .eq. 1) then
           if (sx .lt. axis_alignment_tol) then
              axis_alignment_local(1) = axis_alignment_local(1) + 1
           else if (sy .lt. axis_alignment_tol) then
              axis_alignment_local(2) = axis_alignment_local(2) + 1
           else
              axis_alignment_local(3) = axis_alignment_local(3) + 1
           end if
        else
           axis_alignment_local(4) = axis_alignment_local(4) + 1
        end if
     end do

     call MPI_Allreduce(axis_alignment_local, axis_alignment, 4, &
          MPI_INTEGER, MPI_SUM, NEKO_COMM, ierr)
     if (total_size .gt. 0 .and. pe_rank .eq. 0) then
        normal_alignment = 'none'
        if (axis_alignment(1) .eq. total_size) then
           normal_alignment = 'x'
        else if (axis_alignment(2) .eq. total_size) then
           normal_alignment = 'y'
        else if (axis_alignment(3) .eq. total_size) then
           normal_alignment = 'z'
        end if

        write(*,'(A,I2,A,I0,A,A)') &
             '    Zone ', i, ': ', total_size, &
             ' faces. Normal alignment: ', trim(normal_alignment)

     end if
  end do

  if (write_zone_ids) then
     if (pe_rank .eq. 0) write(*,*) 'Writing zone ids to zone_indices0.f00000'
     call bdry_field%init(dofmap)

     do i = 1, size(msh%labeled_zones)
        call bdry_mask%init_from_components(coef, real(i, kind=rp))
        call bdry_mask%mark_zone(msh%labeled_zones(i))
        call bdry_mask%finalize()
        call bdry_mask%apply_scalar(bdry_field%x, dofmap%size())
        call bdry_mask%free()
     end do

     call bdry_file%init('zone_indices.fld')
     call bdry_file%write(bdry_field)

     do e = 1, msh%nelv
        do i = 1, dofmap%Xh%lx
           do j = 1, dofmap%Xh%ly
              do k = 1, dofmap%Xh%lz
                 bdry_field%x(i, j, k, e) = coef%jac(i, j, k, e)
                 if (coef%jac(i, j, k, e) .lt. 0.0_rp) then
                    write(*,*) 'Warning: Found negative jacobian at element ', &
                         e, &
                         ' at local point (', i, ',', j, ',', k, ')'
                 end if
              end do
           end do
        end do
     end do

     call bdry_file%write(bdry_field)

     call bdry_field%free()
     call bdry_mask%free()
  end if

  call normal_alignment_probe%free()
  call coef%free()
  call dofmap%free()
  call Xh%free()
  call gs%free()
  call msh%free()
  deallocate(is_periodic)

  if (pe_rank .eq. 0) write(*,*) 'Done'
  call neko_finalize

  if (failed) then
     call neko_error("Mesh check failed with one or several errors.")
  end if

end program mesh_checker
