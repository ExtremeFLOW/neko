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
!> Implements `cyclic_rotation_t`.
module cyclic_rotation
  use comm, only : NEKO_COMM
  use device, only : HOST_TO_DEVICE
  use dofmap, only : dofmap_t
  use mask, only : mask_t
  use math, only : NEKO_EPS
  use mesh, only : mesh_t
  use mpi_f08, only : MPI_Allreduce, MPI_INTEGER, MPI_SUM
  use num_types, only : rp
  use space, only : space_t
  use utils, only : index_is_on_facet, linear_index, neko_error
  use vector, only : vector_t
  implicit none
  private

  !> Rotation data of cyclic (rotationally periodic) boundaries.
  !! @details For every point on a periodic facet, holds the entries of the
  !! 2D rotation matrix that maps the x and y components of a vector to the
  !! components normal and tangential to the facet. The rotation axis is z.
  !! The rotations are applied by `rotate_cyc` in the `operators` module.
  !! The owner sets `enabled` and then calls `generate`, which allocates and
  !! fills the data. Until then `msk` is not set and has size 0.
  type, public :: cyclic_rotation_t
     !> Whether the periodic boundaries are cyclic.
     logical :: enabled = .false.
     !> Linear indices of the points on the periodic facets of this rank.
     type(mask_t) :: msk
     !> Entry (1,1) of the rotation matrix at each point of `msk`.
     type(vector_t) :: R11
     !> Entry (1,2) of the rotation matrix at each point of `msk`.
     type(vector_t) :: R12
   contains
     !> Destructor.
     procedure, pass(this) :: free => cyclic_rotation_free
     !> Compute the mask and the rotation matrices from the facet normals.
     procedure, pass(this) :: generate => cyclic_rotation_generate
  end type cyclic_rotation_t

contains

  !> Destructor.
  subroutine cyclic_rotation_free(this)
    class(cyclic_rotation_t), intent(inout) :: this

    call this%msk%free()

    call this%R11%free()
    call this%R12%free()

    this%enabled = .false.

  end subroutine cyclic_rotation_free

  !> Compute the mask and the rotation matrices from the facet normals.
  !! @details Does nothing unless `enabled` is set. Can be called again
  !! after the geometry has changed.
  !! @param msh The mesh.
  !! @param Xh The function space.
  !! @param dof The dofmap, for the coordinates of the points.
  !! @param nx The x component of the facet normals, as in `coef_t`.
  !! @param ny The y component of the facet normals, as in `coef_t`.
  subroutine cyclic_rotation_generate(this, msh, Xh, dof, nx, ny)
    class(cyclic_rotation_t), intent(inout) :: this
    type(mesh_t), intent(in) :: msh
    type(space_t), intent(in) :: Xh
    type(dofmap_t), intent(in) :: dof
    real(kind=rp), intent(in) :: nx(:,:,:,:)
    real(kind=rp), intent(in) :: ny(:,:,:,:)
    integer, allocatable :: idx(:)
    real(kind=rp) :: un(2), len, d
    integer :: lx, ly, lz, np, np_glb, ierr
    integer :: i, j, k, pf, pe, n, nc, ncyc

    if (.not. this%enabled) return

    np = msh%periodic%size
    call MPI_Allreduce(np, np_glb, 1, &
         MPI_INTEGER, MPI_SUM, NEKO_COMM, ierr)

    if (np_glb .eq. 0) then
       call neko_error("There are no periodic boundaries. " // &
            "Switch cyclic off in the case file.")
    end if

    if (np .eq. 0) return

    lx = Xh%lx
    ly = Xh%ly
    lz = Xh%lz

    ! Number of points on the periodic facets of this rank.
    ncyc = np * lx * lx
    allocate(idx(ncyc))

    call this%R11%init(ncyc, 'cyclic_R11')
    call this%R12%init(ncyc, 'cyclic_R12')

    nc = 1
    do n = 1, np
       pf = msh%periodic%facet_el(n)%x(1)
       pe = msh%periodic%facet_el(n)%x(2)
       do k = 1, lz
          do j = 1, ly
             do i = 1, lx
                if (index_is_on_facet(i, j, k, lx, ly, lz, pf)) then
                   if (nc .gt. ncyc) then
                      call neko_error("The number of cyclic GLL points " // &
                           "were not estimated correctly.")
                   end if
                   ! The facet arrays are indexed by the two directions
                   ! tangential to the facet.
                   select case (pf)
                   case (1, 2)
                      un(1) = nx(j, k, pf, pe)
                      un(2) = ny(j, k, pf, pe)
                   case (3, 4)
                      un(1) = nx(i, k, pf, pe)
                      un(2) = ny(i, k, pf, pe)
                   case (5, 6)
                      un(1) = nx(i, j, pf, pe)
                      un(2) = ny(i, j, pf, pe)
                   end select
                   len = sqrt(un(1) * un(1) + un(2) * un(2))
                   if (len .gt. NEKO_EPS) then
                      d = dof%y%x(i, j, k, pe) * un(1) &
                           - dof%x%x(i, j, k, pe) * un(2)

                      idx(nc) = linear_index(i, j, k, pe, lx, ly, lz)
                      this%R11%x(nc) = un(1) / len * sign(1.0_rp, d)
                      this%R12%x(nc) = un(2) / len * sign(1.0_rp, d)
                      nc = nc + 1
                   else
                      call neko_error("x and y components of surface " // &
                           "normals are zero. Cyclic rotations must be " // &
                           "around z-axis.")
                   end if
                end if
             end do
          end do
       end do
    end do

    if (nc - 1 /= ncyc) then
       call neko_error("The number of cyclic GLL points were " // &
            "not estimated correctly.")
    end if

    call this%msk%set(idx, ncyc)
    deallocate(idx)

    call this%R11%copy_from(HOST_TO_DEVICE, sync = .false.)
    call this%R12%copy_from(HOST_TO_DEVICE, sync = .false.)

  end subroutine cyclic_rotation_generate

end module cyclic_rotation
