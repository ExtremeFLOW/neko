! Copyright (c) 2023-2024, The Neko Authors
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
!
!> Implements `les_model_t`.
module les_model
  use num_types, only : rp
  use fluid_scheme_base, only : fluid_scheme_base_t
  use fluid_pnpn, only : fluid_pnpn_t
  use time_scheme_controller, only : time_scheme_controller_t
  use rhs_maker, only : rhs_maker_sumab_t, rhs_maker_sumab_fctry
  use field, only : field_t
  use field_series, only : field_series_t
  use json_module, only : json_file
  use registry, only : neko_registry
  use dofmap, only : dofmap_t
  use coefs, only : coef_t
  use gs_ops, only : GS_OP_ADD
  use neko_config, only : NEKO_BCKND_DEVICE
  use device, only : device_memcpy, HOST_TO_DEVICE
  use math, only : col2
  use device_math, only : device_col2
  use utils, only : neko_type_error, neko_error, neko_warning, NEKO_TYPENAME_LEN
  use comm, only : pe_rank
  implicit none
  private

  ! List of all possible types created by the factory routine
  character(len=20) :: DELTA_KNOWN_TYPES(3) = [character(len=20) :: &
       "pointwise", &
       "elementwise_average", &
       "elementwise_max"]

  !> Base abstract type for LES models based on the Boussinesq approximation.
  type, abstract, public :: les_model_t
     !> Pointer to the extrapolation scheme.
     type(time_scheme_controller_t), pointer :: ext_bdf => null()
     !> Pointer to the lag list of the velocities
     type(field_series_t), pointer :: ulag => null()
     type(field_series_t), pointer :: vlag => null()
     type(field_series_t), pointer :: wlag => null()
     !> Summation of AB/BDF contributions to extrapolate the field
     class(rhs_maker_sumab_t), allocatable :: sumab
     !> Logical variable for extrapolation
     logical :: if_ext = .false.
     !> Subgrid kinematic viscosity.
     type(field_t), pointer :: nut => null()
     !> LES lengthscale type
     character(len=:), allocatable :: delta_type
     !> LES lengthscale.
     type(field_t), pointer :: delta => null()
     !> SEM coefficients.
     type(coef_t), pointer :: coef => null()
   contains
     !> Constructor for the les_model_t (base) class.
     procedure, pass(this) :: init_base => les_model_init_base
     !> Destructor for the les_model_t (base) class.
     procedure, pass(this) :: free_base => les_model_free_base
     !> Compute the LES length-scale
     procedure, pass(this) :: compute_delta => les_model_compute_delta
     !> Compute the anisotropic LES filter-width tensor
     procedure, pass(this) :: compute_delta_tensor => &
          les_model_compute_delta_tensor
     !> The common constructor.
     procedure(les_model_init), pass(this), deferred :: init
     !> Destructor.
     procedure(les_model_free), pass(this), deferred :: free
     !> Compute eddy viscosity.
     procedure(les_model_compute), pass(this), deferred :: compute
  end type les_model_t

  abstract interface
     !> Compute eddy viscosity.
     !! @param t The time value.
     !! @param tstep The current time-step.
     subroutine les_model_compute(this, t, tstep)
       import les_model_t, rp
       class(les_model_t), intent(inout) :: this
       real(kind=rp), intent(in) :: t
       integer, intent(in) :: tstep
     end subroutine les_model_compute
  end interface

  abstract interface
     !> Common constructor.
     !! @param fluid The fluid_scheme_t object.
     !! @param json A dictionary with parameters.
     subroutine les_model_init(this, fluid, json)
       import les_model_t, json_file, fluid_scheme_base_t
       class(les_model_t), intent(inout) :: this
       class(fluid_scheme_base_t), intent(inout), target :: fluid
       type(json_file), intent(inout) :: json
     end subroutine les_model_init
  end interface

  abstract interface
     !> Destructor.
     subroutine les_model_free(this)
       import les_model_t
       class(les_model_t), intent(inout) :: this
     end subroutine les_model_free
  end interface

  interface
     !> LES model allocator.
     !! @param object The object to be allocated.
     !! @param type_name The name of the LES model.
     module subroutine les_model_allocator(object, type_name)
       class(les_model_t), allocatable, intent(inout) :: object
       character(len=*), intent(in) :: type_name
     end subroutine les_model_allocator
  end interface

  interface
     !> LES model factory. Both allocates and initializes the object.
     !! @param object The object to be allocated.
     !! @param type_name The name of the LES model.
     !! @param fluid The fluid scheme base type pointer.
     !! @param dofmap SEM map of degrees of freedom.
     !! @param coef SEM coefficients.
     !! @param json A dictionary with parameters.
     module subroutine les_model_factory(object, type_name, fluid, json)
       class(les_model_t), allocatable, intent(inout) :: object
       character(len=*), intent(in) :: type_name
       class(fluid_scheme_base_t), intent(inout) :: fluid
       type(json_file), intent(inout) :: json
     end subroutine les_model_factory
  end interface

  !
  ! Machinery for injecting user-defined types
  !

  !> Interface for an object allocator.
  !! Implemented in the user modules, should allocate the `obj` to the custom
  !! user type.
  abstract interface
     subroutine les_model_allocate(obj)
       import les_model_t
       class(les_model_t), allocatable, intent(inout) :: obj
     end subroutine les_model_allocate
  end interface

  interface
     !> Called in user modules to add an allocator for custom types.
     module subroutine register_les_model(type_name, allocator)
       character(len=*), intent(in) :: type_name
       procedure(les_model_allocate), pointer, intent(in) :: allocator
     end subroutine register_les_model
  end interface

  ! A name-allocator pair for user-defined types. A helper type to define a
  ! registry of custom allocators.
  type allocator_entry
     character(len=NEKO_TYPENAME_LEN) :: type_name
     procedure(les_model_allocate), pointer, nopass :: allocator
  end type allocator_entry

  !> Registry of LES model allocators for user-defined types
  type(allocator_entry), allocatable :: les_model_registry(:)

  !> The size of the `les_model_registry`
  integer :: les_model_registry_size = 0

  public :: les_model_factory, les_model_allocator, register_les_model, &
       les_model_allocate


contains
  !> Constructor for the les_model_t (base) class.
  !! @param fluid The fluid_scheme_t object.
  !! @param nu_name The name of the turbulent viscosity field.
  !! @param delta_type The type of filter size.
  !! @param if_ext Whether trapolate the velocity.
  subroutine les_model_init_base(this, fluid, nut_name, delta_type, if_ext)
    class(les_model_t), intent(inout) :: this
    class(fluid_scheme_base_t), intent(inout), target :: fluid
    character(len=*), intent(in) :: nut_name
    character(len=*), intent(in) :: delta_type
    logical, intent(in) :: if_ext

    associate(dofmap => fluid%dm_Xh, &
         coef => fluid%c_Xh)

      call neko_registry%add_field(dofmap, trim(nut_name), .true.)
      call neko_registry%add_field(dofmap, "les_delta", .true.)
      this%nut => neko_registry%get_field(trim(nut_name))
      this%delta => neko_registry%get_field("les_delta")
      this%coef => fluid%c_Xh
      this%delta_type = delta_type
      this%if_ext = if_ext

      if (pe_rank .eq. 0) then
         if (if_ext .eqv. .true.) then
            call neko_warning("Extrapolation of the velocity in eddy &
            &viscosity estimation might be unstable.")
         else
            call neko_warning("The time integration for eddy viscosity &
            &estimation is only first-order accurate")
         end if
      end if

      call this%compute_delta()

      select type (fluid)
      class is (fluid_pnpn_t)
         this%ulag => fluid%ulag
         this%vlag => fluid%vlag
         this%wlag => fluid%wlag
         ! Setup backend dependent summation of AB/BDF
         this%ext_bdf => fluid%ext_bdf
         call rhs_maker_sumab_fctry(this%sumab)
      class default
         if (this%if_ext .eqv. .true.) then
            call neko_error("Fluid scheme does not support &
            &velocity extrapolation")
         end if
      end select

    end associate
  end subroutine les_model_init_base

  !> Destructor for the les_model_t (base) class.
  subroutine les_model_free_base(this)
    class(les_model_t), intent(inout) :: this

    nullify(this%nut)
    nullify(this%delta)
    nullify(this%coef)
    nullify(this%ulag)
    nullify(this%vlag)
    nullify(this%wlag)
    nullify(this%ext_bdf)

    if (allocated(this%delta_type)) then
       deallocate(this%delta_type)
    end if

    if (allocated(this%sumab)) then
       deallocate(this%sumab)
    end if
  end subroutine les_model_free_base

  !> Compute the LES lengthscale.
  !! For each GLL point, we take the distance between its neighbours in all 3
  !! directions divided by 2 with the exception of face nodes, where only one
  !! neighbour exists. To form the lengthscale the distances along 3 directions
  !! are multiplied, and a cubic root is extracted from the result. This
  !! roughly corresponds to a cubic root of the cell volume in FVM computations.
  subroutine les_model_compute_delta(this)
    class(les_model_t), intent(inout) :: this
    integer :: e, i, j, k
    integer :: im, ip, jm, jp, km, kp
    real(kind=rp) :: di, dj, dk, ndim_inv, volume_element
    integer :: lx_half, ly_half, lz_half
    character(len=:), allocatable :: type_string

    lx_half = this%coef%Xh%lx / 2
    ly_half = this%coef%Xh%ly / 2
    lz_half = this%coef%Xh%lz / 2

    associate(dof => this%coef%dof)

      if (this%delta_type .eq. "elementwise_max") then
         ! use a same length scale throughout an entire element
         ! the length scale is based on maximum GLL spacing
         do e = 1, this%coef%msh%nelv
            di = (dof%x%x(lx_half, 1, 1, e) &
                 - dof%x%x(lx_half + 1, 1, 1, e))**2 &
                 + (dof%y%x(lx_half, 1, 1, e) &
                 - dof%y%x(lx_half + 1, 1, 1, e))**2 &
                 + (dof%z%x(lx_half, 1, 1, e) &
                 - dof%z%x(lx_half + 1, 1, 1, e))**2

            dj = (dof%x%x(1, ly_half, 1, e) &
                 - dof%x%x(1, ly_half + 1, 1, e))**2 &
                 + (dof%y%x(1, ly_half, 1, e) &
                 - dof%y%x(1, ly_half + 1, 1, e))**2 &
                 + (dof%z%x(1, ly_half, 1, e) &
                 - dof%z%x(1, ly_half + 1, 1, e))**2

            dk = (dof%x%x(1, 1, lz_half, e) &
                 - dof%x%x(1, 1, lz_half + 1, e))**2 &
                 + (dof%y%x(1, 1, lz_half, e) &
                 - dof%y%x(1, 1, lz_half + 1, e))**2 &
                 + (dof%z%x(1, 1, lz_half, e) &
                 - dof%z%x(1, 1, lz_half + 1, e))**2
            di = sqrt(di)
            dj = sqrt(dj)
            dk = sqrt(dk)
            this%delta%x(:,:,:,e) = (di * dj * dk)**(1.0_rp / 3.0_rp)
         end do
      else if (this%delta_type .eq. "elementwise_average") then
         ! use a same length scale throughout an entire element
         ! the length scale is based on (volume)^(1/3)/(N+1)
         do e = 1, this%coef%msh%nelv
            volume_element = 0.0_rp
            do k = 1, this%coef%Xh%lx * this%coef%Xh%ly * this%coef%Xh%lz
               volume_element = volume_element + this%coef%B(k, 1, 1, e)
            end do
            this%delta%x(:,:,:,e) = (volume_element / &
                 (this%coef%Xh%lx - 1.0_rp) / &
                 (this%coef%Xh%ly - 1.0_rp) / &
                 (this%coef%Xh%lz - 1.0_rp) ) ** (1.0_rp / 3.0_rp)
         end do
      else if (this%delta_type .eq. "pointwise") then
         do e = 1, this%coef%msh%nelv
            do k = 1, this%coef%Xh%lz
               km = max(1, k-1)
               kp = min(this%coef%Xh%lz, k+1)

               do j = 1, this%coef%Xh%ly
                  jm = max(1, j-1)
                  jp = min(this%coef%Xh%ly, j+1)

                  do i = 1, this%coef%Xh%lx
                     im = max(1, i-1)
                     ip = min(this%coef%Xh%lx, i+1)

                     di = (dof%x%x(ip, j, k, e) - &
                          dof%x%x(im, j, k, e))**2 &
                          + (dof%y%x(ip, j, k, e) - &
                          dof%y%x(im, j, k, e))**2 &
                          + (dof%z%x(ip, j, k, e) - &
                          dof%z%x(im, j, k, e))**2

                     dj = (dof%x%x(i, jp, k, e) - &
                          dof%x%x(i, jm, k, e))**2 &
                          + (dof%y%x(i, jp, k, e) - &
                          dof%y%x(i, jm, k, e))**2 &
                          + (dof%z%x(i, jp, k, e) - &
                          dof%z%x(i, jm, k, e))**2

                     dk = (dof%x%x(i, j, kp, e) - &
                          dof%x%x(i, j, km, e))**2 &
                          + (dof%y%x(i, j, kp, e) - &
                          dof%y%x(i, j, km, e))**2 &
                          + (dof%z%x(i, j, kp, e) - &
                          dof%z%x(i, j, km, e))**2

                     di = sqrt(di) / (ip - im)
                     dj = sqrt(dj) / (jp - jm)
                     dk = sqrt(dk) / (kp - km)
                     this%delta%x(i,j,k,e) = (di * dj * dk)**(1.0_rp / 3.0_rp)

                  end do
               end do
            end do
         end do
      else
         call neko_type_error("delta_type for LES model", &
              this%delta_type, DELTA_KNOWN_TYPES)
         stop
      end if

      if (NEKO_BCKND_DEVICE .eq. 1) then
         call device_memcpy(this%delta%x, this%delta%x_d, this%delta%dof%size(),&
              HOST_TO_DEVICE, sync = .false.)
      end if
    end associate
  end subroutine les_model_compute_delta

  !> Compute the anisotropic LES filter-width tensor
  !! G_{ab} = \sum_m d_{m,a} d_{m,b}, where d_m is the
  !! physical grid-step vector along the m-th local (r, s, t) direction.
  !! For a cartesian axis-aligned element G = diag(dx^2, dy^2, dz^2), so
  !! that the Vreman tensor beta = A G A^T reduce to Vreman's
  !! beta_{ij} = \Delta_m^2 \partial_m u_i \partia_m u_j .
  !! @param g11, g12, g13, g22, g23, g33 Components of the symmetric tensor.
  subroutine les_model_compute_delta_tensor(this, g11, g12, g13, &
       g22, g23, g33)
    class(les_model_t), intent(inout) :: this
    type(field_t), intent(inout) :: g11, g12, g13, g22, g23, g33
    integer :: e, i, j, k, lx, ly, lz
    integer :: im, ip, jm, jp, km, kp
    real(kind=rp) :: dr(3), ds(3), dt(3)

    lx = this%coef%Xh%lx
    ly = this%coef%Xh%ly
    lz = this%coef%Xh%lz

    do e = 1, this%coef%msh%nelv
       if (this%delta_type .eq. "elementwise_max") then
          call step(dr, lx/2, 1, 1, lx/2 + 1, 1, 1, e, 1)
          call step(ds, 1, ly/2, 1, 1, ly/2 + 1, 1, e, 1)
          call step(dt, 1, 1, lz/2, 1, 1, lz/2 + 1, e, 1)
       else if (this%delta_type .eq. "elementwise_average") then
          call step(dr, 1, 1, 1, lx, 1, 1, e, lx - 1)
          call step(ds, 1, 1, 1, 1, ly, 1, e, ly - 1)
          call step(dt, 1, 1, 1, 1, 1, lz, e, lz - 1)
       else if (this%delta_type .ne. "pointwise") then
          call neko_type_error("delta_type for LES model", &
               this%delta_type, DELTA_KNOWN_TYPES)
       end if

       do k = 1, lz
          km = max(1, k-1)
          kp = min(lz, k+1)
          do j = 1, ly
             jm = max(1, j-1)
             jp = min(ly, j+1)
             do i = 1, lx
                im = max(1, i-1)
                ip = min(lx, i+1)
                if (this%delta_type .eq. "pointwise") then
                   call step(dr, im, j, k, ip, j, k, e, ip - im)
                   call step(ds, i, jm, k, i, jp, k, e, jp - jm)
                   call step(dt, i, j, km, i, j, kp, e, kp - km)
                end if
                g11%x(i,j,k,e) = dr(1)*dr(1) + ds(1)*ds(1) + dt(1)*dt(1)
                g12%x(i,j,k,e) = dr(1)*dr(2) + ds(1)*ds(2) + dt(1)*dt(2)
                g13%x(i,j,k,e) = dr(1)*dr(3) + ds(1)*ds(3) + dt(1)*dt(3)
                g22%x(i,j,k,e) = dr(2)*dr(2) + ds(2)*ds(2) + dt(2)*dt(2)
                g23%x(i,j,k,e) = dr(2)*dr(3) + ds(2)*ds(3) + dt(2)*dt(3)
                g33%x(i,j,k,e) = dr(3)*dr(3) + ds(3)*ds(3) + dt(3)*dt(3)
             end do
          end do
       end do
    end do

    if (NEKO_BCKND_DEVICE .eq. 1) then
       call device_memcpy(g11%x, g11%x_d, g11%dof%size(), HOST_TO_DEVICE, &
            sync = .false.)
       call device_memcpy(g12%x, g12%x_d, g12%dof%size(), HOST_TO_DEVICE, &
            sync = .false.)
       call device_memcpy(g13%x, g13%x_d, g13%dof%size(), HOST_TO_DEVICE, &
            sync = .false.)
       call device_memcpy(g22%x, g22%x_d, g22%dof%size(), HOST_TO_DEVICE, &
            sync = .false.)
       call device_memcpy(g23%x, g23%x_d, g23%dof%size(), HOST_TO_DEVICE, &
            sync = .false.)
       call device_memcpy(g33%x, g33%x_d, g33%dof%size(), HOST_TO_DEVICE, &
            sync = .true.)
    end if

  contains

    !> Step vector from GLL point (i1,j1,k1) to (i2,j2,k2) divided by n.
    subroutine step(d, i1, j1, k1, i2, j2, k2, el, n)
      real(kind=rp), intent(out) :: d(3)
      integer, intent(in) :: i1, j1, k1, i2, j2, k2, el, n
      d(1) = (this%coef%dof%x%x(i2,j2,k2,el) &
           - this%coef%dof%x%x(i1,j1,k1,el)) / real(n, rp)
      d(2) = (this%coef%dof%y%x(i2,j2,k2,el) &
           - this%coef%dof%y%x(i1,j1,k1,el)) / real(n, rp)
      d(3) = (this%coef%dof%z%x(i2,j2,k2,el) &
           - this%coef%dof%z%x(i1,j1,k1,el)) / real(n, rp)
    end subroutine step

  end subroutine les_model_compute_delta_tensor

end module les_model
