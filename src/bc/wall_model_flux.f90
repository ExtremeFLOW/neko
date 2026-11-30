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
!> Defines `wall_model_flux_t`, a Neumann condition applying the scalar flux
!! computed by a wall model.
module wall_model_flux
  use num_types, only : rp
  use coefs, only : coef_t
  use neumann, only : neumann_t
  use field, only : field_t
  use vector, only : vector_t
  use registry, only : neko_registry
  use json_module, only : json_file
  use json_utils, only : json_get
  use utils, only : neko_error
  use device_math, only : device_masked_gather_copy_0, device_col2
  use neko_config, only : NEKO_BCKND_DEVICE
  use time_state, only : time_state_t
  use, intrinsic :: iso_c_binding, only : c_ptr
  implicit none
  private

  !> Weak (Neumann) boundary condition that imposes on a scalar the wall
  !! flux computed by a thermal wall model (e.g. MOST, Richardson).
  !! @details The wall model is owned by the fluid `wall_model_bc_t` and is
  !! evaluated during the fluid step. It writes the kinematic wall flux
  !! (units of [scalar] * m/s) into a registry field named
  !! `<scalar_name>_wm_flux`. This boundary condition reads that field at
  !! its own facet nodes, multiplies by rho * cp to obtain the flux expected
  !! by the scalar equation, and applies it through `neumann_t`.
  !! A separate type is used, rather than applying `wall_model_bc_t` to the
  !! scalar, so that the wall model is evaluated only once per time step and
  !! the fluid and scalar boundary conditions exchange data only through the
  !! registry.
  !! @note The boundary condition must be applied to the same zones as the
  !! fluid wall model. At nodes not covered by the wall model the flux is zero.
  type, public, extends(neumann_t) :: wall_model_flux_t
     !> The kinematic scalar flux computed by the wall model, registered as
     !! `<scalar_name>_wm_flux`.
     type(field_t), pointer :: wm_flux => null()
     !> The density field.
     type(field_t), pointer :: rho => null()
     !> The specific heat capacity field of the scalar.
     type(field_t), pointer :: cp => null()
     !> Work array on the facet nodes, used on the device.
     type(vector_t), private :: work
   contains
     !> Constructor from JSON.
     procedure, pass(this) :: init => wall_model_flux_init
     !> Constructor from components.
     procedure, pass(this) :: wall_model_flux_init_from_components
     generic :: init_from_components => wall_model_flux_init_from_components
     !> Destructor.
     procedure, pass(this) :: free => wall_model_flux_free
     !> Finalize the construction.
     procedure, pass(this) :: finalize => wall_model_flux_finalize
     !> Add the weak flux contribution to a scalar right-hand side.
     procedure, pass(this) :: apply_scalar => wall_model_flux_apply_scalar
     !> Add the weak flux contribution to a scalar right-hand side (device).
     procedure, pass(this) :: apply_scalar_dev => &
          wall_model_flux_apply_scalar_dev
     !> Apply to a vector: not supported, raises an error.
     procedure, pass(this) :: apply_vector => wall_model_flux_apply_vector
     !> Apply to a vector (device): not supported, raises an error.
     procedure, pass(this) :: apply_vector_dev => &
          wall_model_flux_apply_vector_dev
     !> Common part of the constructors.
     procedure, pass(this), private :: init_flux_field => &
          wall_model_flux_init_flux_field
  end type wall_model_flux_t

contains

  !> Constructor from JSON.
  !! @param coef The SEM coefficients.
  !! @param json The JSON object configuring the boundary condition.
  !! @note The `rho` and `cp` pointers must be set before this call. This is
  !! done by the scalar boundary condition factory, which also adds the name
  !! of the scalar as `field_name` to the JSON.
  subroutine wall_model_flux_init(this, coef, json)
    class(wall_model_flux_t), intent(inout), target :: this
    type(coef_t), target, intent(in) :: coef
    type(json_file), intent(inout) :: json
    character(len=:), allocatable :: field_name

    call json_get(json, "field_name", field_name)
    call this%init_flux_field(coef, field_name)
    deallocate(field_name)
  end subroutine wall_model_flux_init

  !> Constructor from components.
  !! @param coef The SEM coefficients.
  !! @param field_name The name of the scalar the flux is applied to.
  !! @param rho The density field.
  !! @param cp The specific heat capacity field of the scalar.
  subroutine wall_model_flux_init_from_components(this, coef, field_name, &
       rho, cp)
    class(wall_model_flux_t), intent(inout), target :: this
    type(coef_t), target, intent(in) :: coef
    character(len=*), intent(in) :: field_name
    type(field_t), target, intent(in) :: rho
    type(field_t), target, intent(in) :: cp

    this%rho => rho
    this%cp => cp
    call this%init_flux_field(coef, field_name)
  end subroutine wall_model_flux_init_from_components

  !> Common part of the constructors. Initializes the underlying Neumann
  !! condition with a zero flux and gets the wall model flux field.
  !! Raises an error if no wall model has registered a flux for the scalar.
  !! @param coef The SEM coefficients.
  !! @param field_name The name of the scalar the flux is applied to.
  subroutine wall_model_flux_init_flux_field(this, coef, field_name)
    class(wall_model_flux_t), intent(inout), target :: this
    type(coef_t), target, intent(in) :: coef
    character(len=*), intent(in) :: field_name

    call this%neumann_t%init_from_components(coef, 0.0_rp)

    ! The fluid, and with it its wall model, is initialized before the
    ! scalars, so the flux field must already exist. If it does not, no wall
    ! model computes a flux for this scalar, and the condition would silently
    ! apply a zero flux.
    if (.not. neko_registry%field_exists(trim(field_name) // "_wm_flux")) then
       call neko_error("wall_model_flux on scalar '" // trim(field_name) // &
            "': no wall model computes a flux for this scalar. Use a " // &
            "MOST or Richardson wall model with scalar_field = '" // &
            trim(field_name) // "' on the same zones.")
    end if
    this%wm_flux => neko_registry%get_field(trim(field_name) // "_wm_flux")
  end subroutine wall_model_flux_init_flux_field

  !> Destructor.
  subroutine wall_model_flux_free(this)
    class(wall_model_flux_t), target, intent(inout) :: this

    call this%neumann_t%free()
    call this%work%free()

    nullify(this%wm_flux)
    nullify(this%rho)
    nullify(this%cp)
  end subroutine wall_model_flux_free

  !> Finalize the construction.
  subroutine wall_model_flux_finalize(this)
    class(wall_model_flux_t), target, intent(inout) :: this

    if (.not. associated(this%rho) .or. .not. associated(this%cp)) then
       call neko_error("wall_model_flux: rho and cp are not set")
    end if

    call this%neumann_t%finalize()

    ! The flux is updated every time step, so the homogeneous shortcut of
    ! neumann_t must not be used, even though it starts from zero.
    this%uniform_0 = .false.

    call this%work%init(this%facet_node_msk(0))
  end subroutine wall_model_flux_finalize

  !> Add the weak flux contribution to a scalar right-hand side.
  !! @param x The right-hand side.
  !! @param n The size of x.
  !! @param time The current time state.
  !! @param strong Whether we are setting a strong or a weak bc.
  !! @note Called inside the parallel region of `bc_list_t`, hence the
  !! orphaned `omp do`.
  subroutine wall_model_flux_apply_scalar(this, x, n, time, strong)
    class(wall_model_flux_t), intent(inout) :: this
    integer, intent(in) :: n
    real(kind=rp), intent(inout), dimension(n) :: x
    type(time_state_t), intent(in), optional :: time
    logical, intent(in), optional :: strong
    integer :: i, k
    logical :: strong_

    if (present(strong)) then
       strong_ = strong
    else
       strong_ = .true.
    end if

    if (.not. strong_) then
       ! Gather the wall model flux at the facet nodes and convert it from
       ! a kinematic flux to the flux of the scalar equation.
       !$omp do
       do i = 1, this%facet_node_msk(0)
          k = this%facet_node_msk(i)
          this%flux(1)%x(i) = this%wm_flux%x(k,1,1,1) * &
               this%rho%x(k,1,1,1) * this%cp%x(k,1,1,1)
       end do
       !$omp end do
    end if

    call this%neumann_t%apply_scalar(x, n, time, strong_)
  end subroutine wall_model_flux_apply_scalar

  !> Add the weak flux contribution to a scalar right-hand side (device).
  !! @param x_d Device pointer to the right-hand side.
  !! @param time The current time state.
  !! @param strong Whether we are setting a strong or a weak bc.
  !! @param strm Device stream.
  subroutine wall_model_flux_apply_scalar_dev(this, x_d, time, strong, strm)
    class(wall_model_flux_t), intent(inout), target :: this
    type(c_ptr), intent(inout) :: x_d
    type(time_state_t), intent(in), optional :: time
    logical, intent(in), optional :: strong
    type(c_ptr), intent(inout) :: strm
    integer :: m, n
    logical :: strong_

    if (present(strong)) then
       strong_ = strong
    else
       strong_ = .true.
    end if

    m = this%facet_node_msk(0)
    if (.not. strong_ .and. m .gt. 0) then
       n = this%wm_flux%size()
       ! Gather the wall model flux at the facet nodes and convert it from
       ! a kinematic flux to the flux of the scalar equation.
       call device_masked_gather_copy_0(this%flux(1)%x_d, this%wm_flux%x_d, &
            this%facet_node_msk_d, n, m, strm)
       call device_masked_gather_copy_0(this%work%x_d, this%rho%x_d, &
            this%facet_node_msk_d, n, m, strm)
       call device_col2(this%flux(1)%x_d, this%work%x_d, m, strm)
       call device_masked_gather_copy_0(this%work%x_d, this%cp%x_d, &
            this%facet_node_msk_d, n, m, strm)
       call device_col2(this%flux(1)%x_d, this%work%x_d, m, strm)
    end if

    call this%neumann_t%apply_scalar_dev(x_d, time, strong_, strm)
  end subroutine wall_model_flux_apply_scalar_dev

  !> Apply to a vector: not supported, raises an error.
  subroutine wall_model_flux_apply_vector(this, x, y, z, n, time, strong)
    class(wall_model_flux_t), intent(inout) :: this
    integer, intent(in) :: n
    real(kind=rp), intent(inout), dimension(n) :: x
    real(kind=rp), intent(inout), dimension(n) :: y
    real(kind=rp), intent(inout), dimension(n) :: z
    type(time_state_t), intent(in), optional :: time
    logical, intent(in), optional :: strong

    call neko_error("wall_model_flux cannot be applied to vector fields")
  end subroutine wall_model_flux_apply_vector

  !> Apply to a vector (device): not supported, raises an error.
  subroutine wall_model_flux_apply_vector_dev(this, x_d, y_d, z_d, time, &
       strong, strm)
    class(wall_model_flux_t), intent(inout), target :: this
    type(c_ptr), intent(inout) :: x_d
    type(c_ptr), intent(inout) :: y_d
    type(c_ptr), intent(inout) :: z_d
    type(time_state_t), intent(in), optional :: time
    logical, intent(in), optional :: strong
    type(c_ptr), intent(inout) :: strm

    call neko_error("wall_model_flux cannot be applied to vector fields")
  end subroutine wall_model_flux_apply_vector_dev

end module wall_model_flux
