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
!> A material property, such as the density or the viscosity, together
!! with how it varies in space and time.
!! @details The variation is fixed when the property is initialized, so that
!! a scheme can select code paths from it once. A property that is uniform in
!! space keeps its value in `value` on the host, which can be passed to
!! kernels as an argument without copying the field from the device. The
!! field `f` is always kept up to date as well, for code that needs the
!! property as a field.
module material_property
  use neko_config, only : NEKO_BCKND_DEVICE
  use num_types, only : rp
  use device, only : device_memcpy, DEVICE_TO_HOST
  use field, only : field_t
  use field_math, only : field_cfill, field_glmax, field_glmin
  use utils, only : neko_error
  implicit none
  private

  !> Uniform in space and constant in time.
  integer, parameter, public :: MP_CONSTANT = 1
  !> Uniform in space, but changing in time.
  integer, parameter, public :: MP_TIME_DEPENDENT = 2
  !> Varying in space, and possibly in time.
  integer, parameter, public :: MP_FIELD = 3

  !> A material property and how it varies.
  !! @details The field `f` is filled for all variations, so code using it is
  !! always correct. When `is_uniform` is true, `value` can be used instead, to
  !! avoid reading a field in a kernel. On device backends, only the device
  !! values of `f` are kept up to date. Anything computed from a property and
  !! stored must be recomputed when the property changes.
  type, public :: material_property_t
     !> How the property varies, one of `MP_CONSTANT`, `MP_TIME_DEPENDENT`
     !! or `MP_FIELD`.
     integer :: variation = MP_CONSTANT
     !> The value of the property, when it is uniform in space.
     !! Not used for `MP_FIELD`.
     real(kind=rp) :: value = 0.0_rp
     !> The property as a field.
     type(field_t), pointer :: f => null()
   contains
     !> Constructor.
     procedure, pass(this) :: init => material_property_init
     !> Destructor.
     procedure, pass(this) :: free => material_property_free
     !> Whether the property is uniform in space.
     procedure, pass(this) :: is_uniform => material_property_is_uniform
     !> Whether the property is constant in space and time.
     procedure, pass(this) :: is_constant => material_property_is_constant
     !> Set a uniform value, filling the field.
     procedure, pass(this) :: set_value => material_property_set_value
     !> Set the uniform value from the field.
     procedure, pass(this) :: value_from_field => &
          material_property_value_from_field
  end type material_property_t

  public :: material_property_variation_from_name

contains

  !> Constructor.
  !! @param f The field holding the property.
  !! @param variation How the property varies, one of `MP_CONSTANT`,
  !! `MP_TIME_DEPENDENT` or `MP_FIELD`.
  subroutine material_property_init(this, f, variation)
    class(material_property_t), intent(inout) :: this
    type(field_t), target, intent(in) :: f
    integer, intent(in) :: variation

    call this%free()

    if (variation .ne. MP_CONSTANT .and. &
         variation .ne. MP_TIME_DEPENDENT .and. &
         variation .ne. MP_FIELD) then
       call neko_error("Invalid material property variation")
    end if

    this%f => f
    this%variation = variation
  end subroutine material_property_init

  !> Destructor.
  subroutine material_property_free(this)
    class(material_property_t), intent(inout) :: this

    nullify(this%f)
    this%variation = MP_CONSTANT
    this%value = 0.0_rp
  end subroutine material_property_free

  !> Whether the property is uniform in space, so that `value` holds it.
  pure function material_property_is_uniform(this) result(uniform)
    class(material_property_t), intent(in) :: this
    logical :: uniform

    uniform = this%variation .ne. MP_FIELD
  end function material_property_is_uniform

  !> Whether the property is constant in space and time.
  pure function material_property_is_constant(this) result(constant)
    class(material_property_t), intent(in) :: this
    logical :: constant

    constant = this%variation .eq. MP_CONSTANT
  end function material_property_is_constant

  !> Set a uniform value, and fill the field with it.
  !! @param value The value.
  subroutine material_property_set_value(this, value)
    class(material_property_t), intent(inout) :: this
    real(kind=rp), intent(in) :: value

    if (.not. this%is_uniform()) then
       call neko_error("Cannot set a single value of a material property " // &
            "that varies in space")
    end if

    this%value = value
    call field_cfill(this%f, value)
  end subroutine material_property_set_value

  !> Set the uniform value from the field, e.g. after a user routine has
  !! filled the field.
  !! @details The first value of the field is used. For device backends, only
  !! that value is copied to the host. On a rank without elements the value is
  !! left unchanged.
  !! @param check Also check that the field is uniform, which costs two global
  !! reductions. Defaults to false.
  !! @param name The name of the property, used in the error message.
  subroutine material_property_value_from_field(this, check, name)
    class(material_property_t), intent(inout) :: this
    logical, intent(in), optional :: check
    character(len=*), intent(in), optional :: name
    real(kind=rp) :: min_value, max_value
    logical :: check_
    character(len=:), allocatable :: name_

    if (.not. this%is_uniform()) then
       call neko_error("A material property that varies in space has no " // &
            "single value")
    end if

    check_ = .false.
    if (present(check)) check_ = check

    if (this%f%size() .gt. 0) then
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call device_memcpy(this%f%x, this%f%x_d, 1, DEVICE_TO_HOST, &
               sync = .true.)
       end if
       this%value = this%f%x(1,1,1,1)
    end if

    if (check_) then
       min_value = field_glmin(this%f)
       max_value = field_glmax(this%f)
       if (max_value - min_value .gt. &
            1.0e2_rp * epsilon(1.0_rp) * max(abs(max_value), tiny(1.0_rp))) &
            then
          if (present(name)) then
             name_ = trim(name)
          else
             name_ = trim(this%f%name)
          end if
          call neko_error("The material property " // name_ // &
               " is declared uniform in space, but its values are not. " // &
               "Set its variation to 'field'.")
          deallocate(name_)
       end if
    end if
  end subroutine material_property_value_from_field

  !> Convert the name of a variation, as given in the case file, to its
  !! integer value.
  !! @param name One of "constant", "time_dependent" or "field".
  function material_property_variation_from_name(name) result(variation)
    character(len=*), intent(in) :: name
    integer :: variation

    select case (trim(name))
    case ("constant")
       variation = MP_CONSTANT
    case ("time_dependent")
       variation = MP_TIME_DEPENDENT
    case ("field")
       variation = MP_FIELD
    case default
       call neko_error("Invalid material property variation '" // &
            trim(name) // "'. Valid options are 'constant', " // &
            "'time_dependent' and 'field'.")
       variation = MP_CONSTANT
    end select
  end function material_property_variation_from_name

end module material_property
