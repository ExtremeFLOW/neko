! Copyright (c) 2023-2026, The Neko Authors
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
!> Implements the `brinkman_source_term_t` type.
module brinkman_source_term
  use aabb, only : aabb_t, get_aabb
  use coefs, only : coef_t
  use device, only : device_memcpy, HOST_TO_DEVICE, DEVICE_TO_HOST
  use field, only : field_t
  use field_list, only : field_list_t
  use math, only : cfill_mask, copy, col2, invcol2
  use device_math, only : device_cfill_mask, device_col2, device_invcol2
  use field_math, only : field_pwmax2, field_subcol3, field_copy, &
       field_col3, field_sub2
  use registry, only : neko_registry
  use scratch_registry, only : neko_scratch_registry, scratch_registry_t
  use mappings, only : smooth_step_field, step_function_field, ramp_field
  use file, only : file_t
  use json_module, only : json_file, json_core, json_value
  use json_utils, only : json_get, json_get_or_default, json_extract_item, &
       json_get_or_lookup, json_get_or_lookup_or_default
  use logger, only : neko_log, LOG_SIZE, NEKO_LOG_DEBUG
  use tri_mesh, only : tri_mesh_t
  use neko_config, only : NEKO_BCKND_DEVICE
  use num_types, only : rp, dp, sp
  use point_zone, only : point_zone_t
  use point_zone_registry, only : neko_point_zone_registry
  use profiler, only : profiler_start_region, profiler_end_region
  use signed_distance, only : signed_distance_field
  use source_term, only : source_term_t
  use utils, only : neko_error, filename_suffix
  use filter, only : filter_t
  use PDE_filter, only : PDE_filter_t
  use field_output, only : field_output_t
  use fld_file_output, only : fld_file_output_t
  use fld_file_data, only : fld_file_data_t
  use fld_file, only : fld_file_t
  use time_state, only : time_state_t

  use global_interpolation, only : global_interpolation_t
  use interpolation, only : interpolator_t
  use space, only : space_t, GLL
  implicit none
  private

  !> A helper type that is needed to have an array of polymorphic filters.
  type :: filter_wrapper_t
     !> Wrapped polymorphic filter, not allocated for no filtering.
     class(filter_t), allocatable :: filter
  end type filter_wrapper_t

  !> A Brinkman source term.
  !! The region and strength are controlled by assigning regions types and
  !! brinkman limits to the source term. The indicator, 0 in the fluid and 1
  !! in the solid, is mapped to the permeability by the RAMP interpolation
  !! between the limits, with the penalty as its parameter.
  !!
  !! The term can also be built from components with
  !! `init_from_components`, for codes such as Neko-TOP that compute the
  !! permeability themselves. The term then uses the permeability field and
  !! the velocity fields given to it, and owns none of them: it reads them on
  !! every call to `compute`, so a change the caller makes to them in place is
  !! seen, also by a copy of the term held by a source term handler. It
  !! creates no fields in the registry. Over-integration is optional and uses
  !! a Gauss-Legendre space given by the caller.
  type, public, extends(source_term_t) :: brinkman_source_term_t
     private

     !> The unfiltered indicator field
     type(field_t), pointer :: unfiltered => null()
     !> The value of the source term.
     type(field_t), pointer :: indicator => null()
     !> Brinkman permeability field, the RAMP interpolation of the indicator.
     type(field_t), pointer :: brinkman => null()
     !> Filter
     class(filter_t), allocatable :: filter
     !> The filters of the objects that have a filter of their own, by object.
     type(filter_wrapper_t), allocatable :: object_filters(:)

     ! The following components are only associated by
     ! `init_from_components`. They point to data owned by the caller.

     !> The x-velocity the force acts on, the registry `u` if not associated.
     type(field_t), pointer :: u => null()
     !> The y-velocity the force acts on, the registry `v` if not associated.
     type(field_t), pointer :: v => null()
     !> The z-velocity the force acts on, the registry `w` if not associated.
     type(field_t), pointer :: w => null()
     !> SEM coefficients on the Gauss-Legendre space, associated if the
     !! force is over-integrated.
     type(coef_t), pointer :: coef_GL => null()
     !> Interpolator between the Gauss-Lobatto-Legendre space of `coef` and
     !! the Gauss-Legendre space of `coef_GL`.
     type(interpolator_t), pointer :: GLL_to_GL => null()
     !> Scratch registry of fields on the Gauss-Legendre space.
     type(scratch_registry_t), pointer :: scratch_GL => null()

   contains
     !> The common constructor using a JSON object.
     procedure, public, pass(this) :: init => &
          brinkman_source_term_init_from_json
     !> The constructor from an external permeability field.
     procedure, public, pass(this) :: init_from_components => &
          brinkman_source_term_init_from_components
     !> Destructor.
     procedure, public, pass(this) :: free => brinkman_source_term_free
     !> Computes the source term and adds the result to `fields`.
     procedure, public, pass(this) :: compute_ => brinkman_source_term_compute

     ! ----------------------------------------------------------------------- !
     ! Internal subroutines for adding a given object type to the Brinkman
     ! source term

     procedure, pass(this) :: add_object
     procedure, pass(this) :: add_boundary_mesh
     procedure, pass(this) :: add_point_zone
     procedure, pass(this) :: add_file
     procedure, pass(this) :: add_field

  end type brinkman_source_term_t

contains

  ! ========================================================================== !
  ! Public methods

  !> The common constructor using a JSON object.
  !! @param json The JSON object for the source.
  !! @param fields A list of fields for adding the source values.
  !! @param coef The SEM coeffs.
  !! @param variable_name The name of the variable where the source term acts.
  subroutine brinkman_source_term_init_from_json(this, json, fields, coef, &
       variable_name)
    class(brinkman_source_term_t), intent(inout) :: this
    type(json_file), intent(inout) :: json
    type(field_list_t), intent(in), target :: fields
    type(coef_t), intent(in), target :: coef
    character(len=*), intent(in) :: variable_name
    real(kind=rp) :: start_time, end_time

    real(kind=rp), dimension(:), allocatable :: brinkman_limits
    real(kind=rp) :: brinkman_penalty

    type(json_file) :: object_settings
    integer :: n_objects, i
    logical :: any_object_filter
    type(field_t), pointer :: object_field, filtered_field
    integer :: object_idx, filtered_idx

    type(file_t) :: output
    type(field_list_t) :: output_fields
    logical :: output_enable
    character(len=:), allocatable :: output_path, output_format, &
         output_precision, fname, suffix
    integer :: precision

    ! ------------------------------------------------------------------------ !
    ! Read the general options for the Brinkman source term

    call neko_log%section('Brinkman source term')

    ! Read the options for the permeability field
    call json_get_or_lookup(json, 'limits', brinkman_limits)
    call json_get_or_lookup(json, 'penalty', brinkman_penalty)

    ! Mandatory fields for the general source term
    call json_get_or_lookup_or_default(json, "start_time", start_time, 0.0_rp)
    call json_get_or_lookup_or_default(json, "end_time", end_time, huge(0.0_rp))

    ! Output settings
    call json_get_or_default(json, 'output.enable', output_enable, .false.)
    call json_get_or_default(json, 'output.precision', output_precision, 'sp')
    call json_get_or_default(json, 'output.path', output_path, './')
    call json_get_or_default(json, 'output.format', output_format, 'fld')

    if (size(brinkman_limits) .ne. 2) then
       call neko_error('brinkman_limits must be a 2 element array of reals')
    end if

    if (brinkman_penalty .lt. 0.0_rp) then
       call neko_error('The Brinkman penalty must be non-negative')
    end if

    if (output_path(len_trim(output_path):len_trim(output_path)) .ne. '/') then
       output_path = trim(output_path) // '/'
    end if

    call this%free()
    call this%init_base(fields, coef, start_time, end_time)

    ! ------------------------------------------------------------------------ !
    ! Allocate the permeability and indicator field

    call neko_registry%add_field(coef%dof, 'brinkman_indicator', .true.)
    call neko_registry%add_field(coef%dof, 'brinkman_permeability', .true.)

    this%indicator => neko_registry%get_field('brinkman_indicator')
    this%brinkman => neko_registry%get_field('brinkman_permeability')

    ! ------------------------------------------------------------------------ !
    ! Add the objects without a filter of their own to the indicator field

    call json%info('objects', n_children = n_objects)
    allocate(this%object_filters(n_objects))
    any_object_filter = .false.

    ! The filters of the other objects are only set up here, and applied
    ! below. A PDE filter takes its preconditioner from the state of the SEM
    ! coefficients when it is set up, and applying a PDE filter changes that
    ! state, so all filters are set up before any of them is applied.
    do i = 1, n_objects
       call json_extract_item(json, "objects", i, object_settings)

       if (object_settings%valid_path('filter')) then
          call init_filter(this%object_filters(i)%filter, object_settings, &
               coef)
          any_object_filter = any_object_filter .or. &
               allocated(this%object_filters(i)%filter)
       else
          call this%add_object(object_settings, i, this%indicator)
       end if
    end do

    ! ------------------------------------------------------------------------ !
    ! Filter the indicator field with the top-level filter

    call init_filter(this%filter, json, coef)

    if (allocated(this%filter) .or. any_object_filter) then
       ! Copy the current indicator to unfiltered (essentially a rename)
       call neko_registry%add_field(coef%dof, 'brinkman_unfiltered', .true.)
       this%unfiltered => neko_registry%get_field('brinkman_unfiltered')
       call field_copy(this%unfiltered, this%indicator)
    end if

    if (allocated(this%filter)) then
       call this%filter%apply(this%indicator, this%unfiltered)
    end if

    ! ------------------------------------------------------------------------ !
    ! Add the objects with a filter of their own, each filtered separately.
    ! The unfiltered indicator gets the unfiltered object.

    do i = 1, n_objects
       call json_extract_item(json, "objects", i, object_settings)
       if (.not. object_settings%valid_path('filter')) cycle

       call neko_scratch_registry%request_field(object_field, object_idx, &
            .true.)
       call this%add_object(object_settings, i, object_field)

       if (associated(this%unfiltered)) then
          call field_pwmax2(this%unfiltered, object_field)
       end if

       if (allocated(this%object_filters(i)%filter)) then
          call neko_scratch_registry%request_field(filtered_field, &
               filtered_idx, .false.)
          call this%object_filters(i)%filter%apply(filtered_field, &
               object_field)
          call field_pwmax2(this%indicator, filtered_field)
          call neko_scratch_registry%relinquish(filtered_idx)
       else
          call field_pwmax2(this%indicator, object_field)
       end if

       call neko_scratch_registry%relinquish(object_idx)
    end do

    ! ------------------------------------------------------------------------ !
    ! Compute the permeability field

    this%brinkman = this%indicator
    call ramp_field(this%brinkman, &
         brinkman_limits(1), brinkman_limits(2), brinkman_penalty)

    ! ------------------------------------------------------------------------ !
    ! Set up output the brinkman fields if enabled

    if (output_enable) then
       fname = trim(output_path) // 'brinkman'
       select case (trim(output_format))
       case ('nek5000')
          suffix = '.fld'
       case ('adios2')
          suffix = '.bp'
       case ('hdf5')
          suffix = '.h5'
       case default
          suffix = '.' // trim(output_format)
       end select
       fname = trim(fname) // trim(suffix)

       select case (trim(output_precision))
       case ('sp', 'single')
          precision = sp
       case ('dp', 'double')
          precision = dp
       case default
          call neko_error('Unknown output precision')
       end select

       call output%init(fname, precision = precision)

       call output_fields%init(2)
       call output_fields%assign_to_field(1, this%indicator)
       call output_fields%assign_to_field(2, this%brinkman)

       call neko_log%message('Brinkman output')
       call neko_log%message('  1: Indicator')
       call neko_log%message('  2: Permeability')
       if (associated(this%unfiltered)) then
          call output_fields%append(this%unfiltered)
          call neko_log%message('  3: Unfiltered Indicator')
       end if

       if (NEKO_BCKND_DEVICE .eq. 1) then
          call output_fields%copy_from(DEVICE_TO_HOST, sync = .true.)
       end if

       call output%write(output_fields)

       call output%free()
       call output_fields%free()
    end if

    call neko_log%end_section()
  end subroutine brinkman_source_term_init_from_json

  !> The constructor from an external permeability field.
  !! @details The force is \f$ f_i = -\chi u_i \f$ for the permeability
  !! field \f$ \chi \f$ and the velocity fields \f$ u_i \f$ given here;
  !! \f$ \chi \f$ is the field the user guide calls \f$ B \f$. The
  !! term keeps pointers to them, owns none of them, and neither maps nor
  !! filters @a chi. If @a coef_GL, @a GLL_to_GL and @a scratch_GL are given,
  !! the force is over-integrated: it is computed as
  !! \f$ P^T (B_{GL} \, P\chi \, P u_i) / B \f$, where \f$ P \f$ interpolates
  !! to the Gauss-Legendre space and \f$ B \f$ is the mass matrix of @a coef,
  !! by which the source term handler multiplies the result.
  !! @param fields The list of fields the force is added to.
  !! @param coef The SEM coefficients.
  !! @param chi The permeability field.
  !! @param u The x-velocity the force acts on.
  !! @param v The y-velocity the force acts on.
  !! @param w The z-velocity the force acts on.
  !! @param start_time When to start adding the force, 0 if absent.
  !! @param end_time When to stop adding the force, `huge(0.0_rp)` if absent.
  !! @param coef_GL The SEM coefficients on the Gauss-Legendre space.
  !! @param GLL_to_GL Interpolator between the spaces of @a coef and
  !! @a coef_GL.
  !! @param scratch_GL Scratch registry of fields on the space of @a coef_GL;
  !! the term takes up to three fields from it at a time.
  !! @note The three over-integration arguments are given together or not
  !! at all, and @a coef_GL must be on the mesh of @a coef.
  subroutine brinkman_source_term_init_from_components(this, fields, coef, &
       chi, u, v, w, start_time, end_time, coef_GL, GLL_to_GL, scratch_GL)
    class(brinkman_source_term_t), intent(inout) :: this
    type(field_list_t), intent(in), target :: fields
    type(coef_t), intent(in), target :: coef
    type(field_t), intent(in), target :: chi
    type(field_t), intent(in), target :: u, v, w
    real(kind=rp), intent(in), optional :: start_time, end_time
    type(coef_t), intent(in), target, optional :: coef_GL
    type(interpolator_t), intent(in), target, optional :: GLL_to_GL
    type(scratch_registry_t), intent(in), target, optional :: scratch_GL
    real(kind=rp) :: t_start, t_end
    integer :: n_GL

    n_GL = count([present(coef_GL), present(GLL_to_GL), present(scratch_GL)])
    if (n_GL .ne. 0 .and. n_GL .ne. 3) then
       call neko_error('Brinkman: give coef_GL, GLL_to_GL, scratch_GL or none')
    end if
    if (n_GL .eq. 3) then
       if (coef_GL%msh%nelv .ne. coef%msh%nelv) then
          call neko_error('Brinkman: coef_GL and coef are on different meshes')
       end if
    end if

    t_start = 0.0_rp
    if (present(start_time)) t_start = start_time
    t_end = huge(0.0_rp)
    if (present(end_time)) t_end = end_time

    call this%free()
    call this%init_base(fields, coef, t_start, t_end)

    this%brinkman => chi
    this%u => u
    this%v => v
    this%w => w

    if (n_GL .eq. 3) then
       this%coef_GL => coef_GL
       this%GLL_to_GL => GLL_to_GL
       this%scratch_GL => scratch_GL
    end if

  end subroutine brinkman_source_term_init_from_components

  !> Destructor.
  subroutine brinkman_source_term_free(this)
    class(brinkman_source_term_t), intent(inout) :: this
    integer :: i

    if (associated(this%indicator)) nullify(this%indicator)
    if (associated(this%unfiltered)) nullify(this%unfiltered)
    if (associated(this%brinkman)) nullify(this%brinkman)
    nullify(this%u, this%v, this%w)
    nullify(this%coef_GL, this%GLL_to_GL, this%scratch_GL)

    if (allocated(this%filter)) then
       call this%filter%free()
       deallocate(this%filter)
    end if

    if (allocated(this%object_filters)) then
       do i = 1, size(this%object_filters)
          if (allocated(this%object_filters(i)%filter)) then
             call this%object_filters(i)%filter%free()
             deallocate(this%object_filters(i)%filter)
          end if
       end do
       deallocate(this%object_filters)
    end if
    call this%free_base()

  end subroutine brinkman_source_term_free

  !> Computes the source term and adds the result to `fields`.
  !! @param time The time state.
  subroutine brinkman_source_term_compute(this, time)
    class(brinkman_source_term_t), intent(inout) :: this
    type(time_state_t), intent(in) :: time
    type(field_t), pointer :: u, v, w, fu, fv, fw
    integer :: n

    n = this%fields%item_size(1)

    if (associated(this%u)) then
       u => this%u
       v => this%v
       w => this%w
    else
       u => neko_registry%get_field('u')
       v => neko_registry%get_field('v')
       w => neko_registry%get_field('w')
    end if

    fu => this%fields%get(1)
    fv => this%fields%get(2)
    fw => this%fields%get(3)

    if (associated(this%coef_GL)) then
       call compute_over_integrated(this, fu, fv, fw, u, v, w)
    else
       call field_subcol3(fu, u, this%brinkman, n)
       call field_subcol3(fv, v, this%brinkman, n)
       call field_subcol3(fw, w, this%brinkman, n)
    end if

    nullify(u, v, w, fu, fv, fw)

  end subroutine brinkman_source_term_compute

  ! ========================================================================== !
  ! Private methods

  !> Subtracts the over-integrated force from the fields @a fu, @a fv and
  !! @a fw, divided by the mass matrix, which the source term handler
  !! multiplies the result by.
  !! @param this The source term, built with the over-integration arguments.
  !! @param fu The field the x-component of the force is added to.
  !! @param fv The field the y-component of the force is added to.
  !! @param fw The field the z-component of the force is added to.
  !! @param u The x-velocity.
  !! @param v The y-velocity.
  !! @param w The z-velocity.
  subroutine compute_over_integrated(this, fu, fv, fw, u, v, w)
    class(brinkman_source_term_t), intent(inout) :: this
    type(field_t), intent(inout) :: fu, fv, fw
    type(field_t), intent(in) :: u, v, w
    type(field_t), pointer :: chi_GL
    integer :: chi_idx, nel

    nel = this%coef%msh%nelv
    call this%scratch_GL%request_field(chi_GL, chi_idx, .false.)
    call this%GLL_to_GL%map(chi_GL%x, this%brinkman%x, nel, this%coef_GL%Xh)

    call subtract_over_integrated(this, fu, u, chi_GL)
    call subtract_over_integrated(this, fv, v, chi_GL)
    call subtract_over_integrated(this, fw, w, chi_GL)

    call this%scratch_GL%relinquish_field(chi_idx)
    nullify(chi_GL)

  end subroutine compute_over_integrated

  !> Subtracts one component of the over-integrated force,
  !! \f$ P^T (B_{GL} \, P\chi \, P u) / B \f$, from @a f.
  !! @param this The source term, built with the over-integration arguments.
  !! @param f The field the force component is added to.
  !! @param vel The velocity component.
  !! @param chi_GL The permeability on the Gauss-Legendre space.
  subroutine subtract_over_integrated(this, f, vel, chi_GL)
    class(brinkman_source_term_t), intent(inout) :: this
    type(field_t), intent(inout) :: f
    type(field_t), intent(in) :: vel
    type(field_t), intent(in) :: chi_GL
    type(field_t), pointer :: work, acc_GL, vel_GL
    integer :: work_idx, idx_GL(2), nel, n_GL

    nel = this%coef%msh%nelv
    n_GL = nel * this%coef_GL%Xh%lxyz

    call neko_scratch_registry%request_field(work, work_idx, .false.)
    call this%scratch_GL%request_field(acc_GL, idx_GL(1), .false.)
    call this%scratch_GL%request_field(vel_GL, idx_GL(2), .false.)

    call this%GLL_to_GL%map(vel_GL%x, vel%x, nel, this%coef_GL%Xh)
    call field_col3(acc_GL, chi_GL, vel_GL)
    if (NEKO_BCKND_DEVICE .eq. 1) then
       call device_col2(acc_GL%x_d, this%coef_GL%B_d, n_GL)
       call this%GLL_to_GL%map(work%x, acc_GL%x, nel, this%coef%Xh)
       call device_invcol2(work%x_d, this%coef%B_d, work%size())
    else
       call col2(acc_GL%x, this%coef_GL%B, n_GL)
       call this%GLL_to_GL%map(work%x, acc_GL%x, nel, this%coef%Xh)
       call invcol2(work%x, this%coef%B, work%size())
    end if
    call field_sub2(f, work)

    call this%scratch_GL%relinquish_field(idx_GL)
    call neko_scratch_registry%relinquish_field(work_idx)
    nullify(work, acc_GL, vel_GL)

  end subroutine subtract_over_integrated

  !> Sets up the filter given by the `filter` object of a JSON object.
  !! @param filter The filter, left unallocated for the filter type `none`.
  !! @param json The JSON object holding the `filter` object.
  !! @param coef The SEM coefficients.
  subroutine init_filter(filter, json, coef)
    class(filter_t), allocatable, intent(inout) :: filter
    type(json_file), intent(inout) :: json
    type(coef_t), intent(in), target :: coef
    character(len=:), allocatable :: filter_type
    type(json_file) :: filter_settings

    call json_get_or_default(json, 'filter.type', filter_type, 'none')
    select case (filter_type)
    case ('PDE')
       allocate(PDE_filter_t::filter)
       call json_get(json, 'filter', filter_settings)
       call filter%init(filter_settings, coef)
    case ('none')
       ! Do nothing
    case default
       call neko_error('Brinkman source term unknown filter type')
    end select

  end subroutine init_filter

  !> Adds an object to an indicator field by a point-wise max operator.
  !! @param json The JSON object of the object.
  !! @param i The index of the object in the `objects` array.
  !! @param indicator The indicator field to add the object to.
  subroutine add_object(this, json, i, indicator)
    class(brinkman_source_term_t), intent(inout) :: this
    type(json_file), intent(inout) :: json
    integer, intent(in) :: i
    type(field_t), intent(inout) :: indicator
    character(len=:), allocatable :: object_type
    character(len=LOG_SIZE) :: error_msg

    call json_get(json, 'type', object_type)

    select case (object_type)
    case ('boundary_mesh')
       call this%add_boundary_mesh(json, indicator)
    case ('point_zone')
       call this%add_point_zone(json, indicator)
    case ('field')
       call this%add_field(json, indicator)
    case ('file')
       call this%add_file(json, indicator)

    case default
       write(error_msg, '(A,I0)') 'Brinkman object: ', i
       call neko_error(trim(error_msg) // ' unknown type: ' // &
            trim(object_type))
    end select

  end subroutine add_object

  !> Initializes the source term from a boundary mesh.
  !! @param json The JSON object of the boundary mesh.
  !! @param indicator The indicator field to add the boundary mesh to.
  subroutine add_boundary_mesh(this, json, indicator)
    class(brinkman_source_term_t), intent(inout) :: this
    type(json_file), intent(inout) :: json
    type(field_t), intent(inout) :: indicator

    ! Options
    character(len=:), allocatable :: mesh_file_name
    character(len=:), allocatable :: distance_transform
    character(len=:), allocatable :: mesh_transform

    ! Read the options for the boundary mesh
    type(file_t) :: mesh_file
    type(tri_mesh_t) :: boundary_mesh
    real(kind=rp) :: scalar_r
    real(kind=dp) :: scalar_d
    logical :: cache, cache_exist
    character(len=:), allocatable :: cache_filename
    type(file_t) :: cache_file
    type(fld_file_output_t) :: cache_output
    type(fld_file_data_t) :: cache_data
    type(field_list_t) :: cache_fields
    type(global_interpolation_t) :: global_interp
    type(space_t) :: prev_Xh
    type(interpolator_t) :: space_interp

    ! Mesh transform options variables
    real(kind=dp), dimension(:), allocatable :: box_min, box_max
    logical :: keep_aspect_ratio
    real(kind=dp), dimension(3) :: scaling
    real(kind=dp), dimension(3) :: translation
    type(field_t), pointer :: temp_field
    type(aabb_t) :: mesh_box, target_box
    integer :: idx_p, temp_idx
    character(len=LOG_SIZE) :: log_msg

    ! ------------------------------------------------------------------------ !
    ! Read the options for the boundary mesh

    call json_get(json, 'name', mesh_file_name)
    call json_get_or_default(json, 'cache', cache, .false.)

    ! Settings on how to filter the design field
    call json_get(json, 'distance_transform.type', distance_transform)

    ! ------------------------------------------------------------------------ !
    ! Check if we can load from cache
    if (cache) then
       call json_get(json, 'cache_file', cache_filename)

       inquire(file=trim(cache_filename) // "0.nek5000", exist=cache_exist)
       write(log_msg, '(A)') "Checking for Brinkman source term cache."
       call neko_log%message(log_msg, NEKO_LOG_DEBUG)

       if (cache_exist) then
          write(log_msg, '(A)') "Loading Brinkman source term from cache."
          call neko_log%message(log_msg, NEKO_LOG_DEBUG)

          call neko_scratch_registry%request_field(temp_field, temp_idx, .true.)

          call cache_data%init()
          call cache_file%init(cache_filename // "0.fld")
          call cache_file%set_counter(0)
          call cache_file%read(cache_data)

          ! The cache holds the indicator in the pressure slot, but caches
          ! written by earlier versions hold it as the first scalar. Ranks
          ! without elements allocate no slots and import nothing either way.
          if (.not. allocated(cache_data%p%x) .and. &
               cache_data%n_scalars .gt. 0) then
             call cache_fields%init(1)
             call cache_fields%assign(1, temp_field)
             call cache_data%import_fields(s_target_list = cache_fields, &
                  s_index_list = [1])
             call cache_fields%free()
          else
             call cache_data%import_fields(p = temp_field)
          end if

          ! Update the indicator field by max operator
          call field_pwmax2(indicator, temp_field)

          ! Clean up
          call neko_scratch_registry%relinquish(temp_idx)
          call cache_data%free()
          call cache_file%free()
          return
       end if
    end if

    ! ------------------------------------------------------------------------ !
    ! Load the immersed boundary mesh

    call mesh_file%init(mesh_file_name)
    call mesh_file%read(boundary_mesh)

    if (boundary_mesh%nelv .eq. 0) then
       call neko_error('No elements in the boundary mesh')
    end if

    ! ------------------------------------------------------------------------ !
    ! Transform the mesh if specified.

    call json_get_or_default(json, 'mesh_transform.type', &
         mesh_transform, 'none')

    select case (mesh_transform)
    case ('none')
       ! Do nothing
    case ('bounding_box')
       call json_get_or_lookup(json, 'mesh_transform.box_min', box_min)
       call json_get_or_lookup(json, 'mesh_transform.box_max', box_max)
       call json_get_or_default(json, 'mesh_transform.keep_aspect_ratio', &
            keep_aspect_ratio, .true.)

       if (size(box_min) .ne. 3 .or. size(box_max) .ne. 3) then
          call neko_error('Case file: mesh_transform. &
          &box_min and box_max must be 3 element arrays of reals')
       end if

       call target_box%init(box_min, box_max)

       mesh_box = get_aabb(boundary_mesh)

       scaling = target_box%get_diagonal() / mesh_box%get_diagonal()
       if (keep_aspect_ratio) then
          scaling = minval(scaling)
       end if

       translation = - scaling * mesh_box%get_min() + target_box%get_min()

       do idx_p = 1, boundary_mesh%mpts
          boundary_mesh%points(idx_p)%x = &
               scaling * boundary_mesh%points(idx_p)%x + translation
       end do

       ! Report the transformation applied
       write(log_msg, '(A)') "The following transformation was applied:"
       call neko_log%message(log_msg)
       write(log_msg, '(A, 3F12.6)') "Scaling: ", scaling
       call neko_log%message(log_msg)
       write(log_msg, '(A, 3F12.6)') "Translation: ", translation
       call neko_log%message(log_msg)

    case default
       call neko_error('Unknown mesh transform')
    end select

    ! ------------------------------------------------------------------------ !
    ! Compute the permeability field

    ! Assign the signed distance field to all GLL points in the permeability
    ! field. Initially we just run a brute force loop over all GLL points and
    ! compute the signed distance function. This should be replaced with a
    ! more efficient method, such as a tree search.

    call neko_scratch_registry%request_field(temp_field, temp_idx, .true.)

    ! Select how to transform the distance field to a design field
    select case (distance_transform)
    case ('smooth_step')
       call json_get_or_lookup(json, 'distance_transform.value', scalar_d)
       scalar_r = real(scalar_d, kind=rp)

       call signed_distance_field(temp_field, boundary_mesh, scalar_d)
       call smooth_step_field(temp_field, scalar_r, 0.0_rp)

    case ('step')

       call json_get_or_lookup(json, 'distance_transform.value', scalar_d)
       scalar_r = real(scalar_d, kind=rp)

       call signed_distance_field(temp_field, boundary_mesh, scalar_d)
       call step_function_field(temp_field, scalar_r, 1.0_rp, 0.0_rp)

    case default
       call neko_error('Unknown distance transform')
    end select

    ! Write the field to cache
    if (cache) then
       write(log_msg, '(A)') "Writing Brinkman source term to cache."
       call neko_log%message(log_msg, NEKO_LOG_DEBUG)
       call cache_output%init(dp, cache_filename, 1)
       call cache_output%fields%assign_to_field(1, temp_field)

       ! Write the indicator to the pressure slot, which is read back above
       select type (ft => cache_output%file_%file_type)
       type is (fld_file_t)
          ft%skip_pressure = .false.
       end select

       call cache_output%sample(0.0_dp)
       call cache_output%free()
    end if

    ! Update the indicator field by max operator
    call field_pwmax2(indicator, temp_field)

    call neko_scratch_registry%relinquish(temp_idx)

  end subroutine add_boundary_mesh

  !> Initializes the source term from a point zone.
  !! @param json The JSON object of the point zone.
  !! @param indicator The indicator field to add the point zone to.
  subroutine add_point_zone(this, json, indicator)
    class(brinkman_source_term_t), intent(inout) :: this
    type(json_file), intent(inout) :: json
    type(field_t), intent(inout) :: indicator

    ! Options
    character(len=:), allocatable :: zone_name

    type(field_t), pointer :: temp_field
    class(point_zone_t), pointer :: zone
    integer :: i, temp_idx

    ! ------------------------------------------------------------------------ !
    ! Read the options for the point zone

    call json_get(json, 'name', zone_name)

    ! Compute the indicator field
    call neko_scratch_registry%request_field(temp_field, temp_idx, .true.)

    zone => neko_point_zone_registry%get_point_zone(zone_name)

    if (NEKO_BCKND_DEVICE .eq. 1) then
       call device_cfill_mask(temp_field%x_d, 1.0_rp, temp_field%size(), &
            zone%mask%get_d(), zone%size)
    else
       call cfill_mask(temp_field%x, 1.0_rp, temp_field%size(), &
            zone%mask%get(), zone%size)
    end if

    ! Update the indicator field by max operator
    call field_pwmax2(indicator, temp_field)

    call neko_scratch_registry%relinquish(temp_idx)
  end subroutine add_point_zone

  !> Initializes the source term from a file.
  !! @param json The JSON object of the file.
  !! @param indicator The indicator field to add the file to.
  subroutine add_file(this, json, indicator)
    class(brinkman_source_term_t), intent(inout) :: this
    type(json_file), intent(inout) :: json
    type(field_t), intent(inout) :: indicator
    type(file_t) :: file
    type(field_t), pointer :: temp_field
    character(len=:), allocatable :: file_name, field_name, tmp_str
    character(len=80) :: suffix
    integer :: file_idx, temp_idx

    call json_get(json, 'file_name', file_name)
    ! By default, read the indicator from where the Brinkman output writes it:
    ! the first passive scalar of an fld file, or its name in a VTKHDF file
    call filename_suffix(file_name, suffix)
    if (trim(suffix) .eq. 'fld') then
       call json_get_or_default(json, 'field_name', field_name, 's1')
    else
       call json_get_or_default(json, 'field_name', field_name, &
            'brinkman_indicator')
    end if
    call json_get_or_lookup_or_default(json, 'file_index', file_idx, 0)

    call neko_scratch_registry%request_field(temp_field, temp_idx, .true.)

    call file%init(file_name)
    call file%set_counter(file_idx)

    select case (trim(suffix))
    case ('fld')
       block
         type(fld_file_data_t) :: fld_data
         type(field_list_t) :: fld_fields
         integer :: idx(1)

         call fld_data%init()
         call file%read(fld_data)
         select case (field_name(1:1))
         case ('p')
            call fld_data%import_fields(p = temp_field)
         case ('u')
            call fld_data%import_fields(u = temp_field)
         case ('v')
            call fld_data%import_fields(v = temp_field)
         case ('w')
            call fld_data%import_fields(w = temp_field)
         case ('t')
            call fld_data%import_fields(t = temp_field)
         case ('s')

            if (len_trim(field_name) .eq. 3) then
               read(field_name(2:3), '(I2)') idx(1)
            else if (len_trim(field_name) .eq. 2) then
               read(field_name(2:2), '(I1)') idx(1)
            else
               call neko_error('For fields with prefix s, the field name ' // &
                    'must be in the format sXX, where XX is the index of ' // &
                    'the field in the fld file')
            end if

            call fld_fields%init(1)
            call fld_fields%assign(1, temp_field)

            call fld_data%import_fields(s_target_list = fld_fields, &
                 s_index_list = idx)

            call fld_fields%free()
         case default
            call neko_error('Unknown field prefix in field name: ' // &
                 trim(field_name))
         end select

         call fld_data%free()
       end block

    case ('vtkhdf')

       ! VTKHDF will read the name of the field object.
       tmp_str = trim(temp_field%name)
       temp_field%name = trim(field_name)

       call file%read(temp_field)

       temp_field%name = trim(tmp_str)

    case default
       call neko_error("Brinkman cannot read file: " // trim(file_name))
    end select

    ! Update the indicator field by max operator
    call field_pwmax2(indicator, temp_field)

    call neko_scratch_registry%relinquish(temp_idx)
    call file%free()

  end subroutine add_file

  !> Initializes the source term from a field.
  !! @param json The JSON object of the field.
  !! @param indicator The indicator field to add the field to.
  subroutine add_field(this, json, indicator)
    class(brinkman_source_term_t), intent(inout) :: this
    type(json_file), intent(inout) :: json
    type(field_t), intent(inout) :: indicator
    character(len=:), allocatable :: field_name
    type(field_t), pointer :: temp_field

    ! Read the field name
    call json_get(json, 'name', field_name)
    temp_field => neko_registry%get_field(field_name)

    ! Update the indicator field by max operator
    call field_pwmax2(indicator, temp_field)

    if (associated(temp_field)) nullify(temp_field)

  end subroutine add_field

end module brinkman_source_term
