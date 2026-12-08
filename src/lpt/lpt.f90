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
!> Implements `lpt_t`. (Lagrangian Particle Tracking)
module lpt
  use num_types, only : rp
  use json_module, only : json_file
  use registry, only : neko_registry
  use field, only : field_t
  use case, only : case_t
  use mesh, only : mesh_t
  use dofmap, only : dofmap_t
  use coefs, only : coef_t
  use json_utils, only : json_get, json_get_or_default, &
       json_get_subdict_or_empty
  use time_state, only : time_state_t
  use time_based_controller, only : time_based_controller_t
  use global_interpolation, only : global_interpolation_t
  use logger, only : neko_log, LOG_SIZE
  use utils, only : neko_error
  use file, only : file_t
  use matrix, only : matrix_t
  use vector_math, only : vector_add2s2, vector_cfill, &
       vector_col2, vector_col3, vector_invcol2, vector_sqrt_inplace, &
       vector_power, vector_sub3, vector_vdot3, vector_cmult, &
       vector_cadd
  use ab_time_scheme, only : ab_time_scheme_t
  use lpt_periodic_bc, only : lpt_periodic_bc_t
  use lpt_migrate, only : lpt_migrate_t, LPT_MIGRATE_TO_OWNER, &
       LPT_MIGRATE_NONE
  use lpt_output, only : lpt_output_t
  use lpt_wall_geometry, only : lpt_wall_geometry_t
  use neko_config, only : NEKO_BCKND_DEVICE, NEKO_BCKND_OPENCL, &
       NEKO_BCKND_METAL
  use comm, only : pe_rank
  use csv_file, only : csv_file_t
  use vector, only : vector_t
  use particles, only : particles_t
  use device, only : DEVICE_TO_HOST
  use profiler, only : profiler_start_region, profiler_end_region
  use scratch_registry, only : neko_scratch_registry
  use, intrinsic :: iso_c_binding, only : c_ptr, C_NULL_PTR
  implicit none
  private

  !> Passive Lagrangian particle tracking.
  type, public :: lpt_t
     !> LPT instance name.
     character(:), allocatable :: name
     ! Fields based on the fluid solution space
     type(field_t), pointer :: u_field => null()
     type(field_t), pointer :: v_field => null()
     type(field_t), pointer :: w_field => null()
     type(field_t), pointer :: mu_fluid => null()
     type(field_t), pointer :: rho_fluid => null()
     type(mesh_t), pointer :: msh => null()
     type(dofmap_t), pointer :: dm_Xh => null()
     type(coef_t), pointer :: coef => null()
     integer :: time_order, lag_len
     integer :: history_len = 0
     logical :: inertia = .false.
     real(kind=rp) :: nonlinear_coefficient, nonlinear_exponent
     !> Elastic wall collisions with the zones of case.fluid.curved_wall_indices
     !! (trajectory search on the high-order wall geometry) and/or of
     !! case.fluid.flat_wall_indices (each wall facet treated as a plane).
     logical :: elastic_wall_enabled = .false.
     logical :: curved_wall_enabled = .false.
     logical :: flat_wall_enabled = .false.
     integer, allocatable :: curved_wall_indices(:)
     integer, allocatable :: flat_wall_indices(:)
     !> Facets of the curved and of the flat wall zones, (2*gdim, nelv).
     logical, allocatable :: curved_wall_facet_mask(:, :)
     logical, allocatable :: flat_wall_facet_mask(:, :)
     !> Integer copy of flat_wall_facet_mask for the device kernels.
     integer, allocatable :: flat_wall_facet_mask_i(:, :)
     type(c_ptr) :: flat_wall_facet_mask_d = C_NULL_PTR
     !> High-order geometry of the curved wall zones.
     type(lpt_wall_geometry_t) :: wall_geom
     type(time_state_t) :: lpt_time
     logical :: lpt_time_initialized = .false.
     type(global_interpolation_t) :: global_interp
     type(lpt_periodic_bc_t) :: periodic_bc
     type(lpt_migrate_t) :: migration
     type(particles_t) :: particles
     type(lpt_output_t) :: output
     type(time_based_controller_t) :: output_controller
     logical :: output_enabled = .false.
     logical :: log = .true.
     real(kind=rp) :: start_time = -huge(0.0_rp)
   contains
     procedure, pass(this) :: init => lpt_init_from_json
     procedure, pass(this) :: free => lpt_free
     procedure, pass(this) :: preprocess => lpt_preprocess
     procedure, pass(this) :: compute => lpt_compute
     procedure, private, pass(this) :: read_particles_json
     procedure, private, pass(this) :: read_particles_csv
     procedure, private, pass(this) :: evaluate_velocity
     procedure, private, pass(this) :: evaluate_acceleration
     procedure, private, pass(this) :: sync_time_controller
     procedure, private, pass(this) :: ODE_integrate_ab_3c
     procedure, private, pass(this) :: update_current_rhs
     procedure, private, pass(this) :: write_output
     procedure, private, pass(this) :: log_status
  end type lpt_t
  private :: update_lags

  interface
     !> Build a mask of elastic wall facets from configured mesh zone ids.
     module subroutine lpt_init_wall_facet_mask(wall_facet_mask, msh, &
          wall_zone_indices, key)
       logical, allocatable, intent(inout) :: wall_facet_mask(:, :)
       type(mesh_t), intent(in) :: msh
       integer, intent(in) :: wall_zone_indices(:)
       character(len=*), intent(in) :: key
     end subroutine lpt_init_wall_facet_mask

     !> Copy the flat wall facet mask to the device.
     module subroutine lpt_flat_wall_mask_to_device(this)
       class(lpt_t), intent(inout) :: this
     end subroutine lpt_flat_wall_mask_to_device

     !> Release the device copy of the flat wall facet mask.
     module subroutine lpt_flat_wall_mask_free(this)
       class(lpt_t), intent(inout) :: this
     end subroutine lpt_flat_wall_mask_free

     !> Reflect particles and histories after elastic wall contact.
     module subroutine lpt_handle_elastic_wall_collisions(this, x_old, y_old, &
          z_old, u_old, v_old, w_old)
       class(lpt_t), intent(inout) :: this
       type(vector_t), intent(in) :: x_old, y_old, z_old
       type(vector_t), intent(inout) :: u_old, v_old, w_old
     end subroutine lpt_handle_elastic_wall_collisions
  end interface

contains

  !> Construct from JSON.
  !! Supported particle input is either a flat `coordinates` array
  !! `[x1,y1,z1,x2,y2,z2,...]` or a three-column CSV `points_file`.
  subroutine lpt_init_from_json(this, json, case)
    class(lpt_t), intent(inout), target :: this
    type(json_file), intent(inout) :: json
    class(case_t), intent(inout), target :: case
    type(json_file) :: interp_subdict
    character(len=:), allocatable :: name
    character(len=:), allocatable :: migration_strategy
    character(len=:), allocatable :: output_filename
    character(len=:), allocatable :: output_format
    character(len=:), allocatable :: snapshots_per_file_str
    character(len=:), allocatable :: output_path
    integer :: migration_strategy_id
    integer :: snapshots_per_file
    integer :: i
    integer :: snapshots_per_file_type
    logical :: snapshots_per_file_found

    call this%free()

    call json_get_or_default(json, "name", name, "lpt")
    call json_get_or_default(json, "log", this%log, .true.)
    call json_get_or_default(json, "start_time", this%start_time, &
         -huge(0.0_rp))

    this%name = name
    this%time_order = case%fluid%ext_bdf%advection_time_order
    this%msh => case%fluid%msh
    this%dm_Xh => case%fluid%dm_Xh
    this%coef => case%fluid%c_Xh

    this%lag_len = this%time_order - 1
    call json_get_or_default(json, "migration_strategy", migration_strategy, &
         "owner")
    select case (trim(migration_strategy))
    case ("owner")
       migration_strategy_id = LPT_MIGRATE_TO_OWNER
    case ("none")
       migration_strategy_id = LPT_MIGRATE_NONE
    case default
       call neko_error("lpt migration_strategy must be 'owner' or 'none'")
    end select
    call this%migration%init(this%lag_len, migration_strategy_id)

    call json_get(json, "inertia", this%inertia)

    if (this%inertia) then
       call json_get_or_default(json, "nonlinear_coefficient", &
            this%nonlinear_coefficient, 0.15_rp)
       call json_get_or_default(json, "nonlinear_exponent", &
            this%nonlinear_exponent, 0.687_rp)
       this%mu_fluid => neko_registry%get_field_by_name( &
            case%fluid%name // "_mu")
       this%rho_fluid => neko_registry%get_field_by_name( &
            case%fluid%name // "_rho")
    end if
    this%u_field => neko_registry%get_field_by_name("u")
    this%v_field => neko_registry%get_field_by_name("v")
    this%w_field => neko_registry%get_field_by_name("w")

    ! Elastic walls: curved zones use the trajectory search on the
    ! high-order wall geometry, flat zones the cheaper plane reflection.
    if (case%params%valid_path("case.fluid.wall_zone_indices")) then
       call neko_error("case.fluid.wall_zone_indices has been replaced " // &
            "by case.fluid.flat_wall_indices and " // &
            "case.fluid.curved_wall_indices")
    end if
    if (case%params%valid_path("case.fluid.curved_wall_indices")) then
       call json_get(case%params, "case.fluid.curved_wall_indices", &
            this%curved_wall_indices)
       this%curved_wall_enabled = size(this%curved_wall_indices) .gt. 0
    end if
    if (case%params%valid_path("case.fluid.flat_wall_indices")) then
       call json_get(case%params, "case.fluid.flat_wall_indices", &
            this%flat_wall_indices)
       this%flat_wall_enabled = size(this%flat_wall_indices) .gt. 0
    end if
    this%elastic_wall_enabled = this%curved_wall_enabled .or. &
         this%flat_wall_enabled
    if (this%elastic_wall_enabled) then
       if (.not. this%inertia) then
          call neko_error("lpt wall collisions (flat_wall_indices, " // &
               "curved_wall_indices) require inertia = true")
       end if
       if (migration_strategy_id .eq. LPT_MIGRATE_NONE) then
          call neko_error("lpt migration_strategy = none is not " // &
               "compatible with elastic wall collisions")
       end if
    end if
    if (this%curved_wall_enabled .and. this%flat_wall_enabled) then
       if (any([(any(this%flat_wall_indices .eq. &
            this%curved_wall_indices(i)), &
            i = 1, size(this%curved_wall_indices))])) then
          call neko_error("a zone is listed in both flat_wall_indices " // &
               "and curved_wall_indices")
       end if
    end if
    if (this%flat_wall_enabled .and. &
         (NEKO_BCKND_OPENCL .eq. 1 .or. NEKO_BCKND_METAL .eq. 1)) then
       call neko_error("lpt flat_wall_indices is only supported on the " // &
            "CPU, CUDA and HIP backends; use curved_wall_indices")
    end if
    if (this%curved_wall_enabled) then
       call lpt_init_wall_facet_mask(this%curved_wall_facet_mask, &
            this%msh, this%curved_wall_indices, "curved_wall_indices")
    end if
    if (this%flat_wall_enabled) then
       call lpt_init_wall_facet_mask(this%flat_wall_facet_mask, this%msh, &
            this%flat_wall_indices, "flat_wall_indices")
       if (NEKO_BCKND_DEVICE .eq. 1) call lpt_flat_wall_mask_to_device(this)
    end if

    call this%read_particles_json(json)
    call this%migration%initialize_particle_distribution(this%inertia, &
         this%particles)

    call json_get_subdict_or_empty(json, "interpolation", interp_subdict)
    call this%global_interp%init(case%fluid%dm_Xh, &
         params_subdict = interp_subdict)
    call this%periodic_bc%init(case%fluid%msh, case%fluid%dm_Xh, &
         case%fluid%c_Xh)
    ! High-order geometry of the curved walls, on the host and copied to
    ! the device.
    if (this%curved_wall_enabled) then
       block
         real(kind=rp), allocatable :: images(:,:)
         call lpt_wall_periodic_images(this%periodic_bc, images)
         call this%wall_geom%init(this%msh, this%dm_Xh, this%coef, &
              this%curved_wall_facet_mask, images)
       end block
       if (NEKO_BCKND_DEVICE .eq. 1) call this%wall_geom%to_device()
    end if
    call this%migration%migrate_particles(this%global_interp, &
         this%periodic_bc, this%inertia, this%particles)
    call this%sync_time_controller(case%time)
    call this%update_current_rhs()

    call json_get_or_default(json, "output_filename", output_filename, &
         trim(this%name))
    call json_get_or_default(json, "output_format", output_format, "csv")

    call json%info("snapshots_per_file", found = snapshots_per_file_found, &
         var_type = snapshots_per_file_type)
    if (snapshots_per_file_found) then
       select case (snapshots_per_file_type)
       case (5)
          call json_get(json, "snapshots_per_file", snapshots_per_file)
          if (snapshots_per_file .lt. 1) then
             call neko_error("lpt snapshots_per_file must be a positive " // &
                  "integer or 'all'")
          end if
       case (7)
          call json_get(json, "snapshots_per_file", snapshots_per_file_str)
          if (trim(snapshots_per_file_str) .eq. "all") then
             snapshots_per_file = 0
          else
             call neko_error("lpt snapshots_per_file must be a positive " // &
                  "integer or 'all'")
          end if
       case default
          call neko_error("lpt snapshots_per_file must be a positive " // &
               "integer or 'all'")
       end select
    else
       snapshots_per_file = 0
       call json%add("snapshots_per_file", "all")
    end if
    output_path = case%output_directory // trim(output_filename) // "." // &
         trim(output_format)
    call this%output%init(output_path, this%inertia, snapshots_per_file)

    ! output at the initialisation
    this%output_enabled = .true.
    call this%write_output(case%time)

    call this%log_status()
  end subroutine lpt_init_from_json

  !> Periodic image transforms of the domain for the wall geometry, as
  !! (translation, rotation about z) columns: all non-trivial combinations
  !! of +-1 times each translational shift, or +-1 rotational sector.
  !! @param periodic_bc Periodic boundary description.
  !! @param images Image transforms, (4, m).
  subroutine lpt_wall_periodic_images(periodic_bc, images)
    type(lpt_periodic_bc_t), intent(in) :: periodic_bc
    real(kind=rp), allocatable, intent(out) :: images(:,:)
    real(kind=rp) :: shifts(3, 3)
    integer :: n, m, k, j, code, digit

    if (periodic_bc%rotational_periodic_enabled) then
       allocate(images(4, 2))
       images = 0.0_rp
       images(4, 1) = periodic_bc%rotational_theta_len
       images(4, 2) = -periodic_bc%rotational_theta_len
       return
    end if

    n = 0
    if (periodic_bc%periodic_enabled) n = periodic_bc%n_periodic_dirs
    shifts(:, 1) = [periodic_bc%periodic_shift_x1, &
         periodic_bc%periodic_shift_y1, periodic_bc%periodic_shift_z1]
    shifts(:, 2) = [periodic_bc%periodic_shift_x2, &
         periodic_bc%periodic_shift_y2, periodic_bc%periodic_shift_z2]
    shifts(:, 3) = [periodic_bc%periodic_shift_x3, &
         periodic_bc%periodic_shift_y3, periodic_bc%periodic_shift_z3]

    ! Base-3 digits 0, 1, 2 select -1, 0, +1 times each shift; the code
    ! with all digits 1 is the identity and is skipped.
    allocate(images(4, 3**n - 1))
    images = 0.0_rp
    m = 0
    do code = 0, 3**n - 1
       if (code .eq. (3**n - 1) / 2) cycle
       m = m + 1
       k = code
       do j = 1, n
          digit = mod(k, 3) - 1
          k = k / 3
          images(1:3, m) = images(1:3, m) + real(digit, rp) * shifts(:, j)
       end do
    end do
  end subroutine lpt_wall_periodic_images

  !> Read particle data from JSON and initialise particles on rank 0.
  !! @param json LPT configuration containing either `coordinates` or
  !! `points_file`.
  subroutine read_particles_json(this, json)
    class(lpt_t), intent(inout) :: this
    type(json_file), intent(inout) :: json
    real(kind=rp), allocatable :: coords(:)
    real(kind=rp), allocatable :: vels(:)
    real(kind=rp), allocatable :: diams(:)
    real(kind=rp), allocatable :: densities(:)
    real(kind=rp), pointer, dimension(:) :: x, y, z, u, v, w
    integer :: n_particles, ind(6)

    if (pe_rank .eq. 0) then
       if (json%valid_path("coordinates")) then
          call json_get(json, "coordinates", coords)
          if (mod(size(coords), 3) .ne. 0) then
             call neko_error("lpt coordinates must contain 3 values per " // &
                  "particle")
          end if
          n_particles = size(coords) / 3
          if (this%inertia) then
             call json_get(json, "velocities", vels)
             if (mod(size(vels), 3) .ne. 0) then
                call neko_error("lpt velocities must contain 3 values per " // &
                     "particle")
             end if
             call json_get(json, "diameters", diams)
             call json_get(json, "densities", densities)
             if (size(vels) / 3 .ne. n_particles .or. &
                  size(diams) .ne. n_particles .or. &
                  size(densities) .ne. n_particles) then
                call neko_error("lpt coordinates, velocities, diameters " // &
                     "and densities must describe the same number of " // &
                     "particles")
             end if
          else
             allocate(vels(size(coords)))
             allocate(diams(n_particles))
             allocate(densities(n_particles))
             vels = 0.0_rp
             diams = 0.0_rp
             densities = 0.0_rp
          end if
          call neko_scratch_registry%request(x, ind(1), n_particles, .false.)
          call neko_scratch_registry%request(y, ind(2), n_particles, .false.)
          call neko_scratch_registry%request(z, ind(3), n_particles, .false.)
          call neko_scratch_registry%request(u, ind(4), n_particles, .false.)
          call neko_scratch_registry%request(v, ind(5), n_particles, .false.)
          call neko_scratch_registry%request(w, ind(6), n_particles, .false.)
          x = coords(1::3)
          y = coords(2::3)
          z = coords(3::3)
          u = vels(1::3)
          v = vels(2::3)
          w = vels(3::3)
          call this%particles%init(x, y, z, this%time_order, u, v, &
               w, diams, densities)
          deallocate(coords)
          deallocate(vels)
          deallocate(diams)
          deallocate(densities)
          call neko_scratch_registry%relinquish(ind)

       else if (json%valid_path("points_file")) then
          call this%read_particles_csv(json)
       else
          call neko_error("lpt requires either coordinates or points_file")
       end if
    else
       return
    end if
  end subroutine read_particles_json

  !> Read particle data from a CSV file and initialise particles on rank 0.
  !! @param json LPT configuration containing `points_file`.
  subroutine read_particles_csv(this, json)
    class(lpt_t), intent(inout) :: this
    type(json_file), intent(inout) :: json
    character(len=:), allocatable :: points_file
    type(file_t) :: file_in
    type(matrix_t) :: mat_in
    real(kind=rp), pointer, dimension(:) :: x, y, z, u, v, w
    real(kind=rp), allocatable :: diams(:)
    real(kind=rp), allocatable :: densities(:)
    integer :: n_particles, ind_basic(3), ind_inertia(6)

    if (pe_rank .ne. 0) return

    call json_get(json, "points_file", points_file)
    call file_in%init(trim(points_file))

    select type (ft => file_in%file_type)
    type is (csv_file_t)
       if (this%inertia) then
          call mat_in%init(ft%count_lines(), 8)
          call ft%read(mat_in)
          n_particles = mat_in%get_nrows()
          call neko_scratch_registry%request(x, ind_inertia(1), n_particles, &
               .false.)
          call neko_scratch_registry%request(y, ind_inertia(2), n_particles, &
               .false.)
          call neko_scratch_registry%request(z, ind_inertia(3), n_particles, &
               .false.)
          call neko_scratch_registry%request(u, ind_inertia(4), n_particles, &
               .false.)
          call neko_scratch_registry%request(v, ind_inertia(5), n_particles, &
               .false.)
          call neko_scratch_registry%request(w, ind_inertia(6), n_particles, &
               .false.)
          x = mat_in%x(:, 1)
          y = mat_in%x(:, 2)
          z = mat_in%x(:, 3)
          u = mat_in%x(:, 4)
          v = mat_in%x(:, 5)
          w = mat_in%x(:, 6)
          diams = mat_in%x(:, 7)
          densities = mat_in%x(:, 8)
          call this%particles%init(x, y, z, this%time_order, u, v, &
               w, diams, densities)
          deallocate(diams)
          deallocate(densities)
          call neko_scratch_registry%relinquish(ind_inertia)
       else
          call mat_in%init(ft%count_lines(), 3)
          call ft%read(mat_in)
          n_particles = mat_in%get_nrows()
          call neko_scratch_registry%request(x, ind_basic(1), n_particles, .false.)
          call neko_scratch_registry%request(y, ind_basic(2), n_particles, .false.)
          call neko_scratch_registry%request(z, ind_basic(3), n_particles, .false.)
          x = mat_in%x(:, 1)
          y = mat_in%x(:, 2)
          z = mat_in%x(:, 3)
          call this%particles%init(x, y, z, this%time_order)
          call neko_scratch_registry%relinquish(ind_basic)
       end if
    class default
       call neko_error("lpt points_file must be a csv file")
    end select
    call mat_in%free()
    call file_in%free()
  end subroutine read_particles_csv

  !> Interpolate the carrier velocity at the local particles.
  !! @param u_fluid Interpolated x velocity at particle locations.
  !! @param v_fluid Interpolated y velocity at particle locations.
  !! @param w_fluid Interpolated z velocity at particle locations.
  subroutine evaluate_velocity(this, u_fluid, v_fluid, w_fluid)
    class(lpt_t), intent(inout) :: this
    type(vector_t), intent(inout) :: u_fluid, v_fluid, w_fluid
    logical :: do_interp_on_host

    if (this%particles%n .eq. 0) return

    do_interp_on_host = .false.
    call this%global_interp%evaluate(u_fluid%x, this%u_field%x, &
         do_interp_on_host)
    call this%global_interp%evaluate(v_fluid%x, this%v_field%x, &
         do_interp_on_host)
    call this%global_interp%evaluate(w_fluid%x, this%w_field%x, &
         do_interp_on_host)

  end subroutine evaluate_velocity

  !> Estimate particle acceleration from local carrier-fluid velocity.
  !! @param acc_x Particle acceleration in x.
  !! @param acc_y Particle acceleration in y.
  !! @param acc_z Particle acceleration in z.
  !! @param u_fluid Interpolated x velocity at particle locations.
  !! @param v_fluid Interpolated y velocity at particle locations.
  !! @param w_fluid Interpolated z velocity at particle locations.
  subroutine evaluate_acceleration(this, acc_x, acc_y, acc_z, &
       u_fluid, v_fluid, w_fluid)
    class(lpt_t), intent(inout) :: this
    type(vector_t), intent(in) :: u_fluid, v_fluid, w_fluid
    type(vector_t), intent(inout) :: acc_x, acc_y, acc_z
    type(vector_t), pointer :: tau_p, Re_p, f, rho_fluid_local
    type(vector_t), pointer :: mu_fluid_local, nu_fluid_local
    integer :: ind(5)

    integer :: n
    logical :: do_interp_on_host

    if (this%particles%n .eq. 0) return
    n = this%particles%n

    ! Request the scratch storage used throughout the computation.
    call neko_scratch_registry%request(rho_fluid_local, &
         ind(1), n, .false.)
    call neko_scratch_registry%request(mu_fluid_local, &
         ind(2), n, .false.)
    call neko_scratch_registry%request(tau_p, &
         ind(3), n, .false.)
    call neko_scratch_registry%request(Re_p, &
         ind(4), n, .false.)
    call neko_scratch_registry%request(f, &
         ind(5), n, .false.)

    ! Compute the local fluid properties and particle time scale.
    do_interp_on_host = .false.
    call this%global_interp%evaluate(mu_fluid_local%x, this%mu_fluid%x, &
         do_interp_on_host)
    call this%global_interp%evaluate(rho_fluid_local%x, this%rho_fluid%x, &
         do_interp_on_host)

    ! compute the time scale
    call vector_cfill(tau_p, 1.0_rp/18.0_rp)
    call vector_col2(tau_p, this%particles%rho)
    call vector_invcol2(tau_p, mu_fluid_local)
    call vector_col2(tau_p, this%particles%d)
    call vector_col2(tau_p, this%particles%d)

    ! The dynamic viscosity is no longer needed, so reuse its storage for the
    ! kinematic viscosity.
    call vector_invcol2(mu_fluid_local, rho_fluid_local)
    ! reuse tempoerary array but with a different name for clarity
    nu_fluid_local => mu_fluid_local

    ! Compute the relative velocity and particle Reynolds number.
    ! now use acc_xyz as work arrays
    call vector_sub3(acc_x, u_fluid, this%particles%u)
    call vector_sub3(acc_y, v_fluid, this%particles%v)
    call vector_sub3(acc_z, w_fluid, this%particles%w)
    call vector_vdot3(Re_p, acc_x, acc_y, acc_z, acc_x, acc_y, acc_z)
    call vector_sqrt_inplace(Re_p)
    call vector_col2(Re_p, this%particles%d)
    call vector_invcol2(Re_p, nu_fluid_local)

    ! Compute the nonlinear drag correction.
    call vector_power(f, Re_p, this%nonlinear_exponent)
    call vector_cmult(f, this%nonlinear_coefficient)
    call vector_cadd(f, 1.0_rp)

    ! Assemble the particle acceleration.
    call vector_col2(acc_x, f)
    call vector_col2(acc_y, f)
    call vector_col2(acc_z, f)
    call vector_invcol2(acc_x, tau_p)
    call vector_invcol2(acc_y, tau_p)
    call vector_invcol2(acc_z, tau_p)

    call neko_scratch_registry%relinquish(ind)

  end subroutine evaluate_acceleration

  !> Refresh particle RHS values using the current fluid solution.
  subroutine update_current_rhs(this)
    class(lpt_t), intent(inout) :: this
    type(vector_t), pointer :: u_fluid, v_fluid, w_fluid
    integer :: ind(3)

    call profiler_start_region('LPT_migrate_interp')

    call this%migration%migrate_particles(this%global_interp, &
         this%periodic_bc, this%inertia, this%particles)

    call neko_scratch_registry%request(u_fluid, ind(1), &
         this%particles%n, .false.)
    call neko_scratch_registry%request(v_fluid, ind(2), &
         this%particles%n, .false.)
    call neko_scratch_registry%request(w_fluid, ind(3), &
         this%particles%n, .false.)

    call this%evaluate_velocity(u_fluid, v_fluid, w_fluid)

    if (this%inertia) then
       call this%evaluate_acceleration(this%particles%acc_x, &
            this%particles%acc_y, this%particles%acc_z, &
            u_fluid, v_fluid, w_fluid)
    else
       this%particles%u = u_fluid
       this%particles%v = v_fluid
       this%particles%w = w_fluid
    end if

    call neko_scratch_registry%relinquish(ind)

    call profiler_end_region('LPT_migrate_interp')
  end subroutine update_current_rhs

  !> Shift one particle history level and store new current values.
  !! @param lag Previous-step values.
  !! @param laglag Two-steps-back values.
  !! @param new_values Values to store in `lag`.
  subroutine update_lags(lag, laglag, new_values)
    type(vector_t), intent(inout) :: lag, laglag
    type(vector_t), intent(in) :: new_values

    laglag = lag
    lag = new_values

  end subroutine update_lags

  !> Advance particle positions and, for inertial particles, velocities.
  !! @param time Current simulation time used to build the LPT local step.
  subroutine lpt_preprocess(this, time)
    class(lpt_t), intent(inout) :: this
    type(time_state_t), intent(in) :: time
    type(vector_t), pointer :: x_old, y_old, z_old, u_old, v_old, w_old
    integer :: ind(6)

    associate(x => this%particles%x, y => this%particles%y, &
         z => this%particles%z, u => this%particles%u, &
         v => this%particles%v, w => this%particles%w, &
         acc_x => this%particles%acc_x, &
         acc_y => this%particles%acc_y, &
         acc_z => this%particles%acc_z, &
         u_lag => this%particles%u_lag, &
         v_lag => this%particles%v_lag, &
         w_lag => this%particles%w_lag, &
         u_laglag => this%particles%u_laglag, &
         v_laglag => this%particles%v_laglag, &
         w_laglag => this%particles%w_laglag, &
         acc_xlag => this%particles%acc_xlag, &
         acc_ylag => this%particles%acc_ylag, &
         acc_zlag => this%particles%acc_zlag, &
         acc_xlaglag => this%particles%acc_xlaglag, &
         acc_ylaglag => this%particles%acc_ylaglag, &
         acc_zlaglag => this%particles%acc_zlaglag, &
         n => this%particles%n)
      if (time%t .lt. this%start_time) return
      call this%sync_time_controller(time)
      if (abs(this%lpt_time%dt) .le. epsilon(1.0_rp)) return

      call profiler_start_region('LPT_time_integration')

      call neko_scratch_registry%request(x_old, ind(1), n, .false.)
      call neko_scratch_registry%request(y_old, ind(2), n, .false.)
      call neko_scratch_registry%request(z_old, ind(3), n, .false.)
      call neko_scratch_registry%request(u_old, ind(4), n, .false.)
      call neko_scratch_registry%request(v_old, ind(5), n, .false.)
      call neko_scratch_registry%request(w_old, ind(6), n, .false.)

      x_old = x
      y_old = y
      z_old = z
      u_old = u
      v_old = v
      w_old = w

      ! Advance the particle state from the previously stored RHS.
      if (this%inertia) then
         call this%ODE_integrate_ab_3c(u, v, w, acc_x, acc_y, acc_z, &
              acc_xlag, acc_ylag, acc_zlag, acc_xlaglag, acc_ylaglag, &
              acc_zlaglag, n)
      end if

      ! Advance the coordinates using the velocity history available at step
      ! entry, before the fluid solve refreshes the current RHS.
      call this%ODE_integrate_ab_3c(x, y, z, u_old, v_old, w_old, &
           u_lag, v_lag, w_lag, u_laglag, v_laglag, w_laglag, n)

      ! Handle the wall collisions with the pre-step RHS.
      if (this%inertia .and. this%elastic_wall_enabled) then
         call lpt_handle_elastic_wall_collisions(this, x_old, y_old, z_old, &
              u_old, v_old, w_old)
      end if

      ! Update lag histories for the next Adams-Bashforth step.
      if (this%lag_len .gt. 0) then
         call update_lags(u_lag, u_laglag, u_old)
         call update_lags(v_lag, v_laglag, v_old)
         call update_lags(w_lag, w_laglag, w_old)
         if (this%inertia) then
            call update_lags(acc_xlag, acc_xlaglag, acc_x)
            call update_lags(acc_ylag, acc_ylaglag, acc_y)
            call update_lags(acc_zlag, acc_zlaglag, acc_z)
         end if
         this%history_len = min(this%history_len + 1, this%lag_len)
      end if

      call neko_scratch_registry%relinquish(ind)

    end associate

    call profiler_end_region('LPT_time_integration')

  end subroutine lpt_preprocess

  !> Refresh particle/fluid coupling after the fluid step and emit output.
  !! @param time Current simulation time used for output scheduling.
  subroutine lpt_compute(this, time)
    class(lpt_t), intent(inout) :: this
    type(time_state_t), intent(in) :: time

    if (time%t .lt. this%start_time) return

    call this%update_current_rhs()

    if (this%output_enabled) then
       if (this%output_controller%check(time)) then
          call this%write_output(time)
          call this%output_controller%register_execution(time)
       end if
    end if
  end subroutine lpt_compute

  !> Build an LPT-local time-step history from the times at which LPT runs.
  !! @param time Current simulation time from the main solver.
  subroutine sync_time_controller(this, time)
    class(lpt_t), intent(inout) :: this
    type(time_state_t), intent(in) :: time
    real(kind=rp) :: dt_local
    real(kind=rp) :: t_ref
    integer :: i

    if (.not. this%lpt_time_initialized) then
       this%lpt_time = time
       t_ref = time%t
       if (this%start_time .gt. time%t) t_ref = this%start_time
       this%lpt_time%t = t_ref
       this%lpt_time%tlag = t_ref
       this%lpt_time%dt = 0.0_rp
       this%lpt_time%dtlag = 0.0_rp
       this%lpt_time_initialized = .true.
       return
    end if

    dt_local = time%t - this%lpt_time%t
    if (abs(dt_local) .le. epsilon(1.0_rp)) then
       this%lpt_time%t = time%t
       this%lpt_time%tstep = time%tstep
       this%lpt_time%dt = 0.0_rp
       return
    end if

    do i = size(this%lpt_time%dtlag), 2, -1
       this%lpt_time%dtlag(i) = this%lpt_time%dtlag(i - 1)
       this%lpt_time%tlag(i) = this%lpt_time%tlag(i - 1)
    end do
    this%lpt_time%dtlag(1) = this%lpt_time%dt
    this%lpt_time%tlag(1) = this%lpt_time%t
    this%lpt_time%dt = dt_local
    this%lpt_time%t = time%t
    this%lpt_time%tstep = time%tstep
  end subroutine sync_time_controller

  !> Advance a three-component state with variable-step Adams-Bashforth.
  !! @param sol_x State component in x.
  !! @param sol_y State component in y.
  !! @param sol_z State component in z.
  !! @param n Number of local particles to advance.
  subroutine ODE_integrate_ab_3c(this, sol_x, sol_y, sol_z, &
       rhs_x, rhs_y, rhs_z, rhs_xlag, rhs_ylag, rhs_zlag, &
       rhs_xlaglag, rhs_ylaglag, rhs_zlaglag, n)
    class(lpt_t), intent(inout) :: this
    type(vector_t), intent(inout) :: sol_x, sol_y, sol_z
    type(vector_t), intent(in) :: rhs_x, rhs_y, rhs_z
    type(vector_t), intent(in) :: rhs_xlag, rhs_ylag, rhs_zlag
    type(vector_t), intent(in) :: rhs_xlaglag, rhs_ylaglag
    type(vector_t), intent(in) :: rhs_zlaglag
    integer, intent(in) :: n
    type(ab_time_scheme_t) :: ab_scheme
    real(kind=rp) :: ab_coeffs(4), dt_history(10)
    real(kind=rp) :: dtc
    integer :: i
    integer :: nadv

    if (n .eq. 0) return

    ! set up AB coefficients based on the history length available
    nadv = this%time_order
    nadv = min(nadv, this%history_len + 1)

    dt_history = 0.0_rp
    dt_history(1) = this%lpt_time%dt
    dt_history(2) = this%lpt_time%dtlag(1)
    dt_history(3) = this%lpt_time%dtlag(2)
    call ab_scheme%compute_coeffs(ab_coeffs, dt_history, nadv)

    ! contribution from the current velocity
    dtc = this%lpt_time%dt * ab_coeffs(1)

    call vector_add2s2(sol_x, rhs_x, dtc, n)
    call vector_add2s2(sol_y, rhs_y, dtc, n)
    call vector_add2s2(sol_z, rhs_z, dtc, n)

    if (nadv .ge. 2) then
       dtc = this%lpt_time%dt * ab_coeffs(2)
       call vector_add2s2(sol_x, rhs_xlag, dtc, n)
       call vector_add2s2(sol_y, rhs_ylag, dtc, n)
       call vector_add2s2(sol_z, rhs_zlag, dtc, n)
    end if

    if (nadv .ge. 3) then
       dtc = this%lpt_time%dt * ab_coeffs(3)
       call vector_add2s2(sol_x, rhs_xlaglag, dtc, n)
       call vector_add2s2(sol_y, rhs_ylaglag, dtc, n)
       call vector_add2s2(sol_z, rhs_zlaglag, dtc, n)
    end if

  end subroutine ODE_integrate_ab_3c

  !> Write one trajectory snapshot.
  !! @param time Current simulation time stored with particle data.
  subroutine write_output(this, time)
    class(lpt_t), intent(inout) :: this
    type(time_state_t), intent(in) :: time
    real(kind=rp), allocatable :: local_data(:,:)
    integer :: n_local
    integer :: i
    integer :: n_data

    n_local = this%particles%n

    call this%particles%device_sync(DEVICE_TO_HOST)

    if (this%inertia) then
       n_data = 11
    else
       n_data = 9
    end if
    allocate(local_data(n_data, n_local))
    do i = 1, n_local
       local_data(1,i) = real(time%tstep, rp)
       local_data(2,i) = time%t
       local_data(3,i) = real(this%particles%ids(i), rp)
       local_data(4,i) = this%particles%x%x(i)
       local_data(5,i) = this%particles%y%x(i)
       local_data(6,i) = this%particles%z%x(i)
       local_data(7,i) = this%particles%u%x(i)
       local_data(8,i) = this%particles%v%x(i)
       local_data(9,i) = this%particles%w%x(i)
       if (this%inertia) then
          local_data(10,i) = this%particles%d%x(i)
          local_data(11,i) = this%particles%rho%x(i)
       end if
    end do

    call this%output%write(local_data, n_local)
    deallocate(local_data)
  end subroutine write_output

  !> Free all LPT-owned state and reset pointers/flags.
  subroutine lpt_free(this)
    class(lpt_t), intent(inout) :: this

    call this%particles%free()
    call this%global_interp%free()
    call this%periodic_bc%free()
    call this%migration%free()
    call this%output%free()
    call this%output_controller%free()

    this%u_field => null()
    this%v_field => null()
    this%w_field => null()
    this%msh => null()
    this%dm_Xh => null()
    this%coef => null()
    if (allocated(this%curved_wall_indices)) then
       deallocate(this%curved_wall_indices)
    end if
    if (allocated(this%flat_wall_indices)) deallocate(this%flat_wall_indices)
    if (allocated(this%curved_wall_facet_mask)) then
       deallocate(this%curved_wall_facet_mask)
    end if
    if (allocated(this%flat_wall_facet_mask)) then
       deallocate(this%flat_wall_facet_mask)
    end if
    call lpt_flat_wall_mask_free(this)
    call this%wall_geom%free()
    this%elastic_wall_enabled = .false.
    this%curved_wall_enabled = .false.
    this%flat_wall_enabled = .false.
    this%output_enabled = .false.
    this%log = .true.
    this%start_time = -huge(0.0_rp)
    this%history_len = 0
    if (allocated(this%name)) deallocate(this%name)
    call this%lpt_time%reset()
    this%lpt_time_initialized = .false.
  end subroutine lpt_free

  !> Emit a setup summary for the configured LPT instance.
  subroutine log_status(this)
    class(lpt_t), intent(in) :: this
    character(len=LOG_SIZE) :: log_buf

    if (.not. this%log) return

    call neko_log%section("Lagrangian particle tracking")
    write(log_buf, '(A,A)') "Name: ", trim(this%name)
    call neko_log%message(log_buf)
    write(log_buf, '(A,I0)') "Global seeded particles: ", &
         this%particles%n_global
    call neko_log%message(log_buf)
    if (this%periodic_bc%periodic_enabled) then
       write(log_buf, '(A,I0)') "Periodic wrap directions: ", &
            this%periodic_bc%n_periodic_dirs
       call neko_log%message(log_buf)
    end if
    if (this%periodic_bc%rotational_periodic_enabled) then
       write(log_buf, '(A,3(ES13.5,A),ES13.5)') &
            "Rotational periodic sector: theta_min = ", &
            this%periodic_bc%rotational_theta_min, ", theta_max = ", &
            this%periodic_bc%rotational_theta_max, ", theta_len = ", &
            this%periodic_bc%rotational_theta_len, ""
       call neko_log%message(log_buf)
    end if
    if (this%curved_wall_enabled) then
       write(log_buf, '(A,I0)') "Curved elastic wall zones: ", &
            size(this%curved_wall_indices)
       call neko_log%message(log_buf)
    end if
    if (this%flat_wall_enabled) then
       write(log_buf, '(A,I0)') "Flat elastic wall zones: ", &
            size(this%flat_wall_indices)
       call neko_log%message(log_buf)
    end if
    write(log_buf, '(A,I0)') "Local particles on rank 0 at init: ", &
         this%particles%n
    if (pe_rank .eq. 0) call neko_log%message(log_buf)
    call neko_log%end_section()
  end subroutine log_status

end module lpt
