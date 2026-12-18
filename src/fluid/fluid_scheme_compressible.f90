! Copyright (c) 2025-2026, The Neko Authors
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
module fluid_scheme_compressible
  use field, only : field_t
  use field_math, only : field_col2, field_col3, &
       field_cmult2, field_cmult, field_addcol3, field_add2, &
       field_cfill

  use registry, only : neko_registry
  use bc, only : bc_t
  use fluid_scheme_base, only : fluid_scheme_base_t
  use json_module, only : json_file
  use num_types, only : rp, dp
  use mesh, only : mesh_t
  use scratch_registry, only : neko_scratch_registry
  use space, only : GLL
  use euler_idp, only : euler_idp_config_t, euler_idp_diagnostics_t
  use user_intf, only : user_t, user_material_properties_intf, &
       dummy_user_material_properties
  use json_utils, only : json_get_or_default, json_get_or_lookup, &
       json_get_or_lookup_or_default
  use mpi_f08
  use operators, only : cfl_compressible
  use device, only : device_memcpy, HOST_TO_DEVICE, DEVICE_TO_HOST
  use compressible_ops_cpu, only : &
       compressible_ops_cpu_compute_max_wave_speed, &
       compressible_ops_cpu_conserved_to_primitive, EULER_STATE_OK
  use compressible_ops_device, only : &
       compressible_ops_device_compute_max_wave_speed, &
       compressible_ops_device_update_temperature
  use neko_config, only : NEKO_BCKND_DEVICE, NEKO_BCKND_SX
  use time_state, only : time_state_t
  use logger, only : neko_log, LOG_SIZE
  use math, only : glsum, glamax
  use device_math, only : device_glamax
  use compressible_residual, only : compressible_rhs_set_physical_flux
  use num_types, only : i8
  use comm, only : NEKO_COMM, pe_rank
  use utils, only : neko_error
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use flow_ic, only : set_flow_ic_user_compressible
  implicit none
  private

  public :: fluid_scheme_compressible_validate
  public :: fluid_scheme_compressible_compute_cfl

  !> Base type of compressible fluid formulations.
  type, public, abstract, extends(fluid_scheme_base_t) :: &
       fluid_scheme_compressible_t
     !> The momentum field
     type(field_t), pointer :: m_x => null() !< x-component of Momentum
     type(field_t), pointer :: m_y => null() !< y-component of Momentum
     type(field_t), pointer :: m_z => null() !< z-component of Momentum
     type(field_t), pointer :: E => null() !< Total energy
     type(field_t), pointer :: temperature => null() !< Temperature field
     type(field_t), pointer :: max_wave_speed => null() !< Maximum wave speed field
     type(field_t), pointer :: artificial_visc => null() !< Artificial viscosity field (without physical)
     type(field_t), pointer :: kappa => null() !< Thermal conductivity

     real(kind=rp) :: gamma

     !> Configuration of the opt-in Euler IDP path
     type(euler_idp_config_t) :: euler_idp
     !> Diagnostics produced by the Euler IDP path
     type(euler_idp_diagnostics_t) :: euler_idp_diagnostics
     !> Largest magnitude of the dynamic viscosity over the domain.
     real(kind=rp) :: mu_amax = 0.0_rp
     !> Largest magnitude of the thermal conductivity over the domain.
     real(kind=rp) :: kappa_amax = 0.0_rp

     !> Whether the physical viscous and heat fluxes are evaluated.
     logical :: add_physical_flux = .false.
     !> Whether the physical viscous stress is evaluated.
     logical :: add_physical_stress = .false.
     !> Whether a user routine re-evaluates the material properties every
     !! time-step, in which case the switches above have to be refreshed.
     logical :: variable_material_properties = .false.

     !> Global number of GLL points for the fluid (not unique)
     integer(kind=i8) :: glb_n_points
     !> Global number of GLL points for the fluid (unique)
     integer(kind=i8) :: glb_unique_points

   contains
     !> Constructors
     procedure, pass(this) :: scheme_init => fluid_scheme_compressible_init
     !> Destructor for the base type
     procedure, pass(this) :: scheme_free => fluid_scheme_compressible_free

     !> Validate that all components are properly allocated
     procedure, pass(this) :: validate => fluid_scheme_compressible_validate
     !> Set the initial condition with the user routine
     procedure, pass(this) :: set_user_initial_condition => &
          fluid_scheme_compressible_set_user_initial_condition
     !> Compute the CFL number
     procedure, pass(this) :: compute_cfl &
          => fluid_scheme_compressible_compute_cfl
     !> Set rho and mu
     procedure, pass(this) :: set_material_properties => &
          fluid_scheme_compressible_set_material_properties
     !> Update variable material properties
     procedure, pass(this) :: update_material_properties => &
          fluid_scheme_compressible_update_material_properties
     !> Refresh the physical-flux switches from the material properties
     procedure, pass(this) :: update_physical_flux => &
          fluid_scheme_compressible_update_physical_flux
     !> Compute maximum wave speed
     procedure, pass(this) :: compute_max_wave_speed => &
          fluid_scheme_compressible_compute_max_wave_speed
     !> Log solver information
     procedure, pass(this) :: log_solver_info => &
          fluid_scheme_compressible_log_solver_info

  end type fluid_scheme_compressible_t

contains
  !> Initialize common data for compressible fluid scheme
  !> @param this The compressible fluid scheme object
  !> @param msh Mesh data structure
  !> @param lx Polynomial order in x-direction
  !> @param params The fluid parameters, i.e. `case.fluid`
  !> @param numerics_params The numerical parameters, i.e. `case.numerics`
  !> @param scheme Name of the numerical scheme
  !> @param user User-defined parameters and functions
  subroutine fluid_scheme_compressible_init(this, msh, lx, params, &
       numerics_params, scheme, user)
    class(fluid_scheme_compressible_t), target, intent(inout) :: this
    type(mesh_t), target, intent(inout) :: msh
    integer, intent(in) :: lx
    type(json_file), target, intent(inout) :: params
    type(json_file), target, intent(inout) :: numerics_params
    character(len=*), intent(in) :: scheme
    type(user_t), target, intent(in) :: user
    logical :: compress_geo
    real(kind=rp) :: compress_tol

    !
    ! SEM simulation fundamentals
    !

    this%msh => msh

    if (msh%gdim .eq. 2) then
       call this%Xh%init(GLL, lx, lx)
    else
       call this%Xh%init(GLL, lx, lx, lx)
    end if

    call this%dm_Xh%init(msh, this%Xh)

    call this%gs_Xh%init(this%dm_Xh)

    call this%c_Xh%init(this%gs_Xh)

    ! Assign Dofmap to scratch registry
    call neko_scratch_registry%set_dofmap(this%dm_Xh)

    ! Assign a name
    call json_get_or_default(params, 'name', this%name, "fluid")

    ! Material properties will be set up via set_material_properties
    call neko_registry%add_field(this%dm_Xh, this%name // "_rho")
    this%rho => neko_registry%get_field(this%name // "_rho")

    ! Assign momentum fields
    call neko_registry%add_field(this%dm_Xh, "m_x")
    call neko_registry%add_field(this%dm_Xh, "m_y")
    call neko_registry%add_field(this%dm_Xh, "m_z")
    this%m_x => neko_registry%get_field("m_x")
    this%m_y => neko_registry%get_field("m_y")
    this%m_z => neko_registry%get_field("m_z")
    call this%m_x%init(this%dm_Xh, "m_x")
    call this%m_y%init(this%dm_Xh, "m_y")
    call this%m_z%init(this%dm_Xh, "m_z")

    ! Assign energy field
    call neko_registry%add_field(this%dm_Xh, "E")
    this%E => neko_registry%get_field("E")
    call this%E%init(this%dm_Xh, "E")

    ! Assign temperature field
    call neko_registry%add_field(this%dm_Xh, "temperature")
    this%temperature => neko_registry%get_field("temperature")
    call this%temperature%init(this%dm_Xh, "temperature")

    ! Assign maximum wave speed field
    call neko_registry%add_field(this%dm_Xh, "max_wave_speed")
    this%max_wave_speed => neko_registry%get_field("max_wave_speed")
    call this%max_wave_speed%init(this%dm_Xh, "max_wave_speed")

    ! Assign artificial viscosity field (without physical viscosity)
    call neko_registry%add_field(this%dm_Xh, "artificial_visc")
    this%artificial_visc => neko_registry%get_field("artificial_visc")
    call this%artificial_visc%init(this%dm_Xh, "artificial_visc")

    ! ! Assign velocity fields
    call neko_registry%add_field(this%dm_Xh, "u")
    call neko_registry%add_field(this%dm_Xh, "v")
    call neko_registry%add_field(this%dm_Xh, "w")
    this%u => neko_registry%get_field("u")
    this%v => neko_registry%get_field("v")
    this%w => neko_registry%get_field("w")
    call this%u%init(this%dm_Xh, "u")
    call this%v%init(this%dm_Xh, "v")
    call this%w%init(this%dm_Xh, "w")
    call neko_registry%add_field(this%dm_Xh, 'p')
    this%p => neko_registry%get_field('p')
    call this%p%init(this%dm_Xh, "p")

    !
    ! Setup right-hand side fields.
    !
    allocate(this%f_x)
    allocate(this%f_y)
    allocate(this%f_z)
    call this%f_x%init(this%dm_Xh, fld_name = "fluid_rhs_x")
    call this%f_y%init(this%dm_Xh, fld_name = "fluid_rhs_y")
    call this%f_z%init(this%dm_Xh, fld_name = "fluid_rhs_z")

    ! Material properties
    call this%set_material_properties(params, user)

    ! Compressible parameters
    call json_get_or_default(params, 'gamma', this%gamma, 1.4_rp)

    if (numerics_params%valid_path('euler_idp')) then
       call neko_error('The euler_idp settings have moved from ' // &
            'case.numerics to case.fluid')
    end if
    call this%euler_idp%init(params)
    call validate_idp_setup(this, params, numerics_params, user)

    ! Calculate global points for logging
    this%glb_n_points = int(this%msh%glb_nelv, i8)*int(this%Xh%lxyz, i8)
    this%glb_unique_points = int(glsum(this%c_Xh%mult, this%dm_Xh%size()), i8)

    !
    ! Log solver information
    !
    call this%log_solver_info(numerics_params, scheme, lx)

    ! Compressed geometric factors, read by the standard Helmholtz operator
    call json_get_or_default(numerics_params, &
         'compress_geometric_factors', compress_geo, .false.)
    if (compress_geo) then
       if (numerics_params%valid_path( &
            'compress_geometric_factors_tolerance')) then
          call json_get_or_lookup(numerics_params, &
               'compress_geometric_factors_tolerance', compress_tol)
          call this%c_Xh%enable_geo_compression(compress_tol)
       else
          call this%c_Xh%enable_geo_compression()
       end if
    end if
  end subroutine fluid_scheme_compressible_init

  !> Free allocated memory and cleanup resources
  !> @param this The compressible fluid scheme object to destroy
  subroutine fluid_scheme_compressible_free(this)
    class(fluid_scheme_compressible_t), intent(inout) :: this
    class(bc_t), pointer :: bc
    integer :: i

    do i = 1, this%bcs_vel%size()
       bc => this%bcs_vel%get(i)
       if (associated(bc)) then
          call bc%free()
          deallocate(bc)
       end if
    end do
    call this%bcs_vel%free()

    do i = 1, this%bcs_prs%size()
       bc => this%bcs_prs%get(i)
       if (associated(bc)) then
          call bc%free()
          deallocate(bc)
       end if
    end do
    call this%bcs_prs%free()

    call this%dm_Xh%free()
    call this%gs_Xh%free()
    call this%c_Xh%free()
    call this%Xh%free()

    if (associated(this%m_x)) then
       call this%m_x%free()
    end if

    if (associated(this%m_y)) then
       call this%m_y%free()
    end if

    if (associated(this%m_z)) then
       call this%m_z%free()
    end if

    if (associated(this%E)) then
       call this%E%free()
    end if

    if (associated(this%temperature)) then
       call this%temperature%free()
    end if

    if (associated(this%max_wave_speed)) then
       call this%max_wave_speed%free()
    end if

    if (associated(this%f_x)) then
       call this%f_x%free()
       deallocate(this%f_x)
    end if

    if (associated(this%f_y)) then
       call this%f_y%free()
       deallocate(this%f_y)
    end if

    if (associated(this%f_z)) then
       call this%f_z%free()
       deallocate(this%f_z)
    end if

    nullify(this%f_x)
    nullify(this%f_y)
    nullify(this%f_z)

    nullify(this%m_x)
    nullify(this%m_y)
    nullify(this%m_z)
    nullify(this%E)
    nullify(this%temperature)
    nullify(this%max_wave_speed)

    nullify(this%u)
    nullify(this%v)
    nullify(this%w)
    nullify(this%p)
    nullify(this%rho)
    nullify(this%mu)
    nullify(this%kappa)

    call this%material_properties%free()

  end subroutine fluid_scheme_compressible_free

  !> Validate field initialization and compute derived quantities
  !> @param this The compressible fluid scheme object
  subroutine fluid_scheme_compressible_validate(this)
    class(fluid_scheme_compressible_t), target, intent(inout) :: this
    integer :: n, i, first_invalid
    type(field_t), pointer :: temp
    integer :: temp_indices(1)
    integer, allocatable :: state_status(:)
    real(kind=rp), allocatable :: rho_primitive(:), sound_speed(:)
    real(kind=rp), allocatable :: internal_energy(:)
    character(len=2 * LOG_SIZE) :: log_buf

    n = this%dm_Xh%size()
    call neko_scratch_registry%request_field(temp, temp_indices(1), .false.)

    if (this%euler_idp%enabled) then
       call this%rho%copy_from(DEVICE_TO_HOST, sync = .false.)
       call this%p%copy_from(DEVICE_TO_HOST, sync = .true.)
       do i = 1, n
          if (.not. ieee_is_finite(this%rho%x(i,1,1,1)) .or. &
               this%rho%x(i,1,1,1) .le. 0.0_rp) then
             write(log_buf, '(A,I0,A,I0)') &
                  'Euler IDP initial density is invalid on rank ', pe_rank, &
                  ' at local node ', i
             call neko_error(trim(log_buf))
          end if
          if (.not. ieee_is_finite(this%p%x(i,1,1,1)) .or. &
               this%p%x(i,1,1,1) / (this%gamma - 1.0_rp) .lt. &
               this%euler_idp%internal_energy_floor) then
             write(log_buf, '(A,I0,A,I0)') &
                  'Euler IDP initial internal energy is invalid on rank ', &
                  pe_rank, ' at local node ', i
             call neko_error(trim(log_buf))
          end if
       end do
    end if

    !> Initialize the momentum field
    call field_col3(this%m_x, this%u, this%rho)
    call field_col3(this%m_y, this%v, this%rho)
    call field_col3(this%m_z, this%w, this%rho)

    !> Initialize total energy
    !> Total energy E := p / (gamma - 1) + 0.5 * rho * (u^2 + v^2 + w^2)
    call field_cmult2(this%E, this%p, 1.0_rp/(this%gamma - 1.0_rp), n)
    call field_col3(temp, this%u, this%u, n)
    call field_addcol3(temp, this%v, this%v, n)
    call field_addcol3(temp, this%w, this%w, n)
    call field_col2(temp, this%rho, n)
    call field_cmult(temp, 0.5_rp, n)
    call field_add2(this%E, temp, n)

    !> Initialize temperature T = p / (rho * (gamma - 1))
    if (NEKO_BCKND_DEVICE .eq. 1) then
       call compressible_ops_device_update_temperature( &
            this%temperature%x_d, this%p%x_d, this%rho%x_d, &
            this%gamma, n)
    else
       do i = 1, n
          this%temperature%x(i,1,1,1) = this%p%x(i,1,1,1) / &
               (this%rho%x(i,1,1,1) * (this%gamma - 1.0_rp))
       end do
    end if

    call neko_scratch_registry%relinquish_field(temp_indices)

    if (this%euler_idp%enabled) then
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call this%rho%copy_from(DEVICE_TO_HOST, sync = .false.)
          call this%m_x%copy_from(DEVICE_TO_HOST, sync = .false.)
          call this%m_y%copy_from(DEVICE_TO_HOST, sync = .false.)
          call this%m_z%copy_from(DEVICE_TO_HOST, sync = .false.)
          call this%E%copy_from(DEVICE_TO_HOST, sync = .true.)
       end if
       allocate(rho_primitive(n), sound_speed(n), internal_energy(n))
       allocate(state_status(n))
       call compressible_ops_cpu_conserved_to_primitive(this%rho%x, &
            this%m_x%x, this%m_y%x, this%m_z%x, this%E%x, this%gamma, &
            this%euler_idp%internal_energy_floor, rho_primitive, &
            this%u%x, this%v%x, this%w%x, this%p%x, sound_speed, &
            internal_energy, state_status, n)
       if (any(state_status .ne. EULER_STATE_OK)) then
          first_invalid = minloc(state_status, dim = 1, &
               mask = state_status .ne. EULER_STATE_OK)
          write(log_buf, '(A,I0,A,I0,A,I0)') &
               'Euler IDP initial conserved state is invalid on rank ', &
               pe_rank, ' at local node ', first_invalid, ', status ', &
               state_status(first_invalid)
          call neko_error(trim(log_buf))
       end if
       deallocate(rho_primitive, sound_speed, internal_energy, state_status)
    end if

    !> Compute maximum wave speed from initial conditions
    call this%compute_max_wave_speed()

  end subroutine fluid_scheme_compressible_validate

  !> Set the initial condition of the density, velocity and pressure with the
  !! user routine.
  !! @param user Type with user-defined procedures.
  subroutine fluid_scheme_compressible_set_user_initial_condition(this, user)
    class(fluid_scheme_compressible_t), intent(inout) :: this
    type(user_t), intent(in) :: user

    call set_flow_ic_user_compressible(this%rho, this%u, this%v, this%w, &
         this%p, this%c_Xh, this%gs_Xh, user%initial_conditions, this%name)

  end subroutine fluid_scheme_compressible_set_user_initial_condition

  !> Compute CFL number
  !> @param this The compressible fluid scheme object
  !> @param dt Current timestep size
  !> @return Computed CFL number
  function fluid_scheme_compressible_compute_cfl(this, dt) result(c)
    class(fluid_scheme_compressible_t), intent(in) :: this
    real(kind=dp), intent(in) :: dt
    real(kind=dp) :: c
    integer :: n

    associate(u => this%u, v => this%v, w => this%w, p => this%p, &
         rho => this%rho, Xh => this%Xh, c_Xh => this%c_Xh, &
         msh => this%msh, gamma => this%gamma, &
         max_wave_speed => this%max_wave_speed)

      n = Xh%lx * Xh%ly * Xh%lz * msh%nelv

      ! Use the compressible CFL function with the precomputed maximum wave
      ! speed. The field variant picks the device pointer itself; the array
      ! variant goes through the deprecated implicit-device path.
      c = cfl_compressible(dt, max_wave_speed, Xh, c_Xh, msh%nelv, msh%gdim)
    end associate

  end function fluid_scheme_compressible_compute_cfl

  !> Set material properties mu and rho
  !> @param this The compressible fluid scheme object
  !> @param params The case parameter file
  !> @param user The user interface
  subroutine fluid_scheme_compressible_set_material_properties(this, &
       params, user)
    class(fluid_scheme_compressible_t), target, intent(inout) :: this
    type(json_file), intent(inout) :: params
    type(user_t), target, intent(in) :: user
    procedure(user_material_properties_intf), pointer :: dummy_mp_ptr
    type(time_state_t) :: dummy_time_state
    real(kind=rp) :: const_mu, const_kappa

    dummy_mp_ptr => dummy_user_material_properties

    call neko_registry%add_field(this%dm_Xh, this%name // "_mu")
    this%mu => neko_registry%get_field(this%name // "_mu")

    call neko_registry%add_field(this%dm_Xh, this%name // "_kappa")
    this%kappa => neko_registry%get_field(this%name // "_kappa")

    call this%material_properties%init(3)
    call this%material_properties%assign(1, this%rho)
    call this%material_properties%assign(2, this%mu)
    call this%material_properties%assign(3, this%kappa)

    if (.not. associated(user%material_properties, dummy_mp_ptr)) then
       this%user_material_properties => user%material_properties
       this%variable_material_properties = .true.
       call user%material_properties(this%name, this%material_properties, &
            dummy_time_state)
    else
       this%variable_material_properties = .false.
       this%user_material_properties => dummy_user_material_properties
       call json_get_or_lookup_or_default(params, 'mu', const_mu, &
            0.0_rp)
       call json_get_or_lookup_or_default(params, 'kappa', &
            const_kappa, 0.0_rp)

       call field_cfill(this%mu, const_mu)
       call field_cfill(this%kappa, const_kappa)
    end if

    ! Reported by log_solver_info, once the Fluid section is open.
    call this%update_physical_flux()

  end subroutine fluid_scheme_compressible_set_material_properties

  !> Update variable material properties
  !> @param this The compressible fluid scheme object
  !> @param time The time state
  subroutine fluid_scheme_compressible_update_material_properties(this, time)
    use device, only : device_memcpy, HOST_TO_DEVICE
    class(fluid_scheme_compressible_t), intent(inout) :: this
    type(time_state_t), intent(in) :: time

    if (.not. this%variable_material_properties) return

    call this%user_material_properties(this%name, this%material_properties, &
         time)

    call this%update_physical_flux()

  end subroutine fluid_scheme_compressible_update_material_properties

  !> Refresh the physical-flux switches from the current material properties.
  !> @details Decides whether the physical Navier-Stokes viscous and heat
  !> fluxes have to be evaluated at all, by testing \f$ \max_i |\mu_i| \f$
  !> and \f$ \max_i |\kappa_i| \f$ against zero.
  !>
  !> On a device backend the reduction runs as a kernel over the device
  !> resident arrays. Inspecting the host mirrors `mu%x` and `kappa%x`
  !> instead would be wrong as well as slow: `field_cfill`, and the
  !> `device_math` routines a user file calls, only write `%x_d`, so the
  !> host copies stay at their initial zero and the solver would silently
  !> degrade to Euler.
  !>
  !> The reduction is global, so all ranks agree on the branch taken even
  !> when the viscosity is non-zero on only some of them.
  !> @param this The compressible fluid scheme object
  subroutine fluid_scheme_compressible_update_physical_flux(this)
    class(fluid_scheme_compressible_t), intent(inout) :: this
    real(kind=rp) :: mu_amax, kappa_amax
    integer :: n

    n = this%dm_Xh%size()

    if (NEKO_BCKND_DEVICE .eq. 1) then
       mu_amax = device_glamax(this%mu%x_d, n)
       kappa_amax = device_glamax(this%kappa%x_d, n)
    else
       mu_amax = glamax(this%mu%x, n)
       kappa_amax = glamax(this%kappa%x, n)
    end if

    this%mu_amax = mu_amax
    this%kappa_amax = kappa_amax

    this%add_physical_stress = (mu_amax .ne. 0.0_rp)
    this%add_physical_flux = this%add_physical_stress .or. &
         (kappa_amax .ne. 0.0_rp)

    call compressible_rhs_set_physical_flux(this%add_physical_flux, &
         this%add_physical_stress)

  end subroutine fluid_scheme_compressible_update_physical_flux

  !> Compute maximum wave speed for compressible flows
  !> @param this The compressible fluid scheme object
  subroutine fluid_scheme_compressible_compute_max_wave_speed(this)
    class(fluid_scheme_compressible_t), intent(inout) :: this
    integer :: n

    n = this%u%dof%size()

    !> TODO: Add support for SX
    if (NEKO_BCKND_DEVICE .eq. 1) then
       call compressible_ops_device_compute_max_wave_speed( &
            this%max_wave_speed, this%u, this%v, this%w, this%gamma, this%p, &
            this%rho, n)
    else
       call compressible_ops_cpu_compute_max_wave_speed(this%max_wave_speed%x, &
            this%u%x, this%v%x, this%w%x, this%gamma, this%p%x, this%rho%x, n)
    end if

  end subroutine fluid_scheme_compressible_compute_max_wave_speed

  !> Log comprehensive solver information
  !> @param this The compressible fluid scheme object
  !> @param numerics_params The numerical parameters, i.e. `case.numerics`
  !> @param scheme Name of the numerical scheme
  !> @param lx Polynomial order in x-direction
  subroutine fluid_scheme_compressible_log_solver_info(this, numerics_params, &
       scheme, lx)
    class(fluid_scheme_compressible_t), intent(inout) :: this
    type(json_file), intent(inout) :: numerics_params
    character(len=*), intent(in) :: scheme
    integer, intent(in) :: lx
    character(len=LOG_SIZE) :: log_buf
    logical :: logical_val
    integer :: integer_val

    call neko_log%section('Fluid')
    write(log_buf, '(A, A)') 'Type       : ', trim(scheme)
    call neko_log%message(log_buf)
    write(log_buf, '(A, A)') 'Name       : ', trim(this%name)
    call neko_log%message(log_buf)

    ! Polynomial order
    if (lx .lt. 10) then
       write(log_buf, '(A, I1)') 'Poly order : ', lx-1
    else if (lx .ge. 10) then
       write(log_buf, '(A, I2)') 'Poly order : ', lx-1
    else
       write(log_buf, '(A, I3)') 'Poly order : ', lx-1
    end if
    call neko_log%message(log_buf)

    ! Global points information
    write(log_buf, '(A, I0)') 'GLL points : ', this%glb_n_points
    call neko_log%message(log_buf)
    write(log_buf, '(A, I0)') 'Unique pts.: ', this%glb_unique_points
    call neko_log%message(log_buf)

    ! Material properties
    write(log_buf, '(A,ES13.6)') 'gamma      :', this%gamma
    call neko_log%message(log_buf)

    call json_get_or_default(numerics_params, 'time_order', integer_val, 4)
    write(log_buf, '(A, I0)') 'RK order   : ', integer_val
    call neko_log%message(log_buf)
    if (this%euler_idp%enabled) then
       if (this%euler_idp%low_order_only) then
          write(log_buf, '(A)') 'Euler IDP  : low order only'
       else
          write(log_buf, '(A)') 'Euler IDP  : enabled'
       end if
       call neko_log%message(log_buf)
    end if

    call json_get_or_default(numerics_params, &
         'compress_geometric_factors', logical_val, .false.)
    write(log_buf, '(A, L1)') 'Compress G : ', logical_val
    call neko_log%message(log_buf)

    ! Physical viscosity and conductivity. For user-defined properties the
    ! fields need not be uniform, so report the largest magnitude found.
    if (this%variable_material_properties) then
       write(log_buf, '(A,ES13.6,A)') 'mu         :', this%mu_amax, &
            ' (user, max)'
       call neko_log%message(log_buf)
       write(log_buf, '(A,ES13.6,A)') 'kappa      :', this%kappa_amax, &
            ' (user, max)'
       call neko_log%message(log_buf)
    else
       write(log_buf, '(A,ES13.6)') 'mu         :', this%mu_amax
       call neko_log%message(log_buf)
       write(log_buf, '(A,ES13.6)') 'kappa      :', this%kappa_amax
       call neko_log%message(log_buf)
    end if

    if (this%add_physical_flux) then
       write(log_buf, '(A, A)') 'NS fluxes  : ', 'enabled'
    else
       write(log_buf, '(A, A)') 'NS fluxes  : ', &
            'disabled (mu = kappa = 0, Euler)'
    end if
    call neko_log%message(log_buf)

    call neko_log%end_section()

  end subroutine fluid_scheme_compressible_log_solver_info

  !> Validate the restrictions of the opt-in Euler IDP path.
  subroutine validate_idp_setup(this, params, numerics_params, user)
    class(fluid_scheme_compressible_t), intent(inout) :: this
    type(json_file), intent(inout) :: params, numerics_params
    type(user_t), intent(in) :: user
    procedure(user_material_properties_intf), pointer :: dummy_mp_ptr
    character(len=LOG_SIZE) :: message
    logical :: dealias, oifs, cyclic, ale_enabled
    logical :: local_valid, global_valid
    integer :: time_order, ierr
    integer :: e, f, n_facets

    if (.not. this%euler_idp%enabled) return

    if (.not. this%euler_idp%valid(message)) then
       call neko_error('Invalid Euler IDP configuration: ' // trim(message))
    end if
    if (NEKO_BCKND_SX .eq. 1) then
       call neko_error('Euler IDP does not support the SX backend')
    end if

    call json_get_or_default(numerics_params, 'time_order', &
         time_order, 4)
    if (time_order .ne. 1 .and. time_order .ne. 3) then
       call neko_error('Euler IDP requires time_order 1 or 3')
    end if
    call json_get_or_default(numerics_params, 'dealias', &
         dealias, .false.)
    if (dealias) then
       call neko_error('Euler IDP does not support dealiasing')
    end if
    call json_get_or_default(numerics_params, 'oifs', oifs, .false.)
    if (oifs) then
       call neko_error('Euler IDP does not support OIFS')
    end if
    if (this%Xh%t .ne. GLL) then
       call neko_error('Euler IDP requires collocated GLL nodes')
    end if

    cyclic = .false.
    if (params%valid_path('cyclic')) then
       call json_get_or_default(params, 'cyclic', cyclic, .false.)
    end if
    if (cyclic .or. this%c_Xh%cyclic) then
       call neko_error('Euler IDP does not support rotational periodicity')
    end if
    if (params%valid_path('source_terms')) then
       call neko_error('Euler IDP does not support fluid source terms')
    end if

    ale_enabled = .false.
    if (params%valid_path('ale.enabled')) then
       call json_get_or_default(params, 'ale.enabled', &
            ale_enabled, .false.)
    end if
    if (ale_enabled) then
       call neko_error('Euler IDP does not support ALE')
    end if

    dummy_mp_ptr => dummy_user_material_properties
    if (.not. associated(user%material_properties, dummy_mp_ptr)) then
       call neko_error( &
            'Euler IDP does not support variable material properties')
    end if
    if (any(this%mu%x .ne. 0.0_rp) .or. &
         any(this%kappa%x .ne. 0.0_rp)) then
       call neko_error( &
            'Euler IDP requires zero physical viscosity and conductivity')
    end if
    if (.not. ieee_is_finite(this%gamma) .or. this%gamma .le. 1.0_rp .or. &
         this%gamma .gt. 5.0_rp / 3.0_rp) then
       call neko_error('Euler IDP requires finite gamma with 1 < gamma <= 5/3')
    end if
    local_valid = .true.
    if (this%msh%gdim .eq. 2) then
       n_facets = 4
    else if (this%msh%gdim .eq. 3) then
       n_facets = 6
    else
       local_valid = .false.
       n_facets = 0
    end if
    do e = 1, this%msh%nelv
       do f = 1, n_facets
          if (this%msh%facet_neigh(f,e) .eq. 0 .and. &
               .not. fluid_scheme_compressible_is_periodic_facet( &
               this%msh, f, e) .and. &
               this%msh%facet_type(f,e) .ge. 0) local_valid = .false.
       end do
    end do
    call MPI_Allreduce(local_valid, global_valid, 1, MPI_LOGICAL, MPI_LAND, &
         NEKO_COMM, ierr)
    if (.not. global_valid) then
       call neko_error( &
            'Euler IDP requires every exterior facet to be periodic or labeled')
    end if

  end subroutine validate_idp_setup

  !> Return whether a local mesh facet has periodic metadata.
  logical function fluid_scheme_compressible_is_periodic_facet(msh, facet, &
       element) result(is_periodic)
    type(mesh_t), intent(in) :: msh
    integer, intent(in) :: facet, element
    integer :: i

    is_periodic = .false.
    do i = 1, msh%periodic%size
       if (msh%periodic%facet_el(i)%x(1) .eq. facet .and. &
            msh%periodic%facet_el(i)%x(2) .eq. element) then
          is_periodic = .true.
          return
       end if
    end do
  end function fluid_scheme_compressible_is_periodic_facet

end module fluid_scheme_compressible
