! Copyright (c) 2020-2026, The Neko Authors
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
!> Fluid formulations
module fluid_scheme_incompressible
  use fluid_scheme_base, only : fluid_scheme_base_t
  use gather_scatter, only : gs_t, GS_OP_MIN, GS_OP_MAX
  use neko_config, only : NEKO_BCKND_DEVICE
  use checkpoint, only : chkp_t
  use num_types, only : rp, i8, dp
  use fluid_source_term, only : fluid_source_term_t
  use field, only : field_t
  use space, only : GLL, operator(.ne.)
  use dofmap, only : dofmap_t
  use krylov, only : ksp_t, krylov_solver_factory
  use coefs, only : coef_t
  use dirichlet, only : dirichlet_t
  use precon, only : pc_t, precon_factory
  use fluid_stats, only : fluid_stats_t
  use bc, only : bc_t, BC_DIRICHLET
  use bc_list, only : bc_list_t
  use mesh, only : mesh_t
  use math, only : glsum
  use operators, only : cfl, rotate_cyc
  use logger, only : neko_log, LOG_SIZE, LOG_MSG_SIZE, NEKO_LOG_VERBOSE
  use registry, only : neko_registry
  use json_utils, only : json_get, json_get_or_default, json_get_or_lookup, &
       json_get_or_lookup_or_default
  use json_module, only : json_file
  use scratch_registry, only : neko_scratch_registry
  use user_intf, only : user_t, dummy_user_material_properties, &
       user_material_properties_intf
  use utils, only : neko_error
  use field_math, only : field_addcol3, field_copy, field_glmin, field_sub3
  use device, only : glb_cmd_event, DEVICE_TO_HOST
  use material_property, only : material_property_t, MP_CONSTANT, &
       MP_TIME_DEPENDENT, MP_FIELD, material_property_variation_from_name
  use time_state, only : time_state_t
  use spectral_vanishing_viscosity, only : svv_t
  use flow_ic, only : set_flow_ic_user_incompressible
  implicit none
  private

  !> Base type of all fluid formulations
  type, abstract, extends(fluid_scheme_base_t) :: fluid_scheme_incompressible_t
     !> The source term for the momentum equation.
     type(fluid_source_term_t) :: source_term
     class(ksp_t), allocatable :: ksp_vel !< Krylov solver for velocity
     class(ksp_t), allocatable :: ksp_prs !< Krylov solver for pressure
     class(pc_t), allocatable :: pc_vel !< Velocity Preconditioner
     class(pc_t), allocatable :: pc_prs !< Velocity Preconditioner
     integer :: vel_projection_dim !< Size of the projection space for ksp_vel
     integer :: pr_projection_dim !< Size of the projection space for ksp_pr
     integer :: vel_projection_activ_step !< Steps to activate projection for ksp_vel
     integer :: pr_projection_activ_step !< Steps to activate projection for ksp_pr
     logical :: pr_projection_reorthogonalize_basis !< To reorthogonalize proj basis
     logical :: strict_convergence !< Strict convergence for the velocity solver
     logical :: allow_stabilization !< Allow stabilization period
     !> Whether spectral vanishing viscosity is enabled.
     logical :: svv_enabled = .false.
     !> Spectral vanishing viscosity object.
     type(svv_t), allocatable :: svv
     !> Extrapolation velocity fields for LES
     type(field_t), pointer :: u_e => null() !< Extrapolated x-Velocity
     type(field_t), pointer :: v_e => null() !< Extrapolated y-Velocity
     type(field_t), pointer :: w_e => null() !< Extrapolated z-Velocity

     type(fluid_stats_t) :: stats !< Fluid statistics
     logical :: forced_flow_rate = .false. !< Is the flow rate forced?
     logical :: moving_mesh = .false. !< Is ALE (moving mesh) enabled?

     !> The turbulent kinematic viscosity field name
     character(len=:), allocatable :: nut_field_name

     !> The density, with its variation in space and time.
     type(material_property_t) :: rho
     !> The dynamic viscosity, with its variation in space and time.
     type(material_property_t) :: mu
     !> The total dynamic viscosity, including the turbulent viscosity, with
     !! its variation in space and time.
     type(material_property_t) :: mu_tot

     !> Global number of GLL points for the fluid (not unique)
     integer(kind=i8) :: glb_n_points
     !> Global number of GLL points for the fluid (unique)
     integer(kind=i8) :: glb_unique_points
   contains
     !> Constructor for the base type
     procedure, pass(this) :: init_base => fluid_scheme_init_base
     procedure, pass(this) :: scheme_free => fluid_scheme_free
     !> Validate that all components are properly allocated
     procedure, pass(this) :: validate => fluid_scheme_validate
     !> Set the initial condition with the user routine
     procedure, pass(this) :: set_user_initial_condition => &
          fluid_scheme_set_user_initial_condition
     !> Apply pressure boundary conditions
     procedure, pass(this) :: bc_apply_vel => fluid_scheme_bc_apply_vel
     !> Apply velocity boundary conditions
     procedure, pass(this) :: bc_apply_prs => fluid_scheme_bc_apply_prs
     !> Compute the CFL number
     procedure, pass(this) :: compute_cfl => fluid_compute_cfl
     !> Set rho and mu
     procedure, pass(this) :: set_material_properties => &
          fluid_scheme_set_material_properties

     !> Update variable material properties
     procedure, pass(this) :: update_material_properties => &
          fluid_scheme_update_material_properties
     !> Linear solver factory, wraps a KSP constructor
     procedure, nopass :: solver_factory => fluid_scheme_solver_factory
     !> Preconditioner factory
     procedure, pass(this) :: precon_factory_ => fluid_scheme_precon_factory
  end type fluid_scheme_incompressible_t

  public :: fluid_scheme_incompressible_t

contains

  !> Initialize common data for the current scheme
  !! @param msh The mesh.
  !! @param lx The number of GLL points in each direction.
  !! @param params The fluid parameters, i.e. `case.fluid`.
  !! @param numerics_params The numerical parameters, i.e. `case.numerics`.
  !! @param scheme The name of the scheme, used in the log.
  !! @param user Type with user-defined procedures.
  !! @param kspv_init Whether to initialize the velocity solver.
  !! @param output_boundary Whether the boundary condition markers are
  !! written to file, used in the log.
  subroutine fluid_scheme_init_base(this, msh, lx, params, numerics_params, &
       scheme, user, kspv_init, output_boundary)
    implicit none
    class(fluid_scheme_incompressible_t), target, intent(inout) :: this
    type(mesh_t), target, intent(inout) :: msh
    integer, intent(in) :: lx
    type(json_file), target, intent(inout) :: params
    type(json_file), target, intent(inout) :: numerics_params
    character(len=*), intent(in) :: scheme
    type(user_t), target, intent(in) :: user
    logical, intent(in) :: kspv_init
    logical, intent(in) :: output_boundary
    type(dirichlet_t) :: bdry_mask
    character(len=LOG_SIZE) :: log_buf
    character(len=LOG_MSG_SIZE) :: msg
    real(kind=rp), allocatable :: real_vec(:)
    real(kind=rp) :: real_val, kappa, B, z0
    logical :: logical_val, full_stress_formulation
    integer :: integer_val, ierr
    type(json_file) :: wm_json
    character(len=:), allocatable :: string_val1, string_val2
    type(json_file) :: json_subdict, solver_params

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

    !
    ! First section of fluid log
    !

    call neko_log%section('Fluid')
    write(log_buf, '(A, A)') 'Type       : ', trim(scheme)
    call neko_log%message(log_buf)
    msg = 'Name       : ' // trim(this%name)
    call neko_log%message(msg)

    ! Assign velocity fields
    call neko_registry%add_field(this%dm_Xh, 'u')
    call neko_registry%add_field(this%dm_Xh, 'v')
    call neko_registry%add_field(this%dm_Xh, 'w')
    this%u => neko_registry%get_field('u')
    this%v => neko_registry%get_field('v')
    this%w => neko_registry%get_field('w')

    !
    ! Material properties
    !
    call this%set_material_properties(params, user)

    ! Projection spaces
    call json_get_or_lookup_or_default(params, &
         'velocity_solver.projection_space_size', &
         this%vel_projection_dim, 0)
    call json_get_or_lookup_or_default(params, &
         'pressure_solver.projection_space_size', &
         this%pr_projection_dim, 0)
    call json_get_or_lookup_or_default(params, &
         'velocity_solver.projection_hold_steps', &
         this%vel_projection_activ_step, 5)
    call json_get_or_lookup_or_default(params, &
         'pressure_solver.projection_hold_steps', &
         this%pr_projection_activ_step, 5)
    call json_get_or_default(params, &
         'pressure_solver.projection_reorthogonalize_basis', &
         this%pr_projection_reorthogonalize_basis, .false.)

    call json_get_or_default(params, 'freeze', this%freeze, .false.)

    if (params%valid_path("flow_rate_force")) then
       this%forced_flow_rate = .true.
    end if

    call json_get_or_default(params, 'ale.enabled', this%moving_mesh, .false.)


    if (lx .lt. 10) then
       write(log_buf, '(A, I1)') 'Poly order : ', lx-1
    else if (lx .ge. 10) then
       write(log_buf, '(A, I2)') 'Poly order : ', lx-1
    else
       write(log_buf, '(A, I3)') 'Poly order : ', lx-1
    end if
    call neko_log%message(log_buf)
    this%glb_n_points = int(this%msh%glb_nelv, i8)*int(this%Xh%lxyz, i8)
    this%glb_unique_points = int(glsum(this%c_Xh%mult, this%dm_Xh%size()), i8)

    write(log_buf, '(A, I0)') 'GLL points : ', this%glb_n_points
    call neko_log%message(log_buf)
    write(log_buf, '(A, I0)') 'Unique pts.: ', this%glb_unique_points
    call neko_log%message(log_buf)


    call json_get(numerics_params, 'dealias', logical_val)
    write(log_buf, '(A, L1)') 'Dealias    : ', logical_val
    call neko_log%message(log_buf)


    write(log_buf, '(A, L1)') 'Save bdry  : ', output_boundary
    call neko_log%message(log_buf)

    call json_get_or_default(params, "full_stress_formulation", &
         full_stress_formulation, .false.)
    write(log_buf, '(A, L1)') 'Full stress: ', full_stress_formulation
    call neko_log%message(log_buf)

    ! Compressed geometric factors, read by the standard Helmholtz
    ! operators of the fluid, the scalars and the multigrid levels
    call json_get_or_default(numerics_params, &
         'compress_geometric_factors', logical_val, .false.)
    write(log_buf, '(A, L1)') 'Compress G : ', logical_val
    call neko_log%message(log_buf)
    if (logical_val) then
       if (numerics_params%valid_path( &
            'compress_geometric_factors_tolerance')) then
          call json_get_or_lookup(numerics_params, &
               'compress_geometric_factors_tolerance', real_val)
          call this%c_Xh%enable_geo_compression(real_val)
       else
          call this%c_Xh%enable_geo_compression()
       end if
    end if


    !
    ! Setup right-hand side fields.
    !
    allocate(this%f_x)
    allocate(this%f_y)
    allocate(this%f_z)
    call this%f_x%init(this%dm_Xh, fld_name = "fluid_rhs_x")
    call this%f_y%init(this%dm_Xh, fld_name = "fluid_rhs_y")
    call this%f_z%init(this%dm_Xh, fld_name = "fluid_rhs_z")

    ! Initialize velocity solver
    if (kspv_init) then
       call neko_log%section("Velocity solver")
       call json_get(params, 'velocity_solver', solver_params)
       call json_get(params, 'velocity_solver.type', string_val1)
       call json_get(params, 'velocity_solver.preconditioner.type', &
            string_val2)
       call json_get(params, &
            'velocity_solver.preconditioner', json_subdict)
       call json_get_or_lookup(params, &
            'velocity_solver.absolute_tolerance', &
            real_val)

       call neko_log%message('Type       : ('// trim(string_val1) // &
            ', ' // trim(string_val2) // ')')

       write(log_buf, '(A,ES13.6)') 'Abs tol    :', real_val
       call neko_log%message(log_buf)
       call this%solver_factory(this%ksp_vel, this%dm_Xh%size(), &
            solver_params)
       call this%precon_factory_(this%pc_vel, this%ksp_vel, &
            this%c_Xh, this%bcs_vel, &
            string_val2, json_subdict)
       call neko_log%end_section()
    end if

    ! Strict convergence for the velocity solver
    call json_get_or_default(params, 'strict_convergence', &
         this%strict_convergence, .false.)
    ! Allow stabilization period where we do not warn about non-convergence
    call json_get_or_default(params, 'allow_stabilization', &
         this%allow_stabilization, .false.)


    !! Initialize time-lag fields
    call this%ulag%init(this%u, 2)
    call this%vlag%init(this%v, 2)
    call this%wlag%init(this%w, 2)

    call neko_registry%add_field(this%dm_Xh, 'u_e')
    call neko_registry%add_field(this%dm_Xh, 'v_e')
    call neko_registry%add_field(this%dm_Xh, 'w_e')
    this%u_e => neko_registry%get_field('u_e')
    this%v_e => neko_registry%get_field('v_e')
    this%w_e => neko_registry%get_field('w_e')

    ! Initialize the source term
    call neko_log%section('Fluid Source term')
    call this%source_term%init(this%f_x, this%f_y, this%f_z, this%c_Xh, user, &
         this%name)
    call this%source_term%add(params, 'source_terms')
    call neko_log%end_section()

    if (params%valid_path('svv')) then
       call json_get_or_default(params, 'svv.enabled', &
            this%svv_enabled, .false.)
       if (this%svv_enabled) then
          if (.not. kspv_init) then
             call neko_error("SVV is only supported by fluid " // &
                  "schemes with an implicit velocity solve")
          end if
          if (full_stress_formulation) then
             if (trim(string_val1) .ne. 'coupled_cg' .and. &
                  trim(string_val1) .ne. 'fused_coupled_cg') then
                call neko_error("Full-stress SVV requires a " // &
                     "coupled velocity solver (`coupled_cg` or " // &
                     "`fused_coupled_cg`)")
             end if
          end if
          allocate(this%svv)
          call this%svv%init(params, this%c_Xh, this%rho%f)
       end if
    end if

  end subroutine fluid_scheme_init_base

  subroutine fluid_scheme_free(this)
    class(fluid_scheme_incompressible_t), intent(inout) :: this
    class(bc_t), pointer :: bc
    integer :: i


    if (allocated(this%svv)) then
       call this%svv%free()
       deallocate(this%svv)
    end if
    this%svv_enabled = .false.

    call this%Xh%free()

    if (allocated(this%ksp_vel)) then
       call this%ksp_vel%free()
       deallocate(this%ksp_vel)
    end if

    if (allocated(this%ksp_prs)) then
       call this%ksp_prs%free()
       deallocate(this%ksp_prs)
    end if

    if (allocated(this%pc_vel)) then
       call this%pc_vel%free()
       deallocate(this%pc_vel)
    end if

    if (allocated(this%pc_prs)) then
       call this%pc_prs%free()
       deallocate(this%pc_prs)
    end if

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

    call this%source_term%free()

    call this%gs_Xh%free()

    call this%c_Xh%free()

    nullify(this%u)
    nullify(this%v)
    nullify(this%w)
    nullify(this%p)

    nullify(this%u_e)
    nullify(this%v_e)
    nullify(this%w_e)

    call this%ulag%free()
    call this%vlag%free()
    call this%wlag%free()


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
    call this%rho%free()
    call this%mu%free()
    call this%mu_tot%free()

    call this%dm_Xh%free()
    call this%Xh%free()
    nullify(this%msh)

  end subroutine fluid_scheme_free

  !> Validate that all fields, solvers etc necessary for
  !! performing time-stepping are defined
  subroutine fluid_scheme_validate(this)
    class(fluid_scheme_incompressible_t), target, intent(inout) :: this
    ! Variables for retrieving json parameters
    logical :: logical_val

    if ( (.not. associated(this%u)) .or. &
         (.not. associated(this%v)) .or. &
         (.not. associated(this%w)) .or. &
         (.not. associated(this%p))) then
       call neko_error('Fields are not registered')
    end if

    if ( (.not. allocated(this%u%x)) .or. &
         (.not. allocated(this%v%x)) .or. &
         (.not. allocated(this%w%x)) .or. &
         (.not. allocated(this%p%x))) then
       call neko_error('Fields are not allocated')
    end if

    if (this%u%Xh .ne. this%v%Xh .or. &
         this%u%Xh .ne. this%w%Xh) then
       call neko_error('Different function spaces for velocity components')
    end if

    if (this%u%msh%nelv .ne. this%p%msh%nelv) then
       call neko_error('Velocity and pressure defined on different meshes')
    end if

    if (.not. allocated(this%ksp_vel)) then
       call neko_error('No Krylov solver for velocity defined')
    end if

    if (.not. allocated(this%ksp_prs)) then
       call neko_error('No Krylov solver for pressure defined')
    end if

  end subroutine fluid_scheme_validate

  !> Set the initial condition of the velocity and pressure with the user
  !! routine.
  !! @param user Type with user-defined procedures.
  subroutine fluid_scheme_set_user_initial_condition(this, user)
    class(fluid_scheme_incompressible_t), intent(inout) :: this
    type(user_t), intent(in) :: user

    call set_flow_ic_user_incompressible(this%u, this%v, this%w, this%p, &
         this%c_Xh, this%gs_Xh, user%initial_conditions, this%name)

  end subroutine fluid_scheme_set_user_initial_condition

  !> Apply all boundary conditions defined for velocity
  !! Here we perform additional gs operations to take care of
  !! shared points between elements that have different BCs, as done in Nek5000.
  !! @todo Why can't we call the interface here?
  subroutine fluid_scheme_bc_apply_vel(this, time, strong)
    class(fluid_scheme_incompressible_t), intent(inout) :: this
    type(time_state_t), intent(in) :: time
    logical, intent(in) :: strong
    integer :: i
    class(bc_t), pointer :: b

    call this%bcs_vel%apply_vector(&
         this%u%x, this%v%x, this%w%x, this%dm_Xh%size(), time, strong)

    call rotate_cyc(this%u, this%v, this%w, 1, this%c_Xh)
    call this%gs_Xh%op(this%u%x, this%v%x, this%w%x, this%dm_Xh%size(), &
         GS_OP_MIN, glb_cmd_event)
    call rotate_cyc(this%u, this%v, this%w, 0, this%c_Xh)

    ! Double pass for Dirichlet bcs only.
    b => null()
    do i = 1, this%bcs_vel%size()
       b => this%bcs_vel%get(i)
       if (b%bc_type .eq. BC_DIRICHLET) then
          call b%apply_vector_generic(this%u, this%v, this%w,time, strong)
       end if
    end do

    call rotate_cyc(this%u, this%v, this%w, 1, this%c_Xh)
    call this%gs_Xh%op(this%u%x, this%v%x, this%w%x, this%dm_Xh%size(), &
         GS_OP_MAX, glb_cmd_event)
    call rotate_cyc(this%u, this%v, this%w, 0, this%c_Xh)

    do i = 1, this%bcs_vel%size()
       b => this%bcs_vel%get(i)
       b%updated = .false.
    end do
    nullify(b)

  end subroutine fluid_scheme_bc_apply_vel

  !> Apply all boundary conditions defined for pressure
  !! @todo Why can't we call the interface here?
  subroutine fluid_scheme_bc_apply_prs(this, time)
    class(fluid_scheme_incompressible_t), intent(inout) :: this
    type(time_state_t), intent(in) :: time

    integer :: i
    class(bc_t), pointer :: b
    b => null()

    call this%bcs_prs%apply(this%p, time)
    call this%gs_Xh%op(this%p, GS_OP_MIN, glb_cmd_event)

    call this%bcs_prs%apply(this%p, time)
    call this%gs_Xh%op(this%p, GS_OP_MAX, glb_cmd_event)

    do i = 1, this%bcs_prs%size()
       b => this%bcs_prs%get(i)
       b%updated = .false.
    end do
    nullify(b)

  end subroutine fluid_scheme_bc_apply_prs

  !> Initialize a linear solver from its JSON solver block
  !! @note Currently only supporting Krylov solvers
  subroutine fluid_scheme_solver_factory(ksp, n, params)
    class(ksp_t), allocatable, target, intent(inout) :: ksp
    integer, intent(in), value :: n
    type(json_file), intent(inout) :: params

    call krylov_solver_factory(ksp, n, params)

  end subroutine fluid_scheme_solver_factory

  !> Initialize a Krylov preconditioner
  subroutine fluid_scheme_precon_factory(this, pc, ksp, coef, bclst, &
       pctype, json)
    class(fluid_scheme_incompressible_t), intent(inout) :: this
    class(pc_t), allocatable, target, intent(inout) :: pc
    class(ksp_t), target, intent(inout) :: ksp
    type(coef_t), target, intent(in) :: coef
    type(bc_list_t), target, intent(inout) :: bclst
    character(len=*) :: pctype
    type(json_file), intent(inout) :: json

    call precon_factory(pc, pctype, coef, bclst, json)

    call ksp%set_pc(pc)

  end subroutine fluid_scheme_precon_factory

  !> Compute CFL.
  function fluid_compute_cfl(this, dt) result(c)
    class(fluid_scheme_incompressible_t), intent(in) :: this
    real(kind=dp), intent(in) :: dt
    real(kind=dp) :: c
    type(field_t), pointer :: u_rel, v_rel, w_rel
    integer :: tmp_indices(3)

    if (.not. this%moving_mesh) then
       c = cfl(dt, this%u, this%v, this%w, &
            this%Xh, this%c_Xh, this%msh%nelv, this%msh%gdim)
    else
       ! With a moving mesh, CFL is based
       ! on the velocity relative to the mesh, as done in Nek5000.
       call neko_scratch_registry%request_field(u_rel, tmp_indices(1), .false.)
       call neko_scratch_registry%request_field(v_rel, tmp_indices(2), .false.)
       call neko_scratch_registry%request_field(w_rel, tmp_indices(3), .false.)
       call field_sub3(u_rel, this%u, neko_registry%get_field('wm_x'))
       call field_sub3(v_rel, this%v, neko_registry%get_field('wm_y'))
       call field_sub3(w_rel, this%w, neko_registry%get_field('wm_z'))
       c = cfl(dt, u_rel, v_rel, w_rel, &
            this%Xh, this%c_Xh, this%msh%nelv, this%msh%gdim)
       call neko_scratch_registry%relinquish_field(tmp_indices)
    end if

  end function fluid_compute_cfl


  !> Update the material properties that vary in time.
  !! @details The user routine is only called when the properties are not
  !! constant. The values of time-dependent properties are then taken from the
  !! first point of their fields. The total viscosity is the viscosity plus,
  !! if `nut_field` is set, the turbulent contribution.
  !! @param time The time state.
  subroutine fluid_scheme_update_material_properties(this, time)
    class(fluid_scheme_incompressible_t), intent(inout) :: this
    type(time_state_t), intent(in) :: time
    type(field_t), pointer :: nut

    ! The density and the viscosity have the same variation
    if (.not. this%rho%is_constant()) then
       call this%user_material_properties(this%name, &
            this%material_properties, time)

       if (this%rho%is_uniform()) then
          call this%rho%value_from_field()
          call this%mu%value_from_field()
       end if
    end if

    select case (this%mu_tot%variation)
    case (MP_FIELD)
       call field_copy(this%mu_tot%f, this%mu%f)
       if (len_trim(this%nut_field_name) .gt. 0) then
          nut => neko_registry%get_field(this%nut_field_name)
          call field_addcol3(this%mu_tot%f, nut, this%rho%f)
       end if
    case (MP_TIME_DEPENDENT)
       call this%mu_tot%set_value(this%mu%value)
    end select

  end subroutine fluid_scheme_update_material_properties

  !> Sets rho and mu
  !! @param params The case paramter file.
  !! @param user The user interface.
  subroutine fluid_scheme_set_material_properties(this, params, user)
    class(fluid_scheme_incompressible_t), target, intent(inout) :: this
    type(json_file), intent(inout) :: params
    type(user_t), target, intent(in) :: user
    character(len=LOG_SIZE) :: log_buf
    ! A local pointer that is needed to make Intel happy
    procedure(user_material_properties_intf), pointer :: dummy_mp_ptr
    logical :: nondimensional
    real(kind=rp) :: dummy_lambda, dummy_cp
    real(kind=rp) :: const_mu, const_rho
    type(time_state_t) :: dummy_time_state
    character(len=:), allocatable :: variation_name
    integer :: variation
    type(field_t), pointer :: rho, mu, mu_tot


    dummy_mp_ptr => dummy_user_material_properties

    call neko_registry%add_field(this%dm_Xh, this%name // "_mu")
    call neko_registry%add_field(this%dm_Xh, this%name // "_mu_tot")
    call neko_registry%add_field(this%dm_Xh, this%name // "_rho")
    mu => neko_registry%get_field(this%name // "_mu")
    mu_tot => neko_registry%get_field(this%name // "_mu_tot")
    rho => neko_registry%get_field(this%name // "_rho")

    ! How the properties vary. This is the same for both, since they are set
    ! together by the user routine.
    call json_get_or_default(params, 'material_properties_variation', &
         variation_name, 'constant')
    variation = material_property_variation_from_name(variation_name)

    if (associated(user%material_properties, dummy_mp_ptr) .and. &
         variation .ne. MP_CONSTANT) then
       call neko_error("Material properties that are not constant must be " // &
            "set by the material_properties routine in the user file.")
    end if

    call this%rho%init(rho, variation)
    call this%mu%init(mu, variation)

    ! The turbulent viscosity makes the total viscosity vary in space
    if (params%valid_path('nut_field')) then
       call json_get(params, 'nut_field', this%nut_field_name)
    else
       this%nut_field_name = ""
    end if

    if (len_trim(this%nut_field_name) .gt. 0) then
       call this%mu_tot%init(mu_tot, MP_FIELD)
    else
       call this%mu_tot%init(mu_tot, variation)
    end if

    call this%material_properties%init(2)
    call this%material_properties%assign(1, rho)
    call this%material_properties%assign(2, mu)

    if (.not. associated(user%material_properties, dummy_mp_ptr)) then

       call neko_log%warning('All material properties (rho and mu) ' // &
            'must be set in the user routine.')
       call neko_log%warning('Values given in the case file are not used.')
       this%user_material_properties => user%material_properties

       call user%material_properties(this%name, this%material_properties, &
            dummy_time_state)

    else
       this%user_material_properties => dummy_user_material_properties
       ! Incorrect user input
       if (params%valid_path('Re') .and. &
            (params%valid_path('mu') .or. &
            params%valid_path('rho'))) then
          call neko_error("To set the material properties for the fluid, " // &
               "either provide Re OR mu and rho in the case file.")

       else if (params%valid_path('Re')) then
          ! Non-dimensional case
          write(log_buf, '(A)') 'Non-dimensional fluid material properties &
          & input.'
          call neko_log%message(log_buf, lvl = NEKO_LOG_VERBOSE)
          write(log_buf, '(A)') 'Density will be set to 1, dynamic viscosity to&
          & 1/Re.'
          call neko_log%message(log_buf, lvl = NEKO_LOG_VERBOSE)

          ! Read Re into mu for further manipulation.
          call json_get_or_lookup(params, 'Re', const_mu)
          write(log_buf, '(A)') 'Read non-dimensional material properties'
          call neko_log%message(log_buf)
          write(log_buf, '(A,ES13.6)') 'Re         :', const_mu
          call neko_log%message(log_buf)

          ! Set rho to 1 since the setup is non-dimensional.
          const_rho = 1.0_rp
          ! Invert the Re to get viscosity.
          const_mu = 1.0_rp/const_mu
       else
          ! Dimensional case
          call json_get_or_lookup(params, 'mu', const_mu)
          call json_get_or_lookup(params, 'rho', const_rho)
       end if
    end if

    if (associated(user%material_properties, dummy_mp_ptr)) then
       ! Fill mu and rho field with the physical value
       call this%rho%set_value(const_rho)
       call this%mu%set_value(const_mu)

       write(log_buf, '(A,ES13.6)') 'rho        :', const_rho
       call neko_log%message(log_buf)
       write(log_buf, '(A,ES13.6)') 'mu         :', const_mu
       call neko_log%message(log_buf)
    else
       ! The user routine has filled the fields. Take the values of the
       ! properties declared uniform from them, checking that they are.
       if (this%rho%is_uniform()) then
          call this%rho%value_from_field(check = .true., name = 'rho')
          write(log_buf, '(A,ES13.6)') 'rho        :', this%rho%value
          call neko_log%message(log_buf)
       end if
       if (this%mu%is_uniform()) then
          call this%mu%value_from_field(check = .true., name = 'mu')
          write(log_buf, '(A,ES13.6)') 'mu         :', this%mu%value
          call neko_log%message(log_buf)
       end if
    end if

    ! Also catches a user routine that does not set the density
    if (.not. field_glmin(this%rho%f) .gt. 0.0_rp) then
       call neko_error("The density must be positive everywhere. If the " // &
            "material properties are set in the user file, make sure that " // &
            "the routine sets rho.")
    end if

    write(log_buf, '(A,A)') 'Variation  : ', variation_name
    call neko_log%message(log_buf)
    if (.not. associated(user%material_properties, dummy_mp_ptr) .and. &
         variation .eq. MP_CONSTANT) then
       call neko_log%message('The material properties are constant, so ' // &
            'the fluid only uses the user routine at initialization.')
    end if
    if (allocated(variation_name)) deallocate(variation_name)

    ! Copy over material property to the total one
    if (this%mu_tot%is_uniform()) then
       call this%mu_tot%set_value(this%mu%value)
    else
       call field_copy(this%mu_tot%f, this%mu%f)
    end if

    ! The solver only uses the values on the device. Fill the host values here,
    ! since user code may read them, but do not keep them up to date.
    if (NEKO_BCKND_DEVICE .eq. 1) then
       call this%rho%f%copy_from(DEVICE_TO_HOST, sync = .false.)
       call this%mu%f%copy_from(DEVICE_TO_HOST, sync = .false.)
       call this%mu_tot%f%copy_from(DEVICE_TO_HOST, sync = .true.)
    end if
  end subroutine fluid_scheme_set_material_properties

end module fluid_scheme_incompressible
