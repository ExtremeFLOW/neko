! Copyright (c) 2022-2026, The Neko Authors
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
!> Modular version of the Classic Nek5000 Pn/Pn formulation for fluids
module fluid_pnpn
  use coefs, only : coef_t
  use registry, only : neko_registry
  use logger, only : neko_log, LOG_SIZE
  use num_types, only : rp, dp
  use krylov, only : ksp_monitor_t
  use pnpn_residual, only : pnpn_prs_res_t, pnpn_vel_res_t, &
       pnpn_prs_res_factory, pnpn_vel_res_factory, &
       pnpn_prs_res_stress_factory, pnpn_vel_res_stress_factory
  use rhs_maker, only : rhs_maker_sumab_t, rhs_maker_bdf_t, rhs_maker_ext_t, &
       rhs_maker_oifs_t, rhs_maker_sumab_fctry, rhs_maker_bdf_fctry, &
       rhs_maker_ext_fctry, rhs_maker_oifs_fctry
  use fluid_volflow, only : fluid_volflow_t
  use fluid_scheme_incompressible, only : fluid_scheme_incompressible_t
  use scratch_registry, only : neko_scratch_registry
  use device_mathops, only : device_opcolv, device_opadd2cm
  use fluid_aux, only : fluid_step_info
  use projection, only : projection_t
  use projection_vel, only : projection_vel_t
  use device, only : device_memcpy, HOST_TO_DEVICE, glb_cmd_event
  use advection, only : advection_t, advection_factory
  use adv_oifs, only : adv_oifs_t
  use profiler, only : profiler_start_region, profiler_end_region
  use json_module, only : json_file, json_core, json_value
  use json_utils, only : json_get, json_get_or_default, json_extract_item, &
       json_get_or_lookup, json_get_or_lookup_or_default
  use ax_product, only : ax_t, ax_helm_allocator
  use ax_helm_svv, only : ax_helm_svv_t
  use ax_helm_svv_full, only : ax_helm_svv_full_t
  use field, only : field_t
  use dirichlet, only : dirichlet_t
  use shear_stress, only : shear_stress_t
  use wall_model_bc, only : wall_model_bc_t
  use facet_normal, only : facet_normal_t
  use non_normal_aligned, only : non_normal_aligned_t
  use non_normal, only : non_normal_t
  use symmetry_aligned, only : symmetry_aligned_t
  use symmetry, only : symmetry_t
  use checkpoint, only : chkp_t
  use checkpoint_payload, only : checkpoint_payload_t
  use mesh, only : mesh_t
  use user_intf, only : user_t
  use time_step_controller, only : time_step_controller_t
  use gs_ops, only : GS_OP_ADD
  use neko_config, only : NEKO_BCKND_DEVICE
  use mathops, only : opadd2cm, opcolv
  use math, only : rzero
  use zero_dirichlet, only : zero_dirichlet_t
  use utils, only : neko_error, neko_warning, neko_type_error, &
       NEKO_TYPENAME_LEN
  use field_math, only : field_add2, field_copy, field_rzero
  use field_mathops, only : field_opcolv, field_opadd2col
  use bc, only : bc_t, BC_DIRICHLET
  use mixed_bc, only : mixed_bc_t
  use scalar_bc_projector, only : scalar_bc_projector_t
  use vector_bc_projector, only : vector_bc_projector_t, &
       segregated_vector_bc_projector_t, coupled_vector_bc_projector_t
  use file, only : file_t
  use operators, only : ortho, rotate_cyc
  use opr_device, only : device_ortho
  use time_state, only : time_state_t
  use comm, only : NEKO_COMM
  use ale_manager, only : ale_manager_t
  use field_series, only : field_series_t
  use mpi_f08, only : MPI_Allreduce, MPI_IN_PLACE, MPI_MAX, MPI_LOR, &
       MPI_INTEGER, MPI_LOGICAL
  implicit none
  private



  type, public, extends(fluid_scheme_incompressible_t) :: fluid_pnpn_t

     !> Number of schwarz-like iterations to perform each time step.
     !! Set to 0 for no iterations.
     integer :: schwarz_iterations = 0

     !> The right-hand sides in the linear solves.
     type(field_t) :: p_res, u_res, v_res, w_res

     !> The unknowns in the linear solves, i.e. the solution increments with
     !! respect to the previous time-step.
     type(field_t) :: dp, du, dv, dw

     !> ALE Manager
     type(ale_manager_t) :: ale

     ! ! Implicit operators, i.e. the left-hand-side of the Helmholz problem.
     !

     ! Coupled Helmholz operator for velocity
     class(ax_t), allocatable :: Ax_vel
     ! Helmholz operator for pressure
     class(ax_t), allocatable :: Ax_prs

     !
     ! Projections for solver speed-up
     !

     !> Pressure projection
     type(projection_t) :: proj_prs
     type(projection_vel_t) :: proj_vel

     !
     ! Special Karniadakis scheme boundary conditions in the pressure equation
     !

     !> Surface term in pressure rhs. Masks all strong velocity bcs.
     type(facet_normal_t) :: bc_prs_surface

     !> Surface term in pressure rhs. Masks symmetry bcs.
     type(facet_normal_t) :: bc_sym_surface

     !> Boundary conditions projector for velocity constraints.
     class(vector_bc_projector_t), allocatable :: bcs_vel_projector
     !> Boundary conditions projector for pressure constraints.
     type(scalar_bc_projector_t) :: bcs_prs_projector


     ! Checker for wether we have a strong pressure bc. If not, the pressure
     ! is demeaned at every time step.
     logical :: prs_dirichlet = .false.


     ! The advection operator.
     class(advection_t), allocatable :: adv

     ! Time OIFS interpolation scheme for advection.
     logical :: oifs

     ! Time variables
     type(field_t) :: abx1, aby1, abz1
     type(field_t) :: abx2, aby2, abz2

     ! Advection terms for the oifs method
     type(field_t) :: advx, advy, advz

     !> Pressure residual equation for computing `p_res`.
     class(pnpn_prs_res_t), allocatable :: prs_res

     !> Velocity residual equation for computing `u_res`, `v_res`, `w_res`.
     class(pnpn_vel_res_t), allocatable :: vel_res

     !> Summation of AB/BDF contributions
     class(rhs_maker_sumab_t), allocatable :: sumab

     !> Contributions to kth order extrapolation scheme
     class(rhs_maker_ext_t), allocatable :: makeabf

     !> Contributions to F from lagged BD terms
     class(rhs_maker_bdf_t), allocatable :: makebdf

     !> Contributions to the RHS from the OIFS method
     class(rhs_maker_oifs_t), allocatable :: makeoifs

     !> Adjust flow volume
     type(fluid_volflow_t) :: vol_flow

     !> Whether to use the full formulation of the viscous stress term
     logical :: full_stress_formulation = .false.

     !> Whether the material properties have been evaluated at the time of the
     !! current solution. Not the case before the first step, also after a
     !! restart.
     logical :: material_properties_current = .false.

   contains
     !> Constructor.
     procedure, pass(this) :: init => fluid_pnpn_init
     !> Destructor.
     procedure, pass(this) :: free => fluid_pnpn_free
     !> Perform a single time-step of the scheme.
     procedure, pass(this) :: step => fluid_pnpn_step
     !> Assemble the explicit part of the right-hand side.
     procedure, pass(this) :: assemble_rhs => fluid_pnpn_assemble_rhs
     !> Recompute geometry-dependent quantities after the mesh has moved.
     procedure, pass(this) :: recompute_metrics => &
          fluid_pnpn_recompute_metrics
     !> Shift the velocity history by one time step.
     procedure, pass(this) :: update_velocity_lags => &
          fluid_pnpn_update_velocity_lags
     !> Solve for the pressure and velocity.
     procedure, pass(this) :: solve => fluid_pnpn_solve
     !> Restart from a previous solution.
     procedure, pass(this) :: restart => fluid_pnpn_restart
     !> Set the initial condition, the lagged velocity fields and the ALE
     !! mesh velocity.
     procedure, pass(this) :: set_initial_condition => &
          fluid_pnpn_set_initial_condition
     !> Set up boundary conditions.
     procedure, pass(this) :: setup_bcs => fluid_pnpn_setup_bcs
     !> Write a field with boundary condition specifications.
     procedure, pass(this) :: write_boundary_conditions => &
          fluid_pnpn_write_boundary_conditions
  end type fluid_pnpn_t

  interface
     !> Split a boundary condition entry of the case file into a velocity
     !! part and a pressure part.
     !! @param[inout] json The boundary condition entry.
     !! @param[inout] velocity_json The velocity part, valid if `has_velocity`.
     !! @param[inout] pressure_json The pressure part, valid if `has_pressure`.
     !! @param[out] has_velocity Whether the entry defines a velocity condition.
     !! @param[out] has_pressure Whether the entry defines a pressure condition.
     module subroutine fluid_pnpn_bc_split(json, velocity_json, &
          pressure_json, has_velocity, has_pressure)
       type(json_file), intent(inout) :: json
       type(json_file), intent(inout) :: velocity_json
       type(json_file), intent(inout) :: pressure_json
       logical, intent(out) :: has_velocity
       logical, intent(out) :: has_pressure
     end subroutine fluid_pnpn_bc_split
  end interface

  interface
     !> Boundary condition factory for pressure.
     !! @details Will mark a mesh zone for the bc and finalize.
     !! @param[inout] object The object to be allocated.
     !! @param[in] scheme The `fluid_pnpn` scheme.
     !! @param[inout] json The pressure part of the boundary condition entry.
     !! @param[in] coef SEM coefficients.
     !! @param[in] user The user interface.
     module subroutine pressure_bc_factory(object, scheme, json, coef, user)
       class(bc_t), pointer, intent(inout) :: object
       type(fluid_pnpn_t), intent(in) :: scheme
       type(json_file), intent(inout) :: json
       type(coef_t), target, intent(in) :: coef
       type(user_t), target, intent(in) :: user
     end subroutine pressure_bc_factory
  end interface

  interface
     !> Boundary condition factory for velocity
     !! @details Will mark a mesh zone for the bc and finalize.
     !! @param[inout] object The object to be allocated.
     !! @param[in] scheme The `fluid_pnpn` scheme.
     !! @param[inout] json The velocity part of the boundary condition entry.
     !! @param[in] coef SEM coefficients.
     !! @param[in] user The user interface.
     module subroutine velocity_bc_factory(object, scheme, json, coef, user)
       class(bc_t), pointer, intent(inout) :: object
       type(fluid_pnpn_t), intent(in) :: scheme
       type(json_file), intent(inout) :: json
       type(coef_t), target, intent(in) :: coef
       type(user_t), target, intent(in) :: user
     end subroutine velocity_bc_factory
  end interface

  interface
     !> Velocity boundary condition allocator.
     !! @param[inout] object The object to be allocated.
     !! @param[in] type_name The name of the boundary condition type.
     !! @param[in] full_stress_formulation Whether the scheme uses the full
     !! viscous stress formulation.
     module subroutine fluid_pnpn_velocity_bc_allocator(object, type_name, &
          full_stress_formulation)
       class(bc_t), pointer, intent(inout) :: object
       character(len=*), intent(in) :: type_name
       logical, intent(in) :: full_stress_formulation
     end subroutine fluid_pnpn_velocity_bc_allocator
  end interface

  interface
     !> Pressure boundary condition allocator.
     !! @param[inout] object The object to be allocated.
     !! @param[in] type_name The name of the boundary condition type.
     module subroutine fluid_pnpn_pressure_bc_allocator(object, type_name)
       class(bc_t), pointer, intent(inout) :: object
       character(len=*), intent(in) :: type_name
     end subroutine fluid_pnpn_pressure_bc_allocator
  end interface

  !
  ! Machinery for injecting user-defined types
  !

  !> Interface for a fluid Pn/Pn boundary condition allocator.
  !! Implemented in user modules, it should allocate `obj` to the custom user
  !! type.
  abstract interface
     subroutine fluid_pnpn_bc_allocate(obj)
       import bc_t
       class(bc_t), pointer, intent(inout) :: obj
     end subroutine fluid_pnpn_bc_allocate
  end interface

  interface
     !> Called in user modules to add an allocator for custom velocity
     !! boundary condition types.
     !! @param[in] type_name The name of the boundary condition type.
     !! @param[in] allocator The allocator for the custom user type.
     module subroutine register_fluid_pnpn_velocity_bc(type_name, allocator)
       character(len=*), intent(in) :: type_name
       procedure(fluid_pnpn_bc_allocate), pointer, intent(in) :: allocator
     end subroutine register_fluid_pnpn_velocity_bc
  end interface

  interface
     !> Called in user modules to add an allocator for custom pressure
     !! boundary condition types.
     !! @param[in] type_name The name of the boundary condition type.
     !! @param[in] allocator The allocator for the custom user type.
     module subroutine register_fluid_pnpn_pressure_bc(type_name, allocator)
       character(len=*), intent(in) :: type_name
       procedure(fluid_pnpn_bc_allocate), pointer, intent(in) :: allocator
     end subroutine register_fluid_pnpn_pressure_bc
  end interface

  !> A name-allocator pair for user-defined fluid Pn/Pn boundary conditions.
  type fluid_pnpn_bc_allocator_entry
     character(len=NEKO_TYPENAME_LEN) :: type_name
     procedure(fluid_pnpn_bc_allocate), pointer, nopass :: allocator => null()
  end type fluid_pnpn_bc_allocator_entry

  !> Registry of user-defined velocity boundary condition allocators.
  type(fluid_pnpn_bc_allocator_entry), allocatable, private :: &
       fluid_pnpn_velocity_bc_registry(:)

  !> The size of `fluid_pnpn_velocity_bc_registry`.
  integer, private :: fluid_pnpn_velocity_bc_registry_size = 0

  !> Registry of user-defined pressure boundary condition allocators.
  type(fluid_pnpn_bc_allocator_entry), allocatable, private :: &
       fluid_pnpn_pressure_bc_registry(:)

  !> The size of `fluid_pnpn_pressure_bc_registry`.
  integer, private :: fluid_pnpn_pressure_bc_registry_size = 0

  public :: fluid_pnpn_bc_split, fluid_pnpn_bc_allocate, &
       fluid_pnpn_velocity_bc_allocator, fluid_pnpn_pressure_bc_allocator, &
       register_fluid_pnpn_velocity_bc, register_fluid_pnpn_pressure_bc

contains

  !> Initialize the Pn/Pn fluid scheme
  !! @param msh The mesh.
  !! @param lx The number of GLL points in each direction.
  !! @param params The fluid parameters, i.e. `case.fluid`.
  !! @param numerics_params The numerical parameters, i.e. `case.numerics`.
  !! @param user Type with user-defined procedures.
  !! @param chkp Checkpoint for restarts.
  !! @param output_boundary Whether to write the boundary condition markers
  !! to file.
  subroutine fluid_pnpn_init(this, msh, lx, params, numerics_params, user, &
       chkp, output_boundary)
    class(fluid_pnpn_t), target, intent(inout) :: this
    type(mesh_t), target, intent(inout) :: msh
    integer, intent(in) :: lx
    type(json_file), target, intent(inout) :: params
    type(json_file), target, intent(inout) :: numerics_params
    type(user_t), target, intent(in) :: user
    type(chkp_t), target, intent(inout) :: chkp
    logical, intent(in) :: output_boundary
    character(len=15), parameter :: scheme = 'Modular (Pn/Pn)'
    integer :: i
    class(bc_t), pointer :: bc_i, vel_bc
    real(kind=rp) :: abs_tol
    character(len=LOG_SIZE) :: log_buf
    integer :: ierr, integer_val
    character(len=:), allocatable :: solver_type, precon_type
    logical :: advection
    type(json_file) :: precon_params, solver_params
    type(checkpoint_payload_t), pointer :: payload
    real(kind=dp), pointer :: tlag(:), dtlag(:)

    call this%free()

    ! Initialize base class
    call this%init_base(msh, lx, params, numerics_params, scheme, user, &
         .true., output_boundary)

    ! Add pressure field to the registry. For this scheme it is in the same
    ! Xh as the velocity
    call neko_registry%add_field(this%dm_Xh, 'p')
    this%p => neko_registry%get_field('p')

    !
    ! Select governing equations via associated residual and Ax types
    !

    call json_get_or_lookup(numerics_params, 'time_order', integer_val)
    allocate(this%ext_bdf)
    call this%ext_bdf%init(integer_val)

    call json_get_or_default(params, "full_stress_formulation", &
         this%full_stress_formulation, .false.)

    call json_get_or_default(params, "cyclic", this%c_Xh%cyclic, &
         .false.)
    call this%c_Xh%generate_cyclic_bc()

    ! Setup backend dependent Ax routines for the velocity
    call fluid_pnpn_ax_vel_factory(this)

    if (this%full_stress_formulation) then
       ! Setup backend dependent prs residual routines
       call pnpn_prs_res_stress_factory(this%prs_res)

       ! Setup backend dependent vel residual routines
       call pnpn_vel_res_stress_factory(this%vel_res)

       ! Allocate coupled projector for velocity boundary conditions
       allocate(coupled_vector_bc_projector_t :: this%bcs_vel_projector)
    else
       ! Setup backend dependent prs residual routines
       call pnpn_prs_res_factory(this%prs_res)

       ! Setup backend dependent vel residual routines
       call pnpn_vel_res_factory(this%vel_res)

       ! Allocate segregated projector for velocity boundary conditions
       allocate(segregated_vector_bc_projector_t :: this%bcs_vel_projector)
    end if

    ! Initialize the velocity bc projector
    call this%bcs_vel_projector%init(this%c_Xh)

    ! The residuals of the standard formulation take the material properties
    ! as single values.
    if (.not. this%full_stress_formulation) then
       if (.not. this%rho%is_uniform()) then
          call neko_error("A density that varies in space requires " // &
               "full_stress_formulation to be true.")
       end if
       if (.not. this%mu_tot%is_uniform()) then
          call neko_error("A viscosity that varies in space, e.g. because " // &
               "nut_field is set, requires full_stress_formulation to be " // &
               "true.")
       end if
    end if

    ! Setup Ax for the pressure
    if (this%c_Xh%geo_compression) then
       call ax_helm_allocator(this%Ax_prs, type_name = "standard_compr")
    else
       call ax_helm_allocator(this%Ax_prs, type_name = "standard")
    end if


    ! Setup backend dependent summation of AB/BDF
    call rhs_maker_sumab_fctry(this%sumab)

    ! Setup backend dependent summation of extrapolation scheme
    call rhs_maker_ext_fctry(this%makeabf)

    ! Setup backend depenent contributions to F from lagged BD terms
    call rhs_maker_bdf_fctry(this%makebdf)

    ! Setup backend dependent summations of the OIFS method
    call rhs_maker_oifs_fctry(this%makeoifs)

    ! Initialize variables specific to this plan
    associate(Xh_lx => this%Xh%lx, Xh_ly => this%Xh%ly, Xh_lz => this%Xh%lz, &
         dm_Xh => this%dm_Xh, nelv => this%msh%nelv)

      call this%p_res%init(dm_Xh, "p_res")
      call this%u_res%init(dm_Xh, "u_res")
      call this%v_res%init(dm_Xh, "v_res")
      call this%w_res%init(dm_Xh, "w_res")
      call this%abx1%init(dm_Xh, "abx1")
      call this%aby1%init(dm_Xh, "aby1")
      call this%abz1%init(dm_Xh, "abz1")
      call this%abx2%init(dm_Xh, "abx2")
      call this%aby2%init(dm_Xh, "aby2")
      call this%abz2%init(dm_Xh, "abz2")
      call this%advx%init(dm_Xh, "advx")
      call this%advy%init(dm_Xh, "advy")
      call this%advz%init(dm_Xh, "advz")
    end associate

    call this%du%init(this%dm_Xh, 'du')
    call this%dv%init(this%dm_Xh, 'dv')
    call this%dw%init(this%dm_Xh, 'dw')
    call this%dp%init(this%dm_Xh, 'dp')
    ! Initialize ALE
    call this%ale%init(this%c_Xh, params, numerics_params, user, chkp)

    call neko_log%section("Fluid boundary conditions")
    ! Set up boundary conditions
    call this%setup_bcs(user, params)

    ! Check if we need to output boundaries
    if (output_boundary) call this%write_boundary_conditions()
    call neko_log%end_section()

    call this%proj_prs%init(this%dm_Xh%size(), this%pr_projection_dim, &
         this%pr_projection_activ_step, &
         this%pr_projection_reorthogonalize_basis)

    call this%proj_vel%init(this%dm_Xh%size(), this%vel_projection_dim, &
         this%vel_projection_activ_step)



    ! Determine the time-interpolation scheme
    call json_get_or_default(numerics_params, 'oifs', this%oifs, .false.)
    if (params%valid_path('flow_rate_force')) then
       call this%vol_flow%init(this%dm_Xh, params)
       if (.not. this%rho%is_uniform() .or. &
            .not. this%mu_tot%is_uniform()) then
          call neko_warning("The flow rate is forced with material " // &
               "properties that vary in space. The base flow used to " // &
               "adjust the flow rate is only recomputed when the time " // &
               "step changes, not when the properties do.")
       end if
    end if

    ! Setup pressure solver
    call neko_log%section("Pressure solver")

    call json_get(params, 'pressure_solver', solver_params)
    call json_get(params, 'pressure_solver.type', solver_type)
    call json_get(params, 'pressure_solver.preconditioner.type', &
         precon_type)
    call json_get(params, &
         'pressure_solver.preconditioner', precon_params)
    call json_get_or_lookup(params, &
         'pressure_solver.absolute_tolerance', &
         abs_tol)
    call neko_log%message('Type       : ('// trim(solver_type) // &
         ', ' // trim(precon_type) // ')')
    write(log_buf, '(A,ES13.6)') 'Abs tol    :', abs_tol
    call neko_log%message(log_buf)

    call this%solver_factory(this%ksp_prs, this%dm_Xh%size(), solver_params)
    call this%precon_factory_(this%pc_prs, this%ksp_prs, &
         this%c_Xh, this%bcs_prs, &
         precon_type, precon_params)
    call neko_log%end_section()

    ! Initialize the advection factory
    call json_get_or_default(params, 'advection', advection, .true.)
    ! OIFS integrates the advection term. With advection disabled, fall back to
    ! the standard BDF history assembly.
    this%oifs = this%oifs .and. advection
    call chkp%get_time_history(tlag, dtlag)
    call advection_factory(this%adv, numerics_params, this%c_Xh, &
         this%ulag, this%vlag, this%wlag, &
         dtlag, tlag, this%ext_bdf, &
         .not. advection)
    ! Should be in init_base maybe?
    this%chkp => chkp
    ! Register the scheme state for checkpointing.
    payload => this%chkp%add_payload("fluid")
    call payload%add_field(this%u)
    call payload%add_field(this%v)
    call payload%add_field(this%w)
    call payload%add_field(this%p)
    call payload%add_field(this%abx1)
    call payload%add_field(this%abx2)
    call payload%add_field(this%aby1)
    call payload%add_field(this%aby2)
    call payload%add_field(this%abz1)
    call payload%add_field(this%abz2)
    call payload%add_series(this%ulag)
    call payload%add_series(this%vlag)
    call payload%add_series(this%wlag)

    !> Set the number of schwarz iterations to perform each time step.
    call json_get_or_default(params, 'schwarz_iterations', &
         this%schwarz_iterations, 0)

    call neko_log%end_section()

    nullify(bc_i, vel_bc)

  end subroutine fluid_pnpn_init

  !> Allocate and configure the Helmholtz matrix-vector product for the
  !! velocity, `this%Ax_vel`.
  subroutine fluid_pnpn_ax_vel_factory(this)
    class(fluid_pnpn_t), target, intent(inout) :: this

    if (this%full_stress_formulation) then
       if (this%svv_enabled) then
          if (this%svv%formulation .eq. "factorized") then
             call ax_helm_allocator(this%Ax_vel, &
                  type_name = "full_factorized_svv")
          else
             call ax_helm_allocator(this%Ax_vel, &
                  type_name = "full_one_sided_svv")
          end if
          select type (operator => this%Ax_vel)
          class is (ax_helm_svv_full_t)
             operator%svv => this%svv
          end select
       else
          call ax_helm_allocator(this%Ax_vel, type_name = "full")
       end if
    else
       if (this%svv_enabled) then
          if (this%svv%formulation .eq. "factorized") then
             call ax_helm_allocator(this%Ax_vel, type_name = "factorized_svv")
          else
             call ax_helm_allocator(this%Ax_vel, type_name = "one_sided_svv")
          end if
          select type (operator => this%Ax_vel)
          class is (ax_helm_svv_t)
             operator%svv => this%svv
          end select
       else if (this%c_Xh%geo_compression) then
          call ax_helm_allocator(this%Ax_vel, &
               type_name = "standard_compr")
       else
          call ax_helm_allocator(this%Ax_vel, type_name = "standard")
       end if
    end if

  end subroutine fluid_pnpn_ax_vel_factory

  subroutine fluid_pnpn_restart(this, chkp)
    class(fluid_pnpn_t), target, intent(inout) :: this
    type(chkp_t), intent(inout) :: chkp
    integer :: i, j, n
    class(bc_t), pointer :: bc_i
    logical :: interpolated

    n = this%u%dof%size()
    interpolated = chkp%is_interpolated(this%Xh)
    if (interpolated) then
       ! The RHS history is weighted by the mass matrix of the checkpoint's
       ! discretisation, so its interpolated values are meaningless. The
       ! case restart lowers the time order to rebuild it, see
       ! case_restart_from_checkpoint.
       call rzero(this%abx1%x, n)
       call rzero(this%abx2%x, n)
       call rzero(this%aby1%x, n)
       call rzero(this%aby2%x, n)
       call rzero(this%abz1%x, n)
       call rzero(this%abz2%x, n)

       associate(u => this%u, v => this%v, w => this%w, p => this%p, &
            c_Xh => this%c_Xh, ulag => this%ulag, vlag => this%vlag, &
            wlag => this%wlag)
         do concurrent (j = 1:n)
            u%x(j,1,1,1) = u%x(j,1,1,1) * c_Xh%mult(j,1,1,1)
            v%x(j,1,1,1) = v%x(j,1,1,1) * c_Xh%mult(j,1,1,1)
            w%x(j,1,1,1) = w%x(j,1,1,1) * c_Xh%mult(j,1,1,1)
            p%x(j,1,1,1) = p%x(j,1,1,1) * c_Xh%mult(j,1,1,1)
         end do
         do i = 1, this%ulag%size()
            do concurrent (j = 1:n)
               ulag%lf(i)%x(j,1,1,1) = ulag%lf(i)%x(j,1,1,1) &
                    * c_Xh%mult(j,1,1,1)
               vlag%lf(i)%x(j,1,1,1) = vlag%lf(i)%x(j,1,1,1) &
                    * c_Xh%mult(j,1,1,1)
               wlag%lf(i)%x(j,1,1,1) = wlag%lf(i)%x(j,1,1,1) &
                    * c_Xh%mult(j,1,1,1)
            end do
         end do
       end associate
    end if

    if (NEKO_BCKND_DEVICE .eq. 1) then
       associate(u => this%u, v => this%v, w => this%w, &
            ulag => this%ulag, vlag => this%vlag, wlag => this%wlag,&
            p => this%p)
         call device_memcpy(u%x, u%x_d, u%dof%size(), &
              HOST_TO_DEVICE, sync = .false.)
         call device_memcpy(v%x, v%x_d, v%dof%size(), &
              HOST_TO_DEVICE, sync = .false.)
         call device_memcpy(w%x, w%x_d, w%dof%size(), &
              HOST_TO_DEVICE, sync = .false.)
         call device_memcpy(p%x, p%x_d, p%dof%size(), &
              HOST_TO_DEVICE, sync = .false.)
         call device_memcpy(ulag%lf(1)%x, ulag%lf(1)%x_d, &
              u%dof%size(), HOST_TO_DEVICE, sync = .false.)
         call device_memcpy(ulag%lf(2)%x, ulag%lf(2)%x_d, &
              u%dof%size(), HOST_TO_DEVICE, sync = .false.)

         call device_memcpy(vlag%lf(1)%x, vlag%lf(1)%x_d, &
              v%dof%size(), HOST_TO_DEVICE, sync = .false.)
         call device_memcpy(vlag%lf(2)%x, vlag%lf(2)%x_d, &
              v%dof%size(), HOST_TO_DEVICE, sync = .false.)

         call device_memcpy(wlag%lf(1)%x, wlag%lf(1)%x_d, &
              w%dof%size(), HOST_TO_DEVICE, sync = .false.)
         call device_memcpy(wlag%lf(2)%x, wlag%lf(2)%x_d, &
              w%dof%size(), HOST_TO_DEVICE, sync = .false.)
         call device_memcpy(this%abx1%x, this%abx1%x_d, &
              w%dof%size(), HOST_TO_DEVICE, sync = .false.)
         call device_memcpy(this%abx2%x, this%abx2%x_d, &
              w%dof%size(), HOST_TO_DEVICE, sync = .false.)
         call device_memcpy(this%aby1%x, this%aby1%x_d, &
              w%dof%size(), HOST_TO_DEVICE, sync = .false.)
         call device_memcpy(this%aby2%x, this%aby2%x_d, &
              w%dof%size(), HOST_TO_DEVICE, sync = .false.)
         call device_memcpy(this%abz1%x, this%abz1%x_d, &
              w%dof%size(), HOST_TO_DEVICE, sync = .false.)
         call device_memcpy(this%abz2%x, this%abz2%x_d, &
              w%dof%size(), HOST_TO_DEVICE, sync = .false.)
         call device_memcpy(this%advx%x, this%advx%x_d, &
              w%dof%size(), HOST_TO_DEVICE, sync = .false.)
         call device_memcpy(this%advy%x, this%advy%x_d, &
              w%dof%size(), HOST_TO_DEVICE, sync = .false.)
         call device_memcpy(this%advz%x, this%advz%x_d, &
              w%dof%size(), HOST_TO_DEVICE, sync = .false.)
       end associate
    end if
    ! Make sure that continuity is maintained (important for interpolation)
    ! Do not do this for lagged rhs
    ! (derivatives are not necessairly coninous across elements)

    if (interpolated) then

       call rotate_cyc(this%u, this%v, this%w, 1, this%c_Xh)
       call this%gs_Xh%op(this%u, GS_OP_ADD)
       call this%gs_Xh%op(this%v, GS_OP_ADD)
       call this%gs_Xh%op(this%w, GS_OP_ADD)
       call this%gs_Xh%op(this%p, GS_OP_ADD)
       call rotate_cyc(this%u, this%v, this%w, 0, this%c_Xh)

       do i = 1, this%ulag%size()
          call rotate_cyc(this%ulag%lf(i), this%vlag%lf(i), &
               this%wlag%lf(i), 1, this%c_Xh)
          call this%gs_Xh%op(this%ulag%lf(i), GS_OP_ADD)
          call this%gs_Xh%op(this%vlag%lf(i), GS_OP_ADD)
          call this%gs_Xh%op(this%wlag%lf(i), GS_OP_ADD)
          call rotate_cyc(this%ulag%lf(i), this%vlag%lf(i), &
               this%wlag%lf(i), 0, this%c_Xh)
       end do
    end if

    call this%ale%sync_chkp(this%c_Xh, this%Xh, this%adv, chkp, this%gs_Xh)
    if (this%ale%active) then
       call this%bc_prs_surface%recompute_normals()
       call this%bc_sym_surface%recompute_normals()
    end if

    ! Restore velocity bcs that need it (overset mostly)
    do i = 1, this%bcs_vel%size()
       bc_i => this%bcs_vel%get(i)
       call bc_i%restart(this%u, this%v, this%w, &
            this%ulag, this%vlag, this%wlag)
    end do

    ! Restore pressure bcs that need it (overset mostly)
    do i = 1, this%bcs_prs%size()
       bc_i => this%bcs_prs%get(i)
       call bc_i%restart(this%p)
    end do

    nullify(bc_i)

    ! The material properties are re-evaluated at the restart time before the
    ! next step.
    this%material_properties_current = .false.

    ! The OIFS convecting field series is not in the checkpoint, rebuild it
    ! from the restored velocity lags.
    select type (adv => this%adv)
    type is (adv_oifs_t)
       call adv%restart()
    end select

  end subroutine fluid_pnpn_restart

  !> Set the initial condition of the velocity and pressure, copy the initial
  !! velocity to the lagged velocity fields, and set the initial ALE mesh
  !! velocity.
  !! @param params The fluid parameters, i.e. `case.fluid`.
  !! @param user Type with user-defined procedures.
  !! @param is_restart Whether the case is restarting from a checkpoint.
  subroutine fluid_pnpn_set_initial_condition(this, params, user, is_restart)
    class(fluid_pnpn_t), intent(inout) :: this
    type(json_file), intent(inout) :: params
    type(user_t), intent(in) :: user
    logical, intent(in) :: is_restart

    ! Set before the IC
    if (.not. is_restart) then
       call this%ale%set_initial_mesh_velocity(this%c_Xh)
    end if

    call this%set_initial_condition_base(params, user, is_restart)

    if (.not. is_restart) then
       call this%ulag%set(this%u)
       call this%vlag%set(this%v)
       call this%wlag%set(this%w)
    end if

  end subroutine fluid_pnpn_set_initial_condition

  subroutine fluid_pnpn_free(this)
    class(fluid_pnpn_t), intent(inout) :: this

    if (allocated(this%Ax_vel)) then
       call this%Ax_vel%free()
       deallocate(this%Ax_vel)
    end if

    if (allocated(this%Ax_prs)) then
       call this%Ax_prs%free()
       deallocate(this%Ax_prs)
    end if

    !Deallocate velocity and pressure fields
    call this%scheme_free()

    if (allocated(this%ext_bdf)) then
       call this%ext_bdf%free()
       deallocate(this%ext_bdf)
    end if

    call this%bc_prs_surface%free()
    call this%bc_sym_surface%free()
    if (allocated(this%bcs_vel_projector)) then
       call this%bcs_vel_projector%free()
       deallocate(this%bcs_vel_projector)
    end if
    call this%bcs_prs_projector%free()
    call this%proj_prs%free()
    call this%proj_vel%free()

    call this%p_res%free()
    call this%u_res%free()
    call this%v_res%free()
    call this%w_res%free()

    call this%ale%free()

    call this%du%free()
    call this%dv%free()
    call this%dw%free()
    call this%dp%free()

    call this%abx1%free()
    call this%aby1%free()
    call this%abz1%free()

    call this%abx2%free()
    call this%aby2%free()
    call this%abz2%free()

    call this%advx%free()
    call this%advy%free()
    call this%advz%free()

    if (allocated(this%adv)) then
       call this%adv%free()
       deallocate(this%adv)
    end if

    if (allocated(this%prs_res)) then
       deallocate(this%prs_res)
    end if

    if (allocated(this%vel_res)) then
       deallocate(this%vel_res)
    end if

    if (allocated(this%sumab)) then
       deallocate(this%sumab)
    end if

    if (allocated(this%makeabf)) then
       deallocate(this%makeabf)
    end if

    if (allocated(this%makebdf)) then
       deallocate(this%makebdf)
    end if

    if (allocated(this%makeoifs)) then
       deallocate(this%makeoifs)
    end if

    if (allocated(this%ext_bdf)) then
       deallocate(this%ext_bdf)
    end if

    call this%vol_flow%free()

    this%material_properties_current = .false.

  end subroutine fluid_pnpn_free

  !> Advance fluid simulation in time.
  !! @param t The time value.
  !! @param tstep The current interation.
  !! @param dt The timestep
  !! @param ext_bdf Time integration logic.
  !! @param dt_controller timestep controller
  subroutine fluid_pnpn_step(this, time, dt_controller)
    class(fluid_pnpn_t), target, intent(inout) :: this
    type(time_state_t), intent(in) :: time
    type(time_step_controller_t), intent(in) :: dt_controller

    if (this%freeze) return

    call profiler_start_region('Fluid', 1)

    call this%assemble_rhs(time)

    if (this%ale%active) then
       ! Advance Mesh (Moves points, updates B history, updates wm_lags)
       call this%ale%advance_mesh(this%c_Xh, time, this%ext_bdf%nadv)
       call this%recompute_metrics()
    end if

    call this%update_velocity_lags()

    call this%solve(time, dt_controller, this%proj_prs, this%proj_vel)

    ! Update mesh velocities for ALE
    ! We update them here (end of step) for the next step.
    if (this%ale%active) then
       call this%ale%update_mesh_velocity(this%c_Xh, time)
    end if

    call profiler_end_region('Fluid', 1)
  end subroutine fluid_pnpn_step

  !> Assemble the explicit part of the right-hand side and extrapolate the
  !! velocity.
  !! @details Also updates the material properties to the new time level. On
  !! entry, they are at the time level of the current solution, which is what
  !! the terms extrapolated in time need.
  !! @param time The time state.
  subroutine fluid_pnpn_assemble_rhs(this, time)
    class(fluid_pnpn_t), target, intent(inout) :: this
    type(time_state_t), intent(in) :: time
    type(time_state_t) :: previous_time
    ! number of degrees of freedom
    integer :: n
    ! Scratch fields for the BDF or OIFS terms with a density field
    type(field_t), pointer :: tx, ty, tz
    integer :: tmp_idx(3)

    n = this%dm_Xh%size()

    associate(u => this%u, v => this%v, w => this%w, &
         u_e => this%u_e, v_e => this%v_e, w_e => this%w_e, &
         Xh => this%Xh, &
         c_Xh => this%c_Xh, dm_Xh => this%dm_Xh, &
         ulag => this%ulag, vlag => this%vlag, wlag => this%wlag, &
         sumab => this%sumab, makeoifs => this%makeoifs, &
         makeabf => this%makeabf, makebdf => this%makebdf, &
         oifs => this%oifs, &
         rho => this%rho, &
         f_x => this%f_x, f_y => this%f_y, f_z => this%f_z, &
         dt => time%dt, &
         ext_bdf => this%ext_bdf, &
         ale => this%ale)

      ! Initialization does not evaluate the material properties at the starting
      ! time of the simulation, so it is done here before the first step.
      if (.not. this%material_properties_current) then
         if (.not. rho%is_constant()) then
            previous_time = time
            previous_time%t = time%tlag(1)
            previous_time%tstep = time%tstep - 1
            call this%update_material_properties(previous_time)
         end if
         this%material_properties_current = .true.
      end if

      ! Extrapolate the velocity if it's not done in nut_field estimation
      call sumab%compute_fluid(u_e, v_e, w_e, u, v, w, &
           ulag, vlag, wlag, ext_bdf%advection_coeffs%x, ext_bdf%nadv)

      ! Compute the source terms that are extrapolated in time below
      call this%source_term%compute(time, extrapolate = .true.)

      if (this%ale%active) then
         if (oifs) then
            call neko_error("ALE is not yet supported " // &
                 "with OIFS time integration.")
         end if
         !> adds div.(u_i*wm) to RHS
         call this%adv%compute_ale(u, v, w, &
              ale%wm_x, ale%wm_y, ale%wm_z, &
              f_x, f_y, f_z, &
              Xh, c_Xh, dm_Xh%size())
      end if

      if (oifs) then
         ! The advection operator is integrated separately by OIFS.
         call this%adv%compute(u, v, w, &
              this%advx, this%advy, this%advz, &
              Xh, this%c_Xh, dm_Xh%size(), real(dt, kind=rp))
      else
         ! Add the advection operators to the right-hand-side.
         call this%adv%compute(u, v, w, &
              f_x, f_y, f_z, &
              Xh, this%c_Xh, dm_Xh%size())
      end if

      ! The source and advection terms are per unit mass, so they are
      ! multiplied by the density.
      call field_opcolv(f_x, f_y, f_z, rho%f, this%msh%gdim, n)

      ! Add the Neumann bc contributions, which are tractions, to the RHS.
      call this%bcs_vel%apply_vector(f_x%x, f_y%x, f_z%x, n, time, &
           strong = .false.)

      ! At this point the RHS contains the explicit terms, evaluated using the
      ! velocity field from the previous time step. They are extrapolated in
      ! time with the explicit scheme.
      call makeabf%compute_fluid(this%abx1, this%aby1, this%abz1,&
           this%abx2, this%aby2, this%abz2, &
           f_x%x, f_y%x, f_z%x, &
           ext_bdf%advection_coeffs%x, n)

      ! The terms above belong to the previous time step and are multiplied by
      ! the density at that time. Everything from here on, including the
      ! solve, needs the material properties at the new time level.
      call this%update_material_properties(time)

      ! Add the time-derivative terms of the previous time steps, which are
      ! multiplied by the density. The kernels take the density as a single
      ! value, so with a density field they are computed for a unit density
      ! and then multiplied by the field.
      if (rho%is_uniform()) then
         if (oifs) then
            ! Add the velocity advected by OIFS to the RHS.
            call makeoifs%compute_fluid(this%advx%x, this%advy%x, &
                 this%advz%x, f_x%x, f_y%x, f_z%x, &
                 rho%value, real(dt, kind=rp), n)
         else
            ! Add the RHS contributions coming from the BDF scheme.
            ! Blag and Blaglag are history of B matrices, mainly used for
            ! ALE. For a normal simulation (no moving mesh), Blag and Blaglag
            ! are just the initial B matrix, filled at initialization.
            call makebdf%compute_fluid(ulag, vlag, wlag, f_x%x, f_y%x, &
                 f_z%x, u, v, w, c_Xh%B, c_Xh%Blag, c_Xh%Blaglag, &
                 rho%value, real(dt, kind=rp), &
                 ext_bdf%diffusion_coeffs%x, ext_bdf%ndiff, n)
         end if
      else
         call neko_scratch_registry%request_field(tx, tmp_idx(1), .false.)
         call neko_scratch_registry%request_field(ty, tmp_idx(2), .false.)
         call neko_scratch_registry%request_field(tz, tmp_idx(3), .false.)
         call field_rzero(tx, n)
         call field_rzero(ty, n)
         call field_rzero(tz, n)
         if (oifs) then
            call makeoifs%compute_fluid(this%advx%x, this%advy%x, &
                 this%advz%x, tx%x, ty%x, tz%x, &
                 1.0_rp, real(dt, kind=rp), n)
         else
            call makebdf%compute_fluid(ulag, vlag, wlag, tx%x, ty%x, tz%x, &
                 u, v, w, c_Xh%B, c_Xh%Blag, c_Xh%Blaglag, 1.0_rp, &
                 real(dt, kind=rp), &
                 ext_bdf%diffusion_coeffs%x, ext_bdf%ndiff, n)
         end if
         call field_opadd2col(f_x, f_y, f_z, tx, ty, tz, rho%f, &
              this%msh%gdim, n)
         call neko_scratch_registry%relinquish_field(tmp_idx)
      end if

      ! Source terms that must not be extrapolated in time are added as
      ! computed, weighted by the mass matrix and the density like the
      ! extrapolated terms above.
      call this%source_term%compute(time, extrapolate = .false., &
           scale = rho%f)

    end associate
  end subroutine fluid_pnpn_assemble_rhs

  !> Recompute geometry-dependent quantities after the mesh has moved.
  subroutine fluid_pnpn_recompute_metrics(this)
    class(fluid_pnpn_t), target, intent(inout) :: this

    call profiler_start_region('ALE recompute metrics')
    ! Update Metrics
    call this%c_Xh%recompute_metrics()
    ! Update the metrics used by the adv operator for delaiasing (coef_GL)
    ! Maps the updated coef_GLL to coef_GL.
    call this%adv%recompute_metrics(this%c_Xh, .true.)

    call this%bc_prs_surface%recompute_normals()
    call this%bc_sym_surface%recompute_normals()
    call profiler_end_region('ALE recompute metrics')
  end subroutine fluid_pnpn_recompute_metrics

  !> Shift the velocity history by one time step. Called once per step,
  !! after the right-hand side is assembled and before the velocity is
  !! overwritten.
  subroutine fluid_pnpn_update_velocity_lags(this)
    class(fluid_pnpn_t), intent(inout) :: this

    call this%ulag%update()
    call this%vlag%update()
    call this%wlag%update()
  end subroutine fluid_pnpn_update_velocity_lags

  !> Solve for the pressure and velocity, given an assembled right-hand side.
  !! @param time The time state.
  !! @param dt_controller timestep controller
  !! @param proj_prs Projection space for the pressure solve.
  !! @param proj_vel Projection space for the velocity solve.
  !! @note A solve is done without projection when its projection space is
  !! not passed.
  subroutine fluid_pnpn_solve(this, time, dt_controller, proj_prs, proj_vel)
    class(fluid_pnpn_t), target, intent(inout) :: this
    type(time_state_t), intent(in) :: time
    type(time_step_controller_t), intent(in) :: dt_controller
    type(projection_t), intent(inout), optional :: proj_prs
    type(projection_vel_t), intent(inout), optional :: proj_vel
    ! number of degrees of freedom
    integer :: n
    ! Solver results monitors (pressure + 3 velocity)
    type(ksp_monitor_t) :: ksp_results(4)
    integer :: iter

    n = this%dm_Xh%size()

    associate(u => this%u, v => this%v, w => this%w, p => this%p, &
         u_e => this%u_e, v_e => this%v_e, w_e => this%w_e, &
         du => this%du, dv => this%dv, dw => this%dw, dp => this%dp, &
         u_res => this%u_res, v_res => this%v_res, w_res => this%w_res, &
         p_res => this%p_res, Ax_vel => this%Ax_vel, Ax_prs => this%Ax_prs, &
         Xh => this%Xh, &
         c_Xh => this%c_Xh, dm_Xh => this%dm_Xh, gs_Xh => this%gs_Xh, &
         msh => this%msh, prs_res => this%prs_res, &
         vel_res => this%vel_res, &
         rho => this%rho, mu_tot => this%mu_tot, &
         f_x => this%f_x, f_y => this%f_y, f_z => this%f_z, &
         tstep => time%tstep, dt => time%dt, &
         ext_bdf => this%ext_bdf, event => glb_cmd_event)

      ! Update the SVV coefficient if necessary
      if (this%svv_enabled) then
         call this%svv%update(rho%f, tstep)
      end if

      do iter = 1, 1 + this%schwarz_iterations

         call this%bc_apply_vel(time, strong = .true.)
         call this%bc_apply_prs(time)

         ! Compute pressure residual.
         call profiler_start_region('Pressure_residual', 18)
         call prs_res%compute(p, p_res,&
              u, v, w, &
              u_e, v_e, w_e, &
              f_x, f_y, f_z, &
              c_Xh, gs_Xh, &
              this%bc_prs_surface, this%bc_sym_surface,&
              Ax_prs, ext_bdf%diffusion_coeffs%x(1), real(dt, kind=rp), &
              mu_tot, rho, event)


         ! De-mean the pressure residual when no strong pressure boundaries present
         if (.not. this%prs_dirichlet .and. NEKO_BCKND_DEVICE .eq. 1) then
            call device_ortho(p_res%x_d, this%glb_n_points, n)
         else if (.not. this%prs_dirichlet) then
            call ortho(p_res%x, this%glb_n_points, n)
         end if

         call gs_Xh%op(p_res, GS_OP_ADD, event)

         ! Set the residual to zero at strong pressure boundaries.
         call this%bcs_prs_projector%apply(p_res%x, p%dof%size())


         call profiler_end_region('Pressure_residual', 18)

         ! Do projections only on the actual solutions of the tstep
         ! not intermediate solutions from the subiterations.
         if (iter .eq. 1 .and. present(proj_prs)) then
            call proj_prs%pre_solving(p_res%x, tstep, c_Xh, n, &
                 dt_controller, Ax = Ax_prs, gs_h = gs_Xh, &
                 bclst = this%bcs_prs_projector, string = 'Pressure')
         end if

         call this%pc_prs%update()

         call profiler_start_region('Pressure_solve', 3)

         ! Solve for the pressure increment.
         ksp_results(1) = &
              this%ksp_prs%solve(Ax_prs, dp, p_res%x, n, c_Xh, &
              this%bcs_prs_projector, gs_Xh)
         ksp_results(1)%name = 'Pressure'


         call profiler_end_region('Pressure_solve', 3)

         if (iter .eq. 1 .and. present(proj_prs)) then
            call proj_prs%post_solving(dp%x, Ax_prs, c_Xh, &
                 this%bcs_prs_projector, gs_Xh, n, tstep, dt_controller)
         end if

         ! Update the pressure with the increment. Demean if necessary.
         call field_add2(p, dp, n)
         if (.not. this%prs_dirichlet .and. NEKO_BCKND_DEVICE .eq. 1) then
            call device_ortho(p%x_d, this%glb_n_points, n)
         else if (.not. this%prs_dirichlet) then
            call ortho(p%x, this%glb_n_points, n)
         end if

         ! Compute velocity residual.
         call profiler_start_region('Velocity_residual', 19)
         call vel_res%compute(Ax_vel, u, v, w, &
              u_res, v_res, w_res, &
              p, &
              f_x, f_y, f_z, &
              c_Xh, msh, Xh, &
              mu_tot, rho, ext_bdf%diffusion_coeffs%x(1), &
              real(dt, kind=rp), dm_Xh%size())

         call rotate_cyc(u_res, v_res, w_res, 1, c_Xh)
         call gs_Xh%op(u_res%x, v_res%x, w_res%x, dm_Xh%size(), &
              GS_OP_ADD, event)
         call rotate_cyc(u_res, v_res, w_res, 0, c_Xh)

         ! Set residual to zero at strong velocity boundaries.
         call this%bcs_vel_projector%apply(u_res%x, v_res%x, w_res%x, &
              dm_Xh%size())


         call profiler_end_region('Velocity_residual', 19)

         if (iter .eq. 1 .and. present(proj_vel)) then
            call proj_vel%pre_solving(u_res%x, v_res%x, w_res%x, &
                 tstep, c_Xh, n, dt_controller, 'Velocity')
         end if

         call this%pc_vel%update()

         call profiler_start_region("Velocity_solve", 4)
         ksp_results(2:4) = this%ksp_vel%solve_coupled(Ax_vel, du, dv, dw, &
              u_res%x, v_res%x, w_res%x, n, c_Xh, &
              this%bcs_vel_projector, gs_Xh, &
              this%ksp_vel%max_iter)
         call profiler_end_region("Velocity_solve", 4)
         if (this%full_stress_formulation) then
            ksp_results(2)%name = 'Momentum'
         else
            ksp_results(2)%name = 'X-Velocity'
            ksp_results(3)%name = 'Y-Velocity'
            ksp_results(4)%name = 'Z-Velocity'
         end if

         if (iter .eq. 1 .and. present(proj_vel)) then
            call proj_vel%post_solving(du%x, dv%x, dw%x, Ax_vel, c_Xh, &
                 this%bcs_vel_projector, gs_Xh, n, tstep, &
                 dt_controller)
         end if

         if (NEKO_BCKND_DEVICE .eq. 1) then
            call device_opadd2cm(u%x_d, v%x_d, w%x_d, &
                 du%x_d, dv%x_d, dw%x_d, 1.0_rp, n, msh%gdim)
         else
            call opadd2cm(u%x, v%x, w%x, du%x, dv%x, dw%x, 1.0_rp, n, msh%gdim)
         end if

         call fluid_step_info(time, ksp_results, &
              this%full_stress_formulation, this%strict_convergence, &
              this%allow_stabilization, iter)

      end do

      if (this%forced_flow_rate) then
         call this%vol_flow%adjust( u, v, w, p, u_res, v_res, w_res, p_res, &
              c_Xh, gs_Xh, ext_bdf, rho, mu_tot, &
              real(dt, kind=rp), time, this%bcs_prs_projector, &
              this%bcs_vel_projector, Ax_vel, Ax_prs, this%ksp_prs, &
              this%ksp_vel, this%pc_prs, this%pc_vel, this%ksp_prs%max_iter, &
              this%ksp_vel%max_iter)
      end if

    end associate
  end subroutine fluid_pnpn_solve

  !> Sets up the boundary conditions for the scheme.
  !! @details Each entry of `case.fluid.boundary_conditions` is split into a
  !! velocity part and a pressure part by `fluid_pnpn_bc_split`. The parts are
  !! passed to `velocity_bc_factory` and `pressure_bc_factory`, and the
  !! resulting objects are appended to `bcs_vel` and `bcs_prs` and marked in
  !! the residual projectors. The `facet_type` array of the mesh, used by the
  !! FDM preconditioner, is set to 1 on the zones of an entry with a Dirichlet
  !! pressure condition and to 2 otherwise.
  !! @param user The user interface.
  !! @param params The case file parameters.
  subroutine fluid_pnpn_setup_bcs(this, user, params)
    class(fluid_pnpn_t), target, intent(inout) :: this
    type(user_t), target, intent(in) :: user
    type(json_file), intent(inout) :: params
    integer :: i, n_bcs, j, k, l, zone_size, global_zone_size, ierr
    integer :: facet_value
    class(bc_t), pointer :: bc_i
    type(json_core) :: core
    type(json_value), pointer :: bc_object
    type(json_file) :: bc_subdict, velocity_subdict, pressure_subdict
    logical :: moving_, has_velocity, has_pressure, pressure_dirichlet
    logical :: found
    ! Monitor which boundary zones have been marked
    logical, allocatable :: marked_zones(:)
    integer, allocatable :: zone_indices(:)
    character(len=256) :: error_msg
    character(len=:), allocatable :: bc_type_str

    this%ale%has_moving_boundary = .false.

    ! Special PnPn boundary conditions for pressure
    call this%bc_prs_surface%init_from_components(this%c_Xh)
    call this%bc_sym_surface%init_from_components(this%c_Xh)

    ! Populate bcs_vel and bcs_prs based on the case file
    if (params%valid_path('boundary_conditions')) then
       call params%info('boundary_conditions', n_children = n_bcs)
       call params%get_core(core)
       call params%get('boundary_conditions', bc_object, found)

       call this%bcs_vel%init(n_bcs)
       call this%bcs_prs%init(n_bcs)

       allocate(marked_zones(size(this%msh%labeled_zones)))
       marked_zones = .false.

       do i = 1, n_bcs
          ! Create a new json containing just the subdict for this bc
          call json_extract_item(core, bc_object, i, bc_subdict)

          call json_get_or_lookup(bc_subdict, "zone_indices", zone_indices)

          ! Check that we are not trying to assing a bc to zone, for which one
          ! has already been assigned and that the zone has more than 0 size
          ! in the mesh.
          do j = 1, size(zone_indices)
             zone_size = this%msh%labeled_zones(zone_indices(j))%size
             call MPI_Allreduce(zone_size, global_zone_size, 1, &
                  MPI_INTEGER, MPI_MAX, NEKO_COMM, ierr)

             if (global_zone_size .eq. 0) then
                write(error_msg, '(A, I0, A, A, I0, A)') &
                     "Zone index ", zone_indices(j), &
                     " is invalid as this zone has 0 size, meaning it ", &
                     "is not in the mesh. Check fluid boundary condition ", &
                     i, "."
                call neko_error(error_msg)
             end if

             if (marked_zones(zone_indices(j))) then
                write(error_msg, '(A, I0, A, A, A, A)') &
                     "Zone with index ", zone_indices(j), &
                     " has already been assigned a boundary condition. ", &
                     "Please check your boundary_conditions entry for the ", &
                     "fluid and make sure that each zone index appears only ", &
                     "in a single boundary condition."
                call neko_error(error_msg)
             else
                marked_zones(zone_indices(j)) = .true.
             end if
          end do

          call fluid_pnpn_bc_split(bc_subdict, velocity_subdict, &
               pressure_subdict, has_velocity, has_pressure)

          !
          ! Velocity
          !
          bc_i => null()
          if (has_velocity) then
             ! Set the ALE flag to true if there is any moving no_slip wall
             call json_get(velocity_subdict, "type", bc_type_str)
             if (trim(bc_type_str) .eq. "no_slip") then
                call json_get_or_default(velocity_subdict, "moving", moving_, &
                     .false.)
                if (moving_) this%ale%has_moving_boundary = .true.
             end if

             call velocity_bc_factory(bc_i, this, velocity_subdict, &
                  this%c_Xh, user)
          end if

          ! A homogeneous Neumann condition for velocity does not create an
          ! object, so we check.
          if (associated(bc_i)) then

             select type (bc_i)
             type is (symmetry_aligned_t)
                ! In this case we need to tell the segregated projector where
                ! we have the dirichlet dofs component-wise. This is stored
                ! in the nested bcs. Of course, we rely on axis-alignment of
                ! the geometry.
                call this%bcs_vel_projector%mark(bc_i%bc_x, component = 'x')
                call this%bcs_vel_projector%mark(bc_i%bc_y, component = 'y')
                call this%bcs_vel_projector%mark(bc_i%bc_z, component = 'z')
                call this%bcs_vel%append(bc_i)
                call this%bc_sym_surface%mark_facets(bc_i%marked_facet)
             type is (symmetry_t)
                ! In this case we add the bc itself to the projector, which
                ! should be coupled.
                if (.not. this%full_stress_formulation) then
                   call neko_error("The symmetry boundary condition " // &
                        "requires the full stress formulation to be enabled.")
                end if
                call this%bcs_vel_projector%mark(bc_i)
                call this%bcs_vel%append(bc_i)
                call this%bc_sym_surface%mark_facets(bc_i%marked_facet)
             type is (non_normal_aligned_t)
                ! The situation is the same as symmetry.
                call this%bcs_vel_projector%mark(bc_i%bc_x, component = 'x')
                call this%bcs_vel_projector%mark(bc_i%bc_y, component = 'y')
                call this%bcs_vel_projector%mark(bc_i%bc_z, component = 'z')
                call this%bcs_vel%append(bc_i)
             type is (non_normal_t)
                call this%bcs_vel_projector%mark(bc_i)
                call this%bcs_vel%append(bc_i)
             type is (shear_stress_t)
                if (.not. this%full_stress_formulation) then
                   call neko_error("The shear_stress boundary condition " // &
                        "requires the full stress formulation to be enabled.")
                end if
                call this%bcs_vel_projector%mark(bc_i)
                call this%bcs_vel%append(bc_i)
             type is (wall_model_bc_t)
                if (.not. this%full_stress_formulation) then
                   call neko_error("The wall_model boundary condition " // &
                        "requires the full stress formulation to be enabled.")
                end if
                call this%bcs_vel_projector%mark(bc_i)
                call this%bcs_vel%append(bc_i)
             class is (mixed_bc_t)
                ! User-defined mixed conditions, resolved by the coupled
                ! projector.
                if (.not. this%full_stress_formulation) then
                   call neko_error("The " // trim(bc_i%name) // &
                        " boundary condition is a mixed condition and " // &
                        "requires the full stress formulation to be enabled.")
                end if
                call this%bcs_vel_projector%mark(bc_i)
                call this%bcs_vel%append(bc_i)
             class default

                ! Additionally we mark the special PnPn pressure bc.
                if (bc_i%bc_type .eq. BC_DIRICHLET) then
                   call this%bc_prs_surface%mark_labeled_zones( &
                        bc_i%zone_indices)
                   if (this%full_stress_formulation) then
                      call this%bcs_vel_projector%mark(bc_i)
                   else
                      call this%bcs_vel_projector%mark(bc_i, component = 'x')
                      call this%bcs_vel_projector%mark(bc_i, component = 'y')
                      call this%bcs_vel_projector%mark(bc_i, component = 'z')
                   end if
                end if

                call this%bcs_vel%append(bc_i)
             end select
          end if

          !
          ! Pressure
          !
          bc_i => null()
          pressure_dirichlet = .false.
          if (has_pressure) then
             call pressure_bc_factory(bc_i, this, pressure_subdict, &
                  this%c_Xh, user)
          end if

          ! The natural pressure condition does not create an object, so we
          ! check.
          if (associated(bc_i)) then
             call this%bcs_prs%append(bc_i)

             ! Mark strong pressure bcs in the projector to force zero change.
             if (bc_i%bc_type .eq. BC_DIRICHLET) then
                call this%bcs_prs_projector%mark(bc_i)
                pressure_dirichlet = .true.
             end if
          end if

          ! Mark the facets of the zones for the FDM preconditioner: 1 where
          ! the pressure is strongly imposed, 2 otherwise.
          if (pressure_dirichlet) then
             facet_value = 1
          else
             facet_value = 2
          end if

          do j = 1, size(zone_indices)
             do k = 1, this%msh%nelv
                do l = 1, 2 * this%msh%gdim
                   if (this%msh%facet_type(l, k) .eq. -zone_indices(j)) then
                      this%msh%facet_type(l, k) = facet_value
                   end if
                end do
             end do
          end do
       end do

       call velocity_subdict%destroy()
       call pressure_subdict%destroy()

       if (this%ale%active .and. (.not. this%ale%has_moving_boundary)) then
          call neko_error("Case file error: ALE is active, " // &
               "but no moving wall was found. " // &
               "Use type = 'no_slip' with 'moving': true in case file.")
       end if

       ! Make sure all labeled zones with non-zero size have been marked
       do i = 1, size(this%msh%labeled_zones)
          if ((this%msh%labeled_zones(i)%size .gt. 0) .and. &
               (.not. marked_zones(i))) then
             write(error_msg, '(A, I0)') &
                  "No fluid boundary condition assigned to zone ", i
             call neko_error(error_msg)
          end if
       end do
    else
       ! Check that there are no labeled zones, i.e. all are periodic.
       do i = 1, size(this%msh%labeled_zones)
          if (this%msh%labeled_zones(i)%size .gt. 0) then
             call neko_error("No boundary_conditions entry in the case file!")
          end if
       end do

       ! For a pure periodic case, we still need to initilise the bc lists
       ! to a zero size to avoid issues with apply() in step()
       call this%bcs_vel%init()
       call this%bcs_prs%init()

    end if

    call this%bc_prs_surface%finalize()
    call this%bc_sym_surface%finalize()
    call this%bcs_vel_projector%finalize(rebuild_mask = .true.)

    ! If we have no strong pressure bcs, we will demean the pressure
    this%prs_dirichlet = this%bcs_prs_projector%dof_mask%is_set()
    call MPI_Allreduce(MPI_IN_PLACE, this%prs_dirichlet, 1, &
         MPI_LOGICAL, MPI_LOR, NEKO_COMM)

    if (allocated(marked_zones)) then
       deallocate(marked_zones)
    end if

    if (allocated(zone_indices)) then
       deallocate(zone_indices)
    end if

    nullify(bc_i, bc_object)

  end subroutine fluid_pnpn_setup_bcs

  !> Write a field with boundary condition specifications
  subroutine fluid_pnpn_write_boundary_conditions(this)
    use inflow, only : inflow_t
    use field_dirichlet, only : field_dirichlet_t
    use blasius, only : blasius_t
    use field_dirichlet_vector, only : field_dirichlet_vector_t
    use dong_outflow, only : dong_outflow_t
    use no_slip, only : no_slip_t
    class(fluid_pnpn_t), target, intent(inout) :: this
    type(dirichlet_t) :: bdry_mask
    type(field_t), pointer :: bdry_field
    type(file_t) :: bdry_file
    integer :: temp_index, i
    class(bc_t), pointer :: bci
    character(len=LOG_SIZE) :: log_buf

    write(log_buf, '(A)') 'Marking using integer keys in bdry0.f00000'
    call neko_log%message(log_buf)
    write(log_buf, '(A)') 'Condition-value pairs: '
    call neko_log%message(log_buf)
    write(log_buf, '(A)') '  no_slip (stationary wall)       = 1'
    call neko_log%message(log_buf)
    write(log_buf, '(A)') '  velocity_value                  = 2'
    call neko_log%message(log_buf)
    write(log_buf, '(A)') '  outflow, normal_outflow (+dong) = 3'
    call neko_log%message(log_buf)
    write(log_buf, '(A)') '  symmetry                        = 4'
    call neko_log%message(log_buf)
    write(log_buf, '(A)') '  periodic                        = 6'
    call neko_log%message(log_buf)
    write(log_buf, '(A)') '  user_velocity                   = 7'
    call neko_log%message(log_buf)
    write(log_buf, '(A)') '  user_pressure                   = 8'
    call neko_log%message(log_buf)
    write(log_buf, '(A)') '  shear_stress                    = 9'
    call neko_log%message(log_buf)
    write(log_buf, '(A)') '  wall_modelling                  = 10'
    call neko_log%message(log_buf)
    write(log_buf, '(A)') '  blasius_profile                 = 11'
    call neko_log%message(log_buf)
    write(log_buf, '(A)') '  no_slip (moving wall)           = 12'
    call neko_log%message(log_buf)

    call neko_scratch_registry%request_field(bdry_field, temp_index, .true.)



    call bdry_mask%init_from_components(this%c_Xh, 6.0_rp)
    call bdry_mask%mark_zone(this%msh%periodic)
    call bdry_mask%finalize()
    call bdry_mask%apply_scalar(bdry_field%x, this%dm_Xh%size())
    call bdry_mask%free()

    do i = 1, this%bcs_prs%size()
       bci => this%bcs_prs%get(i)
       select type (bc => bci)
       type is (zero_dirichlet_t)
          call bdry_mask%init_from_components(this%c_Xh, 3.0_rp)
          call bdry_mask%mark_facets(bci%marked_facet)
          call bdry_mask%finalize()
          call bdry_mask%apply_scalar(bdry_field%x, this%dm_Xh%size())
          call bdry_mask%free()
       type is (dong_outflow_t)
          call bdry_mask%init_from_components(this%c_Xh, 3.0_rp)
          call bdry_mask%mark_facets(bci%marked_facet)
          call bdry_mask%finalize()
          call bdry_mask%apply_scalar(bdry_field%x, this%dm_Xh%size())
          call bdry_mask%free()
       type is (field_dirichlet_t)
          call bdry_mask%init_from_components(this%c_Xh, 8.0_rp)
          call bdry_mask%mark_facets(bci%marked_facet)
          call bdry_mask%finalize()
          call bdry_mask%apply_scalar(bdry_field%x, this%dm_Xh%size())
          call bdry_mask%free()
       end select
    end do

    do i = 1, this%bcs_vel%size()
       bci => this%bcs_vel%get(i)
       select type (bc => bci)
       type is (no_slip_t)
          if (bc%is_moving) then
             ! moving wall
             call bdry_mask%init_from_components(this%c_Xh, 12.0_rp)
          else
             ! stationary wall
             call bdry_mask%init_from_components(this%c_Xh, 1.0_rp)
          end if
          call bdry_mask%mark_facets(bci%marked_facet)
          call bdry_mask%finalize()
          call bdry_mask%apply_scalar(bdry_field%x, this%dm_Xh%size())
          call bdry_mask%free()
       type is (inflow_t)
          call bdry_mask%init_from_components(this%c_Xh, 2.0_rp)
          call bdry_mask%mark_facets(bci%marked_facet)
          call bdry_mask%finalize()
          call bdry_mask%apply_scalar(bdry_field%x, this%dm_Xh%size())
          call bdry_mask%free()
       type is (symmetry_aligned_t)
          call bdry_mask%init_from_components(this%c_Xh, 4.0_rp)
          call bdry_mask%mark_facets(bci%marked_facet)
          call bdry_mask%finalize()
          call bdry_mask%apply_scalar(bdry_field%x, this%dm_Xh%size())
          call bdry_mask%free()
       type is (symmetry_t)
          call bdry_mask%init_from_components(this%c_Xh, 4.0_rp)
          call bdry_mask%mark_facets(bci%marked_facet)
          call bdry_mask%finalize()
          call bdry_mask%apply_scalar(bdry_field%x, this%dm_Xh%size())
          call bdry_mask%free()
       type is (field_dirichlet_vector_t)
          call bdry_mask%init_from_components(this%c_Xh, 7.0_rp)
          call bdry_mask%mark_facets(bci%marked_facet)
          call bdry_mask%finalize()
          call bdry_mask%apply_scalar(bdry_field%x, this%dm_Xh%size())
          call bdry_mask%free()
       type is (shear_stress_t)
          call bdry_mask%init_from_components(this%c_Xh, 9.0_rp)
          call bdry_mask%mark_facets(bci%marked_facet)
          call bdry_mask%finalize()
          call bdry_mask%apply_scalar(bdry_field%x, this%dm_Xh%size())
          call bdry_mask%free()
       type is (wall_model_bc_t)
          call bdry_mask%init_from_components(this%c_Xh, 10.0_rp)
          call bdry_mask%mark_facets(bci%marked_facet)
          call bdry_mask%finalize()
          call bdry_mask%apply_scalar(bdry_field%x, this%dm_Xh%size())
          call bdry_mask%free()
       type is (blasius_t)
          call bdry_mask%init_from_components(this%c_Xh, 11.0_rp)
          call bdry_mask%mark_facets(bci%marked_facet)
          call bdry_mask%finalize()
          call bdry_mask%apply_scalar(bdry_field%x, this%dm_Xh%size())
          call bdry_mask%free()
       end select
    end do


    call bdry_file%init('bdry.fld')
    call bdry_file%write(bdry_field)

    call neko_scratch_registry%relinquish_field(temp_index)

    nullify(bdry_field, bci)

  end subroutine fluid_pnpn_write_boundary_conditions

end module fluid_pnpn
