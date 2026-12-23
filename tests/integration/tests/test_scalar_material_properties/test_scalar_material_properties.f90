! User file for test_scalar_material_properties.py. Makes either the density of
! the fluid or the specific heat capacity of the scalar grow linearly in time,
! as 1 + 5t, and logs the volume average of the scalar at every time step.
module user
  use neko
  implicit none

  !> The property that varies in time, "rho" or "cp".
  character(len=:), allocatable :: varying

contains

  !> Register user defined functions (see user_intf.f90)
  subroutine user_setup(user)
    type(user_t), intent(inout) :: user
    user%startup => startup
    user%compute => compute
    user%material_properties => material_properties
  end subroutine user_setup

  !> Read which property varies.
  subroutine startup(params)
    type(json_file), intent(inout) :: params

    call json_get(params, "varying", varying)
  end subroutine startup

  !> Set the material properties of the fluid and the scalar.
  subroutine material_properties(scheme_name, properties, time)
    character(len=*), intent(in) :: scheme_name
    type(field_list_t), intent(inout) :: properties
    type(time_state_t), intent(in) :: time
    real(kind=rp) :: growing

    growing = 1.0_rp + 5.0_rp * real(time%t, kind=rp)

    if (scheme_name .eq. "fluid") then
       if (varying .eq. "rho") then
          call field_cfill(properties%get("fluid_rho"), growing)
       else
          call field_cfill(properties%get("fluid_rho"), 1.0_rp)
       end if
       call field_cfill(properties%get("fluid_mu"), 1.0e-2_rp)
    else
       if (varying .eq. "cp") then
          call field_cfill(properties%get("s_cp"), growing)
       else
          call field_cfill(properties%get("s_cp"), 1.0_rp)
       end if
       call field_cfill(properties%get("s_lambda"), 1.0e-2_rp)
    end if
  end subroutine material_properties

  !> Log the volume average of s.
  subroutine compute(time)
    type(time_state_t), intent(in) :: time
    type(field_t), pointer :: s
    type(coef_t), pointer :: coef
    real(kind=rp) :: s_mean
    character(len=LOG_SIZE) :: log_buf
    integer :: n

    coef => neko_user_access%case%fluid%c_Xh
    s => neko_registry%get_field("s")
    n = s%dof%size()

    if (NEKO_BCKND_DEVICE .eq. 1) then
       s_mean = device_glsc2(s%x_d, coef%B_d, n) / coef%volume
    else
       s_mean = glsc2(s%x, coef%B, n) / coef%volume
    end if

    write(log_buf, '(A,ES24.16,1X,ES24.16)') 'Mean s: ', time%t, s_mean
    call neko_log%message(log_buf)
  end subroutine compute

end module user
