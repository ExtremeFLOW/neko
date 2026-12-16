! User file for test_fluid_material_properties.py. Sets a density that grows
! linearly in time, rho = 1 + 5t, and logs the volume average of u at every
! time step.
module user
  use neko
  implicit none

contains

  !> Register user defined functions (see user_intf.f90)
  subroutine user_setup(user)
    type(user_t), intent(inout) :: user
    user%compute => compute
    user%material_properties => material_properties
  end subroutine user_setup

  !> Set the density and the viscosity.
  subroutine material_properties(scheme_name, properties, time)
    character(len=*), intent(in) :: scheme_name
    type(field_list_t), intent(inout) :: properties
    type(time_state_t), intent(in) :: time

    call field_cfill(properties%get("fluid_rho"), &
         1.0_rp + 5.0_rp * real(time%t, kind=rp))
    call field_cfill(properties%get("fluid_mu"), 1.0e-2_rp)
  end subroutine material_properties

  !> Log the volume average of u.
  subroutine compute(time)
    type(time_state_t), intent(in) :: time
    type(field_t), pointer :: u
    type(coef_t), pointer :: coef
    real(kind=rp) :: u_mean
    character(len=LOG_SIZE) :: log_buf
    integer :: n

    coef => neko_user_access%case%fluid%c_Xh
    u => neko_registry%get_field("u")
    n = u%dof%size()

    if (NEKO_BCKND_DEVICE .eq. 1) then
       u_mean = device_glsc2(u%x_d, coef%B_d, n) / coef%volume
    else
       u_mean = glsc2(u%x, coef%B, n) / coef%volume
    end if

    write(log_buf, '(A,ES24.16,1X,ES24.16)') 'Mean u: ', time%t, u_mean
    call neko_log%message(log_buf)
  end subroutine compute

end module user
