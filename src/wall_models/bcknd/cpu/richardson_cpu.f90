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
!> Implements the CPU kernel for the `richardson_t` type.
module richardson_cpu
  use num_types, only : rp
  use utils, only : neko_error, neko_warning
  use logger, only : LOG_SIZE, neko_log
  use math, only : glsum, glmin, glmax
  implicit none
  private

  public :: richardson_compute_cpu

  abstract interface
     function tau_interface(magu, Ri_b, h, z0, l, kappa) result(tau)
       import rp
       real(kind=rp), intent(in) :: magu, Ri_b, h, z0, l, kappa
       real(kind=rp) :: tau
     end function tau_interface

     function heat_flux_interface(ti, ts, Ri_b, h, magu, z0h, Pr,&
          l, utau, kappa) result(heat_flux)
       import rp
       real(kind=rp), intent(in) :: ts, ti, Ri_b, h, magu
       real(kind=rp), intent(in) :: z0h, Pr, l, utau, kappa
       real(kind=rp) :: heat_flux
     end function heat_flux_interface

  end interface

  ! These will point to the correct functions
  ! depending on stability regime and bc_type.
  !! @note These are reassigned per node inside the compute loop, so every
  !! thread needs its own copy. They are always set before being used.
  procedure(tau_interface), pointer :: tau_ptr => null()
  procedure(heat_flux_interface), pointer :: heat_flux_ptr => null()
  !$omp threadprivate(tau_ptr, heat_flux_ptr)

contains

  !> Computes the Richardson number.
  subroutine compute_Ri_b(bc_type, g_dot_n, hi, ti, ts, magu, kappa, q, Ri_b)
    character(len=*), intent(in) :: bc_type
    real(kind=rp), intent(in) :: hi, ti, ts
    real(kind=rp), intent(in) :: magu, kappa, g_dot_n
    real(kind=rp), intent(inout) :: q, Ri_b

    select case (bc_type)
    case ("neumann")
       Ri_b = - g_dot_n*hi / ti*q / (magu**3*kappa**2)
    case ("dirichlet")
       Ri_b = g_dot_n*hi/ti*(ti - ts)/magu**2
    case default
       call neko_error("Invalid specified temperature b.c. type " // &
            "('neumann' or 'dirichlet'?)")
    end select
  end subroutine compute_Ri_b

  !> Initialises q and ts from the surface boundary condition.
  !! @details For a Neumann condition, q is the prescribed flux and ts is set
  !! to the sampled temperature as a placeholder, it is computed later from
  !! the flux law. For a Dirichlet condition, ts is the prescribed surface
  !! temperature and q is a neutral first estimate, overwritten later.
  subroutine assign_bc_value(bc_type, bc_value, q, ts, ti, kappa, utau, z0h, &
       hi, Pr)
    character(len=*), intent(in) :: bc_type
    real(kind=rp), intent(in) :: hi, ti, kappa, utau, z0h, bc_value, Pr
    real(kind=rp), intent(inout) :: q, ts

    select case (bc_type)
    case ("neumann")
       ts = ti
       q = bc_value
    case ("dirichlet")
       ts = bc_value
       q = kappa*utau*(ts - ti)/(Pr*log(hi/z0h))
    case default
       call neko_error("Invalid specified temperature b.c. type " // &
            "('neumann' or 'dirichlet'?)")
    end select
  end subroutine assign_bc_value

  !> Sets the stability regime based on the Richardson number value
  !! (quite arbitrary).
  subroutine set_stability_regime(Ri_b,Ri_threshold)
    real(kind=rp), intent(in) :: Ri_b, Ri_threshold

    if (Ri_b > Ri_threshold) then
       tau_ptr => tau_stable
       heat_flux_ptr => heat_flux_stable
    elseif (Ri_b < -Ri_threshold) then
       tau_ptr => tau_convective
       heat_flux_ptr => heat_flux_convective
    else
       tau_ptr => tau_neutral
       heat_flux_ptr => heat_flux_neutral
    end if
  end subroutine set_stability_regime

  !> Main routine to compute the surface stresses based on richardson.
  !! @param tstep The current time-step
  subroutine richardson_compute_cpu(u, v, w, temp, temp_w, &
       n_x, n_y, n_z, h, tau_x, tau_y, tau_z, n_nodes, &
       kappa, mu_w, rho_w, g_vec, Pr, z0, z0h_in, bc_type, bc_value, tstep, &
       Ri_b_diagn, L_ob_diagn, utau_diagn, magu_diagn, ti_diagn, ts_diagn,&
       q_diagn)
    integer, intent(in) :: n_nodes, tstep
    real(kind=rp), dimension(n_nodes), intent(in) :: u, v, w, temp, temp_w
    real(kind=rp), dimension(n_nodes), intent(in) :: n_x, n_y, n_z, h
    real(kind=rp), intent(in) :: kappa, z0, z0h_in, bc_value, Pr
    real(kind=rp), dimension(3), intent(in) :: g_vec
    real(kind=rp), dimension(n_nodes), intent(in) :: mu_w, rho_w
    real(kind=rp) :: g_dot_n
    character(len=*), intent(in) :: bc_type
    real(kind=rp), dimension(n_nodes), intent(inout) :: tau_x, tau_y, tau_z
    integer :: i
    real(kind=rp) :: ui, vi, wi, hi, rho, mu
    real(kind=rp) :: normu, z0h
    real(kind=rp) :: l
    real(kind=rp), parameter :: tol = 0.001_rp
    real(kind=rp), parameter :: NR_step = 0.001_rp
    real(kind=rp), parameter :: Ri_threshold = 0.0001_rp
    character(len=LOG_SIZE) :: log_buf
    real(kind=rp) :: utau, Ri_b, L_ob, magu, q, ti, ts
    ! Heat transfer coefficient, flux per degree of temperature difference.
    real(kind=rp) :: C
    real(kind=rp), dimension(n_nodes), intent(inout) :: Ri_b_diagn, L_ob_diagn
    real(kind=rp), dimension(n_nodes), intent(inout) :: utau_diagn, magu_diagn
    real(kind=rp), dimension(n_nodes), intent(inout) :: ti_diagn, ts_diagn
    real(kind=rp), dimension(n_nodes), intent(inout) :: q_diagn

    !$omp parallel do private(i, ui, vi, wi, hi, rho, mu, normu, z0h, l, &
    !$omp& utau, Ri_b, L_ob, magu, q, ti, ts, g_dot_n, C)
    do i=1, n_nodes
       ! Sample the variables
       ui = u(i)
       vi = v(i)
       wi = w(i)
       ti = temp(i)
       hi = h(i)
       rho = rho_w(i)
       mu = mu_w(i)

       ! Project on horizontal directions
       normu = ui * n_x(i) + vi * n_y(i) + wi * n_z(i)
       ui = ui - normu * n_x(i)
       vi = vi - normu * n_y(i)
       wi = wi - normu * n_z(i)

       ! Compute velocity magnitude
       magu = sqrt(ui**2 + vi**2 + wi**2)
       magu = max(magu, 1.0e-6_rp)
       utau = magu*kappa / log(hi/z0)

       ! Compute thermal roughness length from Zilitinkevich, 1995
       if (z0h_in < 0) then
          ! z0h_in is interpreted as -C_Zil (Zilitinkevich constant) for z0h
          z0h = z0 * exp(z0h_in*sqrt((utau*z0)/(mu/rho)))
       else
          z0h = z0h_in
       end if

       ! Get q, ts based on bc_type
       ! Maybe redundant, but needed to initialise Rib
       call assign_bc_value(bc_type, bc_value, q, ts, ti, kappa, utau, z0h, &
            hi, Pr)

       ! Compute g along the normal (generalisation for hills and similar)
       g_dot_n = abs(g_vec(1)*n_x(i) + g_vec(2)*n_y(i) + g_vec(3)*n_z(i))

       ! Compute Richardson and set stability accordingly
       call compute_Ri_b(bc_type, g_dot_n, hi, ti, ts, magu, kappa, q, Ri_b)
       call set_stability_regime(Ri_b, Ri_threshold)

       ! Set length scale
       l = kappa * hi
       ! Compute u*
       utau = sqrt(tau_ptr(magu, Ri_b, hi, z0, l, kappa))
       select case (bc_type)
       case ("neumann")
          ! Diagnose ts from the prescribed q. At fixed Ri_b all the flux laws
          ! are linear in (ts - ti), q = C * (ts - ti), so the flux for a
          ! temperature difference of one degree (ti + 1.0) gives the transfer
          ! coefficient C, which is positive in all stability regimes.
          C = heat_flux_ptr(ti, ti + 1.0_rp, Ri_b, hi, magu, z0h, Pr, l, &
               utau, kappa)
          C = max(C, 1.0e-6_rp)
          ts = ti + q / C
       case ("dirichlet")
          ! Compute q
          q = heat_flux_ptr(ti, ts, Ri_b, hi, magu, z0h, Pr, l, utau, kappa)
       case default
          call neko_error("Invalid specified temperature b.c. type " // &
               "('neumann' or 'dirichlet'?)")
       end select

       ! Distribute according to the velocity vector and bound magu
       ! to avoid 0 division
       magu = max(magu, 1.0e-6_rp)
       tau_x(i) = -rho*utau**2 * ui / magu
       tau_y(i) = -rho*utau**2 * vi / magu
       tau_z(i) = -rho*utau**2 * wi / magu
       if (abs(Ri_b) <= Ri_threshold) then
          ! Neutral (L_ob undefined)
          L_ob = 1e10_rp
       else
          L_ob = -(ts*utau**3)/(kappa*g_dot_n*q)
       end if

       Ri_b_diagn(i) = Ri_b
       L_ob_diagn(i) = L_ob
       utau_diagn(i) = utau
       magu_diagn(i) = magu
       ti_diagn(i) = ti
       ts_diagn(i) = temp_w(i)
       q_diagn(i) = q
    end do
    !$omp end parallel do

  end subroutine richardson_compute_cpu

  !> Similarity laws and corrections for the STABLE regime:
  !> Based on Mauritsen et al. 2007
  function tau_stable(magu, Ri_b, h, z0, l, kappa) result(tau)
    real(kind=rp), intent(in) :: magu, Ri_b, h, z0, l, kappa
    real(kind=rp) :: tau

    tau = magu**2/(log(h/z0)**2) * f_tau_stable(Ri_b)/ &
         f_tau_stable(0.0_rp) * (l/h)**2
  end function tau_stable

  function heat_flux_stable(ti, ts, Ri_b, h, magu, z0h, Pr,&
       l, utau, kappa) result(heat_flux)
    real(kind=rp), intent(in) :: ts, ti, Ri_b, h, magu
    real(kind=rp), intent(in) :: z0h, Pr, l, utau, kappa
    real(kind=rp) :: heat_flux

    heat_flux = (ti - ts)/(log(h/z0h)) * &
         f_theta_stable(Ri_b)/abs(f_theta_stable(0.0_rp)) * &
         (l/h) * utau/Pr
  end function heat_flux_stable

  function f_tau_stable(Ri_b) result(f_tau)
    real(kind=rp), intent(in) :: Ri_b
    real(kind=rp) :: f_tau

    f_tau = 0.17 * (0.25 + 0.75 / (1.0 + 4.0*Ri_b))
  end function f_tau_stable

  function f_theta_stable(Ri_b) result(f_theta)
    real(kind=rp), intent(in) :: Ri_b
    real(kind=rp) :: f_theta

    f_theta = -0.145 / (1.0 + 4.0 * Ri_b)
  end function f_theta_stable

  !> Similarity laws and corrections for the UNSTABLE (convective) regime:
  !> Based on Louis 1979
  function tau_convective(magu, Ri_b, h, z0, l, kappa) result(tau)
    real(kind=rp), intent(in) :: magu, Ri_b, h, z0, l, kappa
    real(kind=rp) :: tau
    real(kind=rp) :: a, b, c

    a = kappa / log(h/z0)
    b = 2.0
    c = 7.4 * a**2 * b * (h/z0)**0.5

    tau = a**2 * magu**2 * f_tau_convective(Ri_b, c)
  end function tau_convective

  function heat_flux_convective(ti, ts, Ri_b, h, magu, z0h, Pr,&
       l, utau, kappa) result(heat_flux)
    real(kind=rp), intent(in) :: ts, ti, Ri_b, h, magu
    real(kind=rp), intent(in) :: z0h, Pr, l, utau, kappa
    real(kind=rp) :: heat_flux
    real(kind=rp) :: a, b, c

    a = kappa / log(h/z0h)
    b = 2.0
    c = 5.3 * a**2 * b * (h/z0h)**0.5

    heat_flux = - a**2 / Pr * magu * &
         (ti - ts) * f_theta_convective(Ri_b, c)

  end function heat_flux_convective

  function f_tau_convective(Ri_b, c) result(f_tau)
    real(kind=rp), intent(in) :: Ri_b, c
    real(kind=rp) :: f_tau

    f_tau = 1.0 - 2*Ri_b / (1.0 + c * abs(Ri_b)**0.5)
  end function f_tau_convective

  function f_theta_convective(Ri_b, c) result(f_theta)
    real(kind=rp), intent(in) :: Ri_b, c
    real(kind=rp) :: f_theta

    f_theta = 1.0 - 2*Ri_b / (1.0 + c * abs(Ri_b)**0.5)
  end function f_theta_convective

  !> Similarity laws and corrections for the NEUTRAL regime:
  function tau_neutral(magu, Ri_b, h, z0, l, kappa) result(tau)
    real(kind=rp), intent(in) :: magu, Ri_b, h, z0, l, kappa
    real(kind=rp) :: tau

    tau = (kappa*magu/log(h/z0))**2
  end function tau_neutral

  function heat_flux_neutral(ti, ts, Ri_b, h, magu, z0h, Pr,&
       l, utau, kappa) result(heat_flux)
    real(kind=rp), intent(in) :: ts, ti, Ri_b, h, magu
    real(kind=rp), intent(in) :: z0h, Pr, l, utau, kappa
    real(kind=rp) :: heat_flux

    heat_flux = kappa*utau * (ts - ti)/(Pr*log(h/z0h))
  end function heat_flux_neutral

end module richardson_cpu
