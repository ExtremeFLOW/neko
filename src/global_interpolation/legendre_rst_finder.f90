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

module legendre_rst_finder
  use num_types, only: rp, dp, xp
  use neko_config, only : NEKO_BCKND_DEVICE
  use device, only : HOST_TO_DEVICE, DEVICE_TO_HOST
  use space, only: space_t
  use utils, only: neko_error, neko_warning
  use vector, only: vector_t
  use matrix, only: matrix_t
  use math, only: NEKO_EPS, matinv39
  use tensor_cpu, only: tnsr3d_cpu
  use device_local_interpolation, only: device_find_rst_legendre
  use, intrinsic :: iso_c_binding, only: c_ptr, c_null_ptr
  use device, only: device_alloc, device_free, device_memcpy, &
       device_get_ptr, glb_cmd_queue
  use device_math, only: device_vlsc3
  implicit none
  private

  !> Largest n for which tnsr3d_interp_grad_cpu uses fixed-size work space.
  integer, parameter :: tnsr3d_ig_nmax = 16

  !> Type to compute local element (rst) coordinates
  !! for a gives set points in physical (xyz) space on a SEM grid.
  type, public :: legendre_rst_finder_t
     type(vector_t) :: x_hat, y_hat, z_hat
     type(space_t), pointer :: Xh => Null()
     integer :: nelv = 0
     real(kind=rp) :: tol = NEKO_EPS
     integer :: max_iter = 10
   contains
     procedure, pass(this) :: init => legendre_rst_finder_init
     procedure, pass(this) :: free => legendre_rst_finder_free
     procedure, pass(this) :: find => legendre_rst_finder_find
  end type legendre_rst_finder_t

contains

  subroutine legendre_rst_finder_init(this, x, y, z, nelv, Xh, tol, max_iter)
    class(legendre_rst_finder_t), intent(inout) :: this
    type(space_t), target, intent(in) :: Xh
    integer, intent(in) :: nelv
    real(kind=rp), intent(in), dimension(nelv*Xh%lxyz) :: x, y, z
    real(kind=dp), intent(in), optional :: tol
    integer, intent(in), optional :: max_iter

    call this%free()

    if (present(tol)) then
       if (tol < NEKO_EPS) then
          call neko_error('Tolerance for the Legendre finder is too small')
       end if
       this%tol = tol

    else
       this%tol = NEKO_EPS
    end if
    if (present(max_iter)) then
       if (max_iter < 1) then
          call neko_error('Max iterations for the Legendre finder is too small')
       end if
       this%max_iter = max_iter
    else
       this%max_iter = 10
    end if

    this%Xh => Xh
    this%nelv = nelv

    call this%x_hat%init(nelv*Xh%lxyz)
    call this%y_hat%init(nelv*Xh%lxyz)
    call this%z_hat%init(nelv*Xh%lxyz)

    call tnsr3d_cpu(this%x_hat%x, Xh%lx, x, &
         Xh%lx, Xh%vinv, &
         Xh%vinvt, Xh%vinvt, nelv)
    call tnsr3d_cpu(this%y_hat%x, Xh%lx, y, &
         Xh%lx, Xh%vinv, &
         Xh%vinvt, Xh%vinvt, nelv)
    call tnsr3d_cpu(this%z_hat%x, Xh%lx, z, &
         Xh%lx, Xh%vinv, &
         Xh%vinvt, Xh%vinvt, nelv)

    !> Copy the data to the device (if device exists)
    call this%x_hat%copy_from(HOST_TO_DEVICE, .false.)
    call this%y_hat%copy_from(HOST_TO_DEVICE, .false.)
    call this%z_hat%copy_from(HOST_TO_DEVICE, .false.)

  end subroutine legendre_rst_finder_init

  subroutine legendre_rst_finder_free(this)
    class(legendre_rst_finder_t), intent(inout) :: this

    call this%x_hat%free()
    call this%y_hat%free()
    call this%z_hat%free()

    this%Xh => Null()

  end subroutine legendre_rst_finder_free

!> Given a set of element candidates containing
!! the given points and computes the local RST coordinates for those points.
!! This subroutine supports both CPU and device (GPU) execution, depending
!! on the configugered backend of `NEKO_BCKND_DEVICE`.
!! @param this An instance of the `legendre_rst_finder_t` class.
!! @param rst_local_cand A matrix to store the local RST coordinates
!! of the candidate points.
!! @param x_t A vector containing the x-coordinates of the target points.
!! @param y_t A vector containing the y-coordinates of the target points.
!! @param z_t A vector containing the z-coordinates of the target points.
!! @param el_cands An array with the indices of the candidate elements.
!! @param n_point_cand The number of candidate points to process.
!! @param resx A vector to store the residuals in the x-direction.
!! @param resy A vector to store the residuals in the y-direction.
!! @param resz A vector to store the residuals in the z-direction.
  subroutine legendre_rst_finder_find(this, rst_local_cand, x_t, y_t, z_t, &
       el_cands, n_point_cand, resx, resy, resz)
    class(legendre_rst_finder_t), intent(inout) :: this
    type(matrix_t), intent(inout) :: rst_local_cand
    type(vector_t), intent(in) :: x_t, y_t, z_t
    integer, intent(in) :: n_point_cand
    integer, intent(inout) :: el_cands(:)
    type(vector_t), intent(inout) :: resx, resy, resz
    type(c_ptr) :: el_cands_d = c_null_ptr

    !> Find the elements that contain the points
    if (n_point_cand .lt. 1) return

    rst_local_cand = 0.0_rp

    if (NEKO_BCKND_DEVICE .eq. 1) then
       el_cands_d = device_get_ptr(el_cands)
       call find_rst_legendre_device(this, rst_local_cand%x_d, &
            x_t%x_d, y_t%x_d, z_t%x_d, &
            el_cands_d, n_point_cand, &
            resx%x_d, resy%x_d, resz%x_d)

    else
       call find_rst_legendre_cpu(this, rst_local_cand%x, x_t%x, y_t%x, z_t%x, &
            el_cands, n_point_cand, &
            resx%x, resy%x, resz%x)

    end if

  end subroutine legendre_rst_finder_find

  !> Using the Legendre polynomials to find the rst coordinates on GPU.
  !! @param rst holds the computed rst values
  !! @param pt_{x,y,z} are the xyz coords of the points
  !! @param el_list are the elements in which we look for rst
  !! @param n_pts the number of points
  !! @param res{x,y,z} are the difference between pt_{xyz} and xyz
  subroutine find_rst_legendre_device(this, rst, pt_x, pt_y, pt_z, &
       el_list, n_pts, resx, resy, resz)
    type(legendre_rst_finder_t), intent(inout) :: this
    type(c_ptr), intent(inout) :: rst
    type(c_ptr), intent(in) :: pt_x, pt_y, pt_z
    type(c_ptr), intent(in) :: el_list
    type(c_ptr), intent(inout) :: resx, resy, resz
    integer, intent(in) :: n_pts
    type(vector_t) :: conv_pts
    integer :: iter
    logical :: converged
    real(kind=rp) :: conv_sum

    if (n_pts .eq. 0) return

    call conv_pts%init(n_pts)

    conv_pts = 1.0_rp

    iter = 0
    converged = .false.
    !Iterate until found, not heavily optimized
    do while (.not. converged)
       iter = iter + 1
       call device_find_rst_legendre(rst, pt_x, pt_y, pt_z, &
            this%x_hat%x_d, this%y_hat%x_d, this%z_hat%x_d, &
            resx, resy, resz, &
            this%Xh%lx,el_list, n_pts, this%tol, &
            conv_pts%x_d)
       !This can be made more approriate... avoid memcpy at least
       conv_sum = device_vlsc3(conv_pts%x_d,conv_pts%x_d,conv_pts%x_d,n_pts)
       converged = conv_sum .lt. 0.5
       !print *, conv_sum
       if( iter .ge. this%max_iter) converged = .true.
    end do

    call conv_pts%free()
  end subroutine find_rst_legendre_device

  !> Using the Legendre polynomials to find the rst coordinates.
  !! @param rst holds the computed rst values
  !! @param pt_{x,y,z} are the xyz coords of the points
  !! @param el_list are the elements in which we look for rst
  !! @param n_pts the number of points
  !! @param res{x,y,z} are the difference between pt_{xyz} and xyz
  subroutine find_rst_legendre_cpu(this, rst, pt_x, pt_y, pt_z, &
       el_list, n_pts, resx, resy, resz)
    type(legendre_rst_finder_t), intent(inout) :: this
    integer, intent(in) :: n_pts
    real(kind=rp), intent(inout) :: rst(3, n_pts)
    real(kind=rp), intent(in) :: pt_x(n_pts)
    real(kind=rp), intent(in) :: pt_y(n_pts)
    real(kind=rp), intent(in) :: pt_z(n_pts)
    real(kind=rp), intent(inout) :: resx(n_pts)
    real(kind=rp), intent(inout) :: resy(n_pts)
    real(kind=rp), intent(inout) :: resz(n_pts)
    integer, intent(in) :: el_list(n_pts)
    real(kind=rp) :: r_legendre(1, this%Xh%lx)
    real(kind=rp) :: s_legendre(this%Xh%lx, 1)
    real(kind=rp) :: t_legendre(this%Xh%lx, 1)
    real(kind=rp) :: dr_legendre(1, this%Xh%lx)
    real(kind=rp) :: ds_legendre(this%Xh%lx, 1)
    real(kind=rp) :: dt_legendre(this%Xh%lx, 1)
    real(kind=rp) :: jac(3,3)
    real(kind=xp) :: rst_d(3), jacinv(3,3)
    integer :: conv_pts
    logical :: converged
    integer :: i, j, e, e_end, iter, lx



    lx = this%Xh%lx
    if (n_pts .lt. 1) return

    rst = 0.0_rp
    ! If performance critical we should do multiple points at the time
    ! Currently we do one point at the time
    do i = 1, n_pts
       iter = 0
       converged = .false.
       ! Coefficient range of the candidate element (el_list is zero-based),
       ! fixed for the whole Newton solve
       e = el_list(i) * this%Xh%lxyz + 1
       e_end = e + this%Xh%lxyz - 1
       do while (.not. converged)
          iter = iter + 1
          ! Compute legendre polynomials in this rst coordinate
          r_legendre(1, 1) = 1.0
          r_legendre(1, 2) = rst(1,i)
          s_legendre(1, 1) = 1.0
          s_legendre(2, 1) = rst(2,i)
          t_legendre(1, 1) = 1.0
          t_legendre(2, 1) = rst(3,i)
          dr_legendre(1, 1) = 0.0
          dr_legendre(1, 2) = 1.0
          ds_legendre(1, 1) = 0.0
          ds_legendre(2, 1) = 1.0
          dt_legendre(1, 1) = 0.0
          dt_legendre(2, 1) = 1.0
          do j = 2, lx-1
             r_legendre(1, j+1) = ((2.0_xp*(j-1.0_xp)+1.0_xp) * rst(1,i) &
                  * r_legendre(1, j) - (j-1.0_xp) &
                  * r_legendre(1, j-1)) / (real(j,xp))
             s_legendre(j+1, 1) = ((2.0_xp*(j-1.0_xp)+1.0_xp) * rst(2,i) &
                  * s_legendre(j, 1) - (j-1.0_xp) &
                  * s_legendre(j-1, 1))/(real(j,xp))
             t_legendre(j+1, 1) = ((2.0_xp*(j-1.0_xp)+1.0_xp) * rst(3,i) &
                  * t_legendre(j, 1) - (j-1.0_xp) &
                  * t_legendre(j-1, 1))/(real(j,xp))
             dr_legendre(1, j+1) = ((j-1.0_xp)+1.0_xp) * r_legendre(1, j) &
                  + rst(1,i)*dr_legendre(1, j)
             ds_legendre(j+1, 1) = ((j-1.0_xp)+1.0_xp) * s_legendre(j, 1) &
                  + rst(2,i)*ds_legendre(j, 1)
             dt_legendre(j+1, 1) = ((j-1.0_xp)+1.0_xp) * t_legendre(j, 1) &
                  + rst(3,i)*dt_legendre(j, 1)
          end do
          ! Compute the current xyz value and the jacobian,
          ! jac(d, c) = d(x_c)/d(r_d), in one fused pass per coordinate.
          ! The element's coefficients are passed in place: x is
          ! allocatable, so the sections are contiguous and no copy is made.
          call tnsr3d_interp_grad_cpu(this%x_hat%x(e:e_end), lx, &
               r_legendre, s_legendre, t_legendre, &
               dr_legendre, ds_legendre, dt_legendre, &
               resx(i), jac(1,1), jac(2,1), jac(3,1))
          call tnsr3d_interp_grad_cpu(this%y_hat%x(e:e_end), lx, &
               r_legendre, s_legendre, t_legendre, &
               dr_legendre, ds_legendre, dt_legendre, &
               resy(i), jac(1,2), jac(2,2), jac(3,2))
          call tnsr3d_interp_grad_cpu(this%z_hat%x(e:e_end), lx, &
               r_legendre, s_legendre, t_legendre, &
               dr_legendre, ds_legendre, dt_legendre, &
               resz(i), jac(1,3), jac(2,3), jac(3,3))
          resx(i) = pt_x(i) - resx(i)
          resy(i) = pt_y(i) - resy(i)
          resz(i) = pt_z(i) - resz(i)
          ! Jacobian inverse
          jacinv = matinv39(jac(1,1), jac(1,2), jac(1,3),&
               jac(2,1), jac(2,2), jac(2,3),&
               jac(3,1), jac(3,2), jac(3,3))
          ! Update direction
          rst_d(1) = (resx(i)*jacinv(1,1) &
               + jacinv(2,1)*resy(i) &
               + jacinv(3,1)*resz(i))
          rst_d(2) = (resx(i)*jacinv(1,2) &
               + jacinv(2,2)*resy(i) &
               + jacinv(3,2)*resz(i))
          rst_d(3) = (resx(i)*jacinv(1,3) &
               + jacinv(2,3)*resy(i) &
               + jacinv(3,3)*resz(i))

          conv_pts = 0
          if (norm2(real(rst_d,xp)) .le. this%tol) then
             conv_pts = 1
          end if
          if (norm2(real(rst_d,xp)) .gt. 4.0) then
             conv_pts = 1
          end if
          ! Update rst coordinates
          rst(1,i) = rst(1,i) + rst_d(1)
          rst(2,i) = rst(2,i) + rst_d(2)
          rst(3,i) = rst(3,i) + rst_d(3)

          converged = conv_pts .eq. 1
          if (iter .ge. this%max_iter) converged = .true.
       end do
    end do
  end subroutine find_rst_legendre_cpu

  !> Evaluate a field and its three reference-space derivatives at one point.
  !! @details Computes, for the single-element coefficients \f$ u_{ijk} \f$,
  !! \f[ u = \sum_{ijk} u_{ijk} r_i s_j t_k, \quad
  !!     \partial_r u = \sum_{ijk} u_{ijk} r'_i s_j t_k, \f]
  !! and likewise \f$ \partial_s u \f$ and \f$ \partial_t u \f$. Equivalent to
  !! four calls of tnsr3d_el_cpu with @a nv = 1, but the contractions shared by
  !! the four results are computed only once (sum factorisation, as in
  !! `tensor_ig3` of GSLIB):
  !! \f[ a_{ij} = \sum_k u_{ijk} t_k, \quad b_{ij} = \sum_k u_{ijk} t'_k, \f]
  !! \f[ c_i = \sum_j a_{ij} s_j, \quad d_i = \sum_j a_{ij} s'_j, \quad
  !!     e_i = \sum_j b_{ij} s_j, \f]
  !! \f[ u = \sum_i c_i r_i, \quad \partial_r u = \sum_i c_i r'_i, \quad
  !!     \partial_s u = \sum_i d_i r_i, \quad \partial_t u = \sum_i e_i r_i. \f]
  !! This costs \f$ 2n^3 + 3n^2 + 4n \f$ multiply-adds instead of
  !! \f$ 4(n^3 + n^2 + n) \f$. The slowest index is contracted first so that
  !! every inner loop runs with unit stride over the leading index. The basis
  !! values are arbitrary, so the routine works for any (curved) element and
  !! any point, including points outside the reference element.
  !! @note Contains no OpenMP and is marked `!OCL SERIAL`, since it is called
  !! per point from within find_rst_legendre_cpu.
  !! @param u Input coefficients, n*n*n values.
  !! @param n Number of coefficients per direction (polynomial order + 1).
  !! @param r Basis along the first reference direction, n values.
  !! @param s Basis along the second reference direction, n values.
  !! @param t Basis along the third reference direction, n values.
  !! @param dr Derivative of @a r, n values.
  !! @param ds Derivative of @a s, n values.
  !! @param dt Derivative of @a t, n values.
  !! @param v Interpolated value.
  !! @param dvdr Derivative of the interpolated value with respect to r.
  !! @param dvds Derivative of the interpolated value with respect to s.
  !! @param dvdt Derivative of the interpolated value with respect to t.
  !OCL SERIAL
  subroutine tnsr3d_interp_grad_cpu(u, n, r, s, t, dr, ds, dt, &
       v, dvdr, dvds, dvdt)
    integer, intent(in) :: n
    real(kind=rp), intent(in) :: u(n*n*n)
    real(kind=rp), intent(in) :: r(n), s(n), t(n)
    real(kind=rp), intent(in) :: dr(n), ds(n), dt(n)
    real(kind=rp), intent(out) :: v, dvdr, dvds, dvdt
    ! Fixed-size work space: automatic arrays sized by n end up on the heap
    ! with some compilers, which costs more than the arithmetic here
    real(kind=rp) :: a(tnsr3d_ig_nmax**2), b(tnsr3d_ig_nmax**2)
    real(kind=rp) :: c(tnsr3d_ig_nmax), d(tnsr3d_ig_nmax), e(tnsr3d_ig_nmax)

    if (n .le. tnsr3d_ig_nmax) then
       call tnsr3d_interp_grad_work_cpu(u, n, r, s, t, dr, ds, dt, &
            v, dvdr, dvds, dvdt, a, b, c, d, e)
    else
       call tnsr3d_interp_grad_large_cpu(u, n, r, s, t, dr, ds, dt, &
            v, dvdr, dvds, dvdt)
    end if

  end subroutine tnsr3d_interp_grad_cpu

  !> tnsr3d_interp_grad_cpu for n above tnsr3d_ig_nmax, with work arrays
  !! sized at run time.
  !OCL SERIAL
  subroutine tnsr3d_interp_grad_large_cpu(u, n, r, s, t, dr, ds, dt, &
       v, dvdr, dvds, dvdt)
    integer, intent(in) :: n
    real(kind=rp), intent(in) :: u(n*n*n)
    real(kind=rp), intent(in) :: r(n), s(n), t(n)
    real(kind=rp), intent(in) :: dr(n), ds(n), dt(n)
    real(kind=rp), intent(out) :: v, dvdr, dvds, dvdt
    real(kind=rp) :: a(n*n), b(n*n), c(n), d(n), e(n)

    call tnsr3d_interp_grad_work_cpu(u, n, r, s, t, dr, ds, dt, &
         v, dvdr, dvds, dvdt, a, b, c, d, e)

  end subroutine tnsr3d_interp_grad_large_cpu

  !> Arithmetic of tnsr3d_interp_grad_cpu, with caller-provided work space.
  !! @param a, b Work, at least n*n values each.
  !! @param c, d, e Work, at least n values each.
  !OCL SERIAL
  subroutine tnsr3d_interp_grad_work_cpu(u, n, r, s, t, dr, ds, dt, &
       v, dvdr, dvds, dvdt, a, b, c, d, e)
    integer, intent(in) :: n
    real(kind=rp), intent(in) :: u(n*n, n)
    real(kind=rp), intent(in) :: r(n), s(n), t(n)
    real(kind=rp), intent(in) :: dr(n), ds(n), dt(n)
    real(kind=rp), intent(out) :: v, dvdr, dvds, dvdt
    real(kind=rp), intent(inout) :: a(n*n), b(n*n), c(n), d(n), e(n)
    real(kind=rp) :: tk, dtk, sj, dsj
    integer :: i, j, k, ij, nn, jj

    nn = n * n

    ! Contract the third direction with t and t', the n^3 part. The
    ! (i, j) pairs are contiguous in u, a and b, so each u(:, k) is
    ! streamed once with unit stride and feeds two multiply-adds. The first
    ! k initialises a and b, so no separate zeroing pass is needed.
    tk = t(1)
    dtk = dt(1)
    do ij = 1, nn
       a(ij) = u(ij, 1) * tk
       b(ij) = u(ij, 1) * dtk
    end do
    do k = 2, n
       tk = t(k)
       dtk = dt(k)
       do ij = 1, nn
          a(ij) = a(ij) + u(ij, k) * tk
          b(ij) = b(ij) + u(ij, k) * dtk
       end do
    end do

    ! Contract the second direction: s on a gives c and s' on a gives d,
    ! s on b gives e. Same unit-stride structure over i.
    sj = s(1)
    dsj = ds(1)
    do i = 1, n
       c(i) = a(i) * sj
       d(i) = a(i) * dsj
       e(i) = b(i) * sj
    end do
    do j = 2, n
       sj = s(j)
       dsj = ds(j)
       jj = n * (j - 1)
       do i = 1, n
          c(i) = c(i) + a(i + jj) * sj
          d(i) = d(i) + a(i + jj) * dsj
          e(i) = e(i) + b(i + jj) * sj
       end do
    end do

    ! Contract the first direction
    v = 0.0_rp
    dvdr = 0.0_rp
    dvds = 0.0_rp
    dvdt = 0.0_rp
    do i = 1, n
       v = v + c(i) * r(i)
       dvdr = dvdr + c(i) * dr(i)
       dvds = dvds + d(i) * r(i)
       dvdt = dvdt + e(i) * r(i)
    end do

  end subroutine tnsr3d_interp_grad_work_cpu

end module legendre_rst_finder
