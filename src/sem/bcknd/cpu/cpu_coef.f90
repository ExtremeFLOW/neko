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
!> CPU kernels building the SEM mapping data
!!
!! Each routine builds one quantity from plain arrays, so that a type other
!! than coef_t can assemble the subset of the mapping data it needs without
!! duplicating the arithmetic. coef_t wraps these, see coefs.
!!
!! The pipeline, in dependency order:
!!  1. cpu_coef_generate_dxyzdrst(): \f$ \partial(x,y,z)/\partial(r,s,t) \f$
!!     from the nodal coordinates.
!!  2. cpu_coef_generate_jac(): the Jacobian \f$ J \f$, from step 1. Its
!!     inverse is math::invers2().
!!  3. cpu_coef_generate_drstdxyz(): \f$ J\,\partial(r,s,t)/\partial(x,y,z)
!!     \f$, the cofactors of step 1. These are *not* divided by \f$ J \f$.
!!  4. cpu_coef_generate_geo(): \f$ G_{ij} \f$, from step 3 and \f$ 1/J \f$.
!!  5. cpu_coef_generate_mass(): the mass matrix \f$ B \f$, from \f$ J \f$.
!!  6. cpu_coef_generate_area_and_normal(): facet areas and unit normals,
!!     from step 1.
!!
!! Arrays are indexed (i,j,k,e) or flattened to (n), with n the number of
!! local GLL points, and are passed by sequence association.
module cpu_coef
  use num_types, only : rp
  use math, only : rzero, rone, copy, chsign, addcol3, subcol3, NEKO_EPS
  use mxm_wrapper, only : mxm
  implicit none
  private

  public :: cpu_coef_generate_dxyzdrst, cpu_coef_generate_jac, &
       cpu_coef_generate_drstdxyz, cpu_coef_generate_geo, &
       cpu_coef_generate_mass, cpu_coef_generate_area_and_normal

contains

  !> Derivatives of the physical coordinates with respect to the reference
  !! coordinates, \f$ \partial(x,y,z)/\partial(r,s,t) \f$
  !!
  !! In 2D the t derivatives are set to those of the identity map,
  !! \f$ \partial z/\partial t = 1 \f$ and the rest zero.
  !! @param x, y, z Nodal coordinates.
  !! @param dx Derivative matrix in r.
  !! @param dyt, dzt Transposed derivative matrices in s and t.
  !! @param gdim Geometric dimension of the mesh.
  subroutine cpu_coef_generate_dxyzdrst(dxdr, dydr, dzdr, dxds, dyds, dzds, &
       dxdt, dydt, dzdt, x, y, z, dx, dyt, dzt, lx, ly, lz, nel, gdim)
    integer, intent(in) :: lx, ly, lz, nel, gdim
    real(kind=rp), dimension(lx, ly, lz, nel), intent(inout) :: &
         dxdr, dydr, dzdr, dxds, dyds, dzds, dxdt, dydt, dzdt
    real(kind=rp), dimension(lx, ly, lz, nel), intent(in) :: x, y, z
    real(kind=rp), intent(in) :: dx(lx, lx), dyt(ly, ly), dzt(lz, lz)
    integer :: e, k, lxy, lyz

    lxy = lx * ly
    lyz = ly * lz

    !$omp parallel do private(k)
    do e = 1, nel
       call mxm(dx, lx, x(1,1,1,e), lx, dxdr(1,1,1,e), lyz)
       call mxm(dx, lx, y(1,1,1,e), lx, dydr(1,1,1,e), lyz)
       call mxm(dx, lx, z(1,1,1,e), lx, dzdr(1,1,1,e), lyz)

       do k = 1, lz
          call mxm(x(1,1,k,e), lx, dyt, ly, dxds(1,1,k,e), ly)
          call mxm(y(1,1,k,e), lx, dyt, ly, dyds(1,1,k,e), ly)
          call mxm(z(1,1,k,e), lx, dyt, ly, dzds(1,1,k,e), ly)
       end do

       if (gdim .eq. 3) then
          call mxm(x(1,1,1,e), lxy, dzt, lz, dxdt(1,1,1,e), lz)
          call mxm(y(1,1,1,e), lxy, dzt, lz, dydt(1,1,1,e), lz)
          call mxm(z(1,1,1,e), lxy, dzt, lz, dzdt(1,1,1,e), lz)
       else
          call rzero(dxdt(1,1,1,e), lxy)
          call rzero(dydt(1,1,1,e), lxy)
          call rone(dzdt(1,1,1,e), lxy)
       end if
    end do
    !$omp end parallel do

  end subroutine cpu_coef_generate_dxyzdrst

  !> Jacobian of the map from the reference element,
  !! \f$ J = \det\,\partial(x,y,z)/\partial(r,s,t) \f$
  !! @param n Number of points.
  !! @param gdim Geometric dimension of the mesh.
  subroutine cpu_coef_generate_jac(jac, dxdr, dydr, dzdr, dxds, dyds, dzds, &
       dxdt, dydt, dzdt, n, gdim)
    integer, intent(in) :: n, gdim
    real(kind=rp), dimension(n), intent(inout) :: jac
    real(kind=rp), dimension(n), intent(in) :: &
         dxdr, dydr, dzdr, dxds, dyds, dzds, dxdt, dydt, dzdt
    integer :: i

    if (gdim .eq. 2) then
       call rzero(jac, n)
       call addcol3(jac, dxdr, dyds, n)
       call subcol3(jac, dxds, dydr, n)
    else
       !$omp parallel do simd
       do i = 1, n
          jac(i) = 0.0_rp
          jac(i) = jac(i) + ( dxdr(i) * dyds(i) * dzdt(i) )
          jac(i) = jac(i) + ( dxdt(i) * dydr(i) * dzds(i) )
          jac(i) = jac(i) + ( dxds(i) * dydt(i) * dzdr(i) )
          jac(i) = jac(i) - ( dxdr(i) * dydt(i) * dzds(i) )
          jac(i) = jac(i) - ( dxds(i) * dydr(i) * dzdt(i) )
          jac(i) = jac(i) - ( dxdt(i) * dyds(i) * dzdr(i) )
       end do
       !$omp end parallel do simd
    end if

  end subroutine cpu_coef_generate_jac

  !> Derivatives of the reference coordinates with respect to the physical
  !! coordinates, scaled by the Jacobian, \f$ J\,\partial(r,s,t)/
  !! \partial(x,y,z) \f$
  !!
  !! These are the cofactors of \f$ \partial(x,y,z)/\partial(r,s,t) \f$.
  !! Multiply by \f$ 1/J \f$ for the derivatives themselves.
  !!
  !! In 2D dtdx and dtdy are not written.
  !! @param n Number of points.
  !! @param gdim Geometric dimension of the mesh.
  subroutine cpu_coef_generate_drstdxyz(drdx, drdy, drdz, dsdx, dsdy, dsdz, &
       dtdx, dtdy, dtdz, dxdr, dydr, dzdr, dxds, dyds, dzds, &
       dxdt, dydt, dzdt, n, gdim)
    integer, intent(in) :: n, gdim
    real(kind=rp), dimension(n), intent(inout) :: &
         drdx, drdy, drdz, dsdx, dsdy, dsdz, dtdx, dtdy, dtdz
    real(kind=rp), dimension(n), intent(in) :: &
         dxdr, dydr, dzdr, dxds, dyds, dzds, dxdt, dydt, dzdt
    integer :: i

    if (gdim .eq. 2) then
       call copy(drdx, dyds, n)
       call copy(drdy, dxds, n)
       call chsign(drdy, n)
       call copy(dsdx, dydr, n)
       call chsign(dsdx, n)
       call copy(dsdy, dxdr, n)
       call rzero(drdz, n)
       call rzero(dsdz, n)
       call rone(dtdz, n)
    else
       !$omp parallel do simd
       do i = 1, n
          drdx(i) = dyds(i) * dzdt(i) - dydt(i) * dzds(i)
          drdy(i) = dxdt(i) * dzds(i) - dxds(i) * dzdt(i)
          drdz(i) = dxds(i) * dydt(i) - dxdt(i) * dyds(i)

          dsdx(i) = dydt(i) * dzdr(i) - dydr(i) * dzdt(i)
          dsdy(i) = dxdr(i) * dzdt(i) - dxdt(i) * dzdr(i)
          dsdz(i) = dxdt(i) * dydr(i) - dxdr(i) * dydt(i)

          dtdx(i) = dydr(i) * dzds(i) - dyds(i) * dzdr(i)
          dtdy(i) = dxds(i) * dzdr(i) - dxdr(i) * dzds(i)
          dtdz(i) = dxdr(i) * dyds(i) - dxds(i) * dydr(i)
       end do
       !$omp end parallel do simd
    end if

  end subroutine cpu_coef_generate_drstdxyz

  !> Geometric factors \f$ G_{ij} \f$ of the stiffness matrix
  !!
  !! \f$ G_{ij} = w_3 J \sum_k (\partial r_i/\partial x_k)
  !! (\partial r_j/\partial x_k) \f$, from the Jacobian scaled derivatives of
  !! cpu_coef_generate_drstdxyz() and \f$ 1/J \f$. In 2D, G33, G13 and G23 are
  !! zero.
  !! @param jacinv Inverse of the Jacobian.
  !! @param w3 Tensor product quadrature weights.
  !! @param lxyz Number of points per element.
  !! @param gdim Geometric dimension of the mesh.
  subroutine cpu_coef_generate_geo(G11, G12, G13, G22, G23, G33, &
       drdx, drdy, drdz, dsdx, dsdy, dsdz, dtdx, dtdy, dtdz, &
       jacinv, w3, lxyz, nel, gdim)
    integer, intent(in) :: lxyz, nel, gdim
    real(kind=rp), dimension(lxyz, nel), intent(inout) :: &
         G11, G12, G13, G22, G23, G33
    real(kind=rp), dimension(lxyz, nel), intent(in) :: &
         drdx, drdy, drdz, dsdx, dsdy, dsdz, dtdx, dtdy, dtdz, jacinv
    real(kind=rp), intent(in) :: w3(lxyz)
    integer :: e, i

    if (gdim .eq. 2) then

       do concurrent (e = 1:nel)
          do concurrent (i = 1:lxyz)
             G11(i,e) = drdx(i,e) * drdx(i,e) + drdy(i,e) * drdy(i,e)
             G22(i,e) = dsdx(i,e) * dsdx(i,e) + dsdy(i,e) * dsdy(i,e)
             G12(i,e) = drdx(i,e) * dsdx(i,e) + drdy(i,e) * dsdy(i,e)

             G11(i,e) = G11(i,e) * jacinv(i,e)
             G22(i,e) = G22(i,e) * jacinv(i,e)
             G12(i,e) = G12(i,e) * jacinv(i,e)
             G33(i,e) = 0.0_rp
             G13(i,e) = 0.0_rp
             G23(i,e) = 0.0_rp

             G11(i,e) = G11(i,e) * w3(i)
             G22(i,e) = G22(i,e) * w3(i)
             G12(i,e) = G12(i,e) * w3(i)
          end do
       end do

    else

       !$omp parallel do private(i)
       do e = 1, nel
          do concurrent (i = 1:lxyz)
             G11(i,e) = drdx(i,e) * drdx(i,e) &
                  + drdy(i,e) * drdy(i,e) &
                  + drdz(i,e) * drdz(i,e)

             G22(i,e) = dsdx(i,e) * dsdx(i,e) &
                  + dsdy(i,e) * dsdy(i,e) &
                  + dsdz(i,e) * dsdz(i,e)

             G33(i,e) = dtdx(i,e) * dtdx(i,e) &
                  + dtdy(i,e) * dtdy(i,e) &
                  + dtdz(i,e) * dtdz(i,e)

             G12(i,e) = drdx(i,e) * dsdx(i,e) &
                  + drdy(i,e) * dsdy(i,e) &
                  + drdz(i,e) * dsdz(i,e)

             G13(i,e) = drdx(i,e) * dtdx(i,e) &
                  + drdy(i,e) * dtdy(i,e) &
                  + drdz(i,e) * dtdz(i,e)

             G23(i,e) = dsdx(i,e) * dtdx(i,e) &
                  + dsdy(i,e) * dtdy(i,e) &
                  + dsdz(i,e) * dtdz(i,e)

             G11(i,e) = G11(i,e) * jacinv(i,e) * w3(i)
             G22(i,e) = G22(i,e) * jacinv(i,e) * w3(i)
             G33(i,e) = G33(i,e) * jacinv(i,e) * w3(i)
             G12(i,e) = G12(i,e) * jacinv(i,e) * w3(i)
             G13(i,e) = G13(i,e) * jacinv(i,e) * w3(i)
             G23(i,e) = G23(i,e) * jacinv(i,e) * w3(i)
          end do
       end do
       !$omp end parallel do

    end if

  end subroutine cpu_coef_generate_geo

  !> Diagonal mass matrix \f$ B = w_3 J \f$
  !! @todo Axisymmetric elements need a different weighting.
  !! @param w3 Tensor product quadrature weights.
  !! @param lxyz Number of points per element.
  subroutine cpu_coef_generate_mass(B, jac, w3, lxyz, nel)
    integer, intent(in) :: lxyz, nel
    real(kind=rp), dimension(lxyz, nel), intent(inout) :: B
    real(kind=rp), dimension(lxyz, nel), intent(in) :: jac
    real(kind=rp), intent(in) :: w3(lxyz)
    integer :: e, i

    !$omp parallel do private(i)
    do e = 1, nel
       do concurrent (i = 1:lxyz)
          B(i,e) = jac(i,e) * w3(i)
       end do
    end do
    !$omp end parallel do

  end subroutine cpu_coef_generate_mass

  !> Facet areas and outward unit normals
  !!
  !! Facets are numbered 1 to 6 as r = -1, r = 1, s = -1, s = 1, t = -1,
  !! t = 1, and facet points (j,k) run over the two remaining reference
  !! directions in order. Assumes lx = ly = lz.
  !! @param wx, wy, wz Quadrature weights in r, s and t.
  subroutine cpu_coef_generate_area_and_normal(area, nx, ny, nz, &
       dxdr, dydr, dzdr, dxds, dyds, dzds, dxdt, dydt, dzdt, &
       wx, wy, wz, lx, nel)
    integer, intent(in) :: lx, nel
    real(kind=rp), dimension(lx, lx, 6, nel), intent(inout) :: &
         area, nx, ny, nz
    real(kind=rp), dimension(lx, lx, lx, nel), intent(in) :: &
         dxdr, dydr, dzdr, dxds, dyds, dzds, dxdt, dydt, dzdt
    real(kind=rp), intent(in) :: wx(lx), wy(lx), wz(lx)
    real(kind=rp), allocatable :: a(:,:,:,:), b(:,:,:,:), c(:,:,:,:)
    real(kind=rp), allocatable :: dot(:,:,:,:)
    real(kind=rp) :: weight, len
    integer :: e, i, j, k, n

    n = lx * lx * lx * nel

    allocate(a(lx, lx, lx, nel))
    allocate(b(lx, lx, lx, nel))
    allocate(c(lx, lx, lx, nel))
    allocate(dot(lx, lx, lx, nel))

    !$omp parallel private (e, i, j, k, weight, len)

    ! ds x dt
    !$omp do simd
    do i = 1, n
       a(i,1,1,1) = dyds(i,1,1,1) * dzdt(i,1,1,1) &
            - dzds(i,1,1,1) * dydt(i,1,1,1)

       b(i,1,1,1) = dzds(i,1,1,1) * dxdt(i,1,1,1) &
            - dxds(i,1,1,1) * dzdt(i,1,1,1)

       c(i,1,1,1) = dxds(i,1,1,1) * dydt(i,1,1,1) &
            - dyds(i,1,1,1) * dxdt(i,1,1,1)
    end do
    !$omp end do simd
    !$omp do simd
    do i = 1, n
       dot(i,1,1,1) = a(i,1,1,1) * a(i,1,1,1) &
            + b(i,1,1,1) * b(i,1,1,1) &
            + c(i,1,1,1) * c(i,1,1,1)
    end do
    !$omp end do simd
    !$omp do
    do e = 1, nel
       do concurrent (k = 1:lx)
          do concurrent (j = 1:lx)
             weight = wy(j) * wz(k)
             area(j, k, 2, e) = sqrt(dot(lx, j, k, e)) * weight
             area(j, k, 1, e) = sqrt(dot(1, j, k, e)) * weight
             nx(j, k, 1, e) = -a(1, j, k, e)
             nx(j, k, 2, e) = a(lx, j, k, e)
             ny(j, k, 1, e) = -b(1, j, k, e)
             ny(j, k, 2, e) = b(lx, j, k, e)
             nz(j, k, 1, e) = -c(1, j, k, e)
             nz(j, k, 2, e) = c(lx, j, k, e)
          end do
       end do
    end do
    !$omp end do

    ! dr x dt
    !$omp do simd
    do i = 1, n
       a(i,1,1,1) = dydr(i,1,1,1) * dzdt(i,1,1,1) &
            - dzdr(i,1,1,1) * dydt(i,1,1,1)

       b(i,1,1,1) = dzdr(i,1,1,1) * dxdt(i,1,1,1) &
            - dxdr(i,1,1,1) * dzdt(i,1,1,1)

       c(i,1,1,1) = dxdr(i,1,1,1) * dydt(i,1,1,1) &
            - dydr(i,1,1,1) * dxdt(i,1,1,1)
    end do
    !$omp end do simd
    !$omp do simd
    do i = 1, n
       dot(i,1,1,1) = a(i,1,1,1) * a(i,1,1,1) &
            + b(i,1,1,1) * b(i,1,1,1) &
            + c(i,1,1,1) * c(i,1,1,1)
    end do
    !$omp end do simd
    !$omp do
    do e = 1, nel
       do concurrent (k = 1:lx)
          do concurrent (j = 1:lx)
             weight = wx(j) * wz(k)
             area(j, k, 3, e) = sqrt(dot(j, 1, k, e)) * weight
             area(j, k, 4, e) = sqrt(dot(j, lx, k, e)) * weight
             nx(j, k, 3, e) = a(j, 1, k, e)
             nx(j, k, 4, e) = -a(j, lx, k, e)
             ny(j, k, 3, e) = b(j, 1, k, e)
             ny(j, k, 4, e) = -b(j, lx, k, e)
             nz(j, k, 3, e) = c(j, 1, k, e)
             nz(j, k, 4, e) = -c(j, lx, k, e)
          end do
       end do
    end do
    !$omp end do

    ! dr x ds
    !$omp do simd
    do i = 1, n
       a(i,1,1,1) = dydr(i,1,1,1) * dzds(i,1,1,1) &
            - dzdr(i,1,1,1) * dyds(i,1,1,1)

       b(i,1,1,1) = dzdr(i,1,1,1) * dxds(i,1,1,1) &
            - dxdr(i,1,1,1) * dzds(i,1,1,1)

       c(i,1,1,1) = dxdr(i,1,1,1) * dyds(i,1,1,1) &
            - dydr(i,1,1,1) * dxds(i,1,1,1)
    end do
    !$omp end do simd
    !$omp do simd
    do i = 1, n
       dot(i,1,1,1) = a(i,1,1,1) * a(i,1,1,1) &
            + b(i,1,1,1) * b(i,1,1,1) &
            + c(i,1,1,1) * c(i,1,1,1)
    end do
    !$omp end do simd
    !$omp do
    do e = 1, nel
       do concurrent (k = 1:lx)
          do concurrent (j = 1:lx)
             weight = wx(j) * wy(k)
             area(j, k, 5, e) = sqrt(dot(j, k, 1, e)) * weight
             area(j, k, 6, e) = sqrt(dot(j, k, lx, e)) * weight
             nx(j, k, 5, e) = -a(j, k, 1, e)
             nx(j, k, 6, e) = a(j, k, lx, e)
             ny(j, k, 5, e) = -b(j, k, 1, e)
             ny(j, k, 6, e) = b(j, k, lx, e)
             nz(j, k, 5, e) = -c(j, k, 1, e)
             nz(j, k, 6, e) = c(j, k, lx, e)
          end do
       end do
    end do
    !$omp end do

    ! Normalize
    !$omp do
    do j = 1, size(nz)
       len = sqrt(nx(j,1,1,1)**2 + ny(j,1,1,1)**2 + nz(j,1,1,1)**2)
       if (len .gt. NEKO_EPS) then
          nx(j,1,1,1) = nx(j,1,1,1) / len
          ny(j,1,1,1) = ny(j,1,1,1) / len
          nz(j,1,1,1) = nz(j,1,1,1) / len
       end if
    end do
    !$omp end do
    !$omp end parallel

    deallocate(dot)
    deallocate(c)
    deallocate(b)
    deallocate(a)

  end subroutine cpu_coef_generate_area_and_normal

end module cpu_coef
