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
!> Backend-dispatching wrappers of `mathops` for fields.
!! @details Each routine calls the host implementation in `mathops` or the
!! device implementation in `device_mathops`, depending on the backend, so
!! that an operation on several fields runs in a single loop or kernel.
module field_mathops
  use neko_config, only : NEKO_BCKND_DEVICE
  use num_types, only : rp
  use field, only : field_t
  use mathops, only : opchsign, opcolv, opcolv3c, opadd2cm, opadd2col
  use device_mathops, only : device_opchsign, device_opcolv, &
       device_opcolv3c, device_opadd2cm, device_opadd2col
  implicit none
  private

  public :: field_opchsign, field_opcolv, field_opcolv3c, field_opadd2cm, &
       field_opadd2col

contains

  !> Change the sign of the components of a vector field,
  !! \f$ a_i(j) = -a_i(j) \f$.
  !! @param a1 First component of the vector field.
  !! @param a2 Second component of the vector field.
  !! @param a3 Third component of the vector field, not touched when
  !! `gdim` is 2.
  !! @param gdim Number of components to operate on.
  !! @param n Number of points to operate on, defaults to the size of `a1`.
  subroutine field_opchsign(a1, a2, a3, gdim, n)
    type(field_t), intent(inout) :: a1, a2, a3
    integer, intent(in) :: gdim
    integer, intent(in), optional :: n
    integer :: size

    if (present(n)) then
       size = n
    else
       size = a1%size()
    end if

    if (NEKO_BCKND_DEVICE .eq. 1) then
       call device_opchsign(a1%x_d, a2%x_d, a3%x_d, gdim, size)
    else
       call opchsign(a1%x, a2%x, a3%x, gdim, size)
    end if

  end subroutine field_opchsign

  !> Multiply the components of a vector field by a field,
  !! \f$ a_i(j) = a_i(j) c(j) \f$.
  !! @param a1 First component of the vector field.
  !! @param a2 Second component of the vector field.
  !! @param a3 Third component of the vector field, not touched when
  !! `gdim` is 2.
  !! @param c The multiplying field.
  !! @param gdim Number of components to multiply.
  !! @param n Number of points to operate on, defaults to the size of `a1`.
  subroutine field_opcolv(a1, a2, a3, c, gdim, n)
    type(field_t), intent(inout) :: a1, a2, a3
    type(field_t), intent(in) :: c
    integer, intent(in) :: gdim
    integer, intent(in), optional :: n
    integer :: size

    if (present(n)) then
       size = n
    else
       size = a1%size()
    end if

    if (NEKO_BCKND_DEVICE .eq. 1) then
       call device_opcolv(a1%x_d, a2%x_d, a3%x_d, c%x_d, gdim, size)
    else
       call opcolv(a1%x, a2%x, a3%x, c%x, gdim, size)
    end if

  end subroutine field_opcolv

  !> Multiply the components of a vector field by a field and a scalar,
  !! \f$ a_i(j) = b_i(j) c(j) d \f$.
  !! @param a1 First component of the result.
  !! @param a2 Second component of the result.
  !! @param a3 Third component of the result, not touched when `gdim` is 2.
  !! @param b1 First component of the input vector field.
  !! @param b2 Second component of the input vector field.
  !! @param b3 Third component of the input vector field, not used when
  !! `gdim` is 2.
  !! @param c The multiplying field.
  !! @param d The multiplying scalar.
  !! @param gdim Number of components to operate on.
  !! @param n Number of points to operate on, defaults to the size of `a1`.
  subroutine field_opcolv3c(a1, a2, a3, b1, b2, b3, c, d, gdim, n)
    type(field_t), intent(inout) :: a1, a2, a3
    type(field_t), intent(in) :: b1, b2, b3
    type(field_t), intent(in) :: c
    real(kind=rp), intent(in) :: d
    integer, intent(in) :: gdim
    integer, intent(in), optional :: n
    integer :: size

    if (present(n)) then
       size = n
    else
       size = a1%size()
    end if

    if (NEKO_BCKND_DEVICE .eq. 1) then
       call device_opcolv3c(a1%x_d, a2%x_d, a3%x_d, b1%x_d, b2%x_d, b3%x_d, &
            c%x_d, d, size, gdim)
    else
       call opcolv3c(a1%x, a2%x, a3%x, b1%x, b2%x, b3%x, c%x, d, size, gdim)
    end if

  end subroutine field_opcolv3c

  !> Add a vector field multiplied by a scalar to a vector field,
  !! \f$ a_i(j) = a_i(j) + b_i(j) c \f$.
  !! @param a1 First component of the vector field to add to.
  !! @param a2 Second component of the vector field to add to.
  !! @param a3 Third component of the vector field to add to, not touched
  !! when `gdim` is 2.
  !! @param b1 First component of the added vector field.
  !! @param b2 Second component of the added vector field.
  !! @param b3 Third component of the added vector field, not used when
  !! `gdim` is 2.
  !! @param c The multiplying scalar.
  !! @param gdim Number of components to operate on.
  !! @param n Number of points to operate on, defaults to the size of `a1`.
  subroutine field_opadd2cm(a1, a2, a3, b1, b2, b3, c, gdim, n)
    type(field_t), intent(inout) :: a1, a2, a3
    type(field_t), intent(in) :: b1, b2, b3
    real(kind=rp), intent(in) :: c
    integer, intent(in) :: gdim
    integer, intent(in), optional :: n
    integer :: size

    if (present(n)) then
       size = n
    else
       size = a1%size()
    end if

    if (NEKO_BCKND_DEVICE .eq. 1) then
       call device_opadd2cm(a1%x_d, a2%x_d, a3%x_d, b1%x_d, b2%x_d, b3%x_d, &
            c, size, gdim)
    else
       call opadd2cm(a1%x, a2%x, a3%x, b1%x, b2%x, b3%x, c, size, gdim)
    end if

  end subroutine field_opadd2cm

  !> Add a vector field multiplied by a field to a vector field,
  !! \f$ a_i(j) = a_i(j) + b_i(j) c(j) \f$.
  !! @param a1 First component of the vector field to add to.
  !! @param a2 Second component of the vector field to add to.
  !! @param a3 Third component of the vector field to add to, not touched
  !! when `gdim` is 2.
  !! @param b1 First component of the added vector field.
  !! @param b2 Second component of the added vector field.
  !! @param b3 Third component of the added vector field, not used when
  !! `gdim` is 2.
  !! @param c The multiplying field.
  !! @param gdim Number of components to operate on.
  !! @param n Number of points to operate on, defaults to the size of `a1`.
  subroutine field_opadd2col(a1, a2, a3, b1, b2, b3, c, gdim, n)
    type(field_t), intent(inout) :: a1, a2, a3
    type(field_t), intent(in) :: b1, b2, b3
    type(field_t), intent(in) :: c
    integer, intent(in) :: gdim
    integer, intent(in), optional :: n
    integer :: size

    if (present(n)) then
       size = n
    else
       size = a1%size()
    end if

    if (NEKO_BCKND_DEVICE .eq. 1) then
       call device_opadd2col(a1%x_d, a2%x_d, a3%x_d, b1%x_d, b2%x_d, b3%x_d, &
            c%x_d, size, gdim)
    else
       call opadd2col(a1%x, a2%x, a3%x, b1%x, b2%x, b3%x, c%x, size, gdim)
    end if

  end subroutine field_opadd2col

end module field_mathops
