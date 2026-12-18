! Copyright (c) 2024-2026, The Neko Authors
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
!> Device implementations of the mapping functions.
module mappings_device
  use num_types, only : rp, c_rp
  use, intrinsic :: iso_c_binding, only : c_ptr
  use utils, only : neko_error

  use cuda_mappings, only : &
       cuda_smooth_step, cuda_step_function, cuda_ramp
  use hip_mappings, only : &
       hip_smooth_step, hip_step_function, hip_ramp
  use opencl_mappings, only : &
       opencl_smooth_step, opencl_step_function, opencl_ramp
  use metal_mappings, only : &
       metal_smooth_step, metal_step_function, metal_ramp

  implicit none

contains

  ! ========================================================================== !
  ! Internal functions and subroutines
  ! ========================================================================== !

  !> @brief Apply a smooth step function to a scalar.
  subroutine smooth_step_device(x, edge0, edge1, n)
    type(c_ptr), intent(inout) :: x
    real(kind=rp), intent(in) :: edge0, edge1
    integer, intent(in) :: n

#if HAVE_HIP == 1
    call hip_smooth_step(x, edge0, edge1, n)
#elif HAVE_CUDA == 1
    call cuda_smooth_step(x, edge0, edge1, n)
#elif HAVE_OPENCL == 1
    call opencl_smooth_step(x, edge0, edge1, n)
#elif HAVE_METAL
    call metal_smooth_step(x, edge0, edge1, n)
#else
    call neko_error(&
         "Smooth step function not implemented for the current device.")
#endif

  end subroutine smooth_step_device

  !> @brief Apply a step function to a scalar.
  subroutine step_function_device(x, x_step, value0, value1, n)
    type(c_ptr), intent(inout) :: x
    real(kind=rp), intent(in) :: x_step, value0, value1
    integer, intent(in) :: n

#if HAVE_HIP == 1
    call hip_step_function(x, x_step, value0, value1, n)
#elif HAVE_CUDA == 1
    call cuda_step_function(x, x_step, value0, value1, n)
#elif HAVE_OPENCL == 1
    call opencl_step_function(x, x_step, value0, value1, n)
#elif HAVE_METAL
    call metal_step_function(x, x_step, value0, value1, n)
#else
    call neko_error(&
         "Step function not implemented for the current device.")
#endif

  end subroutine step_function_device

  !> @brief Apply the RAMP interpolation to a device array.
  !! @param[in,out] x Device pointer to values in [0, 1], overwritten by the
  !! interpolated values.
  !! @param[in] f_min Value at x = 0.
  !! @param[in] f_max Value at x = 1.
  !! @param[in] q Penalty parameter, non-negative.
  !! @param[in] n Number of entries.
  subroutine ramp_device(x, f_min, f_max, q, n)
    type(c_ptr), intent(inout) :: x
    real(kind=rp), intent(in) :: f_min, f_max, q
    integer, intent(in) :: n

#if HAVE_HIP == 1
    call hip_ramp(x, f_min, f_max, q, n)
#elif HAVE_CUDA == 1
    call cuda_ramp(x, f_min, f_max, q, n)
#elif HAVE_OPENCL == 1
    call opencl_ramp(x, f_min, f_max, q, n)
#elif HAVE_METAL
    call metal_ramp(x, f_min, f_max, q, n)
#else
    call neko_error(&
         "RAMP interpolation not implemented for the current device.")
#endif

  end subroutine ramp_device


end module mappings_device
