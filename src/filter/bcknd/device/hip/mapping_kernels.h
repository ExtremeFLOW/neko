#ifndef __MAPPING_KERNELS__
#define __MAPPING_KERNELS__
/*
 Copyright (c) 2024-2026, The Neko Authors
 All rights reserved.

 Redistribution and use in source and binary forms, with or without
 modification, are permitted provided that the following conditions
 are met:

   * Redistributions of source code must retain the above copyright
     notice, this list of conditions and the following disclaimer.

   * Redistributions in binary form must reproduce the above
     copyright notice, this list of conditions and the following
     disclaimer in the documentation and/or other materials provided
     with the distribution.

   * Neither the name of the authors nor the names of its
     contributors may be used to endorse or promote products derived
     from this software without specific prior written permission.

 THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
 "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
 LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
 FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
 COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
 INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
 BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
 LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
 CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
 LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN
 ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
 POSSIBILITY OF SUCH DAMAGE.
*/

/**
 * Device kernel for smooth step function.
 *
 * @param x  in/out array
 * @param edge0  lower edge
 * @param edge1  upper edge
 * @param n  size of the input array
 */
template <typename T>
__global__ void smooth_step_kernel(
    T* __restrict__ x, const T edge0, const T edge1, const int n) {

    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int str = blockDim.x * gridDim.x;

    for (int i = idx; i < n; i += str) {
        T t  = (x[i] - edge0) / (edge1 - edge0);
        t    = min(max(t, 0.0), 1.0);
        x[i] = pow(t, 3.0) * (t * (t * 6.0 - 15.0) + 10.0);
    }
}

/**
 * Device kernel for step function.
 *
 * @param x  input array
 * @param edge  step location
 * @param left  value to the left of the step
 * @param right  value to the right of the step
 * @param n  size of the input array
 */
template <typename T>
__global__ void step_kernel(
    T* __restrict__ x, const T edge, const T left, const T right, const int n) {

    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int str = blockDim.x * gridDim.x;

    for (int i = idx; i < n; i += str) {
        const T x_i = x[i];
        x[i]        = (x_i < edge) ? left : right;
    }
}

/**
 * Device kernel for the RAMP interpolation.
 *
 * @param x  in/out array
 * @param f_min  value at x = 0
 * @param f_max  value at x = 1
 * @param q  penalty parameter
 * @param n  size of the input array
 */
template <typename T>
__global__ void ramp_kernel(
    T* __restrict__ x, const T f_min, const T f_max, const T q, const int n) {

    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int str = blockDim.x * gridDim.x;

    for (int i = idx; i < n; i += str) {
        const T x_i = x[i];
        x[i]        = f_min + (f_max - f_min) * x_i / (1.0 + q * (1.0 - x_i));
    }
}

#endif // __MAPPING_KERNELS__
