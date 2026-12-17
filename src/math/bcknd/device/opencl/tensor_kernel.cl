#ifndef __MATH_TENSOR_KERNEL_CL__
#define __MATH_TENSOR_KERNEL_CL__
/*
 Copyright (c) 2022-2025, The Neko Authors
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

#define DEFINE_TNSR3D_KERNEL(N)                                                \
__kernel void tnsr3d_kernel_n##N(__global real  * __restrict__  v,             \
                                 const int nv,                                 \
                                 __global const real * __restrict__ u,         \
                                 const int nu,                                 \
                                 __global const real * __restrict__ A,         \
                                 __global const real * __restrict__ Bt,        \
                                 __global const real * __restrict__ Ct) {      \
  __local real shwork[N*N*N];                                                  \
  __local real shwork2[N*N*N];                                                 \
                                                                               \
  const int idx = get_local_id(0);                                             \
  const int str = get_local_size(0);                                           \
  const int e = get_group_id(0);                                               \
                                                                               \
  for (int ii = idx; ii< nu*nu*nv; ii += str){                                 \
    real tmp = 0.0;                                                            \
    int j = ii/nv;                                                             \
    int i = ii - j*nv;                                                         \
    for( int l = 0; l < nu; l++){                                              \
      tmp += A[i+l*nv]*u[l+nu*j+e*nu*nu*nu];                                   \
    }                                                                          \
    shwork[ii] = tmp;                                                          \
  }                                                                            \
                                                                               \
  barrier(CLK_LOCAL_MEM_FENCE);                                                \
                                                                               \
  for (int ijk = idx; ijk< nu*nv*nv; ijk += str){                              \
    const int jk = ijk / nv;                                                   \
    const int i = ijk - jk * nv;                                               \
    const int k = jk / nv;                                                     \
    const int j = jk - k * nv;                                                 \
    real tmp = 0.0;                                                            \
    const int ik2 = i + k*nv*nu;                                               \
    for( int l = 0; l < nu; l++){                                              \
      tmp += Bt[l+j*nu]*shwork[l*nv+ik2];                                      \
    }                                                                          \
    shwork2[ijk] = tmp;                                                        \
  }                                                                            \
                                                                               \
  barrier(CLK_LOCAL_MEM_FENCE);                                                \
                                                                               \
  for (int ijk = idx; ijk< nv*nv*nv; ijk += str){                              \
    const int jk = ijk / nv;                                                   \
    const int i = ijk - jk * nv;                                               \
    const int k = jk / nv;                                                     \
    const int j = jk - k * nv;                                                 \
    real tmp = 0.0;                                                            \
    const int ij2 = i + j*nv;                                                  \
    for( int l = 0; l < nu; l++){                                              \
      tmp += Ct[l+k*nu]*shwork2[ij2 + l*nv*nv];                                \
    }                                                                          \
    v[ijk+e*nv*nv*nv] = tmp;                                                   \
  }                                                                            \
}

/*
 * Reals of work-group local memory the kernel needs at a given size.
 * A size beyond the 32 KB every device must provide, in double
 * precision, is built only where it fits, see opencl_kernel_jit.
 */
#define TNSR3D_LOCAL_MEM(N) (2 * N * N * N)

DEFINE_TNSR3D_KERNEL(2)
DEFINE_TNSR3D_KERNEL(3)
DEFINE_TNSR3D_KERNEL(4)
DEFINE_TNSR3D_KERNEL(5)
DEFINE_TNSR3D_KERNEL(6)
DEFINE_TNSR3D_KERNEL(7)
DEFINE_TNSR3D_KERNEL(8)
DEFINE_TNSR3D_KERNEL(9)
DEFINE_TNSR3D_KERNEL(10)
DEFINE_TNSR3D_KERNEL(11)
DEFINE_TNSR3D_KERNEL(12)
#if TNSR3D_LOCAL_MEM(13) <= NEKO_LOCAL_MEM_REALS
DEFINE_TNSR3D_KERNEL(13)
#endif
#if TNSR3D_LOCAL_MEM(14) <= NEKO_LOCAL_MEM_REALS
DEFINE_TNSR3D_KERNEL(14)
#endif
#if TNSR3D_LOCAL_MEM(15) <= NEKO_LOCAL_MEM_REALS
DEFINE_TNSR3D_KERNEL(15)
#endif
#if TNSR3D_LOCAL_MEM(16) <= NEKO_LOCAL_MEM_REALS
DEFINE_TNSR3D_KERNEL(16)
#endif

#define DEFINE_TNSR3D_EL_KERNEL(N)                                             \
__kernel void tnsr3d_el_kernel_n##N(__global real  * __restrict__  v,          \
                                    const int nv,                              \
                                    __global const real * __restrict__ u,      \
                                    const int nu,                              \
                                    __global const real * __restrict__ A,      \
                                    __global const real * __restrict__ Bt,     \
                                    __global const real * __restrict__ Ct,     \
                                    __global const int * __restrict__ elements,\
                                    const int n_points) {                      \
  __local real shwork[N*N*N];                                                  \
  __local real shwork2[N*N*N];                                                 \
                                                                               \
  const int idx = get_local_id(0);                                             \
  const int str = get_local_size(0);                                           \
  const int pt = get_group_id(0);                                              \
  const int e = elements[pt];                                                  \
                                                                               \
  for (int ii = idx; ii< nu*nu*nv; ii += str) {                                \
    real tmp = 0.0;                                                            \
    int j = ii/nv;                                                             \
    int i = ii - j*nv;                                                         \
    for( int l = 0; l < nu; l++){                                              \
      tmp += A[i+l*nv+pt*nv*nu]*u[l+nu*j+e*nu*nu*nu];                          \
    }                                                                          \
    shwork[ii] = tmp;                                                          \
  }                                                                            \
                                                                               \
  barrier(CLK_LOCAL_MEM_FENCE);                                                \
                                                                               \
  for (int ijk = idx; ijk< nu*nv*nv; ijk += str) {                             \
    const int jk = ijk / nv;                                                   \
    const int i = ijk - jk * nv;                                               \
    const int k = jk / nv;                                                     \
    const int j = jk - k * nv;                                                 \
    real tmp = 0.0;                                                            \
    const int ik2 = i + k*nv*nu;                                               \
    for( int l = 0; l < nu; l++){                                              \
      tmp += Bt[l+j*nu+pt*nv*nu]*shwork[l*nv+ik2];                             \
    }                                                                          \
    shwork2[ijk] = tmp;                                                        \
  }                                                                            \
                                                                               \
  barrier(CLK_LOCAL_MEM_FENCE);                                                \
                                                                               \
  for (int ijk = idx; ijk< nv*nv*nv; ijk += str) {                             \
    const int jk = ijk / nv;                                                   \
    const int i = ijk - jk * nv;                                               \
    const int k = jk / nv;                                                     \
    const int j = jk - k * nv;                                                 \
    real tmp = 0.0;                                                            \
    const int ij2 = i + j*nv;                                                  \
    for( int l = 0; l < nu; l++){                                              \
      tmp += Ct[l+k*nu+pt*nv*nu]*shwork2[ij2 + l*nv*nv];                       \
    }                                                                          \
    v[ijk+pt*nv*nv*nv] = tmp;                                                  \
  }                                                                            \
}

DEFINE_TNSR3D_EL_KERNEL(2)
DEFINE_TNSR3D_EL_KERNEL(3)
DEFINE_TNSR3D_EL_KERNEL(4)
DEFINE_TNSR3D_EL_KERNEL(5)
DEFINE_TNSR3D_EL_KERNEL(6)
DEFINE_TNSR3D_EL_KERNEL(7)
DEFINE_TNSR3D_EL_KERNEL(8)
DEFINE_TNSR3D_EL_KERNEL(9)
DEFINE_TNSR3D_EL_KERNEL(10)
DEFINE_TNSR3D_EL_KERNEL(11)
DEFINE_TNSR3D_EL_KERNEL(12)
#if TNSR3D_LOCAL_MEM(13) <= NEKO_LOCAL_MEM_REALS
DEFINE_TNSR3D_EL_KERNEL(13)
#endif
#if TNSR3D_LOCAL_MEM(14) <= NEKO_LOCAL_MEM_REALS
DEFINE_TNSR3D_EL_KERNEL(14)
#endif

#endif // __MATH_TENSOR_KERNEL_CL__
