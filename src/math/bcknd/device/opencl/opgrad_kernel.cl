#ifndef __MATH_OPGRAD_KERNEL_CL__
#define __MATH_OPGRAD_KERNEL_CL__
/*
 Copyright (c) 2021-2025, The Neko Authors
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
 * Device kernel for velocity gradients
 */

#define DEFINE_OPGRAD_KERNEL(LX, CHUNKS)                                       \
__kernel void opgrad_kernel_lx##LX(__global real * __restrict__ ux,            \
                                   __global real * __restrict__ uy,            \
                                   __global real * __restrict__ uz,            \
                                   __global const real * __restrict__ u,       \
                                   __global const real * __restrict__ dx,      \
                                   __global const real * __restrict__ dy,      \
                                   __global const real * __restrict__ dz,      \
                                   __global const real * __restrict__ drdx,    \
                                   __global const real * __restrict__ dsdx,    \
                                   __global const real * __restrict__ dtdx,    \
                                   __global const real * __restrict__ drdy,    \
                                   __global const real * __restrict__ dsdy,    \
                                   __global const real * __restrict__ dtdy,    \
                                   __global const real * __restrict__ drdz,    \
                                   __global const real * __restrict__ dsdz,    \
                                   __global const real * __restrict__ dtdz,    \
                                   __global const real * __restrict__ w3) {    \
                                                                               \
  __local real shu[LX * LX * LX];                                              \
                                                                               \
  __local real shdx[LX * LX];                                                  \
  __local real shdy[LX * LX];                                                  \
  __local real shdz[LX * LX];                                                  \
                                                                               \
  int i,j,k;                                                                   \
                                                                               \
  const int e = get_group_id(0);                                               \
  const int iii = get_local_id(0);                                             \
  const int nchunks = (LX * LX * LX - 1) / CHUNKS + 1;                         \
                                                                               \
  if (iii < (LX * LX)) {                                                       \
    shdx[iii] = dx[iii];                                                       \
    shdy[iii] = dy[iii];                                                       \
    shdz[iii] = dz[iii];                                                       \
  }                                                                            \
                                                                               \
  j = iii;                                                                     \
  while(j < (LX * LX * LX)) {                                                  \
    shu[j] = u[j + e * LX * LX * LX];                                          \
    j = j + CHUNKS;                                                            \
  }                                                                            \
                                                                               \
  barrier(CLK_LOCAL_MEM_FENCE);                                                \
                                                                               \
  for (int n = 0; n < nchunks; n++) {                                          \
    const int ijk = iii + n * CHUNKS;                                          \
    const int jk = ijk / LX;                                                   \
    i = ijk - jk * LX;                                                         \
    k = jk / LX;                                                               \
    j = jk - k * LX;                                                           \
    if ( i < LX && j < LX && k < LX) {                                         \
      real rtmp = 0.0;                                                         \
      real stmp = 0.0;                                                         \
      real ttmp = 0.0;                                                         \
      for (int l = 0; l < LX; l++) {                                           \
        rtmp += shdx[i + l * LX] * shu[l + j * LX + k * LX * LX];              \
        stmp += shdy[j + l * LX] * shu[i + l * LX + k * LX * LX];              \
        ttmp += shdz[k + l * LX] * shu[i + j * LX + l * LX * LX];              \
      }                                                                        \
                                                                               \
      ux[ijk + e * LX * LX * LX] = w3[ijk]                                     \
        * (drdx[ijk + e * LX * LX * LX] * rtmp                                 \
           + dsdx[ijk + e * LX * LX * LX] * stmp                               \
           + dtdx[ijk + e * LX * LX * LX] * ttmp);                             \
                                                                               \
      uy[ijk + e * LX * LX * LX] = w3[ijk]                                     \
        * (drdy[ijk + e * LX * LX * LX] * rtmp                                 \
           + dsdy[ijk + e * LX * LX * LX] * stmp                               \
           + dtdy[ijk + e * LX * LX * LX] * ttmp);                             \
                                                                               \
      uz[ijk + e * LX * LX * LX] = w3[ijk]                                     \
        * (drdz[ijk + e * LX * LX * LX] * rtmp                                 \
           + dsdz[ijk + e * LX * LX * LX] * stmp                               \
           + dtdz[ijk + e * LX * LX * LX] * ttmp);                             \
                                                                               \
    }                                                                          \
  }                                                                            \
}

/*
 * Reals of work-group local memory the kernel needs at a given size.
 * A size beyond the 32 KB every device must provide, in double
 * precision, is built only where it fits, see opencl_kernel_jit.
 */
#define OPGRAD_LOCAL_MEM(LX) (LX * LX * LX + 3 * LX * LX)

#if OPGRAD_LOCAL_MEM(16) <= NEKO_LOCAL_MEM_REALS
DEFINE_OPGRAD_KERNEL(16, 256)
#endif
DEFINE_OPGRAD_KERNEL(15, 256)
DEFINE_OPGRAD_KERNEL(14, 256)
DEFINE_OPGRAD_KERNEL(13, 256)
DEFINE_OPGRAD_KERNEL(12, 256)
DEFINE_OPGRAD_KERNEL(11, 256)
DEFINE_OPGRAD_KERNEL(10, 256)
DEFINE_OPGRAD_KERNEL(9, 256)
DEFINE_OPGRAD_KERNEL(8, 256)
DEFINE_OPGRAD_KERNEL(7, 256)
DEFINE_OPGRAD_KERNEL(6, 256)
DEFINE_OPGRAD_KERNEL(5, 256)
DEFINE_OPGRAD_KERNEL(4, 256)
DEFINE_OPGRAD_KERNEL(3, 256)
DEFINE_OPGRAD_KERNEL(2, 256)

#define DEFINE_OPGRAD_KERNEL_KSTEP(LX)                                         \
__kernel                                                                       \
void opgrad_kernel_kstep_lx##LX(__global real * __restrict__ ux,               \
                                __global real * __restrict__ uy,               \
                                __global real * __restrict__ uz,               \
                                __global const real * __restrict__ u,          \
                                __global const real * __restrict__ dx,         \
                                __global const real * __restrict__ dy,         \
                                __global const real * __restrict__ dz,         \
                                __global const real * __restrict__ drdx,       \
                                __global const real * __restrict__ dsdx,       \
                                __global const real * __restrict__ dtdx,       \
                                __global const real * __restrict__ drdy,       \
                                __global const real * __restrict__ dsdy,       \
                                __global const real * __restrict__ dtdy,       \
                                __global const real * __restrict__ drdz,       \
                                __global const real * __restrict__ dsdz,       \
                                __global const real * __restrict__ dtdz,       \
                                __global const real * __restrict__ w3) {       \
                                                                               \
  __local real shu[LX * LX];                                                   \
                                                                               \
  __local real shdx[LX * LX];                                                  \
  __local real shdy[LX * LX];                                                  \
  __local real shdz[LX * LX];                                                  \
                                                                               \
  const int e = get_group_id(0);                                               \
  const int j = get_local_id(1);                                               \
  const int i = get_local_id(0);                                               \
  const int ij = i + j * LX;                                                   \
  const int ele = e*LX*LX*LX;                                                  \
                                                                               \
  shdx[ij] = dx[ij];                                                           \
  shdy[ij] = dy[ij];                                                           \
  shdz[ij] = dz[ij];                                                           \
                                                                               \
  real ru[LX];                                                                 \
                                                                               \
  for (int k = 0; k < LX; ++k) {                                               \
    ru[k] = u[ij + k*LX*LX + ele];                                             \
  }                                                                            \
                                                                               \
  barrier(CLK_LOCAL_MEM_FENCE);                                                \
                                                                               \
  for (int k = 0; k < LX; ++k) {                                               \
    const int ijk = ij + k*LX*LX;                                              \
    const real W3 = w3[ijk];                                                   \
    real ttmp = 0.0;                                                           \
    shu[ij] = ru[k];                                                           \
    for (int l = 0; l < LX; l++) {                                             \
      ttmp += shdz[k+l*LX] * ru[l];                                            \
    }                                                                          \
    barrier(CLK_LOCAL_MEM_FENCE);                                              \
                                                                               \
    real rtmp = 0.0;                                                           \
    real stmp = 0.0;                                                           \
                                                                               \
    for (int l = 0; l < LX; l++) {                                             \
      rtmp += shdx[i+l*LX] * shu[l+j*LX];                                      \
      stmp += shdy[j+l*LX] * shu[i+l*LX];                                      \
    }                                                                          \
                                                                               \
    ux[ijk + ele] = W3 * (drdx[ijk + ele] * rtmp                               \
                          + dsdx[ijk + ele] * stmp                             \
                          + dtdx[ijk + ele] * ttmp);                           \
                                                                               \
    uy[ijk + ele] = W3 * (drdy[ijk + ele] * rtmp                               \
                          + dsdy[ijk + ele] * stmp                             \
                          + dtdy[ijk + ele] * ttmp);                           \
                                                                               \
    uz[ijk + ele] = W3 * (drdz[ijk + ele] * rtmp                               \
                          + dsdz[ijk + ele] * stmp                             \
                          + dtdz[ijk + ele] * ttmp);                           \
    barrier(CLK_LOCAL_MEM_FENCE);                                              \
  }                                                                            \
}

DEFINE_OPGRAD_KERNEL_KSTEP(16)
DEFINE_OPGRAD_KERNEL_KSTEP(15)
DEFINE_OPGRAD_KERNEL_KSTEP(14)
DEFINE_OPGRAD_KERNEL_KSTEP(13)
DEFINE_OPGRAD_KERNEL_KSTEP(12)
DEFINE_OPGRAD_KERNEL_KSTEP(11)
DEFINE_OPGRAD_KERNEL_KSTEP(10)
DEFINE_OPGRAD_KERNEL_KSTEP(9)
DEFINE_OPGRAD_KERNEL_KSTEP(8)
DEFINE_OPGRAD_KERNEL_KSTEP(7)
DEFINE_OPGRAD_KERNEL_KSTEP(6)
DEFINE_OPGRAD_KERNEL_KSTEP(5)
DEFINE_OPGRAD_KERNEL_KSTEP(4)
DEFINE_OPGRAD_KERNEL_KSTEP(3)
DEFINE_OPGRAD_KERNEL_KSTEP(2)

#endif // __MATH_OPGRAD_KERNEL_CL__
