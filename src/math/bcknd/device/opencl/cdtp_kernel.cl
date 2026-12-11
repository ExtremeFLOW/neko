#ifndef __MATH_CDTP_KERNEL_CL__
#define __MATH_CDTP_KERNEL_CL__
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
 * Device kernel for \f$ D^T x \f$
 */

#define DEFINE_CDTP_KERNEL(LX, CHUNKS)                                         \
__kernel void cdtp_kernel_lx##LX(__global real * __restrict__ dtx,             \
                                 __global const real * __restrict__ x,         \
                                 __global const real * __restrict__ dr,        \
                                 __global const real * __restrict__ ds,        \
                                 __global const real * __restrict__ dt,        \
                                 __global const real * __restrict__ dxt,       \
                                 __global const real * __restrict__ dyt,       \
                                 __global const real * __restrict__ dzt,       \
                                 __global const real * __restrict__ w3) {      \
                                                                               \
                                                                               \
  __local real shdxt[LX * LX];                                                 \
  __local real shdyt[LX * LX];                                                 \
  __local real shdzt[LX * LX];                                                 \
                                                                               \
  __local real shtar[LX * LX * LX];                                            \
  __local real shtas[LX * LX * LX];                                            \
  __local real shtat[LX * LX * LX];                                            \
                                                                               \
  int i,j,k;                                                                   \
                                                                               \
  const int e = get_group_id(0);                                               \
  const int iii = get_local_id(0);                                             \
  const int nchunks = (LX * LX * LX - 1) / CHUNKS + 1;                         \
                                                                               \
  if (iii < (LX * LX)) {                                                       \
    shdxt[iii] = dxt[iii];                                                     \
    shdyt[iii] = dyt[iii];                                                     \
    shdzt[iii] = dzt[iii];                                                     \
  }                                                                            \
                                                                               \
  j = iii;                                                                     \
  while(j < (LX * LX * LX)) {                                                  \
                                                                               \
    real wx = x[j + e * LX * LX * LX] * w3[j];                                 \
                                                                               \
    shtar[j] = wx*dr[j + e * LX * LX * LX];                                    \
    shtas[j] = wx*ds[j + e * LX * LX * LX];                                    \
    shtat[j] = wx*dt[j + e * LX * LX * LX];                                    \
                                                                               \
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
    if ( i < LX && j < LX && k < LX && ijk < LX*LX*LX) {                       \
      real rtmp = 0.0;                                                         \
      real stmp = 0.0;                                                         \
      real ttmp = 0.0;                                                         \
      for (int l = 0; l < LX; l++) {                                           \
        rtmp += shdxt[i + l * LX] * shtar[l+j*LX+k*LX*LX];                     \
        stmp += shdyt[j + l * LX] * shtas[i+l*LX + k*LX*LX];                   \
        ttmp += shdzt[k + l * LX] * shtat[i + j*LX + l*LX*LX];                 \
      }                                                                        \
      dtx[ijk + e * LX * LX * LX] = ( rtmp + stmp + ttmp );                    \
                                                                               \
    }                                                                          \
  }                                                                            \
}

/*
 * Reals of work-group local memory the kernel needs at a given size.
 * A size beyond the 32 KB every device must provide, in double
 * precision, is built only where it fits, see opencl_kernel_jit.
 */
#define CDTP_LOCAL_MEM(LX) (3 * LX * LX * LX + 3 * LX * LX)

DEFINE_CDTP_KERNEL(2, 256)
DEFINE_CDTP_KERNEL(3, 256)
DEFINE_CDTP_KERNEL(4, 256)
DEFINE_CDTP_KERNEL(5, 256)
DEFINE_CDTP_KERNEL(6, 256)
DEFINE_CDTP_KERNEL(7, 256)
DEFINE_CDTP_KERNEL(8, 256)
DEFINE_CDTP_KERNEL(9, 256)
DEFINE_CDTP_KERNEL(10, 256)
#if CDTP_LOCAL_MEM(11) <= NEKO_LOCAL_MEM_REALS
DEFINE_CDTP_KERNEL(11, 256)
#endif
#if CDTP_LOCAL_MEM(12) <= NEKO_LOCAL_MEM_REALS
DEFINE_CDTP_KERNEL(12, 256)
#endif
#if CDTP_LOCAL_MEM(13) <= NEKO_LOCAL_MEM_REALS
DEFINE_CDTP_KERNEL(13, 256)
#endif

#define DEFINE_CDTP_KERNEL_KSTEP(LX)                                           \
__kernel void cdtp_kernel_kstep_lx##LX(__global real * __restrict__ dtx,       \
                                       __global const real * __restrict__ x,   \
                                       __global const real * __restrict__ dr,  \
                                       __global const real * __restrict__ ds,  \
                                       __global const real * __restrict__ dt,  \
                                       __global const real * __restrict__ dxt, \
                                       __global const real * __restrict__ dyt, \
                                       __global const real * __restrict__ dzt, \
                                       __global const real * __restrict__ w3) {\
                                                                               \
  __local real shdxt[LX * LX];                                                 \
  __local real shdyt[LX * LX];                                                 \
  __local real shdzt[LX * LX];                                                 \
                                                                               \
  __local real shtar[LX * LX];                                                 \
  __local real shtas[LX * LX];                                                 \
                                                                               \
  real rtar[LX];                                                               \
  real rtas[LX];                                                               \
  real rtat[LX];                                                               \
                                                                               \
  const int e = get_group_id(0);                                               \
  const int j = get_local_id(1);                                               \
  const int i = get_local_id(0);                                               \
  const int ij = i + j * LX;                                                   \
  const int ele = e*LX*LX*LX;                                                  \
                                                                               \
  shdxt[ij] = dxt[ij];                                                         \
  shdyt[ij] = dyt[ij];                                                         \
  shdzt[ij] = dzt[ij];                                                         \
                                                                               \
  for (int k = 0; k < LX; ++k) {                                               \
    real wx = x[ij + k*LX*LX + ele] * w3[ij + k*LX*LX];                        \
                                                                               \
    rtar[k] = wx *dr[ij + k*LX*LX + ele];                                      \
    rtas[k] = wx *ds[ij + k*LX*LX + ele];                                      \
    rtat[k] = wx *dt[ij + k*LX*LX + ele];                                      \
  }                                                                            \
                                                                               \
  barrier(CLK_LOCAL_MEM_FENCE);                                                \
                                                                               \
  for (int k = 0; k < LX; ++k) {                                               \
    const int ijk = ij + k*LX*LX;                                              \
    real ttmp = 0.0;                                                           \
    shtar[ij] = rtar[k];                                                       \
    shtas[ij] = rtas[k];                                                       \
    for (int l = 0; l < LX; l++) {                                             \
      ttmp += shdzt[k+l*LX] * rtat[l];                                         \
    }                                                                          \
    barrier(CLK_LOCAL_MEM_FENCE);                                              \
                                                                               \
    real rtmp = 0.0;                                                           \
    real stmp = 0.0;                                                           \
                                                                               \
    for (int l = 0; l < LX; l++) {                                             \
      rtmp += shdxt[i+l*LX] * shtar[l+j*LX];                                   \
      stmp += shdyt[j+l*LX] * shtas[i+l*LX];                                   \
    }                                                                          \
                                                                               \
    dtx[ijk + ele] = ( rtmp + stmp + ttmp );                                   \
                                                                               \
    barrier(CLK_LOCAL_MEM_FENCE);                                              \
  }                                                                            \
}

DEFINE_CDTP_KERNEL_KSTEP(2)
DEFINE_CDTP_KERNEL_KSTEP(3)
DEFINE_CDTP_KERNEL_KSTEP(4)
DEFINE_CDTP_KERNEL_KSTEP(5)
DEFINE_CDTP_KERNEL_KSTEP(6)
DEFINE_CDTP_KERNEL_KSTEP(7)
DEFINE_CDTP_KERNEL_KSTEP(8)
DEFINE_CDTP_KERNEL_KSTEP(9)
DEFINE_CDTP_KERNEL_KSTEP(10)
DEFINE_CDTP_KERNEL_KSTEP(11)
DEFINE_CDTP_KERNEL_KSTEP(12)
DEFINE_CDTP_KERNEL_KSTEP(13)
DEFINE_CDTP_KERNEL_KSTEP(14)
DEFINE_CDTP_KERNEL_KSTEP(15)
DEFINE_CDTP_KERNEL_KSTEP(16)

#endif // __MATH_CDTP_KERNEL_CL__
