/*
 Copyright (c) 2026, The Neko Authors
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

/*
 * Compressed geometric factors: cuda_ax_helm_compr() and
 * cuda_ax_helm_compr_vector() are cuda_ax_helm() and cuda_ax_helm_vector()
 * of ax_helm.cu on the kernels of ax_helm_compr_kernel.h, with the 1-based
 * copy index of every element, ind, passed after g23. Same strategies, same
 * candidates, same tuner and the same environment variables (NEKO_AUTOTUNE,
 * NEKO_EB, NEKO_EB_TUNE, NEKO_CHUNKS, NEKO_DMMA_NW, NEKO_DMMA_TMA_NW,
 * NEKO_TUNE_ROUNDS, NEKO_TUNE_ITERS), but a tuner state of its own, since
 * reading the compressed factors changes the memory traffic the candidates
 * are measured under; its log sections read "Ax compr". The mass term of the
 * vector operator is cuda_ax_helm_vector_part2() of ax_helm.cu, which reads
 * no geometric factors.
 *
 * Derived mechanically from ax_helm.cu; a change to one belongs in the other.
 */

#include <string.h>
#include <stdlib.h>
#include <stdio.h>
#include "ax_helm_compr_kernel.h"
#include "elem_block_tune.h"
#include <device/device_config.h>
#include <device/cuda/check.h>

extern "C" {
  #include <common/neko_log.h>
}

template < const int, const bool >
int tune_compr(void *w, void *u, void *dx, void *dy, void *dz, void *dxt,
               void *dyt, void *dzt, void *h1, real h1s,
               void *g11, void *g22, void *g33,
               void *g12, void *g13, void *g23, void *ind, int *nelv, int *lx,
               int *eb_sel, int *ch_sel, int *nw_sel, int *tw_sel);

template < const int, const bool >
int tune_compr_padded(void *w, void *u, void *dx, void *dy, void *dz, void *dxt,
                      void *dyt, void *dzt, void *h1, real h1s,
                      void *g11, void *g22,
                      void *g33, void *g12, void *g13, void *g23, void *ind,
                      int *nelv, int *lx, int *eb_sel, int *ch_sel, int *nw_sel,
                      int *tw_sel);

template < const int, const bool >
int tune_compr_large(void *w, void *u, void *dx, void *dy, void *dz,
                     void *h1, real h1s,
                     void *g11, void *g22, void *g33, void *g12,
                     void *g13, void *g23, void *ind,
                     int *nelv, int *lx, int *eb_sel);

template < const int, const bool >
int tune_compr_large_padded(void *w, void *u, void *dx, void *dy, void *dz,
                            void *h1, real h1s,
                            void *g11, void *g22, void *g33, void *g12,
                            void *g13, void *g23, void *ind,
                            int *nelv, int *lx, int *eb_sel);

template < const int, const bool >
int tune_compr_vector(void *au, void *av, void *aw, void *u, void *v, void *w,
                      void *dx, void *dy, void *dz, void *h1, real h1s,
                      void *g11,
                      void *g22, void *g33, void *g12, void *g13, void *g23,
                      void *ind, int *nelv, int *lx, int *eb_sel, int *nw_sel,
                      int *tw_sel, int *bw_sel);

template < const int, const bool >
int tune_compr_vector_padded(void *au, void *av, void *aw, void *u, void *v,
                             void *w, void *dx, void *dy, void *dz, void *h1,
                             real h1s,
                             void *g11, void *g22, void *g33, void *g12,
                             void *g13, void *g23, void *ind, int *nelv,
                             int *lx, int *eb_sel, int *nw_sel, int *tw_sel,
                             int *bw_sel);

/*
 * The operators come in two specialisations: H1U for a uniform h1, which the
 * kernels then take as the scalar h1s rather than read from its array, and
 * the other for an h1 that varies from point to point. The array is valid in
 * both. Everything below, the tuner state included, is per specialisation,
 * so the two are tuned and dispatched independently.
 */
namespace {

  /**
   * Device CUDA Ax,
   * compressed geometric factors
   */
  template< const bool H1U >
  void ax_helm_compr_run(void *w, void *u, void *dx, void *dy, void *dz,
                         void *dxt, void *dyt, void *dzt, void *h1, real h1s,
                         void *g11, void *g22, void *g33, void *g12, void *g13,
                         void *g23, void *ind, int *nelv, int *lx) {

    static int autotune[17] = { 0 };
    /* Elements per block candidate chosen by the autotuner, see
       elem_block<> in elem_block.h */
    static int autotune_eb[17] = { 0 };
    /* chunk candidate chosen for the 1d variant */
    static int autotune_ch[17] = { 0 };
    /* warps per block candidate chosen for the dmma variant */
    static int autotune_nw[17] = { 0 };
    /* warps per block candidate chosen for the tma staged dmma variant */
    static int autotune_tw[17] = { 0 };

    const dim3 nblcks_1d((*nelv), 1, 1);
    const cudaStream_t stream = (cudaStream_t) glb_cmd_queue;

#define CASE_1D(LX, C)                                                          \
    ax_helm_compr_kernel_1d<real, LX, NEKO_CHUNKS(LX, C), H1U>                  \
      <<<nblcks_1d, NEKO_CHUNKS_NTHRDS(LX, C), 0, stream>>>                     \
                         ((real *) w, (real *) u,                               \
                          (real *) dx, (real *) dy, (real *) dz,                \
                          (real *) dxt, (real *) dyt, (real *) dzt,             \
                          (real *) h1, h1s,                                     \
                          (real *) g11, (real *) g22, (real *) g33,             \
                          (real *) g12, (real *) g13, (real *) g23,             \
                          (const int *) ind);                                   \
      CUDA_CHECK(cudaGetLastError());

/* Runtime dispatch onto the tuned chunk candidate */
#define CASE_1D_SEL(LX, SEL)                                                    \
    switch (SEL) {                                                              \
    case 0:  CASE_1D(LX, 0); break;                                             \
    case 1:  CASE_1D(LX, 1); break;                                             \
    case 2:  CASE_1D(LX, 2); break;                                             \
    default: CASE_1D(LX, 3); break;                                             \
    }

#define CASE_KSTEP(LX, C)                                                       \
    ax_helm_compr_kernel_kstep<real, LX, NEKO_EB(LX, C), H1U>                   \
      <<<NEKO_EB_NBLCKS(*nelv, LX, C), NEKO_EB_NTHRDS(LX, C), 0, stream>>>      \
                          ((real *) w, (real *) u,                              \
                           (real *) dx, (real *) dy, (real *) dz,               \
                           (real *) h1, h1s,                                    \
                           (real *) g11, (real *) g22, (real *) g33,            \
                           (real *) g12, (real *) g13, (real *) g23,            \
                           (const int *) ind, *nelv);                           \
      CUDA_CHECK(cudaGetLastError());

#define CASE_KSTEP_PADDED(LX, C)                                                \
    ax_helm_compr_kernel_kstep_padded<real, LX, NEKO_EB(LX, C), H1U>            \
      <<<NEKO_EB_NBLCKS(*nelv, LX, C), NEKO_EB_NTHRDS(LX, C), 0, stream>>>      \
                          ((real *) w, (real *) u,                              \
                           (real *) dx, (real *) dy, (real *) dz,               \
                           (real *) h1, h1s,                                    \
                           (real *) g11, (real *) g22, (real *) g33,            \
                           (real *) g12, (real *) g13, (real *) g23,            \
                           (const int *) ind, *nelv);                           \
      CUDA_CHECK(cudaGetLastError());

/* Runtime dispatch onto the tuned elements per block candidate */
#define CASE_KSTEP_SEL(LX, SEL)                                                 \
    switch (SEL) {                                                              \
    case 0:  CASE_KSTEP(LX, 0); break;                                          \
    case 1:  CASE_KSTEP(LX, 1); break;                                          \
    default: CASE_KSTEP(LX, 2); break;                                          \
    }

#define CASE_KSTEP_PADDED_SEL(LX, SEL)                                          \
    switch (SEL) {                                                              \
    case 0:  CASE_KSTEP_PADDED(LX, 0); break;                                   \
    case 1:  CASE_KSTEP_PADDED(LX, 1); break;                                   \
    default: CASE_KSTEP_PADDED(LX, 2); break;                                   \
    }

#define CASE_DMMA(LX, C)                                                        \
    ax_helm_compr_kernel_dmma<real, LX, NEKO_DMMA_NW(C), H1U>                   \
      <<<NEKO_DMMA_NBLCKS(*nelv, LX), NEKO_DMMA_NTHRDS(C), 0, stream>>>         \
                          ((real *) w, (real *) u,                              \
                           (real *) dx, (real *) dy, (real *) dz,               \
                           (real *) h1, h1s,                                    \
                           (real *) g11, (real *) g22, (real *) g33,            \
                           (real *) g12, (real *) g13, (real *) g23,            \
                           (const int *) ind, *nelv);                           \
      CUDA_CHECK(cudaGetLastError());

/* Runtime dispatch onto the tuned warps per block candidate */
#define CASE_DMMA_SEL(LX, SEL)                                                  \
    switch (SEL) {                                                              \
    case 0:  CASE_DMMA(LX, 0); break;                                           \
    case 1:  CASE_DMMA(LX, 1); break;                                           \
    default: CASE_DMMA(LX, 2); break;                                           \
    }

/*
 * The TMA staged dmma variant. Same grid and the same warps per block
 * candidates as CASE_DMMA -- at the one lx it supports NEKO_DMMA_PACK is 1,
 * so the grid is nelv blocks -- but it takes no nelv: there is no packed tail
 * to clamp when a block is exactly an element. See dmma_tma_kernel.h.
 */
#define CASE_DMMA_TMA(LX, C)                                                    \
    ax_helm_compr_kernel_dmma_tma<real, LX, NEKO_DMMA_NW(C), H1U>               \
      <<<NEKO_DMMA_NBLCKS(*nelv, LX), NEKO_DMMA_NTHRDS(C), 0, stream>>>         \
                          ((real *) w, (real *) u,                              \
                           (real *) dx, (real *) dy, (real *) dz,               \
                           (real *) h1, h1s,                                    \
                           (real *) g11, (real *) g22, (real *) g33,            \
                           (real *) g12, (real *) g13, (real *) g23,            \
                           (const int *) ind);                                  \
      CUDA_CHECK(cudaGetLastError());

/* Runtime dispatch onto the tuned warps per block candidate */
#define CASE_DMMA_TMA_SEL(LX, SEL)                                              \
    switch (SEL) {                                                              \
    case 0:  CASE_DMMA_TMA(LX, 0); break;                                       \
    case 1:  CASE_DMMA_TMA(LX, 1); break;                                       \
    default: CASE_DMMA_TMA(LX, 2); break;                                       \
    }

#define CASE(LX)                                                                \
    case LX:                                                                    \
      if(autotune[LX] == 0 ) {                                                  \
        autotune[LX]=tune_compr<LX, H1U>( w,  u,                                \
                                     dx,  dy, dz,                               \
                                     dxt, dyt, dzt, h1, h1s,                    \
                                     g11, g22, g33,                             \
                                     g12, g13, g23, ind, nelv, lx,              \
                                     &autotune_eb[LX], &autotune_ch[LX],        \
                                     &autotune_nw[LX], &autotune_tw[LX]);       \
      } else if (autotune[LX] == 1 ) {                                          \
        CASE_1D_SEL(LX, autotune_ch[LX]);                                       \
      } else if (autotune[LX] == 2 ) {                                          \
        CASE_KSTEP_SEL(LX, autotune_eb[LX]);                                    \
      } else if (autotune[LX] == 3 ) {                                          \
        CASE_DMMA_SEL(LX, autotune_nw[LX]);                                     \
      } else if (autotune[LX] == 4 ) {                                          \
        CASE_DMMA_TMA_SEL(LX, autotune_tw[LX]);                                 \
      }                                                                         \
      break

#define CASE_PADDED(LX)                                                         \
    case LX:                                                                    \
      if(autotune[LX] == 0 ) {                                                  \
        autotune[LX]=tune_compr_padded<LX, H1U>(w,  u,                          \
                                           dx,  dy, dz,                         \
                                           dxt, dyt, dzt, h1, h1s,              \
                                           g11, g22, g33,                       \
                                           g12, g13, g23, ind,nelv,lx,          \
                                           &autotune_eb[LX], &autotune_ch[LX],  \
                                           &autotune_nw[LX], &autotune_tw[LX]); \
      } else if (autotune[LX] == 1 ) {                                          \
        CASE_1D_SEL(LX, autotune_ch[LX]);                                       \
      } else if (autotune[LX] == 2 ) {                                          \
        CASE_KSTEP_PADDED_SEL(LX, autotune_eb[LX]);                             \
      } else if (autotune[LX] == 3 ) {                                          \
        CASE_DMMA_SEL(LX, autotune_nw[LX]);                                     \
      } else if (autotune[LX] == 4 ) {                                          \
        CASE_DMMA_TMA_SEL(LX, autotune_tw[LX]);                                 \
      }                                                                         \
      break

/*
 * High order cases have no 1d variant to compare against (its shared memory
 * footprint grows as LX^3), which leaves kstep as the only formulation and
 * its elements per block as the only thing to tune, see tune_compr_large()
 */
#define CASE_LARGE(LX)                                                          \
    case LX:                                                                    \
      if(autotune[LX] == 0 ) {                                                  \
        autotune[LX]=tune_compr_large<LX, H1U>(                                 \
            w, u, dx, dy, dz, h1, h1s,                                          \
            g11, g22, g33, g12, g13, g23, ind,                                  \
            nelv, lx, &autotune_eb[LX]);                                        \
      } else {                                                                  \
        CASE_KSTEP_SEL(LX, autotune_eb[LX]);                                    \
      }                                                                         \
      break

#define CASE_LARGE_PADDED(LX)                                                   \
    case LX:                                                                    \
      if(autotune[LX] == 0 ) {                                                  \
        autotune[LX]=tune_compr_large_padded<LX, H1U>(                          \
            w, u, dx, dy, dz, h1, h1s,                                          \
            g11, g22, g33, g12, g13, g23, ind,                                  \
            nelv, lx, &autotune_eb[LX]);                                        \
      } else {                                                                  \
        CASE_KSTEP_PADDED_SEL(LX, autotune_eb[LX]);                             \
      }                                                                         \
      break

    if ((*lx) < 12) {
      switch(*lx) {
        CASE(2);
        CASE(3);
        CASE_PADDED(4);
        CASE(5);
        CASE(6);
        CASE(7);
        CASE_PADDED(8);
        CASE(9);
        CASE(10);
        CASE(11);
      default:
        {
          fprintf(stderr, __FILE__ ": size not supported: %d\n", *lx);
          exit(1);
        }
      }
    }
    else {
      switch(*lx) {
        CASE_LARGE(12);
        CASE_LARGE(13);
        CASE_LARGE(14);
        CASE_LARGE(15);
        CASE_LARGE_PADDED(16);
      default:
        {
          fprintf(stderr, __FILE__ ": size not supported: %d\n", *lx);
          exit(1);
        }
      }
    }
  }

  /**
   * Device CUDA Ax vector version,
   * compressed geometric factors
   */
  template< const bool H1U >
  void ax_helm_compr_vector_run(void *au, void *av, void *aw, void *u, void *v,
                                void *w, void *dx, void *dy, void *dz,
                                void *dxt, void *dyt, void *dzt, void *h1,
                                real h1s,
                                void *g11, void *g22, void *g33, void *g12,
                                void *g13, void *g23, void *ind, int *nelv,
                                int *lx) {

    /* Strategy chosen by the autotuner: 2 kstep, 3 dmma */
    static int autotune_vec[17] = { 0 };
    /* elements per block candidate chosen for the kstep variant */
    static int autotune_vec_eb[17] = { 0 };
    /* warps per block candidate chosen for the dmma variant */
    static int autotune_vec_nw[17] = { 0 };
    /* warps per block candidate chosen for the tma staged dmma variant */
    static int autotune_vec_tw[17] = { 0 };
    /* warps per block candidate chosen for the batched tma variant */
    static int autotune_vec_bw[17] = { 0 };

    const dim3 nblcks_dmma((*nelv), 1, 1);
    const cudaStream_t stream = (cudaStream_t) glb_cmd_queue;

/*
 * The vector kstep variant sweeps the same elements per block candidates as
 * the scalar one, and the tuner picks between it and the dmma variant. The
 * vector kernels hold three times the register blocked state -- six T[LX]
 * arrays rather than two -- and measure at 254-255 registers on sm_90 for
 * every lx from 8 up, spilling at 10, 12, 14 and 16, so blocking is not
 * expected to buy much here: it does not change registers per thread, only
 * threads per block, so it saves the derivative matrix loads and nothing
 * else. It is swept rather than assumed because that is a measurement, and
 * because elem_block<>'s thread clamp already keeps every candidate inside
 * the shared memory budget at every lx.
 */
#define CASE_VECTOR_KSTEP(LX, C)                                               \
    ax_helm_compr_kernel_vector_kstep<real, LX, NEKO_EB(LX, C), H1U>           \
    <<<NEKO_EB_NBLCKS(*nelv, LX, C), NEKO_EB_NTHRDS(LX, C), 0, stream>>>       \
                                    ((real *) au, (real *) av, (real *) aw,    \
                                     (real *) u, (real *) v, (real *) w,       \
                                     (real *) dx, (real *) dy, (real *) dz,    \
                                     (real *) h1, h1s,                         \
                                     (real *) g11, (real *) g22,               \
                                     (real *) g33, (real *) g12, (real *) g13, \
                                     (real *) g23,                             \
                                     (const int *) ind, *nelv);                \
    CUDA_CHECK(cudaGetLastError());

#define CASE_VECTOR_KSTEP_PADDED(LX, C)                                        \
    ax_helm_compr_kernel_vector_kstep_padded<real, LX, NEKO_EB(LX, C), H1U>    \
    <<<NEKO_EB_NBLCKS(*nelv, LX, C), NEKO_EB_NTHRDS(LX, C), 0, stream>>>       \
                                    ((real *) au, (real *) av, (real *) aw,    \
                                     (real *) u, (real *) v, (real *) w,       \
                                     (real *) dx, (real *) dy, (real *) dz,    \
                                     (real *) h1, h1s,                         \
                                     (real *) g11, (real *) g22,               \
                                     (real *) g33, (real *) g12, (real *) g13, \
                                     (real *) g23,                             \
                                     (const int *) ind, *nelv);                \
    CUDA_CHECK(cudaGetLastError());

/* Runtime dispatch onto the tuned elements per block candidate */
#define CASE_VECTOR_KSTEP_SEL(LX, SEL)                                         \
    switch (SEL) {                                                             \
    case 0:  CASE_VECTOR_KSTEP(LX, 0); break;                                  \
    case 1:  CASE_VECTOR_KSTEP(LX, 1); break;                                  \
    default: CASE_VECTOR_KSTEP(LX, 2); break;                                  \
    }

#define CASE_VECTOR_KSTEP_PADDED_SEL(LX, SEL)                                  \
    switch (SEL) {                                                             \
    case 0:  CASE_VECTOR_KSTEP_PADDED(LX, 0); break;                           \
    case 1:  CASE_VECTOR_KSTEP_PADDED(LX, 1); break;                           \
    default: CASE_VECTOR_KSTEP_PADDED(LX, 2); break;                           \
    }

#define CASE_VECTOR_DMMA(LX, C)                                                \
    ax_helm_compr_kernel_dmma_vector<real, LX, NEKO_DMMA_NW(C), H1U>           \
    <<<nblcks_dmma, NEKO_DMMA_NTHRDS(C), 0, stream>>>                          \
                                    ((real *) au, (real *) av, (real *) aw,    \
                                     (real *) u, (real *) v, (real *) w,       \
                                     (real *) dx, (real *) dy, (real *) dz,    \
                                     (real *) h1, h1s,                         \
                                     (real *) g11, (real *) g22,               \
                                     (real *) g33, (real *) g12, (real *) g13, \
                                     (real *) g23,                             \
                                     (const int *) ind);                       \
    CUDA_CHECK(cudaGetLastError());

/* Runtime dispatch onto the tuned warps per block candidate */
#define CASE_VECTOR_DMMA_SEL(LX, SEL)                                          \
    switch (SEL) {                                                             \
    case 0:  CASE_VECTOR_DMMA(LX, 0); break;                                   \
    case 1:  CASE_VECTOR_DMMA(LX, 1); break;                                   \
    default: CASE_VECTOR_DMMA(LX, 2); break;                                   \
    }

/* The TMA staged vector variant, same grid and candidates as
   CASE_VECTOR_DMMA; see dmma_tma_kernel.h */
#define CASE_VECTOR_DMMA_TMA(LX, C)                                            \
    ax_helm_compr_kernel_dmma_tma_vector<real, LX, NEKO_DMMA_NW(C), H1U>       \
    <<<nblcks_dmma, NEKO_DMMA_NTHRDS(C), 0, stream>>>                          \
                                    ((real *) au, (real *) av, (real *) aw,    \
                                     (real *) u, (real *) v, (real *) w,       \
                                     (real *) dx, (real *) dy, (real *) dz,    \
                                     (real *) h1, h1s,                         \
                                     (real *) g11, (real *) g22,               \
                                     (real *) g33, (real *) g12, (real *) g13, \
                                     (real *) g23,                             \
                                     (const int *) ind);                       \
    CUDA_CHECK(cudaGetLastError());

/* Runtime dispatch onto the tuned warps per block candidate */
#define CASE_VECTOR_DMMA_TMA_SEL(LX, SEL)                                      \
    switch (SEL) {                                                             \
    case 0:  CASE_VECTOR_DMMA_TMA(LX, 0); break;                               \
    case 1:  CASE_VECTOR_DMMA_TMA(LX, 1); break;                               \
    default: CASE_VECTOR_DMMA_TMA(LX, 2); break;                               \
    }

/*
 * The batched TMA variant. Unlike every other launch here it carries a dynamic
 * shared memory allocation -- 54800 B, past the 48 kB a block gets for free --
 * which the kernel has to opt into once before its first launch; see
 * ax_helm_compr_dmma_tma_batch_optin(), which is a predictable branch after
 * that.
 */
#define CASE_VECTOR_DMMA_TMA_BATCH(LX, C)                                      \
    (void) ax_helm_compr_dmma_tma_batch_optin<real, LX, NEKO_DMMA_NW(C),       \
                                              H1U>();                          \
    ax_helm_compr_kernel_dmma_tma_batch<real, LX, NEKO_DMMA_NW(C), H1U>        \
    <<<nblcks_dmma, NEKO_DMMA_NTHRDS(C),                                       \
       NEKO_DMMA_TMA_BATCH_SMEM, stream>>>                                     \
                                    ((real *) au, (real *) av, (real *) aw,    \
                                     (real *) u, (real *) v, (real *) w,       \
                                     (real *) dx, (real *) dy, (real *) dz,    \
                                     (real *) h1, h1s,                         \
                                     (real *) g11, (real *) g22,               \
                                     (real *) g33, (real *) g12, (real *) g13, \
                                     (real *) g23,                             \
                                     (const int *) ind);                       \
    CUDA_CHECK(cudaGetLastError());

/* Runtime dispatch onto the tuned warps per block candidate */
#define CASE_VECTOR_DMMA_TMA_BATCH_SEL(LX, SEL)                                \
    switch (SEL) {                                                             \
    case 0:  CASE_VECTOR_DMMA_TMA_BATCH(LX, 0); break;                         \
    case 1:  CASE_VECTOR_DMMA_TMA_BATCH(LX, 1); break;                         \
    default: CASE_VECTOR_DMMA_TMA_BATCH(LX, 2); break;                         \
    }

#define CASE_VECTOR(LX)                                                        \
    case LX:                                                                   \
      if (autotune_vec[LX] == 0 ) {                                            \
        autotune_vec[LX] = tune_compr_vector<LX, H1U>(au, av, aw, u, v, w,     \
                                                 dx, dy, dz, h1, h1s,          \
                                                 g11, g22, g33, g12,           \
                                                 g13, g23, ind, nelv, lx,      \
                                                 &autotune_vec_eb[LX],         \
                                                 &autotune_vec_nw[LX],         \
                                                 &autotune_vec_tw[LX],         \
                                                 &autotune_vec_bw[LX]);        \
      } else if (autotune_vec[LX] == 2 ) {                                     \
        CASE_VECTOR_KSTEP_SEL(LX, autotune_vec_eb[LX]);                        \
      } else if (autotune_vec[LX] == 3 ) {                                     \
        CASE_VECTOR_DMMA_SEL(LX, autotune_vec_nw[LX]);                         \
      } else if (autotune_vec[LX] == 4 ) {                                     \
        CASE_VECTOR_DMMA_TMA_SEL(LX, autotune_vec_tw[LX]);                     \
      } else if (autotune_vec[LX] == 5 ) {                                     \
        CASE_VECTOR_DMMA_TMA_BATCH_SEL(LX, autotune_vec_bw[LX]);               \
      }                                                                        \
       break

#define CASE_VECTOR_PADDED(LX)                                                 \
    case LX:                                                                   \
      if (autotune_vec[LX] == 0 ) {                                            \
        autotune_vec[LX] = tune_compr_vector_padded<LX, H1U>(au, av, aw,       \
                                                        u, v, w,               \
                                                        dx, dy, dz, h1, h1s,   \
                                                        g11, g22, g33,         \
                                                        g12, g13, g23, ind,    \
                                                        nelv, lx,              \
                                                        &autotune_vec_eb[LX],  \
                                                        &autotune_vec_nw[LX],  \
                                                        &autotune_vec_tw[LX],  \
                                                        &autotune_vec_bw[LX]); \
      } else if (autotune_vec[LX] == 2 ) {                                     \
        CASE_VECTOR_KSTEP_PADDED_SEL(LX, autotune_vec_eb[LX]);                 \
      } else if (autotune_vec[LX] == 3 ) {                                     \
        CASE_VECTOR_DMMA_SEL(LX, autotune_vec_nw[LX]);                         \
      } else if (autotune_vec[LX] == 4 ) {                                     \
        CASE_VECTOR_DMMA_TMA_SEL(LX, autotune_vec_tw[LX]);                     \
      } else if (autotune_vec[LX] == 5 ) {                                     \
        CASE_VECTOR_DMMA_TMA_BATCH_SEL(LX, autotune_vec_bw[LX]);               \
      }                                                                        \
       break

    switch(*lx) {
      CASE_VECTOR(2);
      CASE_VECTOR(3);
      CASE_VECTOR_PADDED(4);
      CASE_VECTOR(5);
      CASE_VECTOR(6);
      CASE_VECTOR(7);
      CASE_VECTOR_PADDED(8);
      CASE_VECTOR(9);
      CASE_VECTOR(10);
      CASE_VECTOR(11);
      CASE_VECTOR(12);
      CASE_VECTOR(13);
      CASE_VECTOR(14);
      CASE_VECTOR(15);
      CASE_VECTOR_PADDED(16);
      default:
        {
          fprintf(stderr, __FILE__ ": size not supported: %d\n", *lx);
          exit(1);
        }
      }
  }
}

extern "C" {

  /**
   * Fortran wrapper for device CUDA Ax,
   * compressed geometric factors
   *
   * h1u is non-zero if h1 holds the single value h1s at every point
   */
  void cuda_ax_helm_compr(void *w, void *u, void *dx, void *dy, void *dz,
                          void *dxt, void *dyt, void *dzt, void *h1,
                          real *h1s, int *h1u, void *g11,
                          void *g22, void *g33, void *g12, void *g13, void *g23,
                          void *ind, int *nelv, int *lx) {

    if (*h1u) {
      ax_helm_compr_run<true>(w, u, dx, dy, dz, dxt, dyt, dzt, h1, *h1s,
                              g11, g22, g33, g12, g13, g23, ind, nelv, lx);
    } else {
      ax_helm_compr_run<false>(w, u, dx, dy, dz, dxt, dyt, dzt, h1, *h1s,
                               g11, g22, g33, g12, g13, g23, ind, nelv, lx);
    }
  }

  /**
   * Fortran wrapper for device CUDA Ax vector version,
   * compressed geometric factors
   *
   * h1u is non-zero if h1 holds the single value h1s at every point
   */
  void cuda_ax_helm_compr_vector(void *au, void *av, void *aw, void *u, void *v,
                                 void *w, void *dx, void *dy, void *dz,
                                 void *dxt, void *dyt, void *dzt, void *h1,
                                 real *h1s, int *h1u,
                                 void *g11, void *g22, void *g33, void *g12,
                                 void *g13, void *g23, void *ind, int *nelv,
                                 int *lx) {

    if (*h1u) {
      ax_helm_compr_vector_run<true>(au, av, aw, u, v, w, dx, dy, dz,
                                     dxt, dyt, dzt, h1, *h1s,
                                     g11, g22, g33, g12, g13, g23,
                                     ind, nelv, lx);
    } else {
      ax_helm_compr_vector_run<false>(au, av, aw, u, v, w, dx, dy, dz,
                                      dxt, dyt, dzt, h1, *h1s,
                                      g11, g22, g33, g12, g13, g23,
                                      ind, nelv, lx);
    }
  }
}

template < const int LX, const bool H1U >
int tune_compr(void *w, void *u, void *dx, void *dy, void *dz, void *dxt,
               void *dyt, void *dzt, void *h1, real h1s,
               void *g11, void *g22, void *g33,
               void *g12, void *g13, void *g23, void *ind, int *nelv, int *lx,
               int *eb_sel, int *ch_sel, int *nw_sel, int *tw_sel) {
  cudaEvent_t start,stop;
  float time1[NEKO_CHUNKS_CANDIDATES];
  int best1 = 0;
  float time2[NEKO_EB_CANDIDATES];
  float time3[NEKO_DMMA_CANDIDATES];
  int best3 = 0;
  float time4[NEKO_DMMA_CANDIDATES];
  int best4 = 0;
  const int rounds = neko_tune_rounds();
  const int iters = neko_tune_iters();
  /* Candidates of the kstep sweep, one -- the unblocked shape -- when the
     elements per block sweep is off */
  const int eb_cand = neko_eb_sweep() ? NEKO_EB_CANDIDATES : 1;
  /* Geometry pinned by each formulation's own variable, -1 to sweep it */
  const int ch_pin = neko_chunks_pin();
  const int eb_pin = neko_eb_pin();
  const int nw_pin = neko_dmma_pin();
  const int tw_pin = neko_dmma_tma_pin();
  /* Formulation pinned by NEKO_AUTOTUNE, as the identifier tune_compr()
     returns */
  int strat = 0;
  const bool dmma = dmma_lx_supported<LX>() && cuda_have_dmma();
  /* Whether the pointers are bulk copy aligned is a property of this call
     rather than of the kernel, so it is checked rather than assumed, see
     dmma_tma_aligned() in dmma_tma_kernel.h */
  const bool tma = dmma_tma_lx_supported<LX>() && cuda_have_tma() &&
                   dmma_tma_aligned(w, u, h1, g11, g22, g33, g12, g13, g23);
  int best = 0;
  int retval;

  for (int c = 0; c < NEKO_EB_CANDIDATES; c++) {
    time2[c] = NEKO_TUNE_INIT;
  }
  for (int c = 0; c < NEKO_CHUNKS_CANDIDATES; c++) {
    time1[c] = NEKO_TUNE_INIT;
  }
  for (int c = 0; c < NEKO_DMMA_CANDIDATES; c++) {
    time3[c] = NEKO_TUNE_INIT;
    time4[c] = NEKO_TUNE_INIT;
  }

  const dim3 nblcks_1d((*nelv), 1, 1);
  const cudaStream_t stream = (cudaStream_t) glb_cmd_queue;

  char *env_value = NULL;
  char neko_log_buf[80];

  env_value=getenv("NEKO_AUTOTUNE");

  sprintf(neko_log_buf, "Autotune Ax compr (lx: %d)", *lx);
  log_section(neko_log_buf);

  *eb_sel = 0;
  *ch_sel = 0;
  *nw_sel = 0;
  *tw_sel = 0;

  /*
   * NEKO_AUTOTUNE names a formulation, and that is all it does: the sweep
   * below is narrowed to that one kernel family, but its geometry -- the
   * chunk size, the elements per block, the warps per block -- is still
   * measured candidate against candidate. A formulation this build or this
   * device does not have is reported and ignored, leaving the full sweep.
   */
  if(env_value) {
    if( !strcmp(env_value,"1D") ) {
      strat = 1;
    } else if( !strcmp(env_value,"KSTEP") ) {
      strat = 2;
    } else if( !strcmp(env_value,"DMMA") ) {
      if (dmma) {
        strat = 3;
      } else {
        sprintf(neko_log_buf, "DMMA strategy not available for this config");
        log_error(neko_log_buf);
      }
    } else if( !strcmp(env_value,"DMMA_TMA") ) {
      if (tma) {
        strat = 4;
      } else {
        sprintf(neko_log_buf,
                "DMMA_TMA strategy not available for this config");
        log_error(neko_log_buf);
      }
    } else {
       sprintf(neko_log_buf, "Invalid value set for NEKO_AUTOTUNE");
       log_error(neko_log_buf);
    }
  }

  /* Geometry of the pinned formulation, if its own variable fixes that too.
     Both pinned leaves nothing to measure, so the kernel is launched once and
     reported, which is what pinning has always done */
  const int pin = (strat == 1) ? ch_pin : (strat == 2) ? eb_pin :
                  (strat == 3) ? nw_pin : (strat == 4) ? tw_pin : -1;

  if (pin >= 0) {
    switch (strat) {
    case 1:
      *ch_sel = pin;
      CASE_1D_SEL(LX, pin);
      sprintf(neko_log_buf, "Set by env   : 1 (1D, %d chunk)",
              NEKO_CHUNKS_SEL(LX, pin));
      break;
    case 2:
      *eb_sel = pin;
      CASE_KSTEP_SEL(LX, pin);
      sprintf(neko_log_buf, "Set by env   : 2 (KSTEP, %d elem/block)",
              NEKO_EB_SEL(LX, pin));
      break;
    case 3:
      *nw_sel = pin;
      CASE_DMMA_SEL(LX, pin);
      sprintf(neko_log_buf, "Set by env   : 3 (DMMA, %d warps)",
              NEKO_DMMA_NW(pin));
      break;
    default:
      *tw_sel = pin;
      CASE_DMMA_TMA_SEL(LX, pin);
      sprintf(neko_log_buf, "Set by env   : 4 (DMMA_TMA, %d warps)",
              NEKO_DMMA_NW(pin));
      break;
    }
    log_message(neko_log_buf);
    log_end_section();
    return strat;
  }

  if (strat) {
    sprintf(neko_log_buf, "Set by env   : %d (%s)", strat, env_value);
    log_message(neko_log_buf);
  }

  /* Formulations the sweep considers, see NEKO_TUNE_FOR() */
  const bool try_1d = (strat == 0 || strat == 1);
  const bool try_kstep = (strat == 0 || strat == 2);
  const bool try_dmma = dmma && (strat == 0 || strat == 3);
  const bool try_tma = tma && (strat == 0 || strat == 4);

  cudaEventCreate(&start);
  cudaEventCreate(&stop);

  /* Warm every variant before timing anything: each specialisation has to
     be resident and the clocks at steady state, or whichever variant is
     timed first is measured on a colder part */
  for (int i = 0; i < NEKO_TUNE_WARMUP; i++) {
    NEKO_TUNE_FOR(c, try_1d, ch_pin, NEKO_CHUNKS_CANDIDATES) {
      CASE_1D_SEL(LX, c);
    }
    NEKO_TUNE_FOR(c, try_kstep, eb_pin, eb_cand) {
      CASE_KSTEP_SEL(LX, c);
    }
    NEKO_TUNE_FOR(c, try_dmma, nw_pin, NEKO_DMMA_CANDIDATES) {
      CASE_DMMA_SEL(LX, c);
    }
    NEKO_TUNE_FOR(c, try_tma, tw_pin, NEKO_DMMA_CANDIDATES) {
      CASE_DMMA_TMA_SEL(LX, c);
    }
  }

  /* Interleaved rounds, best time per variant: timing them one after another
     in a fixed order lets clock drift bias the comparison by position */
  for (int r = 0; r < rounds; r++) {
    NEKO_TUNE_FOR(c, try_1d, ch_pin, NEKO_CHUNKS_CANDIDATES) {
      NEKO_TUNE_TIME(time1, CASE_1D_SEL, LX, c, iters);
    }
    NEKO_TUNE_FOR(c, try_kstep, eb_pin, eb_cand) {
      NEKO_TUNE_TIME(time2, CASE_KSTEP_SEL, LX, c, iters);
    }
    NEKO_TUNE_FOR(c, try_dmma, nw_pin, NEKO_DMMA_CANDIDATES) {
      NEKO_TUNE_TIME(time3, CASE_DMMA_SEL, LX, c, iters);
    }
    NEKO_TUNE_FOR(c, try_tma, tw_pin, NEKO_DMMA_CANDIDATES) {
      NEKO_TUNE_TIME(time4, CASE_DMMA_TMA_SEL, LX, c, iters);
    }
  }

  NEKO_TUNE_LOG(LX, time1, time2);
  NEKO_TUNE_LOG_DMMA(LX, time3);
  NEKO_TUNE_LOG_DMMA_TMA(LX, time4);

  NEKO_TUNE_BEST(time1, best1, NEKO_CHUNKS_CANDIDATES);
  NEKO_TUNE_BEST(time2, best, NEKO_EB_CANDIDATES);
  NEKO_TUNE_BEST(time3, best3, NEKO_DMMA_CANDIDATES);
  NEKO_TUNE_BEST(time4, best4, NEKO_DMMA_CANDIDATES);
  *eb_sel = best;
  *ch_sel = best1;
  *nw_sel = best3;
  *tw_sel = best4;

  if (time1[best1] < time2[best]) {
    retval = 1;
  } else {
    retval = 2;
  }

  /* The dmma variants join the comparison only where they exist, their
     candidates are left at NEKO_TUNE_INIT otherwise */
  float tbest = (retval == 1) ? time1[best1] : time2[best];

  if (time3[best3] < tbest) {
    retval = 3;
    tbest = time3[best3];
  }
  if (time4[best4] < tbest) {
    retval = 4;
  }

  cudaEventDestroy(start);
  cudaEventDestroy(stop);

  /* The tuner stands in for a real Ax evaluation, and the variants do not
     sum in the same order, so leave the output of the chosen kernel in w */
  if (retval == 1) {
    CASE_1D_SEL(LX, best1);
  } else if (retval == 2) {
    CASE_KSTEP_SEL(LX, best);
  } else if (retval == 3) {
    CASE_DMMA_SEL(LX, best3);
  } else {
    CASE_DMMA_TMA_SEL(LX, best4);
  }

  if (retval == 1) {
    sprintf(neko_log_buf, "Chose        : 1 (1D, %d chunk)",
            NEKO_CHUNKS_SEL(LX, best1));
  } else if (retval == 2) {
    sprintf(neko_log_buf, "Chose        : 2 (KSTEP, %d elem/block)",
            NEKO_EB_SEL(LX, best));
  } else if (retval == 3) {
    sprintf(neko_log_buf, "Chose        : 3 (DMMA, %d warps, %d elem/blk)",
            NEKO_DMMA_NW(best3), NEKO_DMMA_PACK(LX));
  } else {
    sprintf(neko_log_buf, "Chose        : 4 (DMMA_TMA, %d warps)",
            NEKO_DMMA_NW(best4));
  }
  log_message(neko_log_buf);
  log_end_section();
  return retval;
}

template < const int LX, const bool H1U >
int tune_compr_padded(void *w, void *u, void *dx, void *dy, void *dz, void *dxt,
                      void *dyt, void *dzt, void *h1, real h1s,
                      void *g11, void *g22,
                      void *g33, void *g12, void *g13, void *g23, void *ind,
                      int *nelv, int *lx, int *eb_sel, int *ch_sel, int *nw_sel,
                      int *tw_sel) {
  cudaEvent_t start, stop;
  float time1[NEKO_CHUNKS_CANDIDATES];
  int best1 = 0;
  float time2[NEKO_EB_CANDIDATES];
  float time3[NEKO_DMMA_CANDIDATES];
  int best3 = 0;
  float time4[NEKO_DMMA_CANDIDATES];
  int best4 = 0;
  const int rounds = neko_tune_rounds();
  const int iters = neko_tune_iters();
  /* Candidates of the kstep sweep, see tune_compr() */
  const int eb_cand = neko_eb_sweep() ? NEKO_EB_CANDIDATES : 1;
  /* Geometry pinned by each formulation's own variable, -1 to sweep it */
  const int ch_pin = neko_chunks_pin();
  const int eb_pin = neko_eb_pin();
  const int nw_pin = neko_dmma_pin();
  const int tw_pin = neko_dmma_tma_pin();
  /* Formulation pinned by NEKO_AUTOTUNE, as the identifier this returns */
  int strat = 0;
  const bool dmma = dmma_lx_supported<LX>() && cuda_have_dmma();
  /* Whether the pointers are bulk copy aligned is a property of this call
     rather than of the kernel, so it is checked rather than assumed, see
     dmma_tma_aligned() in dmma_tma_kernel.h */
  const bool tma = dmma_tma_lx_supported<LX>() && cuda_have_tma() &&
                   dmma_tma_aligned(w, u, h1, g11, g22, g33, g12, g13, g23);
  int best = 0;
  int retval;

  for (int c = 0; c < NEKO_EB_CANDIDATES; c++) {
    time2[c] = NEKO_TUNE_INIT;
  }
  for (int c = 0; c < NEKO_CHUNKS_CANDIDATES; c++) {
    time1[c] = NEKO_TUNE_INIT;
  }
  for (int c = 0; c < NEKO_DMMA_CANDIDATES; c++) {
    time3[c] = NEKO_TUNE_INIT;
    time4[c] = NEKO_TUNE_INIT;
  }

  const dim3 nblcks_1d((*nelv), 1, 1);
  const cudaStream_t stream = (cudaStream_t) glb_cmd_queue;

  char *env_value = NULL;
  char neko_log_buf[80];

  env_value=getenv("NEKO_AUTOTUNE");

  sprintf(neko_log_buf, "Autotune Ax compr (lx: %d)", *lx);
  log_section(neko_log_buf);

  *eb_sel = 0;
  *ch_sel = 0;
  *nw_sel = 0;
  *tw_sel = 0;

  /* NEKO_AUTOTUNE names a formulation and nothing more, see tune_compr() */
  if(env_value) {
    if( !strcmp(env_value,"1D") ) {
      strat = 1;
    } else if( !strcmp(env_value,"KSTEP") ) {
      strat = 2;
    } else if( !strcmp(env_value,"DMMA") ) {
      if (dmma) {
        strat = 3;
      } else {
        sprintf(neko_log_buf, "DMMA strategy not available for this config");
        log_error(neko_log_buf);
      }
    } else if( !strcmp(env_value,"DMMA_TMA") ) {
      if (tma) {
        strat = 4;
      } else {
        sprintf(neko_log_buf,
                "DMMA_TMA strategy not available for this config");
        log_error(neko_log_buf);
      }
    } else {
      sprintf(neko_log_buf, "Invalid value set for NEKO_AUTOTUNE");
      log_error(neko_log_buf);
    }
  }

  /* Formulation and geometry both pinned leaves nothing to measure */
  const int pin = (strat == 1) ? ch_pin : (strat == 2) ? eb_pin :
                  (strat == 3) ? nw_pin : (strat == 4) ? tw_pin : -1;

  if (pin >= 0) {
    switch (strat) {
    case 1:
      *ch_sel = pin;
      CASE_1D_SEL(LX, pin);
      sprintf(neko_log_buf, "Set by env   : 1 (1D, %d chunk)",
              NEKO_CHUNKS_SEL(LX, pin));
      break;
    case 2:
      *eb_sel = pin;
      CASE_KSTEP_PADDED_SEL(LX, pin);
      sprintf(neko_log_buf, "Set by env   : 2 (KSTEP, %d elem/block)",
              NEKO_EB_SEL(LX, pin));
      break;
    case 3:
      *nw_sel = pin;
      CASE_DMMA_SEL(LX, pin);
      sprintf(neko_log_buf, "Set by env   : 3 (DMMA, %d warps)",
              NEKO_DMMA_NW(pin));
      break;
    default:
      *tw_sel = pin;
      CASE_DMMA_TMA_SEL(LX, pin);
      sprintf(neko_log_buf, "Set by env   : 4 (DMMA_TMA, %d warps)",
              NEKO_DMMA_NW(pin));
      break;
    }
    log_message(neko_log_buf);
    log_end_section();
    return strat;
  }

  if (strat) {
    sprintf(neko_log_buf, "Set by env   : %d (%s)", strat, env_value);
    log_message(neko_log_buf);
  }

  /* Formulations the sweep considers, see NEKO_TUNE_FOR() */
  const bool try_1d = (strat == 0 || strat == 1);
  const bool try_kstep = (strat == 0 || strat == 2);
  const bool try_dmma = dmma && (strat == 0 || strat == 3);
  const bool try_tma = tma && (strat == 0 || strat == 4);

  cudaEventCreate(&start);
  cudaEventCreate(&stop);

  /* Warm every variant before timing anything: each specialisation has to
     be resident and the clocks at steady state, or whichever variant is
     timed first is measured on a colder part */
  for (int i = 0; i < NEKO_TUNE_WARMUP; i++) {
    NEKO_TUNE_FOR(c, try_1d, ch_pin, NEKO_CHUNKS_CANDIDATES) {
      CASE_1D_SEL(LX, c);
    }
    NEKO_TUNE_FOR(c, try_kstep, eb_pin, eb_cand) {
      CASE_KSTEP_PADDED_SEL(LX, c);
    }
    NEKO_TUNE_FOR(c, try_dmma, nw_pin, NEKO_DMMA_CANDIDATES) {
      CASE_DMMA_SEL(LX, c);
    }
    NEKO_TUNE_FOR(c, try_tma, tw_pin, NEKO_DMMA_CANDIDATES) {
      CASE_DMMA_TMA_SEL(LX, c);
    }
  }

  /* Interleaved rounds, best time per variant: timing them one after another
     in a fixed order lets clock drift bias the comparison by position */
  for (int r = 0; r < rounds; r++) {
    NEKO_TUNE_FOR(c, try_1d, ch_pin, NEKO_CHUNKS_CANDIDATES) {
      NEKO_TUNE_TIME(time1, CASE_1D_SEL, LX, c, iters);
    }
    NEKO_TUNE_FOR(c, try_kstep, eb_pin, eb_cand) {
      NEKO_TUNE_TIME(time2, CASE_KSTEP_PADDED_SEL, LX, c, iters);
    }
    NEKO_TUNE_FOR(c, try_dmma, nw_pin, NEKO_DMMA_CANDIDATES) {
      NEKO_TUNE_TIME(time3, CASE_DMMA_SEL, LX, c, iters);
    }
    NEKO_TUNE_FOR(c, try_tma, tw_pin, NEKO_DMMA_CANDIDATES) {
      NEKO_TUNE_TIME(time4, CASE_DMMA_TMA_SEL, LX, c, iters);
    }
  }

  NEKO_TUNE_LOG(LX, time1, time2);
  NEKO_TUNE_LOG_DMMA(LX, time3);
  NEKO_TUNE_LOG_DMMA_TMA(LX, time4);

  NEKO_TUNE_BEST(time1, best1, NEKO_CHUNKS_CANDIDATES);
  NEKO_TUNE_BEST(time2, best, NEKO_EB_CANDIDATES);
  NEKO_TUNE_BEST(time3, best3, NEKO_DMMA_CANDIDATES);
  NEKO_TUNE_BEST(time4, best4, NEKO_DMMA_CANDIDATES);
  *eb_sel = best;
  *ch_sel = best1;
  *nw_sel = best3;
  *tw_sel = best4;

  if (time1[best1] < time2[best]) {
    retval = 1;
  } else {
    retval = 2;
  }

  /* The dmma variants join the comparison only where they exist, their
     candidates are left at NEKO_TUNE_INIT otherwise */
  float tbest = (retval == 1) ? time1[best1] : time2[best];

  if (time3[best3] < tbest) {
    retval = 3;
    tbest = time3[best3];
  }
  if (time4[best4] < tbest) {
    retval = 4;
  }

  cudaEventDestroy(start);
  cudaEventDestroy(stop);

  /* Leave the output of the chosen kernel in w, see tune_compr() */
  if (retval == 1) {
    CASE_1D_SEL(LX, best1);
  } else if (retval == 2) {
    CASE_KSTEP_PADDED_SEL(LX, best);
  } else if (retval == 3) {
    CASE_DMMA_SEL(LX, best3);
  } else {
    CASE_DMMA_TMA_SEL(LX, best4);
  }

  if (retval == 1) {
    sprintf(neko_log_buf, "Chose        : 1 (1D, %d chunk)",
            NEKO_CHUNKS_SEL(LX, best1));
  } else if (retval == 2) {
    sprintf(neko_log_buf, "Chose        : 2 (KSTEP, %d elem/block)",
            NEKO_EB_SEL(LX, best));
  } else if (retval == 3) {
    sprintf(neko_log_buf, "Chose        : 3 (DMMA, %d warps, %d elem/blk)",
            NEKO_DMMA_NW(best3), NEKO_DMMA_PACK(LX));
  } else {
    sprintf(neko_log_buf, "Chose        : 4 (DMMA_TMA, %d warps)",
            NEKO_DMMA_NW(best4));
  }
  log_message(neko_log_buf);
  log_end_section();
  return retval;
}

/*
 * The tuner of the high order cases, see CASE_LARGE. kstep is the only
 * formulation up here, so NEKO_AUTOTUNE has nothing to choose between and
 * is not consulted: what is measured is the elements per block candidates
 * of elem_block.h, under the same NEKO_EB_TUNE, NEKO_EB, NEKO_TUNE_ROUNDS
 * and NEKO_TUNE_ITERS as in tune_compr(). Returns the kstep identifier, 2.
 *
 * The block size limit folds some candidates onto the same shape at these
 * orders, so repeats are skipped rather than timed and reported twice. With
 * fewer than two shapes left, as when the sweep is off, the kernel is
 * launched one element per block as it always was, with nothing timed and
 * nothing logged.
 */
template < const int LX, const bool H1U >
int tune_compr_large(void *w, void *u, void *dx, void *dy, void *dz,
                     void *h1, real h1s,
                     void *g11, void *g22, void *g33, void *g12,
                     void *g13, void *g23, void *ind,
                     int *nelv, int *lx, int *eb_sel) {
  cudaEvent_t start, stop;
  float time2[NEKO_EB_CANDIDATES];
  bool skip[NEKO_EB_CANDIDATES];
  int ncand = 0;
  int best = 0;
  const int rounds = neko_tune_rounds();
  const int iters = neko_tune_iters();
  /* Candidates of the sweep, one -- the unblocked shape -- when it is off */
  const int eb_cand = neko_eb_sweep() ? NEKO_EB_CANDIDATES : 1;
  const int eb_pin = neko_eb_pin();
  const cudaStream_t stream = (cudaStream_t) glb_cmd_queue;
  char neko_log_buf[80];

  for (int c = 0; c < NEKO_EB_CANDIDATES; c++) {
    time2[c] = NEKO_TUNE_INIT;
    skip[c] = (c >= eb_cand);
    for (int p = 0; p < c && !skip[c]; p++) {
      skip[c] = (NEKO_EB_SEL(LX, p) == NEKO_EB_SEL(LX, c));
    }
    if (!skip[c]) {
      ncand++;
    }
  }

  *eb_sel = 0;

  if (eb_pin < 0 && ncand < 2) {
    CASE_KSTEP_SEL(LX, 0);
    return 2;
  }

  sprintf(neko_log_buf, "Autotune Ax compr (lx: %d)", *lx);
  log_section(neko_log_buf);

  /* Pinned, which leaves nothing to measure: launched once and reported */
  if (eb_pin >= 0) {
    *eb_sel = eb_pin;
    CASE_KSTEP_SEL(LX, eb_pin);
    sprintf(neko_log_buf, "Set by env   : 2 (KSTEP, %d elem/block)",
            NEKO_EB_SEL(LX, eb_pin));
    log_message(neko_log_buf);
    log_end_section();
    return 2;
  }

  cudaEventCreate(&start);
  cudaEventCreate(&stop);

  /* Warm every candidate before timing anything, see tune_compr() */
  for (int i = 0; i < NEKO_TUNE_WARMUP; i++) {
    for (int c = 0; c < NEKO_EB_CANDIDATES; c++) {
      if (!skip[c]) {
        CASE_KSTEP_SEL(LX, c);
      }
    }
  }

  /* Interleaved rounds, best time per candidate, see tune_compr() */
  for (int r = 0; r < rounds; r++) {
    for (int c = 0; c < NEKO_EB_CANDIDATES; c++) {
      if (!skip[c]) {
        NEKO_TUNE_TIME(time2, CASE_KSTEP_SEL, LX, c, iters);
      }
    }
  }

  for (int c = 0; c < NEKO_EB_CANDIDATES; c++) {
    if (time2[c] >= NEKO_TUNE_INIT) { continue; }
    sprintf(neko_log_buf, "KSTEP eb=%-4d: %9.2f us/call",
            NEKO_EB_SEL(LX, c), NEKO_TUNE_US(time2[c], iters));
    log_message(neko_log_buf);
  }

  NEKO_TUNE_BEST(time2, best, NEKO_EB_CANDIDATES);
  *eb_sel = best;

  cudaEventDestroy(start);
  cudaEventDestroy(stop);

  /* The tuner stands in for a real Ax evaluation, so leave the output of
     the chosen kernel in w */
  CASE_KSTEP_SEL(LX, best);

  sprintf(neko_log_buf, "Chose        : 2 (KSTEP, %d elem/block)",
          NEKO_EB_SEL(LX, best));
  log_message(neko_log_buf);
  log_end_section();
  return 2;
}

/* tune_compr_large() on the padded kstep kernel, see CASE_LARGE_PADDED */
template < const int LX, const bool H1U >
int tune_compr_large_padded(void *w, void *u, void *dx, void *dy, void *dz,
                            void *h1, real h1s,
                            void *g11, void *g22, void *g33, void *g12,
                            void *g13, void *g23, void *ind,
                            int *nelv, int *lx, int *eb_sel) {
  cudaEvent_t start, stop;
  float time2[NEKO_EB_CANDIDATES];
  bool skip[NEKO_EB_CANDIDATES];
  int ncand = 0;
  int best = 0;
  const int rounds = neko_tune_rounds();
  const int iters = neko_tune_iters();
  /* Candidates of the sweep, one -- the unblocked shape -- when it is off */
  const int eb_cand = neko_eb_sweep() ? NEKO_EB_CANDIDATES : 1;
  const int eb_pin = neko_eb_pin();
  const cudaStream_t stream = (cudaStream_t) glb_cmd_queue;
  char neko_log_buf[80];

  for (int c = 0; c < NEKO_EB_CANDIDATES; c++) {
    time2[c] = NEKO_TUNE_INIT;
    skip[c] = (c >= eb_cand);
    for (int p = 0; p < c && !skip[c]; p++) {
      skip[c] = (NEKO_EB_SEL(LX, p) == NEKO_EB_SEL(LX, c));
    }
    if (!skip[c]) {
      ncand++;
    }
  }

  *eb_sel = 0;

  if (eb_pin < 0 && ncand < 2) {
    CASE_KSTEP_PADDED_SEL(LX, 0);
    return 2;
  }

  sprintf(neko_log_buf, "Autotune Ax compr (lx: %d)", *lx);
  log_section(neko_log_buf);

  /* Pinned, which leaves nothing to measure: launched once and reported */
  if (eb_pin >= 0) {
    *eb_sel = eb_pin;
    CASE_KSTEP_PADDED_SEL(LX, eb_pin);
    sprintf(neko_log_buf, "Set by env   : 2 (KSTEP, %d elem/block)",
            NEKO_EB_SEL(LX, eb_pin));
    log_message(neko_log_buf);
    log_end_section();
    return 2;
  }

  cudaEventCreate(&start);
  cudaEventCreate(&stop);

  /* Warm every candidate before timing anything, see tune_compr() */
  for (int i = 0; i < NEKO_TUNE_WARMUP; i++) {
    for (int c = 0; c < NEKO_EB_CANDIDATES; c++) {
      if (!skip[c]) {
        CASE_KSTEP_PADDED_SEL(LX, c);
      }
    }
  }

  /* Interleaved rounds, best time per candidate, see tune_compr() */
  for (int r = 0; r < rounds; r++) {
    for (int c = 0; c < NEKO_EB_CANDIDATES; c++) {
      if (!skip[c]) {
        NEKO_TUNE_TIME(time2, CASE_KSTEP_PADDED_SEL, LX, c, iters);
      }
    }
  }

  for (int c = 0; c < NEKO_EB_CANDIDATES; c++) {
    if (time2[c] >= NEKO_TUNE_INIT) { continue; }
    sprintf(neko_log_buf, "KSTEP eb=%-4d: %9.2f us/call",
            NEKO_EB_SEL(LX, c), NEKO_TUNE_US(time2[c], iters));
    log_message(neko_log_buf);
  }

  NEKO_TUNE_BEST(time2, best, NEKO_EB_CANDIDATES);
  *eb_sel = best;

  cudaEventDestroy(start);
  cudaEventDestroy(stop);

  /* The tuner stands in for a real Ax evaluation, so leave the output of
     the chosen kernel in w */
  CASE_KSTEP_PADDED_SEL(LX, best);

  sprintf(neko_log_buf, "Chose        : 2 (KSTEP, %d elem/block)",
          NEKO_EB_SEL(LX, best));
  log_message(neko_log_buf);
  log_end_section();
  return 2;
}


/*
 * Autotuner for the vector Ax
 *
 * The vector operator has no 1d variant, so the sweep is the elements per
 * block candidates of the kstep variant against the warps per block
 * candidates of the dmma variant -- the same two dimensions the scalar tuner
 * sweeps, and the same shape as the HIP vector tuner. See the note at the top
 * of ax_helm_compr_kernel.h for why blocking is not expected to pay here, and
 * why it is measured rather than assumed. Sampling follows the scalar tuner:
 * interleaved rounds, best round per candidate.
 *
 * @note The section title has to fit the 30 character header field in
 * log_section(), which truncates rather than wraps -- hence "Ax compr vec"
 * rather than the "Ax helm compr vector" it reads as.
 */
template < const int LX, const bool H1U >
int tune_compr_vector(void *au, void *av, void *aw, void *u, void *v, void *w,
                      void *dx, void *dy, void *dz, void *h1, real h1s,
                      void *g11,
                      void *g22, void *g33, void *g12, void *g13, void *g23,
                      void *ind, int *nelv, int *lx, int *eb_sel, int *nw_sel,
                      int *tw_sel, int *bw_sel) {
  cudaEvent_t start, stop;
  float time2[NEKO_EB_CANDIDATES];
  int best2 = 0;
  float time3[NEKO_DMMA_CANDIDATES];
  int best3 = 0;
  float time4[NEKO_DMMA_CANDIDATES];
  int best4 = 0;
  float time5[NEKO_DMMA_CANDIDATES];
  int best5 = 0;
  const int rounds = neko_tune_rounds();
  const int iters = neko_tune_iters();
  /* Candidates of the kstep sweep, see tune_compr() */
  const int eb_cand = neko_eb_sweep() ? NEKO_EB_CANDIDATES : 1;
  /* Geometry pinned by each formulation's own variable, -1 to sweep it */
  const int eb_pin = neko_eb_pin();
  const int nw_pin = neko_dmma_pin();
  const int tw_pin = neko_dmma_tma_pin();
  /* Formulation pinned by NEKO_AUTOTUNE, as the identifier this returns */
  int strat = 0;
  const bool dmma = dmma_vector_lx_supported<LX>() && cuda_have_dmma();
  /* Whether the pointers are bulk copy aligned is a property of this call
     rather than of the kernel, see dmma_tma_vector_aligned() */
  const bool tma = dmma_tma_vector_lx_supported<LX>() && cuda_have_tma() &&
                   dmma_tma_vector_aligned(au, av, aw, u, v, w, h1,
                                           g11, g22, g33, g12, g13, g23);
  /* Same pointers, and additionally the device has to grant the block the
     dynamic allocation, see cuda_have_tma_batch() */
  const bool batch = dmma_tma_batch_lx_supported<LX>() && cuda_have_tma_batch()
                     && dmma_tma_vector_aligned(au, av, aw, u, v, w, h1,
                                                g11, g22, g33,
                                                g12, g13, g23);
  int retval;

  for (int c = 0; c < NEKO_EB_CANDIDATES; c++) {
    time2[c] = NEKO_TUNE_INIT;
  }
  for (int c = 0; c < NEKO_DMMA_CANDIDATES; c++) {
    time3[c] = NEKO_TUNE_INIT;
    time4[c] = NEKO_TUNE_INIT;
    time5[c] = NEKO_TUNE_INIT;
  }

  const dim3 nblcks_dmma((*nelv), 1, 1);
  const cudaStream_t stream = (cudaStream_t) glb_cmd_queue;

  char *env_value = NULL;
  char neko_log_buf[80];

  env_value=getenv("NEKO_AUTOTUNE");

  sprintf(neko_log_buf, "Autotune Ax compr vec (lx: %d)", *lx);
  log_section(neko_log_buf);

  *eb_sel = 0;
  *nw_sel = 0;
  *tw_sel = 0;
  *bw_sel = 0;

  /* NEKO_AUTOTUNE names a formulation and nothing more, see tune_compr() */
  if(env_value) {
    if( !strcmp(env_value,"KSTEP") || !strcmp(env_value,"1D") ) {
      /* No 1d variant here, so either pin lands on kstep */
      strat = 2;
    } else if( !strcmp(env_value,"DMMA") ) {
      if (dmma) {
        strat = 3;
      } else {
        sprintf(neko_log_buf, "DMMA strategy not available for this config");
        log_error(neko_log_buf);
      }
    } else if( !strcmp(env_value,"DMMA_TMA") ) {
      if (tma) {
        strat = 4;
      } else {
        sprintf(neko_log_buf,
                "DMMA_TMA strategy not available for this config");
        log_error(neko_log_buf);
      }
    } else if( !strcmp(env_value,"DMMA_TMA_BATCH") ) {
      if (batch) {
        strat = 5;
      } else {
        sprintf(neko_log_buf,
                "DMMA_TMA_BATCH strategy not available for this config");
        log_error(neko_log_buf);
      }
    } else {
      sprintf(neko_log_buf, "Invalid value set for NEKO_AUTOTUNE");
      log_error(neko_log_buf);
    }
  }

  /* Formulation and geometry both pinned leaves nothing to measure. The two
     TMA forms share NEKO_DMMA_TMA_NW, hence the same pin for both */
  const int pin = (strat == 2) ? eb_pin : (strat == 3) ? nw_pin :
                  (strat == 4 || strat == 5) ? tw_pin : -1;

  if (pin >= 0) {
    switch (strat) {
    case 2:
      *eb_sel = pin;
      CASE_VECTOR_KSTEP_SEL(LX, pin);
      sprintf(neko_log_buf, "Set by env   : 2 (KSTEP, %d elem/block)",
              NEKO_EB_SEL(LX, pin));
      break;
    case 3:
      *nw_sel = pin;
      CASE_VECTOR_DMMA_SEL(LX, pin);
      sprintf(neko_log_buf, "Set by env   : 3 (DMMA, %d warps)",
              NEKO_DMMA_NW(pin));
      break;
    case 4:
      *tw_sel = pin;
      CASE_VECTOR_DMMA_TMA_SEL(LX, pin);
      sprintf(neko_log_buf, "Set by env   : 4 (DMMA_TMA, %d warps)",
              NEKO_DMMA_NW(pin));
      break;
    default:
      *bw_sel = pin;
      CASE_VECTOR_DMMA_TMA_BATCH_SEL(LX, pin);
      sprintf(neko_log_buf, "Set by env   : 5 (DMMA_TMA_BATCH, %d warps)",
              NEKO_DMMA_NW(pin));
      break;
    }
    log_message(neko_log_buf);
    log_end_section();
    return strat;
  }

  if (strat) {
    sprintf(neko_log_buf, "Set by env   : %d (%s)", strat, env_value);
    log_message(neko_log_buf);
  }

  /* Formulations the sweep considers, see NEKO_TUNE_FOR() */
  const bool try_kstep = (strat == 0 || strat == 2);
  const bool try_dmma = dmma && (strat == 0 || strat == 3);
  const bool try_tma = tma && (strat == 0 || strat == 4);
  const bool try_batch = batch && (strat == 0 || strat == 5);

  cudaEventCreate(&start);
  cudaEventCreate(&stop);

  /* Warm every variant before timing anything, see tune_compr() */
  for (int i = 0; i < NEKO_TUNE_WARMUP; i++) {
    NEKO_TUNE_FOR(c, try_kstep, eb_pin, eb_cand) {
      CASE_VECTOR_KSTEP_SEL(LX, c);
    }
    NEKO_TUNE_FOR(c, try_dmma, nw_pin, NEKO_DMMA_CANDIDATES) {
      CASE_VECTOR_DMMA_SEL(LX, c);
    }
    NEKO_TUNE_FOR(c, try_tma, tw_pin, NEKO_DMMA_CANDIDATES) {
      CASE_VECTOR_DMMA_TMA_SEL(LX, c);
    }
    NEKO_TUNE_FOR(c, try_batch, tw_pin, NEKO_DMMA_CANDIDATES) {
      CASE_VECTOR_DMMA_TMA_BATCH_SEL(LX, c);
    }
  }

  for (int r = 0; r < rounds; r++) {
    NEKO_TUNE_FOR(c, try_kstep, eb_pin, eb_cand) {
      NEKO_TUNE_TIME(time2, CASE_VECTOR_KSTEP_SEL, LX, c, iters);
    }
    NEKO_TUNE_FOR(c, try_dmma, nw_pin, NEKO_DMMA_CANDIDATES) {
      NEKO_TUNE_TIME(time3, CASE_VECTOR_DMMA_SEL, LX, c, iters);
    }
    NEKO_TUNE_FOR(c, try_tma, tw_pin, NEKO_DMMA_CANDIDATES) {
      NEKO_TUNE_TIME(time4, CASE_VECTOR_DMMA_TMA_SEL, LX, c, iters);
    }
    NEKO_TUNE_FOR(c, try_batch, tw_pin, NEKO_DMMA_CANDIDATES) {
      NEKO_TUNE_TIME(time5, CASE_VECTOR_DMMA_TMA_BATCH_SEL, LX, c, iters);
    }
  }

  for (int c = 0; c < NEKO_EB_CANDIDATES; c++) {
    if (time2[c] >= NEKO_TUNE_INIT) { continue; }
    sprintf(neko_log_buf, "KSTEP eb=%-4d: %9.2f us/call",
            NEKO_EB_SEL(LX, c), NEKO_TUNE_US(time2[c], iters));
    log_message(neko_log_buf);
  }
  NEKO_TUNE_LOG_DMMA(LX, time3);
  NEKO_TUNE_LOG_DMMA_TMA(LX, time4);
  NEKO_TUNE_LOG_DMMA_TMA_BATCH(LX, time5);

  NEKO_TUNE_BEST(time2, best2, NEKO_EB_CANDIDATES);
  NEKO_TUNE_BEST(time3, best3, NEKO_DMMA_CANDIDATES);
  NEKO_TUNE_BEST(time4, best4, NEKO_DMMA_CANDIDATES);
  NEKO_TUNE_BEST(time5, best5, NEKO_DMMA_CANDIDATES);
  *eb_sel = best2;
  *nw_sel = best3;
  *tw_sel = best4;
  *bw_sel = best5;

  /* The dmma variants join the comparison only where they exist, their
     candidates are left at NEKO_TUNE_INIT otherwise */
  float tbest = time2[best2];

  retval = 2;
  if (time3[best3] < tbest) { retval = 3; tbest = time3[best3]; }
  if (time4[best4] < tbest) { retval = 4; tbest = time4[best4]; }
  if (time5[best5] < tbest) { retval = 5; }

  cudaEventDestroy(start);
  cudaEventDestroy(stop);

  /* The tuner stands in for a real Ax evaluation, and the variants do not
     sum in the same order, so leave the output of the chosen kernel in
     au, av and aw */
  if (retval == 2) {
    CASE_VECTOR_KSTEP_SEL(LX, best2);
    sprintf(neko_log_buf, "Chose        : 2 (KSTEP, %d elem/block)",
            NEKO_EB_SEL(LX, best2));
  } else if (retval == 3) {
    CASE_VECTOR_DMMA_SEL(LX, best3);
    sprintf(neko_log_buf, "Chose        : 3 (DMMA, %d warps, %d elem/blk)",
            NEKO_DMMA_NW(best3), NEKO_DMMA_PACK(LX));
  } else if (retval == 4) {
    CASE_VECTOR_DMMA_TMA_SEL(LX, best4);
    sprintf(neko_log_buf, "Chose        : 4 (DMMA_TMA, %d warps)",
            NEKO_DMMA_NW(best4));
  } else {
    CASE_VECTOR_DMMA_TMA_BATCH_SEL(LX, best5);
    sprintf(neko_log_buf, "Chose        : 5 (DMMA_TMA_BATCH, %d warps)",
            NEKO_DMMA_NW(best5));
  }
  log_message(neko_log_buf);
  log_end_section();
  return retval;
}

/* Padded variant of tune_compr_vector(), see the note on bank conflicts
   above */
template < const int LX, const bool H1U >
int tune_compr_vector_padded(void *au, void *av, void *aw, void *u, void *v,
                             void *w, void *dx, void *dy, void *dz, void *h1,
                             real h1s,
                             void *g11, void *g22, void *g33, void *g12,
                             void *g13, void *g23, void *ind, int *nelv,
                             int *lx, int *eb_sel, int *nw_sel, int *tw_sel,
                             int *bw_sel) {
  cudaEvent_t start, stop;
  float time2[NEKO_EB_CANDIDATES];
  int best2 = 0;
  float time3[NEKO_DMMA_CANDIDATES];
  int best3 = 0;
  float time4[NEKO_DMMA_CANDIDATES];
  int best4 = 0;
  float time5[NEKO_DMMA_CANDIDATES];
  int best5 = 0;
  const int rounds = neko_tune_rounds();
  const int iters = neko_tune_iters();
  /* Candidates of the kstep sweep, see tune_compr() */
  const int eb_cand = neko_eb_sweep() ? NEKO_EB_CANDIDATES : 1;
  /* Geometry pinned by each formulation's own variable, -1 to sweep it */
  const int eb_pin = neko_eb_pin();
  const int nw_pin = neko_dmma_pin();
  const int tw_pin = neko_dmma_tma_pin();
  /* Formulation pinned by NEKO_AUTOTUNE, as the identifier this returns */
  int strat = 0;
  const bool dmma = dmma_vector_lx_supported<LX>() && cuda_have_dmma();
  /* Whether the pointers are bulk copy aligned is a property of this call
     rather than of the kernel, see dmma_tma_vector_aligned() */
  const bool tma = dmma_tma_vector_lx_supported<LX>() && cuda_have_tma() &&
                   dmma_tma_vector_aligned(au, av, aw, u, v, w, h1,
                                           g11, g22, g33, g12, g13, g23);
  /* Same pointers, and additionally the device has to grant the block the
     dynamic allocation, see cuda_have_tma_batch() */
  const bool batch = dmma_tma_batch_lx_supported<LX>() && cuda_have_tma_batch()
                     && dmma_tma_vector_aligned(au, av, aw, u, v, w, h1,
                                                g11, g22, g33,
                                                g12, g13, g23);
  int retval;

  for (int c = 0; c < NEKO_EB_CANDIDATES; c++) {
    time2[c] = NEKO_TUNE_INIT;
  }
  for (int c = 0; c < NEKO_DMMA_CANDIDATES; c++) {
    time3[c] = NEKO_TUNE_INIT;
    time4[c] = NEKO_TUNE_INIT;
    time5[c] = NEKO_TUNE_INIT;
  }

  const dim3 nblcks_dmma((*nelv), 1, 1);
  const cudaStream_t stream = (cudaStream_t) glb_cmd_queue;

  char *env_value = NULL;
  char neko_log_buf[80];

  env_value=getenv("NEKO_AUTOTUNE");

  sprintf(neko_log_buf, "Autotune Ax compr vec (lx: %d)", *lx);
  log_section(neko_log_buf);

  *eb_sel = 0;
  *nw_sel = 0;
  *tw_sel = 0;
  *bw_sel = 0;

  /* NEKO_AUTOTUNE names a formulation and nothing more, see tune_compr() */
  if(env_value) {
    if( !strcmp(env_value,"KSTEP") || !strcmp(env_value,"1D") ) {
      /* No 1d variant here, so either pin lands on kstep */
      strat = 2;
    } else if( !strcmp(env_value,"DMMA") ) {
      if (dmma) {
        strat = 3;
      } else {
        sprintf(neko_log_buf, "DMMA strategy not available for this config");
        log_error(neko_log_buf);
      }
    } else if( !strcmp(env_value,"DMMA_TMA") ) {
      if (tma) {
        strat = 4;
      } else {
        sprintf(neko_log_buf,
                "DMMA_TMA strategy not available for this config");
        log_error(neko_log_buf);
      }
    } else if( !strcmp(env_value,"DMMA_TMA_BATCH") ) {
      if (batch) {
        strat = 5;
      } else {
        sprintf(neko_log_buf,
                "DMMA_TMA_BATCH strategy not available for this config");
        log_error(neko_log_buf);
      }
    } else {
      sprintf(neko_log_buf, "Invalid value set for NEKO_AUTOTUNE");
      log_error(neko_log_buf);
    }
  }

  /* Formulation and geometry both pinned leaves nothing to measure. The two
     TMA forms share NEKO_DMMA_TMA_NW, hence the same pin for both */
  const int pin = (strat == 2) ? eb_pin : (strat == 3) ? nw_pin :
                  (strat == 4 || strat == 5) ? tw_pin : -1;

  if (pin >= 0) {
    switch (strat) {
    case 2:
      *eb_sel = pin;
      CASE_VECTOR_KSTEP_PADDED_SEL(LX, pin);
      sprintf(neko_log_buf, "Set by env   : 2 (KSTEP, %d elem/block)",
              NEKO_EB_SEL(LX, pin));
      break;
    case 3:
      *nw_sel = pin;
      CASE_VECTOR_DMMA_SEL(LX, pin);
      sprintf(neko_log_buf, "Set by env   : 3 (DMMA, %d warps)",
              NEKO_DMMA_NW(pin));
      break;
    case 4:
      *tw_sel = pin;
      CASE_VECTOR_DMMA_TMA_SEL(LX, pin);
      sprintf(neko_log_buf, "Set by env   : 4 (DMMA_TMA, %d warps)",
              NEKO_DMMA_NW(pin));
      break;
    default:
      *bw_sel = pin;
      CASE_VECTOR_DMMA_TMA_BATCH_SEL(LX, pin);
      sprintf(neko_log_buf, "Set by env   : 5 (DMMA_TMA_BATCH, %d warps)",
              NEKO_DMMA_NW(pin));
      break;
    }
    log_message(neko_log_buf);
    log_end_section();
    return strat;
  }

  if (strat) {
    sprintf(neko_log_buf, "Set by env   : %d (%s)", strat, env_value);
    log_message(neko_log_buf);
  }

  /* Formulations the sweep considers, see NEKO_TUNE_FOR() */
  const bool try_kstep = (strat == 0 || strat == 2);
  const bool try_dmma = dmma && (strat == 0 || strat == 3);
  const bool try_tma = tma && (strat == 0 || strat == 4);
  const bool try_batch = batch && (strat == 0 || strat == 5);

  cudaEventCreate(&start);
  cudaEventCreate(&stop);

  /* Warm every variant before timing anything, see tune_compr() */
  for (int i = 0; i < NEKO_TUNE_WARMUP; i++) {
    NEKO_TUNE_FOR(c, try_kstep, eb_pin, eb_cand) {
      CASE_VECTOR_KSTEP_PADDED_SEL(LX, c);
    }
    NEKO_TUNE_FOR(c, try_dmma, nw_pin, NEKO_DMMA_CANDIDATES) {
      CASE_VECTOR_DMMA_SEL(LX, c);
    }
    NEKO_TUNE_FOR(c, try_tma, tw_pin, NEKO_DMMA_CANDIDATES) {
      CASE_VECTOR_DMMA_TMA_SEL(LX, c);
    }
    NEKO_TUNE_FOR(c, try_batch, tw_pin, NEKO_DMMA_CANDIDATES) {
      CASE_VECTOR_DMMA_TMA_BATCH_SEL(LX, c);
    }
  }

  for (int r = 0; r < rounds; r++) {
    NEKO_TUNE_FOR(c, try_kstep, eb_pin, eb_cand) {
      NEKO_TUNE_TIME(time2, CASE_VECTOR_KSTEP_PADDED_SEL, LX, c, iters);
    }
    NEKO_TUNE_FOR(c, try_dmma, nw_pin, NEKO_DMMA_CANDIDATES) {
      NEKO_TUNE_TIME(time3, CASE_VECTOR_DMMA_SEL, LX, c, iters);
    }
    NEKO_TUNE_FOR(c, try_tma, tw_pin, NEKO_DMMA_CANDIDATES) {
      NEKO_TUNE_TIME(time4, CASE_VECTOR_DMMA_TMA_SEL, LX, c, iters);
    }
    NEKO_TUNE_FOR(c, try_batch, tw_pin, NEKO_DMMA_CANDIDATES) {
      NEKO_TUNE_TIME(time5, CASE_VECTOR_DMMA_TMA_BATCH_SEL, LX, c, iters);
    }
  }

  for (int c = 0; c < NEKO_EB_CANDIDATES; c++) {
    if (time2[c] >= NEKO_TUNE_INIT) { continue; }
    sprintf(neko_log_buf, "KSTEP eb=%-4d: %9.2f us/call",
            NEKO_EB_SEL(LX, c), NEKO_TUNE_US(time2[c], iters));
    log_message(neko_log_buf);
  }
  NEKO_TUNE_LOG_DMMA(LX, time3);
  NEKO_TUNE_LOG_DMMA_TMA(LX, time4);
  NEKO_TUNE_LOG_DMMA_TMA_BATCH(LX, time5);

  NEKO_TUNE_BEST(time2, best2, NEKO_EB_CANDIDATES);
  NEKO_TUNE_BEST(time3, best3, NEKO_DMMA_CANDIDATES);
  NEKO_TUNE_BEST(time4, best4, NEKO_DMMA_CANDIDATES);
  NEKO_TUNE_BEST(time5, best5, NEKO_DMMA_CANDIDATES);
  *eb_sel = best2;
  *nw_sel = best3;
  *tw_sel = best4;
  *bw_sel = best5;

  /* The dmma variants join the comparison only where they exist, their
     candidates are left at NEKO_TUNE_INIT otherwise */
  float tbest = time2[best2];

  retval = 2;
  if (time3[best3] < tbest) { retval = 3; tbest = time3[best3]; }
  if (time4[best4] < tbest) { retval = 4; tbest = time4[best4]; }
  if (time5[best5] < tbest) { retval = 5; }

  cudaEventDestroy(start);
  cudaEventDestroy(stop);

  /* Leave the output of the chosen kernel in au, av and aw, see tune_compr() */
  if (retval == 2) {
    CASE_VECTOR_KSTEP_PADDED_SEL(LX, best2);
    sprintf(neko_log_buf, "Chose        : 2 (KSTEP, %d elem/block)",
            NEKO_EB_SEL(LX, best2));
  } else if (retval == 3) {
    CASE_VECTOR_DMMA_SEL(LX, best3);
    sprintf(neko_log_buf, "Chose        : 3 (DMMA, %d warps, %d elem/blk)",
            NEKO_DMMA_NW(best3), NEKO_DMMA_PACK(LX));
  } else if (retval == 4) {
    CASE_VECTOR_DMMA_TMA_SEL(LX, best4);
    sprintf(neko_log_buf, "Chose        : 4 (DMMA_TMA, %d warps)",
            NEKO_DMMA_NW(best4));
  } else {
    CASE_VECTOR_DMMA_TMA_BATCH_SEL(LX, best5);
    sprintf(neko_log_buf, "Chose        : 5 (DMMA_TMA_BATCH, %d warps)",
            NEKO_DMMA_NW(best5));
  }
  log_message(neko_log_buf);
  log_end_section();
  return retval;
}
