/* Copyright (c) 2013  Julien Pommier ( pommier@modartt.com )
   Copyright (c) 2020  Hayati Ayguen ( h_ayguen@web.de )

   Based on original fortran 77 code from FFTPACKv4 from NETLIB
   (http://www.netlib.org/fftpack), authored by Dr Paul Swarztrauber
   of NCAR, in 1985.

   As confirmed by the NCAR fftpack software curators, the following
   FFTPACKv5 license applies to FFTPACKv4 sources. My changes are
   released under the same terms.

   FFTPACK license:

   http://www.cisl.ucar.edu/css/software/fftpack5/ftpk.html

   Copyright (c) 2004 the University Corporation for Atmospheric
   Research ("UCAR"). All rights reserved. Developed by NCAR's
   Computational and Information Systems Laboratory, UCAR,
   www.cisl.ucar.edu.

   Redistribution and use of the Software in source and binary forms,
   with or without modification, is permitted provided that the
   following conditions are met:

   - Neither the names of NCAR's Computational and Information Systems
   Laboratory, the University Corporation for Atmospheric Research,
   nor the names of its sponsors or contributors may be used to
   endorse or promote products derived from this Software without
   specific prior written permission.  

   - Redistributions of source code must retain the above copyright
   notices, this list of conditions, and the disclaimer below.

   - Redistributions in binary form must reproduce the above copyright
   notice, this list of conditions, and the disclaimer below in the
   documentation and/or other materials provided with the
   distribution.

   THIS SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
   EXPRESS OR IMPLIED, INCLUDING, BUT NOT LIMITED TO THE WARRANTIES OF
   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
   NONINFRINGEMENT. IN NO EVENT SHALL THE CONTRIBUTORS OR COPYRIGHT
   HOLDERS BE LIABLE FOR ANY CLAIM, INDIRECT, INCIDENTAL, SPECIAL,
   EXEMPLARY, OR CONSEQUENTIAL DAMAGES OR OTHER LIABILITY, WHETHER IN AN
   ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
   CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS WITH THE
   SOFTWARE.


   PFFFT : a Pretty Fast FFT.

   This file is largerly based on the original FFTPACK implementation, modified in
   order to take advantage of SIMD instructions of modern CPUs.
*/

/*
  ChangeLog: 
  - 2011/10/02, version 1: This is the very first release of this file.
*/

#include "pffft.h"

/* detect compiler flavour */
#if defined(_MSC_VER)
#  define COMPILER_MSVC
#elif defined(__GNUC__)
#  define COMPILER_GCC
#endif

#include <stdlib.h>
#include <stdint.h>
#include <stdio.h>
#include <math.h>
#include <assert.h>

#if defined(COMPILER_GCC)
#  define ALWAYS_INLINE(return_type) inline return_type __attribute__ ((always_inline))
#  define NEVER_INLINE(return_type) return_type __attribute__ ((noinline))
#  define RESTRICT __restrict
#  define VLA_ARRAY_ON_STACK(type__, varname__, size__) type__ varname__[size__];
#elif defined(COMPILER_MSVC)
#  define ALWAYS_INLINE(return_type) __forceinline return_type
#  define NEVER_INLINE(return_type) __declspec(noinline) return_type
#  define RESTRICT __restrict
/* _alloca aligns to 16 bytes only: AVX vectors (32 bytes) need more, and clang-cl
   loads them with instructions that fault where they are not aligned */
#  define VLA_ARRAY_ON_STACK(type__, varname__, size__) type__ *varname__ = \
     (type__*)(((uintptr_t)_alloca((size__) * sizeof(type__) + 64) + 63) & ~(uintptr_t)63)
#endif


#ifdef COMPILER_MSVC
#pragma warning( disable : 4244 4305 4204 4456 )
#endif

/* 
   vector support macros: the rest of the code is independant of
   SSE/Altivec/NEON -- adding support for other platforms with 4-element
   vectors should be limited to these macros 
*/
#include "simd/pf_float.h"
/* a variant of a build that dispatches at run time names itself (pffft_variant_x86v3_f32.c) */
#ifdef PFFFT_VARIANT_NAME
#  undef VARCH
#  define VARCH PFFFT_VARIANT_NAME
#endif
#ifndef PF_STACK_ARRAY_ALIGN /* the alignment of large v4sf arrays on the stack beyond the type's */
#  define PF_STACK_ARRAY_ALIGN
#endif

/* have code comparable with this definition */
#ifdef PFFFT_DISPATCH
/* a build that dispatches at run time (pffft_dispatch.h): this copy's names
   take a prefix (pffft_dispatch_names.h); the baseline's here, the other variants
   set theirs (pffft_variant_x86v3_f32.c) */
#  ifndef PFFFT_VARIANT_PREFIX
#    define PFFFT_VARIANT_PREFIX pffft_sse1_ /* x86-64: SSE1 */
#    define PFFFT_VARIANT_TABLE pffft_variant_base
#  endif
#  define SETUP_STRUCT               PFFFT_Setup
#  define FUNC_ALIGNED_MALLOC        pffft_aligned_malloc
#  define FUNC_ALIGNED_FREE          pffft_aligned_free
#  include "pffft_dispatch_names.h"
#else
#define SETUP_STRUCT               PFFFT_Setup
#define FUNC_NEW_SETUP             pffft_new_setup
#define FUNC_DESTROY               pffft_destroy_setup
/* the public pffft_new_setup_tuned() is pffft_common.c's: it checks the SIMD
   variant that the tuning asks for, then calls this */
#define FUNC_NEW_SETUP_TUNED       pffft_priv_new_setup_tuned
#define FUNC_DEFAULT_TUNING        pffft_default_tuning
#define FUNC_TRANSFORM_UNORDRD     pffft_transform
#define FUNC_TRANSFORM_ORDERED     pffft_transform_ordered
#define FUNC_ZREORDER              pffft_zreorder
#define FUNC_ZCONVOLVE_ACCUMULATE  pffft_zconvolve_accumulate
#define FUNC_ZCONVOLVE              pffft_zconvolve
#define FUNC_ZCONVERT_ZP            pffft_zconvert_zp
#define FUNC_ZCONVOLVE_ZP           pffft_zconvolve_zp
#define FUNC_ZCONVOLVE_SCALE       pffft_zconvolve_scale

#define FUNC_ALIGNED_MALLOC        pffft_aligned_malloc
#define FUNC_ALIGNED_FREE          pffft_aligned_free
#define FUNC_SIMD_SIZE             pffft_simd_size
#define FUNC_MIN_FFT_SIZE          pffft_min_fft_size
#define FUNC_IS_VALID_SIZE         pffft_is_valid_size
#define FUNC_NEAREST_SIZE          pffft_nearest_transform_size
#define FUNC_SIMD_ARCH             pffft_simd_arch
#define FUNC_VALIDATE_SIMD_A       validate_pffft_simd
#define FUNC_VALIDATE_SIMD_EX      validate_pffft_simd_ex

#define FUNC_CPLX_FINALIZE         pffft_cplx_finalize
#define FUNC_CPLX_PREPROCESS       pffft_cplx_preprocess
#define FUNC_REAL_PREPROCESS_4X4   pffft_real_preprocess_4x4
#define FUNC_REAL_PREPROCESS       pffft_real_preprocess
#define FUNC_REAL_FINALIZE_4X4     pffft_real_finalize_4x4
#define FUNC_REAL_FINALIZE         pffft_real_finalize
#define FUNC_TRANSFORM_INTERNAL    pffft_transform_internal
#endif



#ifdef PFFFT_DISPATCH
#  include "pffft_dispatch.h"
void FUNC_DESTROY(SETUP_STRUCT *s); /* new_setup() calls it before its definition */
/* none of this copy's functions is exported: pffft_common.c has the public ones */
#  undef PFFFT_EXPORT
#  define PFFFT_EXPORT
/* the table of the variant that made the setup (pffft_dispatch.h) */
#  define PFFFT_SETUP_EXTRA const void *variant;
#  if (defined(__GNUC__) || defined(__clang__)) && !defined(_WIN32)
#    pragma GCC visibility push(hidden)
#  endif
#else
#  define PFFFT_SETUP_EXTRA
#endif

#include "pffft_priv_impl.h"

#ifdef PFFFT_DISPATCH
/* the table of this variant, stored in every setup it makes */
PFFFT_VARIANT_TABLE_TYPE(pffft_variant_t, PFFFT_Setup, float)
extern const pffft_variant_t PFFFT_VARIANT_TABLE;
typedef char PF_VNAME(setup_layout_check)[
  offsetof(SETUP_STRUCT, variant) == offsetof(struct pffft_setup_layout, variant) ? 1 : -1];

static SETUP_STRUCT *variant_new_setup_tuned(int N, pffft_transform_t transform, const pffft_tuning_t *tuning) {
  SETUP_STRUCT *s = FUNC_NEW_SETUP_TUNED(N, transform, tuning);
  if (s) s->variant = &PFFFT_VARIANT_TABLE;
  return s;
}

const pffft_variant_t PFFFT_VARIANT_TABLE = {
  FUNC_SIMD_ARCH, variant_new_setup_tuned, FUNC_DESTROY, FUNC_DEFAULT_TUNING,
  FUNC_TRANSFORM_UNORDRD, FUNC_TRANSFORM_ORDERED, FUNC_ZREORDER,
  FUNC_ZCONVOLVE_ACCUMULATE, FUNC_ZCONVOLVE_SCALE, FUNC_ZCONVOLVE, FUNC_ZCONVERT_ZP, FUNC_ZCONVOLVE_ZP,
  FUNC_SIMD_SIZE, FUNC_MIN_FFT_SIZE, FUNC_IS_VALID_SIZE, FUNC_NEAREST_SIZE,
  FUNC_VALIDATE_SIMD_A, FUNC_VALIDATE_SIMD_EX
};
#  if (defined(__GNUC__) || defined(__clang__)) && !defined(_WIN32)
#    pragma GCC visibility pop
#  endif
#else

/* for pffft_common.c: two of the functions above under hidden names (aliases:
   no code). In an ELF shared library its calls to the exported names would
   go through the PLT, whose new entries would move all the code. */
#if defined(__ELF__) && (defined(__GNUC__) || defined(__clang__))
const char *pffft_priv_simd_arch(void) __attribute__((alias("pffft_simd_arch"), visibility("hidden")));
int pffft_priv_validate_simd_ex(FILE *DbgOut) __attribute__((alias("validate_pffft_simd_ex"), visibility("hidden")));
#endif



/* deprecated synonym for pffft_zconvolve_scale() -- kept for ABI compatibility */
void pffft_zconvolve_no_accu(const PFFFT_Setup *setup, const float *dft_a, const float *dft_b, float *dft_ab, float scaling) {
  pffft_zconvolve_scale(setup, dft_a, dft_b, dft_ab, scaling);
}

#endif /* PFFFT_DISPATCH */
