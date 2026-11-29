/* Copyright (c) 2013  Julien Pommier ( pommier@modartt.com )
   Copyright (c) 2020  Hayati Ayguen ( h_ayguen@web.de )
   Copyright (c) 2020  Dario Mambro ( dario.mambro@gmail.com )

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
   NOTE: This file is adapted from Julien Pommier's original PFFFT,
   which works on 32 bit floating point precision using SSE instructions,
   to work with 64 bit floating point precision using AVX instructions.
   Author: Dario Mambro @ https://github.com/unevens/pffft
*/

#include "pffft_double.h"

/* detect compiler flavour */
#if defined(_MSC_VER)
#  define COMPILER_MSVC
#elif defined(__GNUC__)
#  define COMPILER_GCC
#endif

#ifdef COMPILER_MSVC
#  ifndef _USE_MATH_DEFINES
#    define _USE_MATH_DEFINES
#  endif
#  include <malloc.h>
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
#  ifdef PFFFT_AVX_DOUBLE_UNALIGNED
/* the AVX+FMA variant's v4sf is aligned to 16 bytes only (simd/pf_avx_double.h):
   an array aligned to 64, as MSVC's below */
#    define VLA_ARRAY_ON_STACK(type__, varname__, size__) \
       unsigned char varname__##_bytes[(size__) * sizeof(type__) + 63]; \
       type__ *varname__ = (type__*)(((uintptr_t)varname__##_bytes + 63) & ~(uintptr_t)63);
#  else
#    define VLA_ARRAY_ON_STACK(type__, varname__, size__) type__ varname__[size__];
#  endif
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
   AVX -- adding support for other platforms with 4-element
   vectors should be limited to these macros 
*/
#include "simd/pf_double.h"
/* a variant of a build that dispatches at run time names itself (pffft_variant_x86v3_f32.c) */
#ifdef PFFFT_VARIANT_NAME
#  undef VARCH
#  define VARCH PFFFT_VARIANT_NAME
#endif
#ifndef PF_STACK_ARRAY_ALIGN /* the alignment of large v4sf arrays on the stack beyond the type's */
#  define PF_STACK_ARRAY_ALIGN
#endif

/* have code comparable with this definition */
#define float double
#ifdef PFFFT_DISPATCH
/* a build that dispatches at run time (pffft_dispatch.h): this copy's names
   take a prefix (pffft_dispatch_names.h); the baseline's here, the other variants
   set theirs (pffft_variant_x86v3_f32.c) */
#  ifndef PFFFT_VARIANT_PREFIX
#    if defined(__AVX__) /* the compiler's baseline: AVX if its flags enable it, else SSE2 */
#      define PFFFT_VARIANT_PREFIX pffftd_avx_
#    else
#      define PFFFT_VARIANT_PREFIX pffftd_sse2_
#    endif
#    define PFFFT_VARIANT_TABLE pffftd_variant_base
#  endif
#  define SETUP_STRUCT               PFFFTD_Setup
#  define FUNC_ALIGNED_MALLOC        pffftd_aligned_malloc
#  define FUNC_ALIGNED_FREE          pffftd_aligned_free
#  include "pffft_dispatch_names.h"
#else
#define SETUP_STRUCT               PFFFTD_Setup
#define FUNC_NEW_SETUP             pffftd_new_setup
#define FUNC_DESTROY               pffftd_destroy_setup
/* the public pffftd_new_setup_tuned() is pffft_common.c's: it checks the SIMD
   variant that the tuning asks for, then calls this */
#define FUNC_NEW_SETUP_TUNED       pffftd_priv_new_setup_tuned
#define FUNC_DEFAULT_TUNING        pffftd_default_tuning
#define FUNC_TRANSFORM_UNORDRD     pffftd_transform
#define FUNC_TRANSFORM_ORDERED     pffftd_transform_ordered
#define FUNC_ZREORDER              pffftd_zreorder
#define FUNC_ZCONVOLVE_ACCUMULATE  pffftd_zconvolve_accumulate
#define FUNC_ZCONVOLVE              pffftd_zconvolve
#define FUNC_ZCONVERT_ZP            pffftd_zconvert_zp
#define FUNC_ZCONVOLVE_ZP           pffftd_zconvolve_zp
#define FUNC_ZCONVOLVE_SCALE       pffftd_zconvolve_scale

#define FUNC_ALIGNED_MALLOC        pffftd_aligned_malloc
#define FUNC_ALIGNED_FREE          pffftd_aligned_free
#define FUNC_SIMD_SIZE             pffftd_simd_size
#define FUNC_MIN_FFT_SIZE          pffftd_min_fft_size
#define FUNC_IS_VALID_SIZE         pffftd_is_valid_size
#define FUNC_NEAREST_SIZE          pffftd_nearest_transform_size
#define FUNC_SIMD_ARCH             pffftd_simd_arch
#define FUNC_VALIDATE_SIMD_A       validate_pffftd_simd
#define FUNC_VALIDATE_SIMD_EX      validate_pffftd_simd_ex

#define FUNC_CPLX_FINALIZE         pffftd_cplx_finalize
#define FUNC_CPLX_PREPROCESS       pffftd_cplx_preprocess
#define FUNC_REAL_PREPROCESS_4X4   pffftd_real_preprocess_4x4
#define FUNC_REAL_PREPROCESS       pffftd_real_preprocess
#define FUNC_REAL_FINALIZE_4X4     pffftd_real_finalize_4x4
#define FUNC_REAL_FINALIZE         pffftd_real_finalize
#define FUNC_TRANSFORM_INTERNAL    pffftd_transform_internal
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
PFFFT_VARIANT_TABLE_TYPE(pffftd_variant_t, PFFFTD_Setup, double)
extern const pffftd_variant_t PFFFT_VARIANT_TABLE;
typedef char PF_VNAME(setup_layout_check)[
  offsetof(SETUP_STRUCT, variant) == offsetof(struct pffft_setup_layout, variant) ? 1 : -1];

static SETUP_STRUCT *variant_new_setup_tuned(int N, pffft_transform_t transform, const pffft_tuning_t *tuning) {
  SETUP_STRUCT *s = FUNC_NEW_SETUP_TUNED(N, transform, tuning);
  if (s) s->variant = &PFFFT_VARIANT_TABLE;
  return s;
}

const pffftd_variant_t PFFFT_VARIANT_TABLE = {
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
const char *pffftd_priv_simd_arch(void) __attribute__((alias("pffftd_simd_arch"), visibility("hidden")));
int pffftd_priv_validate_simd_ex(FILE *DbgOut) __attribute__((alias("validate_pffftd_simd_ex"), visibility("hidden")));
#endif



/* deprecated synonym for pffftd_zconvolve_scale() -- kept for ABI compatibility */
void pffftd_zconvolve_no_accu(const PFFFTD_Setup *setup, const double *dft_a, const double *dft_b, double *dft_ab, double scaling) {
  pffftd_zconvolve_scale(setup, dft_a, dft_b, dft_ab, scaling);
}

#endif /* PFFFT_DISPATCH */
