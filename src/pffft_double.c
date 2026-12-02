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

/* a SIMD variant above the baseline of a build that dispatches at run time
   (src/variants/), with MSVC: the C runtime's inline stdio functions,
   compiled with the variant's flags, could be the copy the linker keeps for
   every caller */
#if defined(PFFFT_VARIANT_ID) && defined(_MSC_VER) && !defined(_NO_CRT_STDIO_INLINE)
#  define _NO_CRT_STDIO_INLINE
#endif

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
/* PF_STACK_ARRAY_ALIGN (below): where v4sf is aligned less than its size */
#  define VLA_ARRAY_ON_STACK(type__, varname__, size__) type__ varname__[size__] PF_STACK_ARRAY_ALIGN;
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
#if defined(PFFFT_DISPATCH) && defined(PFFFT_VARIANT_ID)
/* a variant above the baseline of a build that dispatches at run time: its
   vectors aligned to 16 bytes, so that it takes the buffers of the SSE2
   baseline (simd/pf_avx_double.h) */
#  define PFFFT_AVX_DOUBLE_UNALIGNED 1
#endif
#include "simd/pf_double.h"
#ifndef PF_STACK_ARRAY_ALIGN /* the alignment of large v4sf arrays on the stack beyond the type's */
#  define PF_STACK_ARRAY_ALIGN
#endif

/* have code comparable with this definition */
#define float double

/* the names of this copy's functions (pffft_names.h) */
#define SETUP_STRUCT               PFFFTD_Setup
#define PFFFT_VARIANT_TABLE_T      pffftd_variant_t
#define FUNC_ALIGNED_MALLOC        pffftd_aligned_malloc
#define FUNC_ALIGNED_FREE          pffftd_aligned_free
#ifdef PFFFT_DISPATCH
/* a SIMD variant of a build that dispatches at run time (pffft_dispatch.h):
   src/variants/<id>_f64.c, compiled with PFFFT_VARIANT_ID=<id>, includes
   this file; without PFFFT_VARIANT_ID, this file is the baseline */
#  include "pffft_dispatch.h"
#  ifdef PFFFT_VARIANT_ID
#    define PFFFT_VARIANT_NAMED 1
#    define PFFFT_VARIANT_REQUIRES (PF_VCAT(PFFFT_REQUIRES_, PFFFT_VARIANT_ID)) /* src/variants/variants.cmake */
#  else
#    define PFFFT_VARIANT_ID baseline
#    define PFFFT_VARIANT_REQUIRES 0u
#  endif
#  define PFFFT_PREFIX PF_VCAT3(pffftd_, PFFFT_VARIANT_ID, _)
#else
#  ifdef PFFFT_VARIANT_ID
#    error "src/variants/: a build that dispatches at run time defines PFFFT_DISPATCH"
#  endif
#  define PFFFT_PREFIX pffftd_
/* the public pffftd_new_setup_tuned() is pffft_common.c's: it checks the SIMD
   variant that the tuning asks for, then calls this */
#  define FUNC_NEW_SETUP_TUNED     pffftd_priv_new_setup_tuned
#endif
#include "pffft_names.h"

#ifdef PFFFT_DISPATCH
#  include "pffft_dispatch_variant.h" /* pffft_priv_impl.h as a variant: hidden, with its table */
#else
#  define PFFFT_SETUP_EXTRA
#  include "pffft_priv_impl.h"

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

#endif /* !PFFFT_DISPATCH */
