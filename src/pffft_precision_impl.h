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

/* The body of pffft.cpp and pffft_double.cpp, the copies f32 and f64 of pffft
   (docs/code-layout.md): the compiler macros, the SIMD macros of the
   precision, the names of the copy's functions, then the implementation,
   pffft_priv_impl.h. Each of the two files includes it once, after
   defining
     PFFFT_PRECISION_DOUBLE  (pffft_double.cpp only) the copy is double
     PFFFT_NAME_STEM         the prefix of its functions: pffft_, pffftd_
     SETUP_STRUCT, PFFFT_VARIANT_TABLE_T, FUNC_ALIGNED_MALLOC and
     FUNC_ALIGNED_FREE, and in a build without runtime dispatch
     FUNC_NEW_SETUP_TUNED: its names that do not take the prefix
   and adds what only a build without runtime dispatch has after it. */

/* a SIMD variant above the baseline of a build that dispatches at run time
   (src/variants/), with Microsoft's C runtime (clang-cl): its inline stdio functions,
   compiled with the variant's flags, could be the copy the linker keeps for
   every caller */
#if defined(PFFFT_VARIANT_ID) && defined(_MSC_VER) && !defined(_NO_CRT_STDIO_INLINE)
#  define _NO_CRT_STDIO_INLINE
#endif

#ifdef PFFFT_PRECISION_DOUBLE
#  include "pffft_double.h"
#else
#  include "pffft.h"
#endif

/* detect compiler flavour */
#if defined(_MSC_VER)
#  define COMPILER_MSVC
#elif defined(__GNUC__)
#  define COMPILER_GCC
#endif

#if defined(COMPILER_MSVC) && defined(PFFFT_PRECISION_DOUBLE)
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
#ifdef __cplusplus
#  include <cstddef>     /* std::max_align_t */
#  include <type_traits> /* the properties of the setups (pffft_priv_impl.h) */
#endif

#if defined(COMPILER_GCC)
#  define ALWAYS_INLINE(return_type) inline return_type __attribute__ ((always_inline))
#  define NEVER_INLINE(return_type) return_type __attribute__ ((noinline))
/* not __restrict: compiled as C++, macOS's <sys/cdefs.h> defines it away */
#  define RESTRICT __restrict__
/* PF_STACK_ARRAY_ALIGN (below): where v4sf is aligned less than its size.
   An array of variable length, which C++ has as an extension of GCC and
   Clang: their warning (-pedantic) left out here only */
#  if !defined(__cplusplus)
#    define VLA_ARRAY_ON_STACK(type__, varname__, size__) type__ varname__[size__] PF_STACK_ARRAY_ALIGN;
#  else
#    if defined(__clang__)
#      define PF_VLA_PUSH _Pragma("clang diagnostic push") _Pragma("clang diagnostic ignored \"-Wvla-extension\"")
#      define PF_VLA_POP _Pragma("clang diagnostic pop")
#    else
#      define PF_VLA_PUSH _Pragma("GCC diagnostic push") _Pragma("GCC diagnostic ignored \"-Wvla\"")
#      define PF_VLA_POP _Pragma("GCC diagnostic pop")
#    endif
#    define VLA_ARRAY_ON_STACK(type__, varname__, size__) \
       PF_VLA_PUSH type__ varname__[size__] PF_STACK_ARRAY_ALIGN; PF_VLA_POP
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
   SSE/AVX/Altivec/NEON -- adding support for other platforms with 4-element
   vectors should be limited to these macros 
*/
/* compiled as C++, the types of the backend and of pffft_priv_impl.h are
   this copy's own (simd/pf_local_types.h) */
#ifdef __cplusplus
#  define PF_LOCAL_TYPES_BEGIN namespace {
#  define PF_LOCAL_TYPES_END }
#endif
#ifdef PFFFT_PRECISION_DOUBLE
#  if defined(PFFFT_DISPATCH) && defined(PFFFT_VARIANT_ID)
/* a variant above the baseline of a build that dispatches at run time: its
   vectors aligned to 16 bytes, so that it takes the buffers of the SSE2
   baseline (simd/pf_avx_double.h) */
#    define PFFFT_AVX_DOUBLE_UNALIGNED 1
#  endif
#  include "simd/pf_double.h"
#else
#  include "simd/pf_float.h"
#endif
#ifndef PF_STACK_ARRAY_ALIGN /* the alignment of large v4sf arrays on the stack beyond the type's */
#  define PF_STACK_ARRAY_ALIGN
#endif

#ifdef PFFFT_PRECISION_DOUBLE
/* have code comparable with this definition: pffft_priv_impl.h is
   written for float (in C++, Clang warns of a keyword's macro) */
#  if defined(__cplusplus) && defined(__clang__)
#    pragma clang diagnostic push
#    pragma clang diagnostic ignored "-Wkeyword-macro"
#  endif
#  define float double
#  if defined(__cplusplus) && defined(__clang__)
#    pragma clang diagnostic pop
#  endif
#endif

/* the names of this copy's functions (pffft_names.h) */
#ifdef PFFFT_DISPATCH
/* a SIMD variant of a build that dispatches at run time (pffft_dispatch.h):
   src/variants/<id>_f32.cpp (_f64.cpp), compiled with PFFFT_VARIANT_ID=<id>,
   includes pffft.cpp (pffft_double.cpp); without PFFFT_VARIANT_ID, that file is
   the baseline */
#  include "pffft_dispatch.h"
#  ifdef PFFFT_VARIANT_ID
#    define PFFFT_VARIANT_NAMED 1
#    define PFFFT_VARIANT_REQUIRES (PF_VCAT(PFFFT_REQUIRES_, PFFFT_VARIANT_ID)) /* src/variants/<arch>.cmake */
#  else
#    define PFFFT_VARIANT_ID baseline
#    define PFFFT_VARIANT_REQUIRES 0u
#  endif
#  define PFFFT_COPY_PREFIX PF_VCAT3(PFFFT_NAME_STEM, PFFFT_VARIANT_ID, _)
#else
#  ifdef PFFFT_VARIANT_ID
#    error "src/variants/: a build that dispatches at run time defines PFFFT_DISPATCH"
#  endif
#  define PFFFT_COPY_PREFIX PFFFT_NAME_STEM
#endif
/* The eight-lane copy (pffft_eight.cpp, pffft_double_eight.cpp and
   src/variants/<id>_<prec>_eight.cpp, compiled with PFFFT_EIGHT_LANES and the
   flags of the copy it belongs to): the same code with eight lanes per
   vector (simd/pf_avx_float.h, simd/pf_avx512_double.h), for the complex
   transforms that its four-lane copy hands it (new_setup). Its functions
   take the prefix of that copy followed by eight_ (pffft_eight_,
   pffft_x86_64_v3_eight_). Where the flags do not target its backend, the
   file is empty. The four-lane copy hands it setups (PF_TWIN) where the
   flags target that backend and the build compiles the eight-lane file next
   to it, which PFFFT_EIGHT_TWIN says (the CMake build defines it). */
#ifdef PFFFT_PRECISION_DOUBLE
#  ifdef PF_EIGHT_LANES_F64
#    define PF_EIGHT_LANES_HERE 1
#  endif
#elif defined(PF_EIGHT_LANES_F32)
#  define PF_EIGHT_LANES_HERE 1
#endif
#ifdef PFFFT_EIGHT_LANES
#  define PFFFT_PREFIX PF_VCAT(PFFFT_COPY_PREFIX, eight_)
#  define PF_LANES_FIELD 1
#else
#  define PFFFT_PREFIX PFFFT_COPY_PREFIX
#  if defined(PFFFT_EIGHT_TWIN) && defined(PF_EIGHT_LANES_HERE)
#    define PF_TWIN(name) PF_VCAT3(PFFFT_COPY_PREFIX, eight_, name)
#    define PF_LANES_FIELD 1
#  endif
#endif
#include "pffft_names.h"

#ifdef PFFFT_DISPATCH
#  define PF_CPU_FEATURES_NO_DETECT /* the bits only: pffft_common.c detects */
#  include "pf_cpu_features.h" /* for pffft_dispatch_variant.h, with its system headers */
#endif

/* Compiled as C++, the implementation has C linkage: the functions that
   are not static keep their names (those of the API, the eight-lane copy's,
   the variants' and their tables, which pffft_dispatch.c and
   pffft_common.c call). The headers of the system and of the compiler are
   included above. */
#ifdef __cplusplus
extern "C" {
#endif
#ifdef PFFFT_EIGHT_LANES
#  if SIMD_SZ == 8
/* hidden, without a table: only its four-lane copy calls it */
#    if (defined(__GNUC__) || defined(__clang__)) && !defined(_WIN32)
#      pragma GCC visibility push(hidden)
#    endif
#    undef PFFFT_EXPORT
#    define PFFFT_EXPORT
void FUNC_DESTROY(SETUP_STRUCT *s); /* new_setup() calls it before its definition */
#    include "pffft_priv_impl.h"
#    if (defined(__GNUC__) || defined(__clang__)) && !defined(_WIN32)
#      pragma GCC visibility pop
#    endif
#  else
/* the flags do not target the eight-lane backend: nothing (ISO C wants a
   declaration in every file) */
typedef int PF_VNAME(no_eight_lanes);
#  endif
#elif defined(PFFFT_DISPATCH)
#  include "pffft_dispatch_variant.h" /* pffft_priv_impl.h as a variant: hidden, with its table */
#else
#  include "pffft_priv_impl.h"
#endif
#ifdef __cplusplus
}
#endif
