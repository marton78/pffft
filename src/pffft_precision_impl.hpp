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

   This file is largely based on the original FFTPACK implementation, modified in
   order to take advantage of SIMD instructions of modern CPUs.
*/

/* The body of pffft.cpp and pffft_double.cpp, the copies f32 and f64 of pffft
   (docs/architecture.md): the compiler macros, the SIMD macros of the
   precision, the names of the copy's functions, then the implementation,
   pffft_priv_impl.hpp. Each of the two files includes it once, after
   defining
     PFFFT_PRECISION_DOUBLE  (pffft_double.cpp only) the copy is double
     PFFFT_NAME_STEM         the prefix of its functions: pffft_, pffftd_
     SETUP_STRUCT            the public type of its setups
     PFFFT_VARIANT_TABLE_T   the type of a variant's table (pffft_dispatch.h)
   and adds what only a build without runtime dispatch has after it.

   selftest_f32.cpp and selftest_f64.cpp include the two files with
   PFFFT_VALIDATE_ONLY defined: the self-test of the same copy, in an object of
   its own. A program that links the static library gets this object only if it
   calls the self-test. */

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

#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <cstddef>     /* std::max_align_t */
#include <type_traits> /* the properties of the setups (fft/setup.hpp) */

/* GCC, Clang and clang-cl have these attributes */
#define ALWAYS_INLINE(return_type) inline return_type __attribute__((always_inline))
#define NEVER_INLINE(return_type)  return_type __attribute__((noinline))
/* not __restrict: compiled as C++, macOS's <sys/cdefs.h> defines it away */
#define RESTRICT __restrict__

/* ALWAYS_INLINE for a lambda. It stands between the parameters and the body. */
#define ALWAYS_INLINE_LAMBDA __attribute__((always_inline))

#include "pf_stack_array.hpp"

/*
   The SIMD backend: the rest of the code has no intrinsics. A new backend
   needs a header with a struct of functions, which
   simd/pf_ops.h describes (docs/architecture.md, "How to add ..."). The code
   that the copies share (pffft_priv_impl.hpp and the files it includes) says
   Scalar for the type of an element (fft/layout.hpp), never float
*/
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

/* the names of this copy's C functions (pffft_names.h). fft/api.hpp and
   selftest/selftest_simd.hpp define the functions. pffft_dispatch_impl.h
   calls them, and tools find them, by these names */
#ifdef PFFFT_DISPATCH
/* a SIMD variant of a build that dispatches at run time (pffft_dispatch.h):
   src/variants/<id>_f32.cpp (_f64.cpp), compiled with PFFFT_VARIANT_ID=<id>,
   includes pffft.cpp (pffft_double.cpp); without PFFFT_VARIANT_ID, that file is
   the baseline */
#  include "dispatch/pffft_dispatch.h"
#  ifdef PFFFT_VARIANT_ID
#    define PFFFT_VARIANT_NAMED 1
#    define PFFFT_VARIANT_REQUIRES \
      (PF_VCAT(PFFFT_REQUIRES_, PFFFT_VARIANT_ID)) /* src/variants/<arch>.cmake */
#  else
#    define PFFFT_VARIANT_ID       baseline
#    define PFFFT_VARIANT_REQUIRES 0u
#  endif
#  define PFFFT_PREFIX PF_VCAT3(PFFFT_NAME_STEM, PFFFT_VARIANT_ID, _)
#else
#  ifdef PFFFT_VARIANT_ID
#    error "src/variants/: a build that dispatches at run time defines PFFFT_DISPATCH"
#  endif
#  define PFFFT_PREFIX PFFFT_NAME_STEM
#endif
#include "pffft_names.h"

#ifdef PFFFT_DISPATCH
#  define PF_CPU_FEATURES_NO_DETECT         /* the bits only: pffft_common.c detects */
#  include "cpu_features/pf_cpu_features.h" /* for pffft_dispatch_variant.hpp, with its system headers */
#  include "dispatch/pffft_dispatch_variant.hpp" /* pffft_priv_impl.hpp as a variant: hidden, with its table */
#else
#  include "pffft_priv_impl.hpp"
#endif
