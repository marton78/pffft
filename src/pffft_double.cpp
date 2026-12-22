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

/* the copy f64 of pffft (pffft_precision_impl.h) */
#define PFFFT_PRECISION_DOUBLE

/* the prefix of this copy's functions (in a build that dispatches at run
   time, pffft_precision_impl.h adds the variant's id), and its names that
   do not take it */
#define PFFFT_NAME_STEM            pffftd_
#define SETUP_STRUCT               PFFFTD_Setup
#define PFFFT_VARIANT_TABLE_T      pffftd_variant_t
#define FUNC_ALIGNED_MALLOC        pffftd_aligned_malloc
#define FUNC_ALIGNED_FREE          pffftd_aligned_free
#if !defined(PFFFT_DISPATCH) && !defined(PFFFT_EIGHT_LANES)
/* the public pffftd_new_setup_tuned() is pffft_common.c's: it checks the SIMD
   variant that the tuning asks for, then calls this */
#  define FUNC_NEW_SETUP_TUNED     pffftd_priv_new_setup_tuned
#endif

/* the code of both precisions writes its scalar type as Scalar. A float in
   its place compiles here too and loses digits, and the tests do not notice
   it everywhere: these warnings do */
#if defined(__clang__)
#  pragma clang diagnostic push
#  pragma clang diagnostic warning "-Wimplicit-float-conversion"
#elif defined(__GNUC__)
#  pragma GCC diagnostic push
#  pragma GCC diagnostic warning "-Wfloat-conversion"
#endif

#include "pffft_precision_impl.h"

#if defined(__clang__)
#  pragma clang diagnostic pop
#elif defined(__GNUC__)
#  pragma GCC diagnostic pop
#endif

/* the public functions' companions: not in the eight-lane copy */
#if !defined(PFFFT_DISPATCH) && !defined(PFFFT_EIGHT_LANES)
/* for pffft_common.c: two of the functions above under hidden names (aliases:
   no code). In an ELF shared library its calls to the exported names would
   go through the PLT, whose new entries would move all the code. */
#if defined(__ELF__) && (defined(__GNUC__) || defined(__clang__))
#  ifdef __cplusplus
extern "C" {
#  endif
const char *pffftd_priv_simd_arch(void) __attribute__((alias("pffftd_simd_arch"), visibility("hidden")));
int pffftd_priv_validate_simd_ex(FILE *DbgOut) __attribute__((alias("validate_pffftd_simd_ex"), visibility("hidden")));
#  ifdef __cplusplus
}
#  endif
#endif



/* deprecated synonym for pffftd_zconvolve_scale() -- kept for ABI compatibility */
void pffftd_zconvolve_no_accu(const PFFFTD_Setup *setup, const double *dft_a, const double *dft_b, double *dft_ab, double scaling) {
  pffftd_zconvolve_scale(setup, dft_a, dft_b, dft_ab, scaling);
}

#endif /* !PFFFT_DISPATCH && !PFFFT_EIGHT_LANES */
