
/* Copyright (c) 2013  Julien Pommier ( pommier@modartt.com )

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
*/

/* The SIMD backend for double: the preprocessor chooses one by the compiler's flags, and only its
   header is included. pf_f32.h, the same for float, says more. */
#ifndef PF_F64_H
#define PF_F64_H

#include "../pffft_config.h"

/* IWYU pragma: begin_exports */
#if defined(PFFFT_SIMD_DISABLE)
#  include "pf_scalar_f64.h"
#elif defined(__AVX__)
#  if defined(__AVX512F__) && defined(__FMA__) && defined(__x86_64__) && !defined(PFFFT_DISABLE_WIDE)
#    include "pf_avx512_f64.h" /* eight lanes */
#  endif
#  include "pf_avx_f64.h"
#elif defined(__SSE2__)
#  include "pf_sse2_f64.h"
#elif defined(__wasm_simd128__)
#  include "pf_wasm_f64.h"
#elif defined(__ARM_NEON) && defined(__aarch64__)
#  include "pf_neon_f64.h"
#elif defined(__riscv_vector) && __riscv_v_elen >= 64
#  include "pf_rvv_f64.h"
#else
#  pragma message("building double with simd disabled !")
#  define PFFFT_SIMD_DISABLE
#  include "pf_scalar_f64.h"
#endif

#include "pf_ops.h" /* the macros for the operations of the backend */
/* IWYU pragma: end_exports */

#endif /* PF_F64_H */
