
/* Copyright (c) 2026  Michael Neuling ( mikey@neuling.org )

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

#ifndef PF_RVV_DBL_H
#define PF_RVV_DBL_H

/*
  RISC-V Vector (RVV 1.0) support macros for double precision
  (pf_rvv_impl.h).

  pffft hard-codes SIMD_SZ=4 for double precision, matching AVX 256-bit
  vectors. We use 256-bit fixed-length vectors via GCC's vector_size
  attribute. With VLEN >= 256 the compiler lowers these to single RVV
  instructions with VL=4, e64, m1 (e.g. the Spacemit X-class cores); with
  VLEN=128 it splits each operation in two. The lanes need ELEN >= 64.
*/
#if defined(__riscv_vector) && (__riscv_v_elen >= 64)
#  define PF_RVV_SCALAR      double
#  define PF_RVV_LANE_INT    long int
#  define PF_RVV_BYTES       32
#  define PF_RVV_LANE_ALIGN  8
#  define PF_RVV_ALIGN_MASK  0x1F
#  define PF_RVV_ZERO        0.0
#  define PF_RVV_SQRT        __builtin_sqrt
#  include "pf_rvv_impl.h"
#endif

#endif /* PF_RVV_DBL_H */
