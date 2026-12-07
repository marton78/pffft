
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

#ifndef PF_RVV_FLT_H
#define PF_RVV_FLT_H

/*
  RISC-V Vector (RVV 1.0) support macros (pf_rvv_impl.h).

  pffft hard-codes SIMD_SZ=4 for single precision, so we use 128-bit
  fixed-length vectors via GCC's vector_size attribute. The compiler
  lowers these to RVV instructions (vfadd.vv/vfmul.vv/vfmadd.vv/...)
  with VL=4, e32, m1 — which works for any VLEN >= 128.
*/
#if defined(__riscv_vector)
#  define PF_RVV_SCALAR      float
#  define PF_RVV_LANE_INT    int
#  define PF_RVV_BYTES       16
#  define PF_RVV_LANE_ALIGN  4
#  define PF_RVV_ALIGN_MASK  0xF
#  define PF_RVV_ZERO        0.f
#  define PF_RVV_SQRT        __builtin_sqrtf
#  include "pf_rvv_impl.h"
#endif

#endif /* PF_RVV_FLT_H */
