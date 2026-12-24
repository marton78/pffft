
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
  RISC-V Vector (RVV 1.0), single precision (pf_rvv_impl.h).

  The backend has four lanes: vectors of 128 bits with a fixed length, made
  with GCC's vector_size attribute. The compiler translates the operations into
  RVV instructions (vfadd.vv, vfmul.vv, vfmadd.vv, ...). The compiler also chooses
  how many registers form a group (LMUL) and how many instructions an operation
  takes, by the smallest VLEN that its target promises.
*/
#if defined(__riscv_vector)
#  define PF_RVV_OPS    RvvF32x4
#  define PF_RVV_SCALAR float
#  define PF_RVV_SQRT   __builtin_sqrtf
#  include "pf_rvv_impl.h"
#endif

#endif /* PF_RVV_FLT_H */
