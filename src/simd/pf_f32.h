// Copyright (c) 2013 Julien Pommier
// SPDX-License-Identifier: NCL

/**
@file
@brief Chooses the SIMD backend for float, by the instructions that the compiler may use.

The preprocessor looks at the macros that the compiler defines for its flags, and this file includes
the header of one backend. The header defines:

    PF_OPS         the struct with the operations, which pf_ops.h describes
    SIMD_SZ        the number of its lanes, 4 or 1
    VARCH          its name, a string. pffft_simd_arch() returns it.
    PF_OPS_EIGHT   a second struct, with eight lanes. Only with AVX2 and FMA, and on RISC-V with
                   vector registers of at least 256 bits.

The backend is scalar code if the builder defines `PFFFT_SIMD_DISABLE`, or if pffft has no backend
for the flags. In the second case, this file defines `PFFFT_SIMD_DISABLE` itself.
`src/pffft_config.h` has the switches that change the choice.

With runtime dispatch, a library contains several copies of the code. Each copy is compiled with
flags of its own, so this file chooses a backend for each copy. While the program runs, the code in
`src/dispatch/` chooses between the copies.

The header of a backend is empty if the flags do not allow its instructions. So an editor can show
each header without errors.

`pf_f64.h` does the same for double. Code for both precisions includes `pf_backend.h`.
*/

#ifndef PF_F32_H
#define PF_F32_H

#include "../pffft_config.h"
#include "pf_ops_settings.h"

// IWYU pragma: begin_exports
#if defined(PFFFT_SIMD_DISABLE)
#  include "pf_scalar_f32.h"
#elif defined(__SSE__)
#  ifdef PF_X86_F32_WIDE
#    include "pf_avx_f32.h"  // eight lanes, besides the four of the next header
#  endif
#  include "pf_sse1_f32.h"
#elif defined(__wasm_simd128__)
#  include "pf_wasm_f32.h"
#elif defined(__ARM_NEON)
#  include "pf_neon_f32.h"
#elif (defined(__ppc__) || defined(__ppc64__) || defined(__powerpc__) || defined(__powerpc64__)) && \
    (defined(__VEC__) || defined(__ALTIVEC__))
#  include "pf_altivec_f32.h"
#elif defined(__riscv_vector)
#  include "pf_rvv_f32.h"  // four lanes, and eight if the registers have 256 bits
#elif defined(PFFFT_ENABLE_HELIUM) && defined(__ARM_FEATURE_MVE) && (__ARM_FEATURE_MVE & 2)
#  include "pf_helium_f32.h"
#else
#  pragma message("building float with simd disabled !")
#  define PFFFT_SIMD_DISABLE
#  include "pf_scalar_f32.h"
#endif

#include "pf_ops.h"  // the macros for the operations of the backend
// IWYU pragma: end_exports

/// A vector of the backend, for code that is not a template of a layout (`src/dsp/pf_mixer.cpp`).
using v4sf       = PF_OPS::Reg;

/// A vector and its lanes, for the same code.
using v4sf_union = PF_OPS::Union;

#endif  // PF_F32_H
