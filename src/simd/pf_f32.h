// Copyright (c) 2013 Julien Pommier
// SPDX-License-Identifier: NCL

// The SIMD backend for float: the preprocessor chooses one by the compiler's flags, and only its
// header is included. The header defines
//   PF_OPS   the struct with the operations (pf_ops.h describes them);
//   SIMD_SZ  the number of its lanes;
//   VARCH    its name, as pffft_simd_arch() returns it.
// Where the flags allow eight lanes, PF_OPS_EIGHT is a second struct with these.
//
// If no backend is for the flags, the code is scalar, as with PFFFT_SIMD_DISABLE. pffft_config.h
// has the switches that change the choice. pf_f64.h is the same for double.
//
// A header of a backend is empty if the compiler's flags do not have its instructions. So an editor
// can show each of them without errors.
#ifndef PF_F32_H
#define PF_F32_H

#include "../pffft_config.h"
#include "pf_ops_settings.h"

// IWYU pragma: begin_exports
#if defined(PFFFT_SIMD_DISABLE)
#  include "pf_scalar_f32.h"
#elif defined(__SSE__)
#  ifdef PF_X86_F32_WIDE
#    include "pf_avx_f32.h"  // eight lanes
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
#  include "pf_rvv_f32.h"  // also eight lanes
#elif defined(PFFFT_ENABLE_HELIUM) && defined(__ARM_FEATURE_MVE) && (__ARM_FEATURE_MVE & 2)
#  include "pf_helium_f32.h"
#else
#  pragma message("building float with simd disabled !")
#  define PFFFT_SIMD_DISABLE
#  include "pf_scalar_f32.h"
#endif

#include "pf_ops.h"  // the macros for the operations of the backend
// IWYU pragma: end_exports

// The types of a vector and of its lanes, for code that is not a template of a layout
// (dsp/pf_mixer.cpp)
using v4sf       = PF_OPS::Reg;
using v4sf_union = PF_OPS::Union;

#endif  // PF_F32_H
