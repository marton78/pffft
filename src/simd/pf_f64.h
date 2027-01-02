// Copyright (c) 2013 Julien Pommier
// SPDX-License-Identifier: NCL

/**
@file
@brief Chooses the SIMD backend for double, by the instructions that the compiler may use.

This file does for double what `pf_f32.h` does for float. The comment there explains the macros that
the header of a backend defines, such as `PF_OPS`. The struct with eight lanes, `PF_OPS_EIGHT`,
needs AVX-512F and FMA.

32-bit Arm, PowerPC and Helium have no backend for double, and neither do RISC-V CPUs whose vectors
cannot have lanes of 64 bits. There, double is scalar code.
*/

#ifndef PF_F64_H
#define PF_F64_H

#include "../pffft_config.h"

// IWYU pragma: begin_exports
#if defined(PFFFT_SIMD_DISABLE)
#  include "pf_scalar_f64.h"
#elif defined(__AVX__)
#  if defined(__AVX512F__) && defined(__FMA__) && defined(__x86_64__) && !defined(PFFFT_DISABLE_WIDE)
#    include "pf_avx512_f64.h"  // eight lanes, besides the four of the next header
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

#include "pf_ops.h"  // the macros for the operations of the backend
// IWYU pragma: end_exports

#endif  // PF_F64_H
