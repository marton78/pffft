// Copyright (c) 2026 Michael Neuling
// SPDX-License-Identifier: NCL

/**
@file
@brief The SIMD backend for double with the vector instructions of RISC-V (RVV 1.0): four lanes in a
vector of 256 bits.

`pf_rvv_impl.h` has the code. It also says how many registers such a vector takes.

A CPU can have vector instructions without having lanes of 64 bits. ELEN is the size of the largest
lane, so this backend needs ELEN >= 64.
*/

#ifndef PF_RVV_F64_H
#define PF_RVV_F64_H

#if defined(__riscv_vector) && (__riscv_v_elen >= 64)
// the definitions that pf_rvv_impl.h needs
#  define PF_RVV_OPS    RvvF64x4
#  define PF_RVV_SCALAR double
#  define PF_RVV_SQRT   __builtin_sqrt
#  include "pf_rvv_impl.h"  // IWYU pragma: export
#endif

#endif  // PF_RVV_F64_H
