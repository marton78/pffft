// Copyright (c) 2026 Michael Neuling
// SPDX-License-Identifier: NCL

#ifndef PF_RVV_F64_H
#define PF_RVV_F64_H

// RISC-V Vector (RVV 1.0), double precision (pf_rvv_impl.h).
//
// The backend has four lanes: vectors of 256 bits with a fixed length, made
// with GCC's vector_size attribute. The compiler translates the operations into
// RVV instructions. The compiler also chooses how many registers form a group
// (LMUL) and how many instructions an operation takes, by the smallest VLEN that
// its target promises. With VLEN=128, for example, GCC 14 adds two vectors with
// two instructions, and Clang 18 with one, on groups of two registers. The lanes
// need ELEN >= 64.
#if defined(__riscv_vector) && (__riscv_v_elen >= 64)
#  define PF_RVV_OPS    RvvF64x4
#  define PF_RVV_SCALAR double
#  define PF_RVV_SQRT   __builtin_sqrt
#  include "pf_rvv_impl.h"  // IWYU pragma: export
#endif

#endif  // PF_RVV_F64_H
