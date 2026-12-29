// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// SPDX-License-Identifier: NCL

// The settings that several SIMD backends share.
#ifndef PF_OPS_SETTINGS_H
#define PF_OPS_SETTINGS_H

// The values of PF_OPS_ARITHMETIC: how the macros of the arithmetic call the
// functions of the struct. pf_ops.h explains them.
#define PF_ARITHMETIC_CALLS     1
#define PF_ARITHMETIC_NO_MADD   2
#define PF_ARITHMETIC_HALVES    3
#define PF_ARITHMETIC_OPERATORS 4

// PF_X86_F32_WIDE: float on x86 uses 256-bit registers. pf_avx_f32.h has eight lanes then, and the
// four-lane struct of pf_sse1_f32.h has the struct Wide. Both need AVX2 and FMA. 32-bit x86 has
// neither: it has 8 vector registers, and the kernels would keep most of their values on the
// stack.
#if defined(__x86_64__) && defined(__AVX2__) && defined(__FMA__) && !defined(PFFFT_DISABLE_WIDE)
#  define PF_X86_F32_WIDE 1
#endif

// A mark for functions that need more 32-byte vectors at a time than AVX has registers. The
// compiler saves the others on the stack. Clang aligns the stack for them only in a function with
// this mark or with a frame pointer (the default on macOS). Otherwise every second saved vector can
// cross a cache line, depending on the stack of the caller. GCC aligns the stack without the mark,
// but not on Windows. With AVX-512 there are 32 registers, and these functions save no vectors.
#if defined(__clang__) && defined(__AVX__) && !defined(__AVX512VL__)
#  define PF_ALIGN_STACK __attribute__((force_align_arg_pointer))
#else
#  define PF_ALIGN_STACK
#endif

// How the kernels that also reorder (fft/steps/reorder.hpp) access their
// streams: by whole vectors, or by pairs of scalars, each pair at its own place.
// A backend that has the functions for pairs says in its member pair_access where
// the kernels use them (pf_avx_f64.h). The other backends have no such
// member, which means none.
namespace {
enum class PairAccess { none, loads, loads_and_stores };
}  // namespace

// A backend whose passes must not store whole lines (fft/layout.hpp) says so with a member
// whole_lines = false. The other backends have no such member, which means true.

// A backend for which zreorder moves single scalars (fft/steps/reorder.hpp) says so with a member
// zreorder_by_scalars = true. The other backends have no such member, which means false.

#endif
