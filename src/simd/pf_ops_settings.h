// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// SPDX-License-Identifier: NCL

/**
@file
@brief Settings that several SIMD backends share: how the macros for arithmetic work, where float
uses 256-bit registers on x86, and how the transforms can access pairs of scalars.

A backend that uses one of these settings includes this file before it defines its struct.
`pf_ops.h` describes such a struct, and all optional constants that it can have.
*/

#ifndef PF_OPS_SETTINGS_H
#define PF_OPS_SETTINGS_H

/// The values of `PF_OPS_ARITHMETIC`: how the macros for arithmetic, such as VADD, call the
/// functions of the struct. `pf_ops.h` explains them.
#define PF_ARITHMETIC_CALLS     1
#define PF_ARITHMETIC_NO_MADD   2
#define PF_ARITHMETIC_HALVES    3
#define PF_ARITHMETIC_OPERATORS 4

/// `PF_X86_F32_WIDE` is defined if float on x86 uses 256-bit registers, in two ways: `pf_avx_f32.h`
/// has a backend with eight lanes, and the four-lane struct of `pf_sse1_f32.h` has the struct
/// `Wide`. Both need AVX2 and FMA, and 64-bit code. 32-bit x86 has only 8 vector registers, so the
/// kernels would keep most of their values on the stack.
#if defined(__x86_64__) && defined(__AVX2__) && defined(__FMA__) && !defined(PFFFT_DISABLE_WIDE)
#  define PF_X86_F32_WIDE 1
#endif

/// `PF_ALIGN_STACK` is an attribute for functions that need more 32-byte vectors at a time than AVX
/// has registers. The compiler saves the other vectors on the stack.
///
/// The stack should be aligned to 32 bytes for this. Otherwise every second saved vector can cross
/// a cache line, depending on the stack of the caller. Clang aligns the stack only in a function
/// with this attribute or with a frame pointer (the default on macOS). GCC aligns the stack without
/// the attribute, but not on Windows. With AVX-512 there are 32 registers, and these functions save
/// no vectors.
#if defined(__clang__) && defined(__AVX__) && !defined(__AVX512VL__)
#  define PF_ALIGN_STACK __attribute__((force_align_arg_pointer))
#else
#  define PF_ALIGN_STACK
#endif

namespace {
/// Says for which accesses the transforms use pairs of scalars. Some steps load or store a spectrum
/// in the canonical order. These steps can move each pair of scalars from or to an address of its
/// own (`src/fft/steps/pair_access.hpp`). The other way is to move whole vectors.
///
/// - `none`: for no accesses. This holds for each backend without the constant `pair_access`.
/// - `loads`: only to load the spectrum.
/// - `loads_and_stores`: to load the spectrum, and to store the spectrum.
///
/// `pf_avx_f64.h` says why pairs are faster with AVX.
enum class PairAccess { none, loads, loads_and_stores };
}  // namespace

#endif
