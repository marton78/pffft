/* Copyright (c) 2013 Julien Pommier
   Copyright (c) 2020 Hayati Ayguen
   Copyright (c) 2020 Dario Mambro
   Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
   Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
   SPDX-License-Identifier: NCL */

/* The configuration of a build: the switches that the builder can set, and what follows from them,
   from the compiler and from the target.

   A condition on the target or on the compiler that decides how the code works has a name here, and
   the other files use the name. Three things stand elsewhere: the thresholds of the transforms per
   CPU (pffft_tuning.h), the table of the short transforms (fft/short_lengths.hpp), and the choice of
   the SIMD backend (simd/pf_f32.h, simd/pf_f64.h). A workaround for one compiler at one place stands
   at that place.

   What needs no #if is a typed constant and not a macro. C files and C++11 files can include this
   file too. It must come before the headers of the system, see _NO_CRT_STDIO_INLINE below.


   The switches of the builder. A switch without "= 0 or 1" is off if it is not defined. All sources
   of a library must have the same ones. In brackets: the option of CMake that sets the switch.

   PFFFT_SIMD_DISABLE              No SIMD: the transforms are scalar code [PFFFT_USE_SIMD=OFF].
                                   simd/pf_f32.h and simd/pf_f64.h define it themselves if the
                                   compiler's flags have no SIMD instructions that pffft uses.
   PFFFT_SCALVEC_ENABLED           Scalar code computes on vectors of four scalars, and not on single
                                   scalars [PFFFT_USE_SCALAR_VECT].
   PFFFT_DISABLE_WIDE              No transform has eight lanes, and no pass holds two vectors of
                                   four lanes in one 256-bit register [PFFFT_DISABLE_WIDE].
   PFFFT_WIDE_REAL_ROWS = 0 or 1   Whether the real passes of radix 4 hold two rows per 256-bit
                                   register. The default depends on the compiler (wide_real_rows).
   PFFFT_DISABLE_PREFETCH          The code has no prefetches [PFFFT_DISABLE_PREFETCH].
   PFFFT_DISABLE_SHORT_TRANSFORMS  The shortest transforms have no functions of their own
                                   [PFFFT_DISABLE_SHORT_TRANSFORMS].
   PFFFT_ENABLE_HELIUM             The SIMD backend for Helium (MVE) of the Cortex-M CPUs is used
                                   where the compiler's flags have it.

   For a library with several SIMD variants, which chooses one at run time (dispatch/pffft_dispatch.h,
   docs/platforms.md). cmake/simd_dispatch.cmake sets them:

   PFFFT_DISPATCH                  For all sources: the library has such variants.
   PFFFT_VARIANT_ID = <id>         For the sources of one variant above the baseline: its name.

   Two more macros select what a source has. The sources of pffft define them, not the builder:

   PFFFT_PRECISION_DOUBLE          Double precision (pffft_f64.cpp). Otherwise the code has single
                                   precision.
   PFFFT_VALIDATE_ONLY             The self-test instead of the transforms (selftest/). */

#ifndef PFFFT_CONFIG_H
#define PFFFT_CONFIG_H

/* ---- the compiler ---- */

/* The C runtime of Microsoft has the functions of stdio.h as inline functions. A SIMD variant would
   compile them with its flags, and the linker could keep this copy for every caller. This macro of
   the runtime makes them ordinary functions. */
#if defined(PFFFT_VARIANT_ID) && defined(_MSC_VER) && !defined(_NO_CRT_STDIO_INLINE)
#  define _NO_CRT_STDIO_INLINE
#endif

/* The kernels need GCC, Clang or clang-cl, which have these attributes. A source that includes the
   SIMD backends only (simd/) can bring its own ALWAYS_INLINE and RESTRICT. */
#ifndef ALWAYS_INLINE
#  define ALWAYS_INLINE(return_type) inline return_type __attribute__((always_inline))
#endif

#ifndef NEVER_INLINE
#  define NEVER_INLINE(return_type) return_type __attribute__((noinline))
#endif

/* ALWAYS_INLINE for a lambda. It stands between the parameters and the body. */
#define ALWAYS_INLINE_LAMBDA __attribute__((always_inline))

/* Not __restrict: in C++, <sys/cdefs.h> of macOS defines it as nothing. */
#ifndef RESTRICT
#  define RESTRICT __restrict__
#endif

/* PFFFT_HIDDEN: a function or a variable that a shared library does not export, also in the
   declarations of other sources. The compiler then calls the function directly. Without this mark
   in the declaration, an ELF library calls the function through the PLT. */
#if (defined(__ELF__) || defined(__MACH__)) && (defined(__GNUC__) || defined(__clang__))
#  define PFFFT_HIDDEN __attribute__((visibility("hidden")))
#else
#  define PFFFT_HIDDEN
#endif

/* PFFFT_HIDDEN_ALIASES: whether an exported function also gets a hidden name, by which the library
   itself calls it. Only ELF needs this. There, a call to the exported name goes through the PLT,
   and a new entry of the PLT moves all the code of the library. */
#if defined(__ELF__) && (defined(__GNUC__) || defined(__clang__))
#  define PFFFT_HIDDEN_ALIASES 1
#else
#  define PFFFT_HIDDEN_ALIASES 0
#endif

/* ---- the target, and what the code has there ---- */

#ifdef __cplusplus

namespace {

/* Whether the target is a 64-bit Arm CPU, and whether it is one of Apple. Some code has another
   order of operations or another threshold there. */
#if defined(__aarch64__) || defined(_M_ARM64)
constexpr bool arm64_target = true;
#else
constexpr bool arm64_target = false;
#endif

#if defined(__APPLE__) && defined(__aarch64__)
constexpr bool apple_arm_target = true;
#else
constexpr bool apple_arm_target = false;
#endif

/* Whether the compiler targets AMD Zen: -march=znverN, or -march=native on such a CPU. The list
   needs the later versions of Zen when compilers add them. */
#if defined(__znver1__) || defined(__znver2__) || defined(__znver3__) || defined(__znver4__) || \
    defined(__znver5__) || defined(__znver6__)
constexpr bool zen_target = true;
#else
constexpr bool zen_target = false;
#endif

/* Whether the code has prefetches at all. WebAssembly has no instruction for them: _mm_prefetch of
   Emscripten does nothing. */
#if defined(PFFFT_DISABLE_PREFETCH) || defined(__EMSCRIPTEN__) || defined(__wasm__)
constexpr bool prefetch_code = false;
#else
constexpr bool prefetch_code = true;
#endif

/* Whether the passes have kernels that prefetch their output (fft/passes/pass_policy.hpp), if the
   SIMD backend has a function for it. AMD Zen does not gain from these prefetches. A library that
   runs on other CPUs too has the kernels, and does not use them on Zen (pffft_tuning.h). */
constexpr bool prefetch_output_code = prefetch_code && !zen_target;

/* Whether the real passes of radix 4 have kernels with two rows per 256-bit register. Without them,
   the thresholds wide_rows_min_real and wide_rows_max_real do nothing. The code that GCC makes for
   them is slower than its code for the four-lane loops. With Clang they are faster (docs/tuning.md).
   The row kernels of the complex passes are faster with both compilers, so this constant does not
   concern them. */
#if defined(PFFFT_WIDE_REAL_ROWS)
constexpr bool wide_real_rows = PFFFT_WIDE_REAL_ROWS;
#elif defined(__GNUC__) && !defined(__clang__)
constexpr bool wide_real_rows = false;
#else
constexpr bool wide_real_rows = true;
#endif

} /* namespace */

#endif /* __cplusplus */

#endif /* PFFFT_CONFIG_H */
