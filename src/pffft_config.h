/* Copyright (c) 2013 Julien Pommier
   Copyright (c) 2020 Hayati Ayguen
   Copyright (c) 2020 Dario Mambro
   Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
   Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
   SPDX-License-Identifier: NCL */

/**
@file
@brief The configuration of a build: the switches that the builder can set, and what follows from
them, from the compiler and from the target.

Almost every source of the library includes this file first, directly or through another header. It
must come before the headers of the system, see `_NO_CRT_STDIO_INLINE` below. C files and C++11
files can include it too.

A condition on the target or on the compiler that decides how the code works has a name here, and
the other files use the name. A value that needs no `#if` is a typed constant, not a macro. A
workaround for one compiler at one place stays at that place. Three other things are elsewhere:

- the thresholds of the transforms per CPU: `pffft_tuning.h`,
- the table of the short transforms: `fft/short_lengths.hpp`,
- the choice of the SIMD backend: `simd/pf_f32.h` and `simd/pf_f64.h`.

## The switches of the builder

A switch is off if it is not defined. All sources of a library must have the same switches. Brackets
show the option of CMake that sets the switch.

    PFFFT_SIMD_DISABLE              No SIMD: the transforms are scalar code [PFFFT_USE_SIMD=OFF].
                                    simd/pf_f32.h and simd/pf_f64.h define this switch themselves
                                    if the compiler's flags have no SIMD instructions that pffft
                                    uses.
    PFFFT_SCALVEC_ENABLED           Scalar code computes on vectors of four scalars, and not on
                                    single scalars [PFFFT_USE_SCALAR_VECT].
    PFFFT_DISABLE_WIDE              No transform has eight lanes, and no pass holds two vectors
                                    of four lanes in one 256-bit register [PFFFT_DISABLE_WIDE].
    PFFFT_DISABLE_PREFETCH          The code has no prefetches [PFFFT_DISABLE_PREFETCH].
    PFFFT_DISABLE_SHORT_TRANSFORMS  The shortest transforms have no functions of their own
                                    [PFFFT_DISABLE_SHORT_TRANSFORMS].
    PFFFT_DISABLE_LONG_TRANSFORMS   There is no code that helps only transforms whose data do not
                                    fit in the L1 cache (long_transform_code). All lengths
                                    still work [PFFFT_DISABLE_LONG_TRANSFORMS].
    PFFFT_ALL_KERNELS               The library also has the kernels that no row of pffft_tuning.h
                                    chooses in this build (fft/chosen_kernels.hpp)
                                    [PFFFT_ALL_KERNELS].
    PFFFT_REAL_LENGTHS = 256,1024   The only lengths that the library can transform. The code that
    PFFFT_COMPLEX_LENGTHS = 512     no such length needs is left out (fft/named_lengths.hpp). With
                                    only one of the two switches, the library has no transforms of
                                    the other kind [PFFFT_LENGTHS].
    PFFFT_ENABLE_HELIUM             pffft uses the SIMD backend for Helium (MVE) of the Cortex-M
                                    CPUs where the compiler's flags have Helium.

A library can have several SIMD variants and choose one at run time (`dispatch/pffft_dispatch.h`,
docs/platforms.md). `cmake/simd_dispatch.cmake` sets these two switches for it:

    PFFFT_DISPATCH                  For all sources: the library has such variants.
    PFFFT_VARIANT_ID = <id>         For the sources of one variant above the baseline: its name.

Two more macros select what a source has. The sources of pffft define them, not the builder:

    PFFFT_PRECISION_DOUBLE          Double precision (pffft_f64.cpp). Without this macro, the code
                                    has single precision.
    PFFFT_VALIDATE_ONLY             The source has the self-test instead of the transforms
                                    (selftest/).
*/

#ifndef PFFFT_CONFIG_H
#define PFFFT_CONFIG_H

/* ---- the compiler ---- */

/* The C runtime of Microsoft has the functions of stdio.h as inline functions. A SIMD variant
   would compile these functions with its own flags, and the linker could keep the variant's code
   for every caller, also on a CPU that cannot run it. This macro of the runtime makes the
   functions of stdio.h ordinary functions. */
#if defined(PFFFT_VARIANT_ID) && defined(_MSC_VER) && !defined(_NO_CRT_STDIO_INLINE)
#  define _NO_CRT_STDIO_INLINE
#endif

/* ALWAYS_INLINE(type) and NEVER_INLINE(type) stand where the return type of a function stands.
   The kernels need GCC, Clang or clang-cl, which have these attributes. A source that includes
   only the SIMD backends (simd/) can define its own ALWAYS_INLINE and RESTRICT first. */
#ifndef ALWAYS_INLINE
#  define ALWAYS_INLINE(return_type) inline return_type __attribute__((always_inline))
#endif

#ifndef NEVER_INLINE
#  define NEVER_INLINE(return_type) return_type __attribute__((noinline))
#endif

/* ALWAYS_INLINE for a lambda. The macro stands between the parameters and the body. */
#define ALWAYS_INLINE_LAMBDA __attribute__((always_inline))

/* PFFFT_CLANG_RISCV_SCALAR is 1 if Clang compiles scalar code with four lanes for 64-bit RISC-V
   without the vector extension V.
   Clang then needs some help to keep the values in registers:

   - The functions of the backend pass vectors in another way (simd/pf_scalar_impl.h).
   - RESTRICT promises nothing. A butterfly with four lanes needs most of the 32 registers. If
     Clang knows that the stores of a butterfly do not change its inputs, Clang moves loads before
     these stores. Then the registers are too few, and Clang keeps many values on the stack.
   - The backward pass of radix 4 stores in another order (fft/passes/radix_real_4.hpp).

   Scalar code with one lane has enough registers and needs none of this. */
#if defined(__clang__) && defined(__riscv) && __riscv_xlen == 64 && !defined(__riscv_vector) && \
    defined(PFFFT_SCALVEC_ENABLED)
#  define PFFFT_CLANG_RISCV_SCALAR 1
#else
#  define PFFFT_CLANG_RISCV_SCALAR 0
#endif

/* RESTRICT promises that no other pointer reaches the data of this pointer. The macro is not
   __restrict: in C++, <sys/cdefs.h> of macOS defines __restrict as nothing. The comment of
   PFFFT_CLANG_RISCV_SCALAR says why the macro is empty there. */
#ifndef RESTRICT
#  if PFFFT_CLANG_RISCV_SCALAR
#    define RESTRICT
#  else
#    define RESTRICT __restrict__
#  endif
#endif

/* PFFFT_HIDDEN marks a function or a variable that a shared library does not export. Other
   sources put the mark on their declarations too. The compiler then calls the function directly.
   Without the mark in the declaration, an ELF library calls the function through the PLT. */
#if (defined(__ELF__) || defined(__MACH__)) && (defined(__GNUC__) || defined(__clang__))
#  define PFFFT_HIDDEN __attribute__((visibility("hidden")))
#else
#  define PFFFT_HIDDEN
#endif

/* PFFFT_HIDDEN_ALIASES is 1 if an exported function also gets a hidden name, and the library
   itself calls the function by that name. Only ELF needs this. There, a call to the exported
   name goes through the PLT, and a new entry of the PLT moves all the code of the library. */
#if defined(__ELF__) && (defined(__GNUC__) || defined(__clang__))
#  define PFFFT_HIDDEN_ALIASES 1
#else
#  define PFFFT_HIDDEN_ALIASES 0
#endif

/* ---- the target, and what the code has there ---- */

#ifdef __cplusplus

namespace {

#if defined(__aarch64__) || defined(_M_ARM64)
/**
Whether the target is a 64-bit Arm CPU. Some code has another order of operations or another
threshold there.
*/
constexpr bool arm64_target = true;
#else
constexpr bool arm64_target = false;
#endif

#if defined(__APPLE__) && defined(__aarch64__)
/**
Whether the target is a 64-bit Arm CPU of Apple. Some code has another order of operations or
another threshold there.
*/
constexpr bool apple_arm_target = true;
#else
constexpr bool apple_arm_target = false;
#endif

#if defined(__znver1__) || defined(__znver2__) || defined(__znver3__) || defined(__znver4__) || \
    defined(__znver5__) || defined(__znver6__)
/**
Whether the compiler targets AMD Zen: -march=znverN, or -march=native on such a CPU. The list needs
the later versions of Zen when compilers add them.
*/
constexpr bool zen_target = true;
#else
constexpr bool zen_target = false;
#endif

#if defined(PFFFT_REAL_LENGTHS) || defined(PFFFT_COMPLEX_LENGTHS)
/** Whether the library can run transforms of all valid lengths. If not, the builder has named the
    lengths. */
constexpr bool all_lengths = false;

#  ifndef PFFFT_REAL_LENGTHS
#    define PFFFT_REAL_LENGTHS 0
#  endif

#  ifndef PFFFT_COMPLEX_LENGTHS
#    define PFFFT_COMPLEX_LENGTHS 0
#  endif

/** Says whether all numbers of a list are below a limit.
    @tparam N     the numbers
    @param limit  the limit
    @returns true if they are */
template <int... N> constexpr bool all_below(int limit) { return (... && (N < limit)); }

#  ifdef PFFFT_PRECISION_DOUBLE
/** The number of scalars in an array of 16 KiB, in double precision. */
constexpr int small_array_length = 16 * 1024 / 8;
#  else
/** The number of scalars in an array of 16 KiB, in single precision. */
constexpr int small_array_length = 16 * 1024 / 4;
#  endif

/** Whether the arrays of all named lengths are smaller than 16 KiB. No threshold in pffft_tuning.h
    for the code for long transforms is lower, except one: prefetches in backward real transforms
    start at 8 KiB on some Intel CPUs. */
constexpr bool named_arrays_small = all_below<PFFFT_REAL_LENGTHS>(small_array_length) &&
                                    all_below<PFFFT_COMPLEX_LENGTHS>(small_array_length / 2);
#else
#  define PFFFT_REAL_LENGTHS    0
#  define PFFFT_COMPLEX_LENGTHS 0
/** The library can run transforms of all valid lengths. */
constexpr bool all_lengths = true;

/** No lengths are named, so this is never true. */
constexpr bool named_arrays_small = false;
#endif

#if defined(PFFFT_DISABLE_LONG_TRANSFORMS)
/**
Whether the library has the code that helps only transforms whose data do not fit in the L1 cache:
- the split into blocks (fft/split.hpp);
- the kernels and steps that store whole lines (PASS_WHOLE_LINES in fft/passes/pass_policy.hpp);
- all prefetches (prefetch_code).

On 64-bit Arm, the real passes of radix 4 also have loops only for arrays from 64 KiB on
(RealPass<L, 4>::block_loop_min_bytes). They stay in all builds: without them, GCC would change the
other loops of these kernels, which short transforms use. On RISC-V, zreorder() with eight lanes has
small loops for arrays above 32 KiB, which stay too.

Without the code for long transforms, all lengths still work. The thresholds split_*,
prefetch_min_* and whole_lines_min_* of the tuning then select no kernels. But
find_short_functions() (fft/short_transform.hpp) still reads the last two.

A library for named lengths does not have this code either if all arrays are small.
*/
constexpr bool long_transform_code = false;
#else
constexpr bool long_transform_code = !named_arrays_small;
#endif

#if defined(PFFFT_DISABLE_PREFETCH) || defined(__EMSCRIPTEN__) || defined(__wasm__)
/**
Whether the code has prefetches at all. WebAssembly has no instruction for them: _mm_prefetch of
Emscripten does nothing.
*/
constexpr bool prefetch_code = false;
#else
constexpr bool prefetch_code = long_transform_code;
#endif

/**
Whether the passes have kernels that prefetch their output (fft/passes/pass_policy.hpp). Such
kernels also need a SIMD backend with a function for the prefetch. AMD Zen does not gain from these
prefetches, so a build for Zen has no such kernels. A library that is built for other CPUs too has
the kernels, and does not use them on Zen (pffft_tuning.h).
*/
constexpr bool prefetch_output_code = prefetch_code && !zen_target;

#if defined(PFFFT_ALL_KERNELS)
/**
Whether the library also has the kernels that no row of pffft_tuning.h chooses in this build
(fft/chosen_kernels.hpp). A program reaches them only with its own thresholds.
*/
constexpr bool all_kernels = true;
#else
constexpr bool all_kernels = false;
#endif

} /* namespace */

#endif /* __cplusplus */

#endif /* PFFFT_CONFIG_H */
