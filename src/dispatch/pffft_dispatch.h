/* Copyright (c) 2026 Marton Danoczy
   SPDX-License-Identifier: NCL */

/**
@file
@brief Runtime SIMD dispatch: how the variants of a library are built, and the table of a variant.

A build with PFFFT_DISPATCH has several SIMD variants, and chooses one at run time.
`cmake/simd_dispatch.cmake` sets such a build up. This file says which files make up a variant and
declares the type of its table. The words copy, variant and baseline are in docs/glossary.md.

**Variants.** Each variant is one copy of `pffft_priv_impl.hpp`. The table of the target's
architecture, `src/variants/<arch>.cmake`, lists the variants in order of preference. For each, it
gives the id, the precisions, the CPU features that the variant needs and its compiler flags (that
file says what each of these must hold). The sources of a variant, `src/variants/<id>_f32.cpp` and
`<id>_f64.cpp` (those of its precisions), include `pffft_f32.cpp` or `pffft_f64.cpp`. They are
compiled with the flags of the variant and with PFFFT_VARIANT_ID=<id>. The baseline is
`pffft_f32.cpp` and `pffft_f64.cpp` themselves, compiled with the compiler's own flags, with the id
baseline. Every function of a copy has the prefix `pffft_<id>_` or `pffftd_<id>_` (`pffft_names.h`)
and is hidden. Each copy defines a table of its functions, `<prefix>table`, and stores a pointer to
the table in the head of every setup that it makes (`pffft_setup_head.h`).

**Public functions.** `pffft_dispatch_f32.c` has the public functions for float,
`pffft_dispatch_f64.c` those for double. Both include `pffft_dispatch_impl.h`. `pffft_new_setup()`
makes the setup with the best variant that this CPU runs. The other functions call the variant of
the setup through its table. No object refers to the functions or tables of both precisions: a
program that links the static library and uses one precision gets no code of the other.

**Self-tests.** The self-test of each copy (`selftest/selftest_simd.hpp`) is in an object of its
own, and the table does not mention it. So a program that links the static library gets the
self-tests only if it calls one. `src/selftest/selftest_f32.cpp`, `src/selftest/selftest_f64.cpp`,
`src/variants/selftest_<id>_f32.cpp` and `selftest_<id>_f64.cpp` are compiled like the sources of
the same names without `selftest_`. `src/selftest/selftest_dispatch_f32.c` and
`src/selftest/selftest_dispatch_f64.c` have the public functions of the self-tests.

**The list of the variants.** Every source of the library gets PFFFT_DISPATCH and finds the header
`pffft_variants.h`, the list of the variants that the build has. CMake writes this header. For a
build by hand, docs/platforms.md has an example. The header defines:

    PFFFT_F32_VARIANTS(X)  X(<id>) for each variant for float besides the baseline, in order of
                           preference, the best one last; nothing if there is none
    PFFFT_F64_VARIANTS(X)  the same for double
    PFFFT_REQUIRES_<id>    for each variant, the CPU features that it needs: bits of
                           src/cpu_features, in parentheses

Only pointers and scalars pass between copies. The copies disagree on how a vector (`v4sf`) is
passed by value.
*/

#ifndef PFFFT_DISPATCH_H
#define PFFFT_DISPATCH_H

#include "pffft_types.h"

#include <stddef.h>

/**
Declares the type of the table of a variant.

A table has the functions of a copy and four facts about the copy. `pffft_dispatch_impl.h` calls the
functions through the table. `dispatch/pffft_dispatch_variant.hpp` defines one table per copy.

The functions do the same as the public functions of the same names. `new_setup_tuned` also writes
the table into the setup. `simd_arch` returns the name of the SIMD backend (SSE2, AVX). The four
last fields are:

- `required`: the CPU features that the variant needs,
- `compiled`, `compiled_other`: the CPU features that the compiler flags of the variant enable
  (PF_CPU_COMPILED, PF_CPU_COMPILED_OTHER),
- `name`: the name of the variant (AVX/x86_64_v3).

@param T  the name of the type
@param S  the type of a setup
@param R  the scalar type
*/
#define PFFFT_VARIANT_TABLE_TYPE(T, S, R)                                                        \
  typedef struct T {                                                                             \
    const char *(*simd_arch)(void);                                                              \
    S *(*new_setup_tuned)(int N, pffft_transform_t transform, const pffft_tuning_t *tuning);     \
    void (*destroy_setup)(S *setup);                                                             \
    void (*default_tuning)(pffft_tuning_t *tuning, size_t size);                                 \
    void (*transform)(const S *setup, const R *input, R *output, R *work, pffft_direction_t d); \
    void (*transform_ordered)(const S *setup, const R *input, R *output, R *work,                \
                              pffft_direction_t d);                                              \
    void (*zreorder)(const S *setup, const R *input, R *output, pffft_direction_t d);           \
    void (*zconvolve_accumulate)(const S *setup, const R *a, const R *b, R *ab, R scaling);     \
    void (*zconvolve_scale)(const S *setup, const R *a, const R *b, R *ab, R scaling);          \
    void (*zconvolve)(const S *setup, const R *a, const R *b, R *ab);                           \
    int (*zconvert_zp)(const S *setup, const R *in, R *out, R scaling);                         \
    int (*zconvolve_zp)(const S *setup, const R *x, const R *hzp, R *ab);                       \
    int (*simd_size)(void);                                                                      \
    int (*min_fft_size)(pffft_transform_t transform);                                            \
    int (*is_valid_size)(int N, pffft_transform_t transform);                                    \
    int (*nearest_transform_size)(int N, pffft_transform_t transform, int higher);              \
    unsigned required;                                                                           \
    unsigned compiled;                                                                           \
    unsigned compiled_other;                                                                     \
    const char *name;                                                                            \
  } T;

#endif /* PFFFT_DISPATCH_H */
