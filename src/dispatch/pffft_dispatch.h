/* Copyright (c) 2026 Marton Danoczy
   SPDX-License-Identifier: NCL */

/* Internal: runtime SIMD dispatch (a build with PFFFT_DISPATCH, set up by
   cmake/simd_dispatch.cmake).

   Each SIMD variant is one copy of pffft_priv_impl.hpp. The variants are
   listed in the table of the target's architecture,
   src/variants/<arch>.cmake, in order of preference, each with its id, its
   precisions, the CPU features it needs and its compiler flags (that file
   says what each must hold). A variant's sources src/variants/<id>_f32.cpp
   and <id>_f64.cpp (those of its precisions) include pffft_f32.cpp or
   pffft_f64.cpp, and are compiled with its flags and
   PFFFT_VARIANT_ID=<id>. The baseline, compiled with the compiler's own flags,
   is pffft_f32.cpp and pffft_f64.cpp themselves, with the id baseline. Every function of a copy takes the prefix
   pffft_<id>_ or pffftd_<id>_ (pffft_names.h) and is hidden. Each copy
   defines a table of its functions, <prefix>table, and stores a pointer to
   it in the head of every setup it makes (pffft_setup_head.h).

   pffft_dispatch_f32.c holds the public functions for float, pffft_dispatch_f64.c
   those for double (both include pffft_dispatch_impl.h): pffft_new_setup() makes
   the setup with the best variant this CPU runs, the others call the setup's
   variant through its table. No object refers to the functions or tables of
   both precisions: a program that links the static library and uses one
   precision gets no code of the other.

   The self-test of each copy (selftest/selftest_simd.hpp) is in an object of its
   own, and the table does not mention it: a program that links the static
   library gets the self-tests only if it calls one. src/selftest/selftest_f32.cpp,
   src/selftest/selftest_f64.cpp, src/variants/selftest_<id>_f32.cpp and
   selftest_<id>_f64.cpp are compiled like the sources of the same names
   without selftest_, and src/selftest/selftest_dispatch_f32.c and
   src/selftest/selftest_dispatch_f64.c have their public functions.

   Every source of the library gets PFFFT_DISPATCH, and finds the header
   pffft_variants.h, the list of the variants that the build has. CMake writes
   it. For a build by hand, docs/platforms.md has an example. It defines

     PFFFT_F32_VARIANTS(X)  X(<id>) for each variant for float besides the
                            baseline, in order of preference, the best one last;
                            nothing if there is none
     PFFFT_F64_VARIANTS(X)  the same for double
     PFFFT_REQUIRES_<id>    the CPU features that the variant needs, for each
                            variant: bits of src/cpu_features, in parentheses

   Between copies only pointers and scalars pass: the copies disagree on how
   a v4sf is passed by value. */

#ifndef PFFFT_DISPATCH_H
#define PFFFT_DISPATCH_H

#include "pffft_types.h"

#include <stddef.h>

/* the table of a variant: T the type, S the setup, R the scalar. simd_arch
   names its SIMD backend (SSE2, AVX); the last four fields: the CPU
   features the variant needs, those its compiler flags enable
   (PF_CPU_COMPILED, PF_CPU_COMPILED_OTHER), and its name (AVX/x86_64_v3). */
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
