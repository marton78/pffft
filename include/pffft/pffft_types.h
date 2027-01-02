/*
   What pffft.h (single precision) and pffft_double.h (double precision)
   have in common: the export macros, the enums, the tuning of a setup,
   and the functions that serve both. Both headers include this file.

   Copyright (c) 2013 Julien Pommier
   Copyright (c) 2020 Hayati Ayguen
   Copyright (c) 2026 Marton Danoczy
   SPDX-License-Identifier: NCL */

#ifndef PFFFT_TYPES_H
#define PFFFT_TYPES_H

#include <stddef.h> /* for size_t */

#ifndef PFFFT_EXPORT
  #ifdef PFFFT_STATIC_DEFINE
    #define PFFFT_EXPORT
  #elif defined(_WIN32) || defined(__CYGWIN__)
    #ifdef PFFFT_EXPORTS
      #define PFFFT_EXPORT __declspec(dllexport)
    #else
      #define PFFFT_EXPORT __declspec(dllimport)
    #endif
  #elif defined(PFFFT_EXPORTS) && (defined(__GNUC__) || defined(__clang__))
    #define PFFFT_EXPORT __attribute__((visibility("default")))
  #else
    #define PFFFT_EXPORT
  #endif
#endif

#ifndef PFFFT_DEPRECATED
  #if defined(__GNUC__) || defined(__clang__)
    #define PFFFT_DEPRECATED __attribute__((deprecated))
  #elif defined(_MSC_VER)
    #define PFFFT_DEPRECATED __declspec(deprecated)
  #else
    #define PFFFT_DEPRECATED
  #endif
#endif

#ifdef __cplusplus
extern "C" {
#endif

  /* the direction of a transform: from the signal to the spectrum, or back */
  typedef enum { PFFFT_FORWARD, PFFFT_BACKWARD } pffft_direction_t;

  /* type of transform */
  typedef enum { PFFFT_REAL, PFFFT_COMPLEX } pffft_transform_t;

  /*
    The choices of a setup that depend on the CPU. pffft_new_setup() takes
    those that pffft_default_tuning() / pffftd_default_tuning() give for the
    CPU it runs on, pffft_new_setup_tuned() those of the caller.
    docs/tuning.md explains each of them.

    Units. Every size_t below is a number of bytes, except size and the
    split_level_sweeps_ fields. The bytes are those of one array of the
    transform: N values for a real transform, 2*N for a complex one, of
    float for pffft_, of double for pffftd_. The split_level_sweeps_ fields
    count blocks.

    Limits. A _min field takes effect from that size on: 0 means always,
    SIZE_MAX never. A _max field is the largest size: 0 means none, SIZE_MAX
    no limit.

    Results. Most fields choose between ways that give the same bits. These
    can change the last bits: radix6_max, eight_lanes_max_complex,
    split_radix8_min_complex, split_max_complex in double precision and on
    RISC-V, split_max_real in single precision (if eight_lanes_max_complex is
    SIZE_MAX, transforms above these limits run with four lanes), and variant.
    If split_radix8_min_complex is not SIZE_MAX, split_max_complex changes the
    bits in single precision too.

    Kernels that the library lacks. A library leaves out most of the kernels
    that the default thresholds choose on no CPU (docs/tuning.md). If the fields
    whole_lines_min_, prefetch_min_ and wide_rows_ ask for such a kernel, a
    similar one runs, with the same results to the last bit. So these fields can
    have less effect, or none. A library built with the CMake option
    PFFFT_ALL_KERNELS has all kernels.

    PFFFT_DISABLE_LONG_TRANSFORMS. A library built with this option has no code
    for prefetches, whole-line stores and splits. All lengths still work. The
    fields prefetch_min_, whole_lines_min_ and split_ have no effect on the
    passes then. The limits split_max_real and split_max_complex do not limit
    eight_lanes_max_complex either: if that is SIZE_MAX, all transforms that
    can have eight lanes have them. pffft_default_tuning() still gives the
    values for the CPU.
  */
  typedef struct pffft_tuning_t {
    /* The size of the struct in bytes, as far as both the caller and the
       library know it. The default functions set it. A setup reads only the
       fields within it, so that a program and a library of different
       versions understand each other. */
    size_t size;
    /* The largest arrays of real transforms that are not split. Longer
       transforms are split into blocks, which are transformed one after the
       other while they are in the cache. A transform with too few factors
       is not split either. SIZE_MAX: never split. Without effect in the
       one-lane scalar code and with PFFFT_DISABLE_LONG_TRANSFORMS, which do
       not split. */
    size_t split_max_real;
    /* the same for complex transforms */
    size_t split_max_complex;
    /* x86: the passes of a real transform prefetch the lines they write. The
       first pass of a backward real transform that is not split, or of each
       of its blocks if it is, does so from half of this size on. Without
       effect on other CPUs, and in builds without the prefetches
       (PFFFT_DISABLE_PREFETCH, PFFFT_DISABLE_LONG_TRANSFORMS, a compiler
       that targets AMD Zen, no SIMD). */
    size_t prefetch_min_real;
    /* the same for complex transforms */
    size_t prefetch_min_complex;
    /* Real transforms up to this size whose last pass would have radix 8 end
       with a radix-6 pass instead, if their length has a factor 3. */
    size_t radix6_max;
    /* The SIMD variant that the setup runs. 0: the best one for this CPU,
       which is the default. k >= 1: the k-th variant built in
       (pffft_variant_name()). */
    int variant;
    /* not used, 0 */
    int reserved;
    /* The passes of a real transform store each output stream in whole
       64-byte cache lines. Otherwise they fill a line over several steps,
       between stores to other streams. Many cores read a line from memory
       before they write a part of it, and skip that for a whole line.
       Without effect in the one-lane scalar code, with
       PFFFT_DISABLE_LONG_TRANSFORMS, and in some SIMD variants of a library
       for x86-64 (docs/tuning.md). On x86, the passes of radix 4 that store
       whole lines always prefetch too. */
    size_t whole_lines_min_real;
    /* The same for complex transforms, except for the prefetches. In single
       precision with AVX2 and four lanes, the passes of radix 4 that store
       whole lines do not prefetch. */
    size_t whole_lines_min_complex;
    /* A number of blocks, not bytes. A split real transform with at least
       this many leaf blocks (blocks that are not split further) moves its
       data into and out of them one split level at a time, with a sweep over
       the array per level. With fewer, one sweep does all levels, together
       with a pass of the leaf blocks. That sweep has a stream per leaf
       block, more than some cores keep up with. It exists where that pass
       has radix 8 or 4. Other transforms always sweep per level. */
    size_t split_level_sweeps_min_real;
    /* The same for complex transforms that are split over 2 levels or more.
       Their one sweep includes the last step of the transform. */
    size_t split_level_sweeps_min_complex;
    /* x86-64, single precision, builds or variants for AVX2 and FMA: the
       radix-4 passes with twiddles of real transforms hold two rows of four
       lanes in each 256-bit register, for arrays from this size up to
       wide_rows_max_real. Where whole_lines_min_real applies too, it wins.
       Only a library built with PFFFT_ALL_KERNELS has these passes. Without
       effect in all other builds, with PFFFT_DISABLE_WIDE, and in builds with
       GCC, which have no such passes for real transforms. */
    size_t wide_rows_min_real;
    /* the same for complex transforms, with GCC too */
    size_t wide_rows_min_complex;
    /* the largest arrays that wide_rows_min_real takes */
    size_t wide_rows_max_real;
    /* the same for wide_rows_min_complex */
    size_t wide_rows_max_complex;
    /* In the builds of wide_rows_min_complex: the last pass of a complex
       transform holds each element [re | im] in a 256-bit register, for
       arrays from this size up to the limit for its radix below. */
    size_t wide_ri_min_complex;
    /* the largest arrays for a last pass of radix 4 */
    size_t wide_ri4_max_complex;
    /* the same for radix 6 */
    size_t wide_ri6_max_complex;
    /* the same for radix 8 */
    size_t wide_ri8_max_complex;
    /* builds or variants for AVX2 and FMA or for RISC-V vector registers of
       256 bits (single precision), or for AVX-512F and FMA (double
       precision), 64-bit code only: transforms up to this size run with
       eight lanes per vector instead of four:
       - complex ones, if their length is a multiple of 64. In single
         precision on x86-64, those longer than split_max_complex are split,
         and SIZE_MAX means no limit. In the other cases, they are not split,
         whatever split_max_complex says, and SIZE_MAX means all that are not
         longer than split_max_complex.
       - in single precision also real ones, if their length is a multiple of
         128 and they are not longer than split_max_real. SIZE_MAX:
         split_max_real is the only limit.
       Their unordered spectrum has another order (pffft.h). Without effect
       in other builds, and with PFFFT_DISABLE_WIDE. */
    size_t eight_lanes_max_complex;
    /* x86-64 builds or variants for AVX2 and FMA: split complex transforms
       from this size on can begin with one or more passes of radix 8. The
       library chooses these passes only for some lengths (docs/tuning.md).
       In single precision, only transforms with eight lanes can have them,
       and only if the length is a multiple of 512. In double precision, only
       transforms with four lanes can have them, and only if the length is a
       multiple of 128.
       Without effect in other builds, with PFFFT_DISABLE_LONG_TRANSFORMS, and
       in single precision with PFFFT_DISABLE_WIDE. */
    size_t split_radix8_min_complex;
  } pffft_tuning_t;

  /* The smallest power of 2 that is not below N, for N from 1 to 2^30. */
  PFFFT_EXPORT int pffft_next_power_of_two(int N);

  /* Whether N is a power of 2: 1 or 0. */
  PFFFT_EXPORT int pffft_is_power_of_two(int N);

  /*
    Memory for the arrays of transforms of both precisions, aligned to 64
    bytes. The transforms need less: at most 16 bytes for float and 32 for
    double (pffft.h, pffft_double.h). pffft_aligned_malloc() returns NULL if
    there is no memory. Its result must be freed with pffft_aligned_free(),
    not with free(). pffftd_aligned_malloc() and pffftd_aligned_free() in
    pffft_double.h are the same functions.
  */
  PFFFT_EXPORT void *pffft_aligned_malloc(size_t nb_bytes);
  PFFFT_EXPORT void pffft_aligned_free(void *);

#ifdef __cplusplus
}
#endif

#endif /* PFFFT_TYPES_H */
