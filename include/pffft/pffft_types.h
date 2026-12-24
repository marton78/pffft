/*
   What pffft.h (single precision) and pffft_double.h (double precision)
   have in common: the export macros, the enums, the tuning of a setup,
   and the helpers that serve both. Both headers include it. Same license
   as pffft.h.
*/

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

  /* direction of the transform */
  typedef enum { PFFFT_FORWARD, PFFFT_BACKWARD } pffft_direction_t;

  /* type of transform */
  typedef enum { PFFFT_REAL, PFFFT_COMPLEX } pffft_transform_t;

  /*
    The thresholds of a setup that depend on the CPU. pffft_new_setup()
    takes those that pffft_default_tuning() / pffftd_default_tuning() give
    for the CPU it runs on, pffft_new_setup_tuned() those of the caller.
    Sizes are in bytes of one array of the transform: N values for a real
    transform, 2N for a complex one, of float for pffft_, of double for
    pffftd_. (size_t)-1 means never.
  */
  typedef struct pffft_tuning_t {
    /* the bytes of the struct that both the caller and the library know:
       the default functions set it to the smaller of the size they are
       given and their own, and the setup reads only the fields within it,
       so that a program and a library of different versions understand
       each other */
    size_t size;
    /* real transforms of larger arrays are split into blocks that are
       transformed one after the other while they are in the cache */
    size_t split_max_real;
    /* the same for complex transforms */
    size_t split_max_complex;
    /* x86: the passes of a real transform over arrays of this size or more
       prefetch the lines they write, the first pass of a backward real
       transform from half of it on; without effect on other CPUs and in
       builds without the prefetching code (PFFFT_DISABLE_PREFETCH, a
       compiler that targets AMD Zen, no SIMD, WebAssembly) */
    size_t prefetch_min_real;
    /* the same for complex transforms */
    size_t prefetch_min_complex;
    /* real transforms of arrays up to this size, whose length has a factor
       3, end with a radix-6 pass instead of a radix-8 one. It changes the
       results in the last bits, as eight_lanes_max_complex does (and so
       split_max_complex, which bounds it); all others choose between ways
       that give the same bits. */
    size_t radix6_max;
    /* the SIMD variant the setup runs: 0 the best this CPU runs (what
       pffft_default_tuning() gives), k >= 1 the k-th variant built in
       (pffft_variant_name()) */
    int variant;
    /* unused, 0 (it made the struct a multiple of 8 bytes on 32-bit
       targets, before the fields after it were added) */
    int reserved;
    /* the passes of a real transform over arrays of this size or more
       store each output stream in whole 64-byte cache lines at a time,
       where they would otherwise fill a line over several steps between
       stores to other streams: cores that read a line from memory before
       they write part of it (write-allocate) then skip that read. Without
       effect in builds without SIMD (SIMD_SZ 1) */
    size_t whole_lines_min_real;
    /* the same for complex transforms */
    size_t whole_lines_min_complex;
    /* a split real transform (split_max_real) with this many leaf blocks
       or more (the blocks that are not split further) moves its data into
       and out of them one split level at a time, a sweep over the array
       per level; with fewer, in one sweep over all levels, fused with the
       first and last pass of the leaf blocks where that pass has radix 8
       or 4 (other leaves always sweep per level). That sweep has a stream
       per leaf block, more than some cores keep up with. A number of
       blocks, not bytes; (size_t)-1: never, 0: always. Without effect in
       builds without SIMD (SIMD_SZ 1), which do not split */
    size_t split_level_sweeps_min_real;
    /* the same for complex transforms split over 2 levels or more (whose
       one sweep is fused with the last step of the transform) */
    size_t split_level_sweeps_min_complex;
    /* x86-64, single precision, builds that target AVX2 and FMA: the
       radix-4 passes with twiddles of real transforms over arrays of this
       size or more, and up to wide_rows_max_real, hold two rows of four
       lanes in each 256-bit register (same results). Where whole-line
       stores apply too (whole_lines_min_real), those run instead. Without
       effect in double precision, in builds without that code (other targets, other
       CPUs, PFFFT_DISABLE_WIDE) and, for real transforms, with gcc, which
       leaves out those kernels of real transforms */
    size_t wide_rows_min_real;
    /* the same for complex transforms */
    size_t wide_rows_min_complex;
    /* the largest arrays that wide_rows_min_real takes; (size_t)-1: no
       limit */
    size_t wide_rows_max_real;
    /* the same for complex transforms */
    size_t wide_rows_max_complex;
    /* in the same builds as wide_rows_min_real: the last pass of a complex
       transform over arrays of this size or more, and up to the limit of
       its radix below, holds each element [re | im] in a 256-bit register
       (same results). Without effect in real transforms */
    size_t wide_ri_min_complex;
    /* the largest arrays whose last pass of radix 4 does so; (size_t)-1:
       no limit */
    size_t wide_ri4_max_complex;
    /* the same for a last pass of radix 6 */
    size_t wide_ri6_max_complex;
    /* the same for a last pass of radix 8 */
    size_t wide_ri8_max_complex;
    /* x86-64 builds, or SIMD variants of a build that dispatches at run
       time, that target AVX2 and FMA (single precision) or AVX-512F and FMA
       (double precision): complex transforms over arrays up to this size
       whose length is a multiple of 64 and that are not split
       (split_max_complex) run with eight lanes per vector instead of four.
       Their unordered output then has another layout (see
       pffft_transform()), and their results differ in the last bits.
       0: never. Without effect in other builds */
    size_t eight_lanes_max_complex;
  } pffft_tuning_t;

  /* simple helper to determine next power of 2
     - without inexact/rounding floating point operations
  */
  PFFFT_EXPORT int pffft_next_power_of_two(int N);

  /* simple helper to determine if power of 2 - returns bool */
  PFFFT_EXPORT int pffft_is_power_of_two(int N);

  /*
    buffers with the alignment that the transforms of both precisions need
    (at most 16 bytes for float and 32 for double; pffft.h, pffft_double.h):
    they are aligned to 64 bytes. pffftd_aligned_malloc() and
    pffftd_aligned_free() in pffft_double.h are the same functions.
  */
  PFFFT_EXPORT void *pffft_aligned_malloc(size_t nb_bytes);
  PFFFT_EXPORT void pffft_aligned_free(void *);

#ifdef __cplusplus
}
#endif

#endif /* PFFFT_TYPES_H */
