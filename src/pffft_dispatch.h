/* Internal: runtime SIMD dispatch (a build with PFFFT_DISPATCH). Every SIMD
   variant is one copy of pffft_priv_impl.h, compiled from pffft.c or
   pffft_double.c with its own flags and the prefix of its names
   (pffft_dispatch_names.h); pffft_common.c holds the public functions, which call
   the variant of the setup through the table that the variant stored in it.

   Between copies only pointers and scalars pass: the copies disagree on how
   a v4sf is passed by value. */

#ifndef PFFFT_DISPATCH_H
#define PFFFT_DISPATCH_H

#include <stddef.h>
#include <stdio.h>

/* the table of a variant: T the type, S the setup, R the scalar */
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
    void (*validate_simd)(void);                                                                 \
    int (*validate_simd_ex)(FILE *out);                                                          \
  } T;

/* the start of SETUP_STRUCT (pffft_priv_impl.h) up to the pointer to the
   table, which a dispatch build appends (PFFFT_SETUP_EXTRA): every copy
   checks at compile time that its setup has the pointer at this offset */
struct pffft_setup_layout {
  int N, Ncvec;
  int ifac[25]; /* IFAC_MAX_SIZE */
  pffft_transform_t transform;
  void *data, *e, *twiddle;
  int split, nf_odd, pf;
  size_t pf_min;
  const void *variant;
};
#define PFFFT_SETUP_VARIANT(setup) \
  (*(const void *const *)((const char *)(setup) + offsetof(struct pffft_setup_layout, variant)))

#endif /* PFFFT_DISPATCH_H */
