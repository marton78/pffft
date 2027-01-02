/* Copyright (c) 2026 Marton Danoczy
   SPDX-License-Identifier: NCL */

/**
@file
@brief The public functions of one precision that deal with the SIMD variants.

`pffft_dispatch_f32.c` and `pffft_dispatch_f64.c` include this file, once each. Before the include,
they define these macros:

- PD_PREFIX: the public prefix, pffft_ or pffftd_,
- PD_SETUP and PD_SCALAR: the types of a setup and of a scalar,
- PD_VARIANTS: the list of the variants of the precision besides the baseline (PFFFT_F32_VARIANTS or
  PFFFT_F64_VARIANTS, pffft_dispatch.h).

A build that dispatches at run time (PFFFT_DISPATCH, pffft_dispatch.h) has several variants. All
public functions except those of pffft_common.c are here, and each calls the variant of its setup.
With PFFFT_VALIDATE_ONLY (selftest_dispatch_f32.c and selftest_dispatch_f64.c), the functions are
those of the self-test instead.

Any other build has one variant, the backend that its compiler targets. Then only four functions are
here, and the others are in pffft_f32.cpp and pffft_f64.cpp.

The public headers pffft.h and pffft_double.h describe what the public functions do for a program.
*/

/* An editor may show this file alone, without the definitions of an including file. The functions
   are then those for float. */
#ifndef PD_PREFIX
#  include "pffft.h"
#  define PD_PREFIX pffft_
#  define PD_SETUP PFFFT_Setup
#  define PD_SCALAR float
#  define PD_VARIANTS PFFFT_F32_VARIANTS
#endif

#include "../pf_concat.h"
#include "../pffft_config.h"
#include "pffft_dispatch.h"
#include "pffft_types.h"

#include <stddef.h>

#define PD(name) PF_VCAT(PD_PREFIX, name)
#define PD_VALIDATE(name) PF_VCAT3(validate_, PD_PREFIX, name)

#ifdef PFFFT_DISPATCH

#include <stdio.h> /* FILE */

#define PF_CPU_FEATURES_NO_DETECT /* the bits only: pffft_common.c detects */
#include "../cpu_features/pf_cpu_features.h"
#include "../pffft_setup_head.h"
#include "pffft_variants.h" /* the list of the build (pffft_dispatch.h) */

/**
Says which features this CPU has. pffft_common.c detects them once.

@returns the bits PF_X86_*, PF_ARM_*, PF_RV_* or PF_PPC_*
*/
PFFFT_HIDDEN unsigned pffft_priv_cpu_features(void);

/* PFFFT_COVERED(id) is true if the flags of the compiler here, those of the baseline, already
   enable the requirements of the variant id. Such a variant never runs (dispatch_has() below). */
#define PFFFT_COVERED(id)                                                      \
  (((PF_CPU_COMPILED | PF_CPU_RUNTIME_ONLY) & PF_VCAT(PFFFT_REQUIRES_, id)) == \
   PF_VCAT(PFFFT_REQUIRES_, id))

/* If all variants are covered, or if the list has no variant at all, a build by hand with dispatch
   gains nothing. CMake does not dispatch then. */
#define PFFFT_OR_NOT_COVERED(id) || !PFFFT_COVERED(id)
#if !defined(PFFFT_VALIDATE_ONLY) && \
    !(0 PFFFT_F32_VARIANTS(PFFFT_OR_NOT_COVERED) PFFFT_F64_VARIANTS(PFFFT_OR_NOT_COVERED))
#  warning "runtime SIMD dispatch: the compiler's flags enable every variant of pffft_variants.h already, or it has none: build without PFFFT_DISPATCH and src/variants/"
#endif

#define PD_T PD(variant_t)
PFFFT_VARIANT_TABLE_TYPE(PD_T, PD_SETUP, PD_SCALAR)
#define PD_TABLE(id) PF_VCAT3(PD_PREFIX, id, _table)

/* PD_EACH_VARIANT(X) calls X(id) for each variant, the baseline first. */
#define PD_EACH_VARIANT(X) X(baseline) PD_VARIANTS(X)

/* The tables of the variants. dispatch_tables lists them in the order of preference, the baseline
   first and the best one last. */
#define PD_EXTERN(id) extern const PD_T PD_TABLE(id) PFFFT_HIDDEN;
PD_EACH_VARIANT(PD_EXTERN)
#undef PD_EXTERN
#define PD_ENTRY(id) &PD_TABLE(id),
static const PD_T *const PD(dispatch_tables)[] = { PD_EACH_VARIANT(PD_ENTRY) };
#undef PD_ENTRY
#define PD_N_TABLES ((int)(sizeof PD(dispatch_tables) / sizeof PD(dispatch_tables)[0]))
#define PD_BASELINE (PD(dispatch_tables)[0])

#ifndef PFFFT_VALIDATE_ONLY
/**
Finds the variant that made a setup.

@param setup  the setup
@returns the table of the variant
*/
static const PD_T *PD(variant_of)(const PD_SETUP *setup) {
  return (const PD_T *)setup->variant;
}
#endif

/**
Says whether the build has the variant `v`.

A variant whose features the flags of the baseline already enable does not count, as
`cmake/simd_dispatch.cmake` leaves it out. Such a variant would be no better, and it would be worse
where the flags of the baseline give more (-march=native, followed by the variant's
-march=x86-64-v3). The features in PF_CPU_RUNTIME_ONLY do not count here, because no flags need to
enable them.

@param v  the table of the variant
@returns 0 if the build does not have the variant, else 1
*/
static int PD(dispatch_has)(const PD_T *v) {
  return v == PD_BASELINE || (v->required & ~(PD_BASELINE->compiled | PF_CPU_RUNTIME_ONLY));
}

/**
Finds the variant with the number `k`. Number 1 is the baseline. The higher numbers count the other
variants that the build has, in the order of dispatch_tables. So the same number can mean another
variant in another build.

@param k  1, 2, ... among the variants that the build has, as in pffft_tuning_t.variant
@returns the table of the variant, or NULL if the build has fewer than `k` variants or `k` < 1
*/
static const PD_T *PD(dispatch_variant)(int k) {
  for (int i = 0; i < PD_N_TABLES && k >= 1; i++) {
    const PD_T *v = PD(dispatch_tables)[i];
    if (PD(dispatch_has)(v) && --k == 0) return v;
  }
  return NULL;
}

/**
Says whether this CPU runs the variant `v`.

The CPU needs the features that the variant needs. The flags of the variant also must not enable a
feature beyond those requirements and the features of the baseline. So a variant whose flags in
`src/variants/<arch>.cmake` enable more than its requirements runs only where the flags of the
baseline enable the extra features too. `required`, `compiled` and `compiled_other` are fields of
the table (pffft_dispatch.h).

@param v  the table of the variant, or NULL
@returns 1 if the CPU runs the variant, else 0
*/
static int PD(dispatch_runs)(const PD_T *v) {
  return v && !(v->required & ~pffft_priv_cpu_features()) &&
         !(v->compiled & ~(v->required | PD_BASELINE->compiled)) &&
         !(v->compiled_other & ~PD_BASELINE->compiled_other);
}

/**
Finds the best variant that this CPU runs: the last one in the list of the variants.

@returns the table of the variant
*/
static const PD_T *PD(dispatch_best)(void) {
  for (int i = PD_N_TABLES - 1; i > 0; i--) {
    const PD_T *v = PD(dispatch_tables)[i];
    if (PD(dispatch_has)(v) && PD(dispatch_runs)(v)) return v;
  }
  return PD_BASELINE;
}

#ifndef PFFFT_VALIDATE_ONLY /* pffft_dispatch_f32.c, pffft_dispatch_f64.c */

/**
Makes a setup with the best variant that this CPU runs.

@param N          the length
@param transform  real or complex
@returns the setup, or NULL if the length is not valid or if there is no memory
*/
PD_SETUP *PD(new_setup)(int N, pffft_transform_t transform) {
  return PD(dispatch_best)()->new_setup_tuned(N, transform, NULL);
}

/**
Makes a setup with the thresholds of the caller, and with the variant that the caller asks for in
`tuning->variant`.

@param N          the length
@param transform  real or complex
@param tuning     the thresholds, or NULL. `tuning->variant` is 0 for the best variant of this CPU,
                  1 for the baseline, or the number of another variant of the build. If
                  `tuning->size` is too small to include the field `variant`, the variant is 0.
@returns the setup, or NULL if the length is not valid, if there is no memory, if `tuning->size` is
         0, or if the build lacks the variant or this CPU cannot run it
*/
PD_SETUP *PD(new_setup_tuned)(int N, pffft_transform_t transform, const pffft_tuning_t *tuning) {
  const PD_T *v;
  int k = 0;
  if (tuning && tuning->size >= offsetof(pffft_tuning_t, variant) + sizeof tuning->variant) k = tuning->variant;
  if (k == 0) return PD(dispatch_best)()->new_setup_tuned(N, transform, tuning);
  v = PD(dispatch_variant)(k);
  if (!PD(dispatch_runs)(v)) return NULL; /* not in the build, or not for this CPU */
  return v->new_setup_tuned(N, transform, tuning);
}

/**
Frees a setup.

@param setup  the setup, or NULL
*/
void PD(destroy_setup)(PD_SETUP *setup) {
  if (setup) PD(variant_of)(setup)->destroy_setup(setup);
}

/**
Writes the default thresholds for this CPU, those of `new_setup()`. All variants take the same ones,
so the function calls the baseline. The field `variant` is 0, which stands for the best variant that
this CPU runs.

@param tuning  gets the thresholds
@param size    the size of `*tuning` in bytes
*/
void PD(default_tuning)(pffft_tuning_t *tuning, size_t size) { PD_BASELINE->default_tuning(tuning, size); }

/**
Runs a transform whose spectrum is in the internal order, with the variant of the setup.

@param setup      the setup
@param input      the signal (forward) or the spectrum (backward)
@param output     the result
@param work       the work array, or NULL
@param direction  forward or backward
*/
void PD(transform)(const PD_SETUP *setup, const PD_SCALAR *input, PD_SCALAR *output, PD_SCALAR *work,
                   pffft_direction_t direction) {
  PD(variant_of)(setup)->transform(setup, input, output, work, direction);
}

/**
Runs a transform whose spectrum is in the canonical order, with the variant of the setup.

@param setup      the setup
@param input      the signal (forward) or the spectrum (backward)
@param output     the result
@param work       the work array, or NULL
@param direction  forward or backward
*/
void PD(transform_ordered)(const PD_SETUP *setup, const PD_SCALAR *input, PD_SCALAR *output, PD_SCALAR *work,
                           pffft_direction_t direction) {
  PD(variant_of)(setup)->transform_ordered(setup, input, output, work, direction);
}

/**
Copies a spectrum and changes its order.

@param setup      the setup
@param input      the spectrum
@param output     the spectrum in the other order
@param direction  forward: from the internal to the canonical order; backward: the other way
*/
void PD(zreorder)(const PD_SETUP *setup, const PD_SCALAR *input, PD_SCALAR *output, pffft_direction_t direction) {
  PD(variant_of)(setup)->zreorder(setup, input, output, direction);
}

/**
Computes `dft_ab += dft_a * dft_b * scaling` for each coefficient.

@param setup    the setup
@param dft_a    a spectrum, in the internal order
@param dft_b    a spectrum, in the internal order
@param dft_ab   the sum to which the product is added
@param scaling  a factor for all coefficients
*/
void PD(zconvolve_accumulate)(const PD_SETUP *setup, const PD_SCALAR *dft_a, const PD_SCALAR *dft_b,
                              PD_SCALAR *dft_ab, PD_SCALAR scaling) {
  PD(variant_of)(setup)->zconvolve_accumulate(setup, dft_a, dft_b, dft_ab, scaling);
}

/**
Computes `dft_ab = dft_a * dft_b * scaling` for each coefficient.

@param setup    the setup
@param dft_a    a spectrum, in the internal order
@param dft_b    a spectrum, in the internal order
@param dft_ab   the product
@param scaling  a factor for all coefficients
*/
void PD(zconvolve_scale)(const PD_SETUP *setup, const PD_SCALAR *dft_a, const PD_SCALAR *dft_b,
                         PD_SCALAR *dft_ab, PD_SCALAR scaling) {
  PD(variant_of)(setup)->zconvolve_scale(setup, dft_a, dft_b, dft_ab, scaling);
}

/**
Computes `dft_ab = dft_a * dft_b` for each coefficient.

@param setup    the setup
@param dft_a    a spectrum, in the internal order
@param dft_b    a spectrum, in the internal order
@param dft_ab   the product
*/
void PD(zconvolve)(const PD_SETUP *setup, const PD_SCALAR *dft_a, const PD_SCALAR *dft_b, PD_SCALAR *dft_ab) {
  PD(variant_of)(setup)->zconvolve(setup, dft_a, dft_b, dft_ab);
}

/**
Prepares the spectrum of a zero-phase filter for `zconvolve_zp()`.

@param setup    the setup, for real transforms
@param in       the spectrum of the filter, in the internal order
@param out      the result, in the internal order
@param scaling  a factor for all coefficients. The result is also divided by N.
@returns 0, or -1 if the setup is for complex transforms
*/
int PD(zconvert_zp)(const PD_SETUP *setup, const PD_SCALAR *in, PD_SCALAR *out, PD_SCALAR scaling) {
  return PD(variant_of)(setup)->zconvert_zp(setup, in, out, scaling);
}

/**
Computes `dft_ab = dft_x * dft_hzp` for each coefficient.

@param setup    the setup, for real transforms
@param dft_x    the spectrum of a signal, in the internal order
@param dft_hzp  a filter from `zconvert_zp()`
@param dft_ab   the product, in the internal order
@returns 0, or -1 if the setup is for complex transforms
*/
int PD(zconvolve_zp)(const PD_SETUP *setup, const PD_SCALAR *dft_x, const PD_SCALAR *dft_hzp, PD_SCALAR *dft_ab) {
  return PD(variant_of)(setup)->zconvolve_zp(setup, dft_x, dft_hzp, dft_ab);
}

/**
The old name of `zconvolve_scale()`. The library keeps it so that programs that were linked with the
old name still run.

@param setup    the setup
@param dft_a    a spectrum, in the internal order
@param dft_b    a spectrum, in the internal order
@param dft_ab   the product
@param scaling  a factor for all coefficients
*/
void PD(zconvolve_no_accu)(const PD_SETUP *setup, const PD_SCALAR *dft_a, const PD_SCALAR *dft_b,
                           PD_SCALAR *dft_ab, PD_SCALAR scaling) {
  PD(variant_of)(setup)->zconvolve_scale(setup, dft_a, dft_b, dft_ab, scaling);
}

/* The next four functions have the same result in every variant, because the main layout of every
   variant has four lanes. So they call the baseline. */

/**
Says how many lanes the main layout has.

@returns 4
*/
int PD(simd_size)(void) { return PD_BASELINE->simd_size(); }
/**
Says how short a transform can be.

@param transform  real or complex
@returns the smallest valid length
*/
int PD(min_fft_size)(pffft_transform_t transform) { return PD_BASELINE->min_fft_size(transform); }
/**
Says whether a transform can have the length `N`.

@param N          the length
@param transform  real or complex
@returns 1 if the length is valid, else 0
*/
int PD(is_valid_size)(int N, pffft_transform_t transform) {
  return PD_BASELINE->is_valid_size(N, transform);
}
/**
Finds a valid length near `N`.

@param N          any number
@param transform  real or complex
@param higher     not 0: look for a length above `N`; 0: below `N`
@returns `N` if it is valid, else the next valid length in this direction (pffft.h)
*/
int PD(nearest_transform_size)(int N, pffft_transform_t transform, int higher) {
  return PD_BASELINE->nearest_transform_size(N, transform, higher);
}

/**
Says which SIMD backend the variant that `new_setup()` takes on this CPU has.

@returns the name of the backend, such as SSE1 or AVX
*/
const char *PD(simd_arch)(void) { return PD(dispatch_best)()->simd_arch(); }
/**
Says which variant `new_setup()` takes on this CPU.

@returns the name of the variant: the backend, followed by the id of the variant (SSE1/x86_64_v3).
         The baseline has the name of the backend alone.
*/
const char *PD(default_variant)(void) { return PD(dispatch_best)()->name; }
/**
Says which variant a setup has.

@param setup  the setup, or NULL
@returns the name of the variant, or NULL for no setup
*/
const char *PD(variant_in_use)(const PD_SETUP *setup) { return setup ? PD(variant_of)(setup)->name : NULL; }
/**
Gives the name of the variant with the number `k`. Number 1 is the baseline, and the numbers can
differ between builds.

@param k  1, 2, ...
@returns the name, or NULL if the build has no variant `k`
*/
const char *PD(variant_name)(int k) {
  const PD_T *v = PD(dispatch_variant)(k);
  return v ? v->name : NULL;
}

#else /* PFFFT_VALIDATE_ONLY: selftest_dispatch_f32.c, selftest_dispatch_f64.c */

/* The self-tests of the variants (selftest/selftest_simd.hpp). self_tests lists them in the order
   of dispatch_tables. */
#define PD_VALIDATE_VARIANT(id, name) PF_VCAT(PF_VCAT3(validate_, PD_PREFIX, id), name)

#define PD_EXTERN(id)                                             \
  PFFFT_HIDDEN void PD_VALIDATE_VARIANT(id, _simd)(void);            \
  PFFFT_HIDDEN int PD_VALIDATE_VARIANT(id, _simd_ex)(FILE *DbgOut);

PD_EACH_VARIANT(PD_EXTERN)
#undef PD_EXTERN

/** The functions of the self-test of one variant. */
typedef struct PD(self_test) {
  void (*simd)(void);              /**< runs the self-test and checks it with assertions */
  int (*simd_ex)(FILE *DbgOut);    /**< runs the self-test and writes the results to DbgOut */
} PD(self_test);
#define PD_ENTRY(id) { PD_VALIDATE_VARIANT(id, _simd), PD_VALIDATE_VARIANT(id, _simd_ex) },
static const PD(self_test) PD(self_tests)[] = { PD_EACH_VARIANT(PD_ENTRY) };
#undef PD_ENTRY
#undef PD_VALIDATE_VARIANT

/**
Finds the self-test of a variant.

@param v  the table of the variant, one of dispatch_tables
@returns the self-test
*/
static const PD(self_test) *PD(self_test_of)(const PD_T *v) {
  int i = 0;
  while (PD(dispatch_tables)[i] != v) ++i;
  return &PD(self_tests)[i];
}

/* The public functions of the self-test. They test the SIMD operations of the variant that
   new_setup() takes, or of the variant k. */

/** Tests the SIMD operations of the best variant of this CPU, prints the results, and checks them
    with assertions. */
PFFFT_EXPORT void PD_VALIDATE(simd)(void) { PD(self_test_of)(PD(dispatch_best)())->simd(); }
/**
Tests the SIMD operations of the best variant of this CPU.

@param DbgOut  the file that gets the results, or NULL
@returns 0 if the test passes, else the number of errors
*/
PFFFT_EXPORT int PD_VALIDATE(simd_ex)(FILE *DbgOut) {
  return PD(self_test_of)(PD(dispatch_best)())->simd_ex(DbgOut);
}
/**
Tests the SIMD operations of the variant with the number `k`.

@param k       1, 2, ...
@param DbgOut  the file that gets the results, or NULL
@returns 0 if the test passes, else the number of errors; -1 if the build lacks the variant; -2 if
         this CPU cannot run it
*/
PFFFT_EXPORT int PD_VALIDATE(simd_variant_ex)(int k, FILE *DbgOut) {
  const PD_T *v = PD(dispatch_variant)(k);
  if (!v) return -1;
  return PD(dispatch_runs)(v) ? PD(self_test_of)(v)->simd_ex(DbgOut) : -2;
}

#endif /* PFFFT_VALIDATE_ONLY */

#elif !defined(PFFFT_VALIDATE_ONLY) /* one variant */

/* This file calls two functions of pffft_f32.cpp or pffft_f64.cpp: priv_new_setup_tuned(), which
   is hidden, and simd_arch(), which is exported. In an ELF shared library, a call to an exported
   function goes through the PLT, and a new entry there would move all the code of the library. To
   avoid that, those files give simd_arch() a second, hidden name (an alias) where
   PFFFT_HIDDEN_ALIASES is 1, and this file calls that name. */
PFFFT_HIDDEN PD_SETUP *PD(priv_new_setup_tuned)(int N, pffft_transform_t transform, const pffft_tuning_t *tuning);
#if PFFFT_HIDDEN_ALIASES
PFFFT_HIDDEN const char *PD(priv_simd_arch)(void);
#  define PD_SIMD_ARCH PD(priv_simd_arch)
#else
#  define PD_SIMD_ARCH PD(simd_arch)
#endif

/**
Says whether `tuning` asks for a variant that this build has: 0, the best one, or 1.

@param tuning  the thresholds of a caller, or NULL. The struct may be too short to have the field
               `variant`. Then the caller asks for no variant.
@returns 1 if the build has the variant, else 0
*/
static int PD(simd_variant_ok)(const pffft_tuning_t *tuning) {
  if (!tuning || tuning->size < offsetof(pffft_tuning_t, variant) + sizeof tuning->variant) return 1;
  return tuning->variant == 0 || tuning->variant == 1;
}

PD_SETUP *PD(new_setup_tuned)(int N, pffft_transform_t transform, const pffft_tuning_t *tuning) {
  return PD(simd_variant_ok)(tuning) ? PD(priv_new_setup_tuned)(N, transform, tuning) : NULL;
}
const char *PD(default_variant)(void) { return PD_SIMD_ARCH(); }
const char *PD(variant_in_use)(const PD_SETUP *setup) { return setup ? PD_SIMD_ARCH() : NULL; }
const char *PD(variant_name)(int k) { return k == 1 ? PD_SIMD_ARCH() : NULL; }

#endif

/* A source can include the files of both precisions (a unity build). So the four macros of the
   including file are removed here, and the next include can define them again. */
#undef PD_PREFIX
#undef PD_SETUP
#undef PD_SCALAR
#undef PD_VARIANTS
