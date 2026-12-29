/* Copyright (c) 2026 Marton Danoczy
   SPDX-License-Identifier: NCL */

/* One precision of the public functions that deal with the SIMD variants
   (pffft_tuning_t.variant). Included by pffft_dispatch_f32.c and
   pffft_dispatch_f64.c, once each, with PD_PREFIX the public prefix (pffft_ or
   pffftd_), PD_SETUP and PD_SCALAR, and PD_VARIANTS the list of the precision's
   variants (PFFFT_F32_VARIANTS or PFFFT_F64_VARIANTS, pffft_dispatch.h).

   A build that dispatches at run time (PFFFT_DISPATCH, pffft_dispatch.h) has
   several variants. All public functions but those of pffft_common.c are here,
   and call the variant of the setup. With PFFFT_VALIDATE_ONLY
   (selftest_dispatch_f32.c and selftest_dispatch_f64.c), the functions
   are those of the self-test instead.

   Any other build has one variant, the backend that its compiler targets. Only
   four functions are here, the others are in pffft_f32.cpp and pffft_f64.cpp. */

/* Without these definitions, as in an editor that shows this file alone, the functions are those for
   float. */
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

/* the features of this CPU (PF_X86_*, PF_ARM_*, PF_RV_* or PF_PPC_*), from
   pffft_common.c, which detects them once */
PFFFT_HIDDEN unsigned pffft_priv_cpu_features(void);

/* whether the compiler's flags here, those of the baseline, enable the
   requirements of a variant already. Then it never runs (dispatch_has below). */
#define PFFFT_COVERED(id)                                                      \
  (((PF_CPU_COMPILED | PF_CPU_RUNTIME_ONLY) & PF_VCAT(PFFFT_REQUIRES_, id)) == \
   PF_VCAT(PFFFT_REQUIRES_, id))

/* A build by hand gains nothing if that holds for all variants. CMake does not
   dispatch then. */
#define PFFFT_OR_NOT_COVERED(id) || !PFFFT_COVERED(id)
#if !defined(PFFFT_VALIDATE_ONLY) && \
    !(0 PFFFT_F32_VARIANTS(PFFFT_OR_NOT_COVERED) PFFFT_F64_VARIANTS(PFFFT_OR_NOT_COVERED))
#  warning "runtime SIMD dispatch: the compiler's flags enable every variant of pffft_variants.h already, or it has none: build without PFFFT_DISPATCH and src/variants/"
#endif

#define PD_T PD(variant_t)
PFFFT_VARIANT_TABLE_TYPE(PD_T, PD_SETUP, PD_SCALAR)
#define PD_TABLE(id) PF_VCAT3(PD_PREFIX, id, _table)

/* X(id) for each variant, the baseline first */
#define PD_EACH_VARIANT(X) X(baseline) PD_VARIANTS(X)

/* the tables of the variants */
#define PD_EXTERN(id) extern const PD_T PD_TABLE(id) PFFFT_HIDDEN;
PD_EACH_VARIANT(PD_EXTERN)
#undef PD_EXTERN
#define PD_ENTRY(id) &PD_TABLE(id),
static const PD_T *const PD(dispatch_tables)[] = { PD_EACH_VARIANT(PD_ENTRY) };
#undef PD_ENTRY
#define PD_N_TABLES ((int)(sizeof PD(dispatch_tables) / sizeof PD(dispatch_tables)[0]))
#define PD_BASELINE (PD(dispatch_tables)[0])

#ifndef PFFFT_VALIDATE_ONLY
/* the variant that made a setup */
static const PD_T *PD(variant_of)(const PD_SETUP *setup) {
  return (const PD_T *)setup->variant;
}
#endif

/* Whether the build has variant v. A variant whose features the baseline's
   flags enable already (but those of PF_CPU_RUNTIME_ONLY, which no flags
   need to) counts as left out, as cmake/simd_dispatch.cmake leaves it out:
   it would be no better, and worse where the baseline's flags give more
   (-march=native followed by the variant's -march=x86-64-v3). */
static int PD(dispatch_has)(const PD_T *v) {
  return v == PD_BASELINE || (v->required & ~(PD_BASELINE->compiled | PF_CPU_RUNTIME_ONLY));
}

/* variant k (1, 2, ...; pffft_tuning_t.variant) of those the build has: NULL
   if it has fewer */
static const PD_T *PD(dispatch_variant)(int k) {
  for (int i = 0; i < PD_N_TABLES && k >= 1; i++) {
    const PD_T *v = PD(dispatch_tables)[i];
    if (PD(dispatch_has)(v) && --k == 0) return v;
  }
  return NULL;
}

/* whether this CPU runs variant v: it has the features the variant needs,
   and the variant's flags enable no feature beyond those and the
   baseline's (a variant whose flags in src/variants/<arch>.cmake enable
   more than its requirements never runs) */
static int PD(dispatch_runs)(const PD_T *v) {
  return v && !(v->required & ~pffft_priv_cpu_features()) &&
         !(v->compiled & ~(v->required | PD_BASELINE->compiled)) &&
         !(v->compiled_other & ~PD_BASELINE->compiled_other);
}

/* the best variant this CPU runs: the last */
static const PD_T *PD(dispatch_best)(void) {
  for (int i = PD_N_TABLES - 1; i > 0; i--) {
    const PD_T *v = PD(dispatch_tables)[i];
    if (PD(dispatch_has)(v) && PD(dispatch_runs)(v)) return v;
  }
  return PD_BASELINE;
}

#ifndef PFFFT_VALIDATE_ONLY /* pffft_dispatch_f32.c, pffft_dispatch_f64.c */

PD_SETUP *PD(new_setup)(int N, pffft_transform_t transform) {
  return PD(dispatch_best)()->new_setup_tuned(N, transform, NULL);
}

PD_SETUP *PD(new_setup_tuned)(int N, pffft_transform_t transform, const pffft_tuning_t *tuning) {
  const PD_T *v;
  int k = 0;
  if (tuning && tuning->size >= offsetof(pffft_tuning_t, variant) + sizeof tuning->variant) k = tuning->variant;
  if (k == 0) return PD(dispatch_best)()->new_setup_tuned(N, transform, tuning);
  v = PD(dispatch_variant)(k);
  if (!PD(dispatch_runs)(v)) return NULL; /* not built, or not for this CPU */
  return v->new_setup_tuned(N, transform, tuning);
}

void PD(destroy_setup)(PD_SETUP *setup) {
  if (setup) PD(variant_of)(setup)->destroy_setup(setup);
}

/* variant 0, the best variant this CPU runs, as in every build */
void PD(default_tuning)(pffft_tuning_t *tuning, size_t size) { PD_BASELINE->default_tuning(tuning, size); }

void PD(transform)(const PD_SETUP *setup, const PD_SCALAR *input, PD_SCALAR *output, PD_SCALAR *work,
                   pffft_direction_t direction) {
  PD(variant_of)(setup)->transform(setup, input, output, work, direction);
}

void PD(transform_ordered)(const PD_SETUP *setup, const PD_SCALAR *input, PD_SCALAR *output, PD_SCALAR *work,
                           pffft_direction_t direction) {
  PD(variant_of)(setup)->transform_ordered(setup, input, output, work, direction);
}

void PD(zreorder)(const PD_SETUP *setup, const PD_SCALAR *input, PD_SCALAR *output, pffft_direction_t direction) {
  PD(variant_of)(setup)->zreorder(setup, input, output, direction);
}

void PD(zconvolve_accumulate)(const PD_SETUP *setup, const PD_SCALAR *dft_a, const PD_SCALAR *dft_b,
                              PD_SCALAR *dft_ab, PD_SCALAR scaling) {
  PD(variant_of)(setup)->zconvolve_accumulate(setup, dft_a, dft_b, dft_ab, scaling);
}

void PD(zconvolve_scale)(const PD_SETUP *setup, const PD_SCALAR *dft_a, const PD_SCALAR *dft_b,
                         PD_SCALAR *dft_ab, PD_SCALAR scaling) {
  PD(variant_of)(setup)->zconvolve_scale(setup, dft_a, dft_b, dft_ab, scaling);
}

void PD(zconvolve)(const PD_SETUP *setup, const PD_SCALAR *dft_a, const PD_SCALAR *dft_b, PD_SCALAR *dft_ab) {
  PD(variant_of)(setup)->zconvolve(setup, dft_a, dft_b, dft_ab);
}

int PD(zconvert_zp)(const PD_SETUP *setup, const PD_SCALAR *in, PD_SCALAR *out, PD_SCALAR scaling) {
  return PD(variant_of)(setup)->zconvert_zp(setup, in, out, scaling);
}

int PD(zconvolve_zp)(const PD_SETUP *setup, const PD_SCALAR *dft_x, const PD_SCALAR *dft_hzp, PD_SCALAR *dft_ab) {
  return PD(variant_of)(setup)->zconvolve_zp(setup, dft_x, dft_hzp, dft_ab);
}

/* deprecated synonym for zconvolve_scale() -- kept for ABI compatibility */
void PD(zconvolve_no_accu)(const PD_SETUP *setup, const PD_SCALAR *dft_a, const PD_SCALAR *dft_b,
                           PD_SCALAR *dft_ab, PD_SCALAR scaling) {
  PD(variant_of)(setup)->zconvolve_scale(setup, dft_a, dft_b, dft_ab, scaling);
}

/* the same in every variant (SIMD_SZ 4): the baseline's */
int PD(simd_size)(void) { return PD_BASELINE->simd_size(); }
int PD(min_fft_size)(pffft_transform_t transform) { return PD_BASELINE->min_fft_size(transform); }
int PD(is_valid_size)(int N, pffft_transform_t transform) {
  return PD_BASELINE->is_valid_size(N, transform);
}
int PD(nearest_transform_size)(int N, pffft_transform_t transform, int higher) {
  return PD_BASELINE->nearest_transform_size(N, transform, higher);
}

const char *PD(simd_arch)(void) { return PD(dispatch_best)()->simd_arch(); }
const char *PD(default_variant)(void) { return PD(dispatch_best)()->name; }
const char *PD(variant_in_use)(const PD_SETUP *setup) { return setup ? PD(variant_of)(setup)->name : NULL; }
const char *PD(variant_name)(int k) {
  const PD_T *v = PD(dispatch_variant)(k);
  return v ? v->name : NULL;
}

#else /* PFFFT_VALIDATE_ONLY: selftest_dispatch_f32.c, selftest_dispatch_f64.c */

/* the self-tests of the variants (selftest/selftest_simd.hpp), in the order of
   dispatch_tables */
#define PD_VALIDATE_VARIANT(id, name) PF_VCAT(PF_VCAT3(validate_, PD_PREFIX, id), name)

#define PD_EXTERN(id)                                             \
  PFFFT_HIDDEN void PD_VALIDATE_VARIANT(id, _simd)(void);            \
  PFFFT_HIDDEN int PD_VALIDATE_VARIANT(id, _simd_ex)(FILE *DbgOut);

PD_EACH_VARIANT(PD_EXTERN)
#undef PD_EXTERN
typedef struct PD(self_test) {
  void (*simd)(void);
  int (*simd_ex)(FILE *DbgOut);
} PD(self_test);
#define PD_ENTRY(id) { PD_VALIDATE_VARIANT(id, _simd), PD_VALIDATE_VARIANT(id, _simd_ex) },
static const PD(self_test) PD(self_tests)[] = { PD_EACH_VARIANT(PD_ENTRY) };
#undef PD_ENTRY
#undef PD_VALIDATE_VARIANT

/* the self-test of variant v, one of dispatch_tables */
static const PD(self_test) *PD(self_test_of)(const PD_T *v) {
  int i = 0;
  while (PD(dispatch_tables)[i] != v) ++i;
  return &PD(self_tests)[i];
}

/* the tests of the SIMD macros: of the variant new_setup() takes, or of variant k
   (-1 if the build lacks it, -2 if this CPU cannot run it) */
PFFFT_EXPORT void PD_VALIDATE(simd)(void) { PD(self_test_of)(PD(dispatch_best)())->simd(); }
PFFFT_EXPORT int PD_VALIDATE(simd_ex)(FILE *DbgOut) {
  return PD(self_test_of)(PD(dispatch_best)())->simd_ex(DbgOut);
}
PFFFT_EXPORT int PD_VALIDATE(simd_variant_ex)(int k, FILE *DbgOut) {
  const PD_T *v = PD(dispatch_variant)(k);
  if (!v) return -1;
  return PD(dispatch_runs)(v) ? PD(self_test_of)(v)->simd_ex(DbgOut) : -2;
}

#endif /* PFFFT_VALIDATE_ONLY */

#elif !defined(PFFFT_VALIDATE_ONLY) /* one variant */

/* The functions of pffft_f32.cpp and pffft_f64.cpp that are called here are
   hidden: in an ELF shared library a call to an exported one goes through
   the PLT, and a new entry there would move all the code of the library.
   pffft_f32.cpp gives an exported function a hidden name (an alias) for that. */
PFFFT_HIDDEN PD_SETUP *PD(priv_new_setup_tuned)(int N, pffft_transform_t transform, const pffft_tuning_t *tuning);
#if PFFFT_HIDDEN_ALIASES
PFFFT_HIDDEN const char *PD(priv_simd_arch)(void);
#  define PD_SIMD_ARCH PD(priv_simd_arch)
#else
#  define PD_SIMD_ARCH PD(simd_arch)
#endif

/* whether tuning asks for a variant this build has: 0, the best, or 1;
   a caller that knows no field variant asks for none */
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

/* for a source that includes the files of both precisions (a unity build) */
#undef PD_PREFIX
#undef PD_SETUP
#undef PD_SCALAR
#undef PD_VARIANTS
