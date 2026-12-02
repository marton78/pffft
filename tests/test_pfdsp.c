/* test_pfdsp: pfdsp's hot loops against independent references.
 *
 *   pf_mixer.h    the mixers and recursive oscillators against
 *                 x[n] * exp(i*phase(n)) in double (test_pfdsp_mixer.c)
 *   pf_carrier.h  the carrier generators against their patterns, bit for
 *                 bit (test_pfdsp_carrier.c)
 *   pf_cic.h      the CIC down-converters against a mixer and an FIR of the
 *                 CIC's impulse response in double (test_pfdsp_cic.c)
 *
 * Builds may differ by more than the last bit (fused multiply-adds in the
 * recursions, by the compiler or by the code), so the bounds are per
 * function, measured on the builds that CI makes, with a margin.
 *
 * The mixers and the carrier generators run once per SIMD variant built in
 * (pfdsp.h; skipped where the CPU cannot run it), through the variant's
 * tables (src/pfdsp_dispatch.h). The variants must give the carriers'
 * bits, as the first variant; the mixers may differ beyond the last bit,
 * within the bounds. The public functions must give the bits of the
 * variant that pfdsp_default_variant() names. CIC has one copy, which runs
 * once.
 *
 *   test_pfdsp [--expect-count=N] [--expect-default=NAME]
 *
 * The options fail the test unless the library has N variants, or this
 * CPU gets the variant NAME: CI checks the choice with them.
 *
 * Prints every function's largest error and its bound, and every
 * bit-for-bit check; exits 1 if a check fails, 2 if memory runs out. */
#include "test_pfdsp.h"

#include "pfdsp_dispatch.h"

/* The public headers go together in one file, as they once could not: each
 * defined complexf. (pf_mixer.h declares a function
 * without a prototype, as C++ code does; recent clang warns about that in
 * C under -pedantic.) */
#if defined(__clang__)
#  pragma clang diagnostic push
#  pragma clang diagnostic ignored "-Wstrict-prototypes"
#endif
#include "pffft/pf_mixer.h"
#include "pffft/pf_carrier.h"
#include "pffft/pf_cic.h"
#if defined(__clang__)
#  pragma clang diagnostic pop
#endif

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

double pfdsp_test_max(double m, double e) {
  return (m != m || e <= m) ? m : e;
}

uint32_t pfdsp_test_rand(uint32_t *state) {
  *state = *state * 1664525u + 1013904223u;
  return *state >> 8;
}

double pfdsp_test_uniform(uint32_t *state) {
  return (double)pfdsp_test_rand(state) / 8388608.0 - 1.0;
}

int pfdsp_test_error(const char *variant, const char *fn, double max_err, double bound) {
  int fail = !(max_err <= bound);
  printf("%-10s %-44s max error %9.3e  bound %7.1e  %s\n", variant, fn, max_err, bound, fail ? "FAILED" : "ok");
  return fail;
}

int pfdsp_test_check(const char *variant, const char *what, int ok) {
  printf("%-10s %-66s %s\n", variant, what, ok ? "ok" : "FAILED");
  return !ok;
}

int main(int argc, char **argv) {
  const char *expect_default = NULL, *arch = pfdsp_default_variant();
  const struct pfdsp_variant *first = NULL, *def = NULL;
  int expect_count = 0, count = 0, failures = 0, r;
  for (int i = 1; i < argc; i++) {
    if (!strncmp(argv[i], "--expect-count=", 15)) {
      /* a positive number: anything else would turn the check off */
      char *end;
      long n = strtol(argv[i] + 15, &end, 10);
      if (end == argv[i] + 15 || *end || n <= 0 || n > 100) {
        fprintf(stderr, "bad option %s\n", argv[i]);
        return 1;
      }
      expect_count = (int)n;
    } else if (!strncmp(argv[i], "--expect-default=", 17)) expect_default = argv[i] + 17;
    else {
      fprintf(stderr, "unknown option %s\n", argv[i]);
      return 1;
    }
  }

  /* the variants: named, and a table for each that this CPU runs */
  while (pfdsp_variant_name(count + 1)) count++;
  printf("pfdsp: %d SIMD variant%s:", count, count == 1 ? "" : "s");
  for (int k = 1; k <= count; k++) printf(" %s", pfdsp_variant_name(k));
  printf("; this CPU runs %s\n", arch ? arch : "(null)");
  for (int k = 1; k <= count; k++) {
    const struct pfdsp_variant *v = pfdsp_variant_table(k);
    if (v && strcmp(v->name, pfdsp_variant_name(k)) != 0) {
      printf("variant %d is %s, its table says %s: FAILED\n", k, pfdsp_variant_name(k), v->name);
      failures++;
    }
    if (v && arch && !strcmp(v->name, arch)) def = v;
  }
  failures += pfdsp_test_check("pfdsp", "the variant of pfdsp_default_variant() is built in and runs", def != NULL);
  failures += pfdsp_test_check("pfdsp", "no variant 0, none past the last",
                               !pfdsp_variant_name(0) && !pfdsp_variant_table(0) &&
                                   !pfdsp_variant_name(count + 1) && !pfdsp_variant_table(count + 1));
  if (expect_count) {
    char what[64];
    snprintf(what, sizeof what, "variants built in: %d, as expected", expect_count);
    failures += pfdsp_test_check("pfdsp", what, count == expect_count);
  }
  if (expect_default) {
    char what[96];
    snprintf(what, sizeof what, "this CPU runs %s, as expected", expect_default);
    failures += pfdsp_test_check("pfdsp", what, arch && !strcmp(arch, expect_default));
  }

  for (int k = 1; k <= count; k++) {
    const struct pfdsp_variant *v = pfdsp_variant_table(k);
    if (!v) {
      printf("%-10s this CPU cannot run it: skipped\n", pfdsp_variant_name(k));
      continue;
    }
    r = pfdsp_test_mixer(v->mixer, v->name);
    if (r < 0) goto nomem;
    failures += r;
    r = pfdsp_test_carrier(v->carrier, v->name);
    if (r < 0) goto nomem;
    failures += r;
    if (!first) {
      first = v;
    } else {
      char what[96];
      snprintf(what, sizeof what, "carrier generators: the bits of %s", first->name);
      r = pfdsp_test_carrier_same(first->carrier, v->carrier, v->name, what);
      if (r < 0) goto nomem;
      failures += r;
    }
  }

  /* the public functions: those of the variant that this CPU runs */
  if (def) {
    char what[96];
    snprintf(what, sizeof what, "mixers: the bits of %s", def->name);
    r = pfdsp_test_mixer_same(def->mixer, pfdsp_test_mixer_public(), "public", what);
    if (r < 0) goto nomem;
    failures += r;
    snprintf(what, sizeof what, "carrier generators: the bits of %s", def->name);
    r = pfdsp_test_carrier_same(def->carrier, pfdsp_test_carrier_public(), "public", what);
    if (r < 0) goto nomem;
    failures += r;
  }

  r = pfdsp_test_cic(pfdsp_test_cic_public(), "pfdsp");
  if (r < 0) goto nomem;
  failures += r;

  printf("%s\n", failures ? "FAILED" : "all checks passed");
  return failures ? 1 : 0;

nomem:
  printf("out of memory\n");
  return 2;
}
