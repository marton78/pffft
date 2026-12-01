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
 * function, measured on the builds that CI makes, with a margin. Prints
 * every function's largest error and its bound, and every bit-for-bit
 * check; exits 1 if a check fails, 2 if memory runs out. */
#include "test_pfdsp.h"

#include <stdio.h>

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
  printf("%-8s %-44s max error %9.3e  bound %7.1e  %s\n", variant, fn, max_err, bound, fail ? "FAILED" : "ok");
  return fail;
}

int pfdsp_test_check(const char *variant, const char *what, int ok) {
  printf("%-8s %-66s %s\n", variant, what, ok ? "ok" : "FAILED");
  return !ok;
}

/* Runs every group on the tables of one variant; returns the number of
 * failed checks, or -1 if memory ran out. */
static int test_variant(const char *variant, const pfdsp_test_mixer_fns *mixer,
                        const pfdsp_test_carrier_fns *carrier, const pfdsp_test_cic_fns *cic) {
  int r[3];
  r[0] = pfdsp_test_mixer(mixer, variant);
  r[1] = pfdsp_test_carrier(carrier, variant);
  r[2] = pfdsp_test_cic(cic, variant);
  if (r[0] < 0 || r[1] < 0 || r[2] < 0) return -1;
  return r[0] + r[1] + r[2];
}

int main(void) {
  int failures = test_variant("pfdsp", pfdsp_test_mixer_public(), pfdsp_test_carrier_public(),
                              pfdsp_test_cic_public());
  if (failures < 0) {
    printf("out of memory\n");
    return 2;
  }
  printf("%s\n", failures ? "FAILED" : "all checks passed");
  return failures ? 1 : 0;
}
