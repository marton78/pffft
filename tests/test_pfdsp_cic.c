/* tests/test_pfdsp_cic.c -- test_pfdsp's checks of pf_cic.h: digital
 * down-conversion, a mixer followed by a CIC decimator of order 3.
 *
 * The functions mix their input with a phase accumulator: 64 bits that
 * advance by rate * 2^64 (modulo 2^64) per input sample, of which the top 12 bits index
 * a table of 32767 * cos (truncated to int16), cos itself for the
 * imaginary part and cos at +pi/2 for the real one: the input is
 * multiplied by i * exp(i*theta), theta = 2*pi * (top 12 bits) / 4096.
 * Then three integrators and two combs: the CIC filter
 * ((1 - z^-R) / (1 - z^-1))^3 with decimation by R, scaled by
 * 1 / (32767 * 32767 * R^3).
 *
 * The reference mixes with the same phase convention, in double precision
 * with the exact cos and sin, and filters with the CIC's impulse response
 * h (the box of length R convolved with itself three times), as an FIR:
 *
 *   out[k] = sum_j h[j] * mixed[(k+1)*R - 3 - j]   (mixed[<0] = 0)
 *
 * The -3 is the delay of the integrators, which take each other's previous
 * value. The error left is that of the int16 table (at most about
 * sqrt(2)/32767 of the input's full scale, which the CIC's positive,
 * normalised weights do not increase) and of the final float conversion.
 *
 * Negative rates too (converting a negative float to uint64 directly would
 * be undefined). One call must give the same bits as two.
 *
 * The integrators are never reset and wrap around on a long stream, which
 * the combs undo: a constant input over WRAP_LEN samples, enough for every
 * integrator to wrap, must still give its constant output. Integrators of
 * int64 would overflow there, which is undefined: a build with
 * -fsanitize=undefined stops there. */
#include "pffft/pf_cic.h"

#include "test_pfdsp.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

struct pfdsp_test_cic_fns {
  void *(*cicddc_init)(int);
  void (*cicddc_free)(void *);
  void (*cicddc_s16_c)(void *, int16_t *, complexf *, int, float);
  void (*cicddc_cs16_c)(void *, int16_t *, complexf *, int, float);
  void (*cicddc_cu8_c)(void *, uint8_t *, complexf *, int, float);
};

const pfdsp_test_cic_fns *pfdsp_test_cic_public(void) {
  static pfdsp_test_cic_fns f; /* filled at run time, see test_pfdsp_mixer.c */
  f.cicddc_init = cicddc_init;
  f.cicddc_free = cicddc_free;
  f.cicddc_s16_c = cicddc_s16_c;
  f.cicddc_cs16_c = cicddc_cs16_c;
  f.cicddc_cu8_c = cicddc_cu8_c;
  return &f;
}

enum { C_S16, C_CS16, C_CU8, C_COUNT };

static const char *const names[C_COUNT] = {"cicddc_s16_c", "cicddc_cs16_c", "cicddc_cu8_c"};

/* The largest error |out - reference| over the rates, factors and inputs
 * below, in units of 32767 (the input's full scale for s16 and cs16): the
 * same in the 20 builds of test_pfdsp_mixer.c, as everything but the final
 * multiplication by the gain is integer arithmetic. Bounds about 4 times
 * that.
 *
 *   function        measured  bound
 *   cicddc_s16_c    2.85e-5   1.5e-4
 *   cicddc_cs16_c   3.20e-5   1.5e-4
 *   cicddc_cu8_c    3.71e-5   1.5e-4
 *
 * (the negative rates measured with Apple clang 21 on arm64 and x86-64
 * only; they raised s16's from 2.67e-5) */
static const double bounds[C_COUNT] = {1.5e-4, 1.5e-4, 1.5e-4};

static const float rates[] = {0.0f, 0.0137f, 0.1919f, 0.25f, 0.4567f, 0.4913f, 0.73f, -0.0137f, -0.4913f, -0.73f};
static const int factors[] = {2, 5, 16};
/* input samples per run: with int16 input, the second integrator grows by
 * less than 2^31 * IN_LEN^2 / 2, the sum of R of it by R times that: far
 * below 2^63 */
#define IN_LEN 4096

/* input samples of the wrap-around check: at full scale (2^30 after the
 * mixer) the second integrator passes 2^64 after about 2^17 samples */
#define WRAP_LEN (1 << 20)
#define WRAP_FACTOR 16
#define WRAP_BOUND 1e-6

#define PI_D 3.14159265358979323846

/* Runs function c on the IN_LEN samples of in (int16_t or uint8_t, complex
 * but for s16) in one call or in two, into out[IN_LEN / factor]. Returns
 * 0, or -1 if init could not allocate. */
static int run(const pfdsp_test_cic_fns *f, int c, const void *in, complexf *out, int factor, float rate,
               int two_calls) {
  void *state = f->cicddc_init(factor);
  int outsize = IN_LEN / factor;
  int first = two_calls ? outsize / 2 : outsize;
  int per_out = (c == C_S16 ? 1 : 2) * factor; /* input elements per output sample */
  if (!state) return -1;
  for (int done = 0, part = first; done < outsize; done += part, part = outsize - done) {
    if (c == C_CU8)
      f->cicddc_cu8_c(state, (uint8_t *)in + (size_t)done * per_out, out + done, part, rate);
    else if (c == C_CS16)
      f->cicddc_cs16_c(state, (int16_t *)in + (size_t)done * per_out, out + done, part, rate);
    else
      f->cicddc_s16_c(state, (int16_t *)in + (size_t)done * per_out, out + done, part, rate);
  }
  f->cicddc_free(state);
  return 0;
}

/* The reference of function c, see above, into ref[2 * (IN_LEN / factor)],
 * in units of the full scale (32767). mixed[] holds IN_LEN complex values. */
static void reference(int c, const void *in, double *ref, double *mixed, int factor, float rate) {
  /* the phase increment as the functions compute it: |rate| * 2^64 (exact
   * in float), truncated, negated modulo 2^64 for a negative rate */
  const float two_64 = (float)(1ULL << 63) * 2;
  uint64_t freq = rate >= 0 ? (uint64_t)(rate * two_64) : (uint64_t)0 - (uint64_t)(-rate * two_64);
  uint64_t phase = 0;
  int outsize = IN_LEN / factor, hlen = 3 * factor - 2;
  double h[3 * 64];
  /* h: the box of length R, three times */
  for (int j = 0; j < hlen; j++) h[j] = 0.0;
  for (int a = 0; a < factor; a++)
    for (int b = 0; b < factor; b++)
      for (int d = 0; d < factor; d++) h[a + b + d] += 1.0;
  for (int k = 0; k < IN_LEN; k++) {
    double theta = 2.0 * PI_D * (double)(phase >> 52) / 4096.0;
    double xi, xq, ci = -sin(theta), cq = cos(theta); /* i * exp(i*theta) */
    if (c == C_S16) {
      xi = ((const int16_t *)in)[k];
      xq = 0.0;
    } else if (c == C_CS16) {
      xi = ((const int16_t *)in)[2 * k];
      xq = ((const int16_t *)in)[2 * k + 1];
    } else { /* cu8: x * 256 - 32614 ("subtract 127.4") */
      xi = ((const uint8_t *)in)[2 * k] * 256.0 - 32614.0;
      xq = ((const uint8_t *)in)[2 * k + 1] * 256.0 - 32614.0;
    }
    mixed[2 * k] = xi * ci - xq * cq;
    mixed[2 * k + 1] = xi * cq + xq * ci;
    phase += freq;
  }
  for (int k = 0; k < outsize; k++) {
    double si = 0.0, sq = 0.0;
    for (int j = 0; j < hlen; j++) {
      int m = (k + 1) * factor - 3 - j;
      if (m < 0) break;
      si += h[j] * mixed[2 * m];
      sq += h[j] * mixed[2 * m + 1];
    }
    ref[2 * k] = si / ((double)factor * factor * factor * 32767.0);
    ref[2 * k + 1] = sq / ((double)factor * factor * factor * 32767.0);
  }
}

/* Function c on WRAP_LEN samples of a constant full-scale input at rate 0,
 * in calls of IN_LEN samples: the mixer multiplies by i (cos at 0 is 32767,
 * at pi/2 0), so from the third output on, when the CIC's impulse response
 * is all inside the input, the output is i * x / 32767 for the input x.
 * Returns the largest error, or -1 if init could not allocate. */
static double wrap_error(const pfdsp_test_cic_fns *f, int c, complexf *out) {
  static int16_t s16[2 * IN_LEN];
  static uint8_t u8[2 * IN_LEN];
  void *state = f->cicddc_init(WRAP_FACTOR);
  const int outsize = IN_LEN / WRAP_FACTOR;
  double xi, xq, err = 0.0;
  if (!state) return -1.0;
  /* s16: real samples; cs16 and cu8: (real, imaginary) pairs */
  for (int k = 0; k < 2 * IN_LEN; k++) {
    s16[k] = (int16_t)((k & 1) && c == C_CS16 ? -32767 : 32767);
    u8[k] = (uint8_t)((k & 1) ? 0 : 255);
  }
  if (c == C_S16) {
    xi = 32767.0;
    xq = 0.0;
  } else if (c == C_CS16) {
    xi = 32767.0;
    xq = -32767.0;
  } else {
    xi = 255 * 256.0 - 32614.0;
    xq = -32614.0;
  }
  for (int call = 0; call < WRAP_LEN / IN_LEN; call++) {
    if (c == C_CU8)
      f->cicddc_cu8_c(state, u8, out, outsize, 0.0f);
    else if (c == C_CS16)
      f->cicddc_cs16_c(state, s16, out, outsize, 0.0f);
    else
      f->cicddc_s16_c(state, s16, out, outsize, 0.0f);
    for (int k = call ? 0 : 2; k < outsize; k++) {
      double di = (double)out[k].i + xq / 32767.0, dq = (double)out[k].q - xi / 32767.0;
      err = pfdsp_test_max(err, sqrt(di * di + dq * dq));
    }
  }
  f->cicddc_free(state);
  return err;
}

int pfdsp_test_cic(const pfdsp_test_cic_fns *f, const char *variant) {
  int16_t *s16 = (int16_t *)malloc(2 * IN_LEN * sizeof(int16_t));
  uint8_t *u8 = (uint8_t *)malloc(2 * IN_LEN);
  complexf *out = (complexf *)malloc(IN_LEN * sizeof(complexf));
  complexf *out2 = (complexf *)malloc(IN_LEN * sizeof(complexf));
  double *ref = (double *)malloc(2 * IN_LEN * sizeof(double));
  double *mixed = (double *)malloc(2 * IN_LEN * sizeof(double));
  double err[C_COUNT] = {0.0, 0.0, 0.0};
  int split_ok[C_COUNT] = {1, 1, 1};
  int failures = 0, nomem = 0;
  uint32_t seed = 3;

  if (!s16 || !u8 || !out || !out2 || !ref || !mixed) {
    nomem = 1;
    goto done;
  }
  for (int k = 0; k < 2 * IN_LEN; k++) {
    s16[k] = (int16_t)(pfdsp_test_rand(&seed) % 65535u) - 32767; /* -32767..32767 */
    u8[k] = (uint8_t)(pfdsp_test_rand(&seed) & 255u);
  }
  for (int c = 0; c < C_COUNT; c++) {
    const void *in = (c == C_CU8) ? (const void *)u8 : (const void *)s16;
    for (int fi = 0; fi < (int)(sizeof factors / sizeof factors[0]); fi++) {
      for (int ri = 0; ri < (int)(sizeof rates / sizeof rates[0]); ri++) {
        int factor = factors[fi], outsize = IN_LEN / factor;
        if (run(f, c, in, out, factor, rates[ri], 0) || run(f, c, in, out2, factor, rates[ri], 1)) {
          nomem = 1;
          goto done;
        }
        if (memcmp(out, out2, (size_t)outsize * sizeof(complexf)) != 0) split_ok[c] = 0;
        reference(c, in, ref, mixed, factor, rates[ri]);
        for (int k = 0; k < outsize; k++) {
          double di = (double)out[k].i - ref[2 * k], dq = (double)out[k].q - ref[2 * k + 1];
          err[c] = pfdsp_test_max(err[c], sqrt(di * di + dq * dq));
        }
      }
    }
  }
  for (int c = 0; c < C_COUNT; c++) failures += pfdsp_test_error(variant, names[c], err[c], bounds[c]);
  for (int c = 0; c < C_COUNT; c++) {
    char what[64];
    double e = wrap_error(f, c, out);
    if (e < 0) {
      nomem = 1;
      goto done;
    }
    snprintf(what, sizeof what, "%s, wrapping around", names[c]);
    failures += pfdsp_test_error(variant, what, e, WRAP_BOUND);
  }
  for (int c = 0; c < C_COUNT; c++) {
    char what[64];
    snprintf(what, sizeof what, "%s: two calls == one", names[c]);
    failures += pfdsp_test_check(variant, what, split_ok[c]);
  }

done:
  free(s16);
  free(u8);
  free(out);
  free(out2);
  free(ref);
  free(mixed);
  return nomem ? -1 : failures;
}
