/* tests/test_pfdsp_mixer.c -- test_pfdsp's checks of pf_mixer.h: the
 * complex mixers (frequency shifters) and the recursive oscillators.
 *
 * Every mixer multiplies its input x[n] by exp(i*phase(n)); the reference
 * does that in double precision. phase(n) is each function's own:
 *
 *   p0 + n*w            shift_math_cc, shift_unroll_*, shift_limited_unroll_*
 *                       (p0 = 0: no starting phase), the _sse_ ones (A, B, C)
 *   p0 + (n+1)*w        shift_addfast_*: one sample ahead
 *   p0 + n*w/2          shift_recursive_osc_*, gen_recursive_osc_c (which
 *                       outputs exp(i*phase(n)) itself)
 *
 * with w = 2*rate*PI, the phase increment that the functions compute in
 * single precision with a single-precision PI (taken exactly as they do,
 * so that the reference does not count the rounding of PI against them).
 *
 * The state is carried from call to call: each function runs on n samples
 * in one call, and in two calls of about n/2, both against the same
 * reference over n. Where the second call continues the same arithmetic
 * (shift_math_cc returns its own running phase; the limited unroll loops
 * renormalise every 128 samples, so a split there changes nothing; the
 * oscillators never renormalise), the two must also agree bit for bit
 * (but see below). So must the three _sse_ loops, which differ only in the
 * layout of their tables, and the in-place and out-of-place versions of
 * shift_unroll and of the recursive oscillator. Those of shift_addfast and
 * of shift_limited_unroll are checked against the reference only: their
 * loops are written differently, and clang with -ffp-contract=fast fuses
 * them differently, so the source does not promise the same bits. The
 * addfast and unroll pairs compute the phase they return for the next call
 * with the same expression, outside the loop: that must be the same.
 *
 * The limited unroll and _sse_ loops renormalise their phasor every 128
 * samples. Without that they would barely drift at these lengths, so they
 * also start once from a phasor of modulus 1.01: from sample 128 on they
 * must be back on the reference, within their bound. The modulus of their
 * phasor (their output for an input of 1) has a much tighter bound of its
 * own, which the drift of the phase does not enter.
 *
 * The recursive oscillators also change their rate in the middle
 * (..._update_rate): the phase goes on from where it was, at the new rate.
 * The bounds below were measured.
 *
 * shift_table_cc is not checked against the reference: it always takes
 * entry 0 of its table (GitHub issue #148). It only has to give the same
 * finite results twice.
 *
 * Length rules (from the loops): the addfast loops do n/4 blocks of 4 and
 * the recursive oscillators n/8 blocks of 8, ignoring the rest; the _sse_
 * loops count down by 4 to exactly 0 and hang otherwise, and
 * shift_limited_unroll_inp_c counts down by 128 likewise. The _sse_
 * functions are assert(0) stubs where have_sse_shift_mixer_impl() is 0. */

/* The header declares have_sse_shift_mixer_impl() without a prototype, as
 * C++ code does; recent clang warns about that in C under -pedantic. */
#if defined(__clang__)
#  pragma clang diagnostic push
#  pragma clang diagnostic ignored "-Wstrict-prototypes"
#endif
#include "pffft/pf_mixer.h"
#if defined(__clang__)
#  pragma clang diagnostic pop
#endif

#include "test_pfdsp.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define PI_F ((float)3.14159265358979323846)
#define PI_D 3.14159265358979323846

struct pfdsp_test_mixer_fns {
  int (*have_sse_shift_mixer_impl)(void);
  float (*shift_math_cc)(const complexf *, complexf *, int, float, float);
  shift_table_data_t (*shift_table_init)(int);
  void (*shift_table_deinit)(shift_table_data_t);
  float (*shift_table_cc)(complexf *, complexf *, int, float, shift_table_data_t, float);
  shift_addfast_data_t (*shift_addfast_init)(float);
  float (*shift_addfast_cc)(complexf *, complexf *, int, shift_addfast_data_t *, float);
  float (*shift_addfast_inp_c)(complexf *, int, shift_addfast_data_t *, float);
  shift_unroll_data_t (*shift_unroll_init)(float, int);
  void (*shift_unroll_deinit)(shift_unroll_data_t *);
  float (*shift_unroll_cc)(complexf *, complexf *, int, shift_unroll_data_t *, float);
  float (*shift_unroll_inp_c)(complexf *, int, shift_unroll_data_t *, float);
  shift_limited_unroll_data_t (*shift_limited_unroll_init)(float);
  void (*shift_limited_unroll_cc)(const complexf *, complexf *, int, shift_limited_unroll_data_t *);
  void (*shift_limited_unroll_inp_c)(complexf *, int, shift_limited_unroll_data_t *);
  shift_limited_unroll_A_sse_data_t (*shift_limited_unroll_A_sse_init)(float, float);
  void (*shift_limited_unroll_A_sse_inp_c)(complexf *, int, shift_limited_unroll_A_sse_data_t *);
  shift_limited_unroll_B_sse_data_t (*shift_limited_unroll_B_sse_init)(float, float);
  void (*shift_limited_unroll_B_sse_inp_c)(complexf *, int, shift_limited_unroll_B_sse_data_t *);
  shift_limited_unroll_C_sse_data_t (*shift_limited_unroll_C_sse_init)(float, float);
  void (*shift_limited_unroll_C_sse_inp_c)(complexf *, int, shift_limited_unroll_C_sse_data_t *);
  void (*shift_recursive_osc_init)(float, float, shift_recursive_osc_conf_t *, shift_recursive_osc_t *);
  void (*shift_recursive_osc_update_rate)(float, shift_recursive_osc_conf_t *, shift_recursive_osc_t *);
  void (*shift_recursive_osc_cc)(const complexf *, complexf *, int, const shift_recursive_osc_conf_t *,
                                 shift_recursive_osc_t *);
  void (*shift_recursive_osc_inp_c)(complexf *, int, const shift_recursive_osc_conf_t *, shift_recursive_osc_t *);
  void (*gen_recursive_osc_c)(complexf *, int, const shift_recursive_osc_conf_t *, shift_recursive_osc_t *);
  void (*shift_recursive_osc_sse_init)(float, float, shift_recursive_osc_sse_conf_t *, shift_recursive_osc_sse_t *);
  void (*shift_recursive_osc_sse_update_rate)(float, shift_recursive_osc_sse_conf_t *, shift_recursive_osc_sse_t *);
  void (*shift_recursive_osc_sse_inp_c)(complexf *, int, const shift_recursive_osc_sse_conf_t *,
                                        shift_recursive_osc_sse_t *);
};

const pfdsp_test_mixer_fns *pfdsp_test_mixer_public(void) {
  /* filled at run time: the address of a function imported from a DLL is
   * no constant */
  static pfdsp_test_mixer_fns f;
  f.have_sse_shift_mixer_impl = have_sse_shift_mixer_impl;
  f.shift_math_cc = shift_math_cc;
  f.shift_table_init = shift_table_init;
  f.shift_table_deinit = shift_table_deinit;
  f.shift_table_cc = shift_table_cc;
  f.shift_addfast_init = shift_addfast_init;
  f.shift_addfast_cc = shift_addfast_cc;
  f.shift_addfast_inp_c = shift_addfast_inp_c;
  f.shift_unroll_init = shift_unroll_init;
  f.shift_unroll_deinit = shift_unroll_deinit;
  f.shift_unroll_cc = shift_unroll_cc;
  f.shift_unroll_inp_c = shift_unroll_inp_c;
  f.shift_limited_unroll_init = shift_limited_unroll_init;
  f.shift_limited_unroll_cc = shift_limited_unroll_cc;
  f.shift_limited_unroll_inp_c = shift_limited_unroll_inp_c;
  f.shift_limited_unroll_A_sse_init = shift_limited_unroll_A_sse_init;
  f.shift_limited_unroll_A_sse_inp_c = shift_limited_unroll_A_sse_inp_c;
  f.shift_limited_unroll_B_sse_init = shift_limited_unroll_B_sse_init;
  f.shift_limited_unroll_B_sse_inp_c = shift_limited_unroll_B_sse_inp_c;
  f.shift_limited_unroll_C_sse_init = shift_limited_unroll_C_sse_init;
  f.shift_limited_unroll_C_sse_inp_c = shift_limited_unroll_C_sse_inp_c;
  f.shift_recursive_osc_init = shift_recursive_osc_init;
  f.shift_recursive_osc_update_rate = shift_recursive_osc_update_rate;
  f.shift_recursive_osc_cc = shift_recursive_osc_cc;
  f.shift_recursive_osc_inp_c = shift_recursive_osc_inp_c;
  f.gen_recursive_osc_c = gen_recursive_osc_c;
  f.shift_recursive_osc_sse_init = shift_recursive_osc_sse_init;
  f.shift_recursive_osc_sse_update_rate = shift_recursive_osc_sse_update_rate;
  f.shift_recursive_osc_sse_inp_c = shift_recursive_osc_sse_inp_c;
  return &f;
}

/* The checked functions. */
enum {
  M_MATH,
  M_ADDFAST,
  M_ADDFAST_INP,
  M_UNROLL,
  M_UNROLL_INP,
  M_LIMITED,
  M_LIMITED_INP,
  M_SSE_A,
  M_SSE_B,
  M_SSE_C,
  M_REC,
  M_REC_INP,
  M_GEN,
  M_REC_SSE,
  M_COUNT
};

enum { PHASE_N, PHASE_N_AHEAD, PHASE_N_HALF }; /* phase(n), see above */

typedef struct mixer_info {
  const char *name;
  int multiple;  /* of the length */
  int sse;       /* only where have_sse_shift_mixer_impl() */
  int has_phase; /* takes a starting phase */
  int phase;     /* PHASE_* */
  int split_bits; /* two calls give one's bits if the first ends at a multiple of this (0: no) */
  int renorm;    /* renormalises its phasor every PF_SHIFT_LIMITED_UNROLL_SIZE samples */
  double bound;  /* of the largest error, see below */
  double bound_two_calls; /* of two calls, if they have one of their own */
} mixer_info;

/* Bounds: about 4 times the largest error |out - reference| measured, over
 * all rates, starting phases and lengths below (the input of modulus <= 1).
 * Measured in 26 builds (Release unless -O0 is named), whose results fall
 * into two groups:
 *
 *   fused:   multiplies and adds fused, by the code (_mm_fmadd_ps) or by
 *            the compiler: arm64 with NEON (Apple clang 21, clang 21,
 *            gcc 15) and without (PFFFT_USE_SIMD=OFF: Apple clang, gcc
 *            15), x86-64-v3 (gcc 13, gcc 15, clang 21; Apple clang with
 *            TARGET_CXX_ARCH=haswell under Rosetta), clang with
 *            -ffp-contract=fast (Apple clang 21 and clang 21 on arm64,
 *            clang 21 at x86-64-v3), Cortex-M55 (gcc arm-none-eabi 14.2
 *            and 15.3, scalar), RISC-V under qemu (gcc 15 RVA23; gcc 14
 *            rv64gc; gcc 13 and 14 rv64gcv)
 *   unfused: x86-64 baseline, SSE (gcc 15, clang 21, Apple clang under
 *            Rosetta), WebAssembly (Emscripten, scalar), arm64 gcc 15
 *            with -ffp-contract=off, gcc 15 at -O0 (arm64, x86-64,
 *            x86-64-v3)
 *
 *   function                            fused     unfused   bound
 *   shift_math_cc                       3.40e-4   3.40e-4   1.5e-3
 *   shift_addfast_cc, _inp_c            2.99e-5   2.97e-5   1.5e-4
 *     two calls                         1.59e-2   1.59e-2   8e-2
 *   shift_unroll_cc, _inp_c             3.40e-4   3.40e-4   1.5e-3
 *     two calls                         1.60e-2   1.60e-2   8e-2
 *   shift_limited_unroll_cc, _inp_c     3.41e-4   3.42e-4   1.5e-3
 *     from 1.01                         3.41e-4   3.42e-4   1.5e-3
 *     modulus                           1.58e-7   1.55e-7   1e-6
 *   shift_limited_unroll_{A,B,C}_sse    3.42e-4   3.42e-4   1.5e-3
 *     from 1.01                         3.42e-4   3.42e-4   1.5e-3
 *     modulus                           1.85e-7   1.85e-7   1e-6
 *   shift_recursive_osc_cc, _inp_c      1.94e-4   1.95e-4   8e-4
 *   gen_recursive_osc_c                 2.01e-4   2.02e-4   1e-3
 *   shift_recursive_osc_sse_inp_c       2.10e-4   2.59e-4   1.5e-3
 *   shift_recursive_osc_update_rate     9.47e-5   9.47e-5   4e-4
 *   shift_recursive_osc_sse_update_rate 1.09e-4   1.69e-4   8e-4
 *
 * Most of the error is the phase in single precision: accumulated sample
 * by sample (shift_math_cc, the tables of the unroll loops) or the
 * increment of a block (the recursive oscillators); it grows with n. The
 * addfast and unroll loops have a bound of their own for two calls: they
 * return the phase for the next call as p0 + n*w in single precision,
 * brought into [-pi, pi] by subtracting 2*PI one at a time, which is off
 * by up to 0.016 after 2048 samples near rate 0.5, whatever the build.
 *
 * "from 1.01" is the error from sample 128 on of a run whose phasor starts
 * with modulus 1.01 (see above): the first renormalisation brings back the
 * state of the plain run, so it has the plain run's bound. "modulus" is
 * max | |phasor| - 1 |, the output for an input of 1: the phase, and so its
 * drift, does not enter, and the renormalisation keeps it to a few units in
 * the last place. A gain or start magnitude off by 1e-4 stays far within
 * the bound of the error, which the drift at sample 4095 sets, but not
 * within this one.
 *
 * Two calls must give the bits of one where split_bits says so, which it
 * does not for shift_recursive_osc_cc and _inp_c: built by gcc for
 * Cortex-M55, two calls of them differ from one in the last bits from the
 * first sample of the second call on (within the bound). That is gcc's
 * Helium code with fused multiply-adds: neither -ffp-contract=off nor
 * -fno-tree-vectorize shows it. */
static const mixer_info mixers[M_COUNT] = {
    {"shift_math_cc", 1, 0, 1, PHASE_N, 1, 0, 1.5e-3, 0},
    {"shift_addfast_cc", 4, 0, 1, PHASE_N_AHEAD, 0, 0, 1.5e-4, 8e-2},
    {"shift_addfast_inp_c", 4, 0, 1, PHASE_N_AHEAD, 0, 0, 1.5e-4, 8e-2},
    {"shift_unroll_cc", 1, 0, 1, PHASE_N, 0, 0, 1.5e-3, 8e-2},
    {"shift_unroll_inp_c", 1, 0, 1, PHASE_N, 0, 0, 1.5e-3, 8e-2},
    {"shift_limited_unroll_cc", 4, 0, 0, PHASE_N, 128, 1, 1.5e-3, 0},
    {"shift_limited_unroll_inp_c", 128, 0, 0, PHASE_N, 128, 1, 1.5e-3, 0},
    {"shift_limited_unroll_A_sse_inp_c", 4, 1, 1, PHASE_N, 128, 1, 1.5e-3, 0},
    {"shift_limited_unroll_B_sse_inp_c", 4, 1, 1, PHASE_N, 128, 1, 1.5e-3, 0},
    {"shift_limited_unroll_C_sse_inp_c", 4, 1, 1, PHASE_N, 128, 1, 1.5e-3, 0},
    {"shift_recursive_osc_cc", 8, 0, 1, PHASE_N_HALF, 0, 0, 8e-4, 0},
    {"shift_recursive_osc_inp_c", 8, 0, 1, PHASE_N_HALF, 0, 0, 8e-4, 0},
    {"gen_recursive_osc_c", 8, 0, 1, PHASE_N_HALF, 1, 0, 1e-3, 0},
    {"shift_recursive_osc_sse_inp_c", 4, 1, 1, PHASE_N_HALF, 1, 0, 1.5e-3, 0},
};

/* The modulus of the phasor of the loops that renormalise, see above. */
#define RENORM_MODULUS_BOUND 1e-6

/* A change of rate in the middle (shift_recursive_osc_update_rate and its
 * _sse_ twin), measured as above. */
#define REC_RATE_CHANGE_BOUND 4e-4
#define REC_SSE_RATE_CHANGE_BOUND 8e-4

/* Rates in cycles per sample. The recursive oscillators step 8 (_sse_: 4)
 * samples at once by tan(half that step): rates near odd multiples of 1/8
 * (_sse_: 1/4) make that step about pi, where tan has a pole and the
 * result depends on the last bit of the C library's tanf; there are none
 * such here. */
static const float rates[] = {0.0137f, -0.0731f, 0.1919f, -0.3333f, 0.4567f, -0.4913f};
static const float start_phases[] = {0.0f, 1.1f, -2.7f};
static const int lengths[] = {4096, 1000};
#define MAX_LEN 4096

#define COUNT(a) ((int)(sizeof(a) / sizeof((a)[0])))

/* The phase increment w as the functions compute it. */
static double increment(float rate) {
  float twice = 2.0f * rate;
  float w = twice * PI_F;
  return (double)w;
}

/* ref[k] = x[k] * exp(i*(p0 + (first + k)*w)), k < n; x NULL: x[k] = 1 */
static void reference(const complexf *x, double *ref, int n, double p0, double w, int first) {
  for (int k = 0; k < n; k++) {
    double a = p0 + (double)(first + k) * w;
    double c = cos(a), s = sin(a);
    double xi = x ? (double)x[k].i : 1.0, xq = x ? (double)x[k].q : 0.0;
    ref[2 * k] = xi * c - xq * s;
    ref[2 * k + 1] = xi * s + xq * c;
  }
}

static double max_error(const complexf *out, const double *ref, int n) {
  double m = 0.0;
  for (int k = 0; k < n; k++) {
    double di = (double)out[k].i - ref[2 * k], dq = (double)out[k].q - ref[2 * k + 1];
    m = pfdsp_test_max(m, sqrt(di * di + dq * dq));
  }
  return m;
}

/* max | |out[k]| - 1 |, k < n */
static double max_modulus_error(const complexf *out, int n) {
  double m = 0.0;
  for (int k = 0; k < n; k++) {
    double i = out[k].i, q = out[k].q;
    m = pfdsp_test_max(m, fabs(sqrt(i * i + q * q) - 1.0));
  }
  return m;
}

static int same_bits(const complexf *a, const complexf *b, int n) {
  return memcmp(a, b, (size_t)n * sizeof(complexf)) == 0;
}

static void scale_phasors(float *i, float *q, float scale) {
  for (int k = 0; k < PF_SHIFT_LIMITED_SIMD_SZ; k++) {
    i[k] *= scale;
    q[k] *= scale;
  }
}

/* Runs function id on in[0..n) into out[0..n): in one call if split is 0 or
 * n, else in two, the first of split samples. In-place functions work on
 * out, a copy of in. The functions that return a phase store in *ret the
 * one the first call returned (ret may be NULL). Those that renormalise
 * (mixer_info.renorm) start from their phasor times scale. Returns 0, or -1
 * if the function's init could not allocate. */
static int run(const pfdsp_test_mixer_fns *f, int id, float rate, float phase, complexf *in, complexf *out,
               int n, int split, float scale, float *ret) {
  int s = (split > 0 && split < n) ? split : n;
  int rest = n - s;
  float p = 0.0f;
  if (id != M_MATH && id != M_ADDFAST && id != M_UNROLL && id != M_LIMITED && id != M_REC)
    memcpy(out, in, (size_t)n * sizeof(complexf));
  switch (id) {
  case M_MATH:
    p = f->shift_math_cc(in, out, s, rate, phase);
    if (rest) f->shift_math_cc(in + s, out + s, rest, rate, p);
    break;
  case M_ADDFAST:
  case M_ADDFAST_INP: {
    shift_addfast_data_t d = f->shift_addfast_init(rate);
    if (id == M_ADDFAST) {
      p = f->shift_addfast_cc(in, out, s, &d, phase);
      if (rest) f->shift_addfast_cc(in + s, out + s, rest, &d, p);
    } else {
      p = f->shift_addfast_inp_c(out, s, &d, phase);
      if (rest) f->shift_addfast_inp_c(out + s, rest, &d, p);
    }
    break;
  }
  case M_UNROLL:
  case M_UNROLL_INP: {
    shift_unroll_data_t d = f->shift_unroll_init(rate, n);
    if (!d.dsin || !d.dcos) {
      f->shift_unroll_deinit(&d);
      return -1;
    }
    if (id == M_UNROLL) {
      p = f->shift_unroll_cc(in, out, s, &d, phase);
      if (rest) f->shift_unroll_cc(in + s, out + s, rest, &d, p);
    } else {
      p = f->shift_unroll_inp_c(out, s, &d, phase);
      if (rest) f->shift_unroll_inp_c(out + s, rest, &d, p);
    }
    f->shift_unroll_deinit(&d);
    break;
  }
  case M_LIMITED:
  case M_LIMITED_INP: {
    shift_limited_unroll_data_t d = f->shift_limited_unroll_init(rate);
    d.complex_phase.i *= scale;
    d.complex_phase.q *= scale;
    if (id == M_LIMITED) {
      f->shift_limited_unroll_cc(in, out, s, &d);
      if (rest) f->shift_limited_unroll_cc(in + s, out + s, rest, &d);
    } else {
      f->shift_limited_unroll_inp_c(out, s, &d);
      if (rest) f->shift_limited_unroll_inp_c(out + s, rest, &d);
    }
    break;
  }
  case M_SSE_A: {
    shift_limited_unroll_A_sse_data_t d = f->shift_limited_unroll_A_sse_init(rate, phase);
    scale_phasors(d.phase_state_i, d.phase_state_q, scale);
    f->shift_limited_unroll_A_sse_inp_c(out, s, &d);
    if (rest) f->shift_limited_unroll_A_sse_inp_c(out + s, rest, &d);
    break;
  }
  case M_SSE_B: {
    shift_limited_unroll_B_sse_data_t d = f->shift_limited_unroll_B_sse_init(rate, phase);
    scale_phasors(d.phase_state_i, d.phase_state_q, scale);
    f->shift_limited_unroll_B_sse_inp_c(out, s, &d);
    if (rest) f->shift_limited_unroll_B_sse_inp_c(out + s, rest, &d);
    break;
  }
  case M_SSE_C: {
    shift_limited_unroll_C_sse_data_t d = f->shift_limited_unroll_C_sse_init(rate, phase);
    scale_phasors(d.phase_state_i, d.phase_state_q, scale);
    f->shift_limited_unroll_C_sse_inp_c(out, s, &d);
    if (rest) f->shift_limited_unroll_C_sse_inp_c(out + s, rest, &d);
    break;
  }
  case M_REC:
  case M_REC_INP:
  case M_GEN: {
    shift_recursive_osc_conf_t conf;
    shift_recursive_osc_t st;
    f->shift_recursive_osc_init(rate, phase, &conf, &st);
    if (id == M_REC) {
      f->shift_recursive_osc_cc(in, out, s, &conf, &st);
      if (rest) f->shift_recursive_osc_cc(in + s, out + s, rest, &conf, &st);
    } else if (id == M_REC_INP) {
      f->shift_recursive_osc_inp_c(out, s, &conf, &st);
      if (rest) f->shift_recursive_osc_inp_c(out + s, rest, &conf, &st);
    } else {
      f->gen_recursive_osc_c(out, s, &conf, &st);
      if (rest) f->gen_recursive_osc_c(out + s, rest, &conf, &st);
    }
    break;
  }
  case M_REC_SSE: {
    shift_recursive_osc_sse_conf_t conf;
    shift_recursive_osc_sse_t st;
    f->shift_recursive_osc_sse_init(rate, phase, &conf, &st);
    f->shift_recursive_osc_sse_inp_c(out, s, &conf, &st);
    if (rest) f->shift_recursive_osc_sse_inp_c(out + s, rest, &conf, &st);
    break;
  }
  }
  if (ret) *ret = p;
  return 0;
}

/* The recursive oscillators (sse: the _sse_ one) on in[0..n), at rate1 up
 * to sample s and at rate2 from there (..._update_rate); returns the
 * largest error. */
static double rate_change(const pfdsp_test_mixer_fns *f, int sse, float rate1, float rate2, float phase,
                          const complexf *in, complexf *out, double *ref, int n, int s) {
  double w1 = increment(rate1) / 2, w2 = increment(rate2) / 2;
  memcpy(out, in, (size_t)n * sizeof(complexf));
  if (sse) {
    shift_recursive_osc_sse_conf_t conf;
    shift_recursive_osc_sse_t st;
    f->shift_recursive_osc_sse_init(rate1, phase, &conf, &st);
    f->shift_recursive_osc_sse_inp_c(out, s, &conf, &st);
    f->shift_recursive_osc_sse_update_rate(rate2, &conf, &st);
    f->shift_recursive_osc_sse_inp_c(out + s, n - s, &conf, &st);
  } else {
    shift_recursive_osc_conf_t conf;
    shift_recursive_osc_t st;
    f->shift_recursive_osc_init(rate1, phase, &conf, &st);
    f->shift_recursive_osc_inp_c(out, s, &conf, &st);
    f->shift_recursive_osc_update_rate(rate2, &conf, &st);
    f->shift_recursive_osc_inp_c(out + s, n - s, &conf, &st);
  }
  reference(in, ref, s, phase, w1, 0);
  reference(in + s, ref + 2 * s, n - s, phase + s * w1, w2, 0);
  return max_error(out, ref, n);
}

int pfdsp_test_mixer(const pfdsp_test_mixer_fns *f, const char *variant) {
  const int have_sse = f->have_sse_shift_mixer_impl();
  complexf *in = (complexf *)malloc(MAX_LEN * sizeof(complexf));
  complexf *ones = (complexf *)malloc(MAX_LEN * sizeof(complexf));
  complexf *tmp = (complexf *)malloc(MAX_LEN * sizeof(complexf));
  complexf *tmp2 = (complexf *)malloc(MAX_LEN * sizeof(complexf));
  complexf *out = (complexf *)malloc((size_t)M_COUNT * MAX_LEN * sizeof(complexf));
  double *ref = (double *)malloc(2 * MAX_LEN * sizeof(double));
  double err[M_COUNT], err2[M_COUNT], err_renorm[M_COUNT], err_modulus[M_COUNT], rec_change = 0.0, rec_sse_change = 0.0;
  float ret[M_COUNT];
  int split_ok[M_COUNT], pairs_ok[4] = {1, 1, 1, 1}, ret_ok[2] = {1, 1}, gen_ok = 1, table_ok = 1;
  int failures = 0, nomem = 0;
  uint32_t seed = 1;
  shift_table_data_t table;

  if (!in || !ones || !tmp || !tmp2 || !out || !ref) {
    nomem = 1;
    goto done;
  }
  for (int k = 0; k < MAX_LEN; k++) {
    /* modulus at most 1 */
    in[k].i = (float)(pfdsp_test_uniform(&seed) * 0.7071);
    in[k].q = (float)(pfdsp_test_uniform(&seed) * 0.7071);
    ones[k].i = 1.0f;
    ones[k].q = 0.0f;
  }
  for (int id = 0; id < M_COUNT; id++) {
    err[id] = err2[id] = err_renorm[id] = err_modulus[id] = 0.0;
    ret[id] = 0.0f;
    split_ok[id] = 1;
  }

  for (int li = 0; li < COUNT(lengths); li++) {
    for (int ri = 0; ri < COUNT(rates); ri++) {
      for (int pi = 0; pi < COUNT(start_phases); pi++) {
        const float rate = rates[ri], phase = start_phases[pi];
        int len[M_COUNT];
        for (int id = 0; id < M_COUNT; id++) {
          const mixer_info *m = &mixers[id];
          int n = lengths[li] / m->multiple * m->multiple;
          int split = n / 2 / m->multiple * m->multiple;
          complexf *o = out + (size_t)id * MAX_LEN;
          double w = increment(rate);
          float p0 = m->has_phase ? phase : 0.0f;
          len[id] = 0;
          if ((m->sse && !have_sse) || (!m->has_phase && pi > 0)) continue;
          len[id] = n;
          if (m->phase == PHASE_N_HALF) w /= 2;
          reference(id == M_GEN ? NULL : in, ref, n, p0, w, m->phase == PHASE_N_AHEAD);
          if (run(f, id, rate, phase, in, o, n, 0, 1.0f, NULL) ||
              run(f, id, rate, phase, in, tmp, n, split, 1.0f, &ret[id])) {
            nomem = 1;
            goto done;
          }
          err[id] = pfdsp_test_max(err[id], max_error(o, ref, n));
          if (m->bound_two_calls > 0)
            err2[id] = pfdsp_test_max(err2[id], max_error(tmp, ref, n));
          else
            err[id] = pfdsp_test_max(err[id], max_error(tmp, ref, n));
          if (m->split_bits > 0 && split % m->split_bits == 0 && !same_bits(o, tmp, n)) split_ok[id] = 0;
          /* from a phasor of modulus 1.01: back on the reference after the
           * first renormalisation */
          if (m->renorm) {
            const int r = PF_SHIFT_LIMITED_UNROLL_SIZE;
            run(f, id, rate, phase, in, tmp, n, 0, 1.01f, NULL);
            reference(in + r, ref, n - r, p0, w, r);
            err_renorm[id] = pfdsp_test_max(err_renorm[id], max_error(tmp + r, ref, n - r));
            /* the phasor itself, the output for an input of 1: its modulus */
            run(f, id, rate, phase, ones, tmp, n, 0, 1.0f, NULL);
            err_modulus[id] = pfdsp_test_max(err_modulus[id], max_modulus_error(tmp, n));
          }
        }
        /* pairs that do the same arithmetic, on the shorter length */
        {
          static const int pairs[4][2] = {
              {M_UNROLL, M_UNROLL_INP}, {M_SSE_A, M_SSE_B}, {M_SSE_A, M_SSE_C}, {M_REC, M_REC_INP}};
          for (int k = 0; k < 4; k++) {
            int a = pairs[k][0], b = pairs[k][1];
            int n = len[a] < len[b] ? len[a] : len[b];
            if (n && !same_bits(out + (size_t)a * MAX_LEN, out + (size_t)b * MAX_LEN, n)) pairs_ok[k] = 0;
          }
        }
        /* pairs that return the next phase with the same expression */
        if (memcmp(&ret[M_ADDFAST], &ret[M_ADDFAST_INP], sizeof(float)) != 0) ret_ok[0] = 0;
        if (memcmp(&ret[M_UNROLL], &ret[M_UNROLL_INP], sizeof(float)) != 0) ret_ok[1] = 0;
        /* shifting 1 gives the oscillator itself */
        if (run(f, M_REC, rate, phase, ones, tmp, len[M_GEN], 0, 1.0f, NULL)) {
          nomem = 1;
          goto done;
        }
        if (!same_bits(tmp, out + (size_t)M_GEN * MAX_LEN, len[M_GEN])) gen_ok = 0;
        /* a change of rate: to the next rate in the list */
        if (li == 0) {
          float rate2 = rates[(ri + 1) % COUNT(rates)];
          int n = lengths[li];
          rec_change = pfdsp_test_max(rec_change, rate_change(f, 0, rate, rate2, phase, in, tmp, ref, n, n / 2));
          if (have_sse)
            rec_sse_change =
                pfdsp_test_max(rec_sse_change, rate_change(f, 1, rate, rate2, phase, in, tmp, ref, n, n / 2));
        }
      }
    }
  }

  /* shift_table_cc (GitHub issue #148): the same finite results twice */
  table = f->shift_table_init(65536);
  if (!table.table) {
    nomem = 1;
    goto done;
  }
  for (int ri = 0; ri < COUNT(rates); ri++) {
    for (int pi = 0; pi < COUNT(start_phases); pi++) {
      int n = lengths[0];
      f->shift_table_cc(in, tmp, n, rates[ri], table, start_phases[pi]);
      f->shift_table_cc(in, tmp2, n, rates[ri], table, start_phases[pi]);
      if (!same_bits(tmp, tmp2, n)) table_ok = 0;
      for (int k = 0; k < n; k++)
        if (!(fabsf(tmp[k].i) <= 2.0f && fabsf(tmp[k].q) <= 2.0f)) table_ok = 0;
    }
  }
  f->shift_table_deinit(table);

  for (int id = 0; id < M_COUNT; id++) {
    if (mixers[id].sse && !have_sse) continue;
    failures += pfdsp_test_error(variant, mixers[id].name, err[id], mixers[id].bound);
    if (mixers[id].bound_two_calls > 0) {
      char what[96];
      snprintf(what, sizeof what, "%s, two calls", mixers[id].name);
      failures += pfdsp_test_error(variant, what, err2[id], mixers[id].bound_two_calls);
    }
    if (mixers[id].renorm) {
      char what[96];
      snprintf(what, sizeof what, "%s, from 1.01", mixers[id].name);
      failures += pfdsp_test_error(variant, what, err_renorm[id], mixers[id].bound);
      snprintf(what, sizeof what, "%s, modulus", mixers[id].name);
      failures += pfdsp_test_error(variant, what, err_modulus[id], RENORM_MODULUS_BOUND);
    }
  }
  failures += pfdsp_test_error(variant, "shift_recursive_osc_update_rate", rec_change, REC_RATE_CHANGE_BOUND);
  if (have_sse)
    failures +=
        pfdsp_test_error(variant, "shift_recursive_osc_sse_update_rate", rec_sse_change, REC_SSE_RATE_CHANGE_BOUND);
  for (int id = 0; id < M_COUNT; id++) {
    char what[96];
    if (mixers[id].split_bits == 0 || (mixers[id].sse && !have_sse)) continue;
    snprintf(what, sizeof what, "%s: two calls == one", mixers[id].name);
    failures += pfdsp_test_check(variant, what, split_ok[id]);
  }
  failures += pfdsp_test_check(variant, "shift_addfast_cc, _inp_c: same returned phase", ret_ok[0]);
  failures += pfdsp_test_check(variant, "shift_unroll_cc, _inp_c: same returned phase", ret_ok[1]);
  failures += pfdsp_test_check(variant, "shift_unroll_cc == shift_unroll_inp_c", pairs_ok[0]);
  if (have_sse) {
    failures += pfdsp_test_check(variant, "shift_limited_unroll_A_sse_inp_c == B", pairs_ok[1]);
    failures += pfdsp_test_check(variant, "shift_limited_unroll_A_sse_inp_c == C", pairs_ok[2]);
  }
  failures += pfdsp_test_check(variant, "shift_recursive_osc_cc == shift_recursive_osc_inp_c", pairs_ok[3]);
  failures += pfdsp_test_check(variant, "gen_recursive_osc_c == shift_recursive_osc_cc of 1", gen_ok);
  failures += pfdsp_test_check(variant, "shift_table_cc: deterministic, finite (not exact, #148)", table_ok);

done:
  free(in);
  free(ones);
  free(tmp);
  free(tmp2);
  free(out);
  free(ref);
  return nomem ? -1 : failures;
}
