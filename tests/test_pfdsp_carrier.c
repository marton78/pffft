/* tests/test_pfdsp_carrier.c -- test_pfdsp's checks of pf_carrier.h: the
 * generators of fixed carriers (dc, +-fs/4, fs/2), which write the same 4
 * complex samples over and over. They must write exactly these, and
 * nothing beyond 2 * size values, at every length up to 64 that they take
 * (a multiple of 4; any for generate_dc_*). Every SIMD variant must write
 * the bits of every other (pfdsp_test_carrier_same()): no tolerance here.
 *
 * The patterns are what the names say: one component of amplitude a
 * (127/128 in float, 32767 in int16), or a sum of components of m = 32767 / 2
 * each, with these exceptions. In generate_pos_neg_fs4_s16 and
 * generate_dc_pos_neg_fs4_s16 the negative carrier is turned by -pi/2,
 * m*(pos(n) - i*neg(n)), not pos + neg = 2*m*cos(pi*n/2). At fs/2, where
 * pos(n) = neg(n) = (-1)^n, generate_pos_neg_fs2_s16 writes that carrier
 * once, m*(-1)^n, and generate_dc_pos_neg_fs2_s16 adds a turned dc,
 * m*(i + (-1)^n). */
#include "pffft/pf_carrier.h"
#include "dsp/pfdsp_dispatch_carrier.h" /* struct pfdsp_carrier_table */

#include "test_pfdsp.h"

#include <stdlib.h>
#include <string.h>

const struct pfdsp_carrier_table *pfdsp_test_carrier_public(void) {
  static struct pfdsp_carrier_table f; /* filled at run time, see test_pfdsp_mixer.c */
#define PUBLIC(ret, name, params, args) f.name = name;
  PFDSP_CARRIER_FUNCTIONS(PUBLIC)
#undef PUBLIC
  return &f;
}

#define A_F (127.0f / 128.0f)
#define A_S 32767
#define M 16383 /* 32767 / 2 */

/* 4 complex samples, i and q, repeated */
static const float dc_f[8] = {A_F, 0, A_F, 0, A_F, 0, A_F, 0};
static const float pos_fs4_f[8] = {A_F, 0, 0, A_F, -A_F, 0, 0, -A_F};
static const float neg_fs4_f[8] = {A_F, 0, 0, -A_F, -A_F, 0, 0, A_F};

static const short dc_s16[8] = {A_S, 0, A_S, 0, A_S, 0, A_S, 0};
static const short pos_fs4_s16[8] = {A_S, 0, 0, A_S, -A_S, 0, 0, -A_S};
static const short neg_fs4_s16[8] = {A_S, 0, 0, -A_S, -A_S, 0, 0, A_S};
static const short dc_pos_fs4_s16[8] = {2 * M, 0, M, M, 0, 0, M, -M};
static const short dc_neg_fs4_s16[8] = {2 * M, 0, M, -M, 0, 0, M, M};
static const short pos_neg_fs4_s16[8] = {M, -M, -M, M, -M, M, M, -M};         /* pos - i*neg */
static const short dc_pos_neg_fs4_s16[8] = {2 * M, -M, 0, M, 0, M, 2 * M, -M}; /* dc + pos - i*neg */
static const short pos_neg_fs2_s16[8] = {M, 0, -M, 0, M, 0, -M, 0};
static const short dc_pos_neg_fs2_s16[8] = {M, M, -M, M, M, M, -M, M}; /* dc = i*m */

#define SIZE 64  /* complex samples, the most; a multiple of 4 */
#define GUARD 16 /* values after them that must stay */

/* Each generator at every length up to SIZE that it takes: a multiple of
 * 4, but for generate_dc_*, which take any. */
static int step_of(int dc) { return dc ? 1 : 4; }

static int check_f(void (*gen)(float *, int), const float *pattern, int dc, float *buf) {
  int ok = 1;
  for (int n = step_of(dc); n <= SIZE; n += step_of(dc)) {
    for (int k = 0; k < 2 * SIZE + GUARD; k++) buf[k] = 1234.5f;
    gen(buf, n);
    for (int k = 0; k < 2 * n; k++)
      if (memcmp(&buf[k], &pattern[k % 8], sizeof(float)) != 0) ok = 0;
    for (int k = 2 * n; k < 2 * SIZE + GUARD; k++)
      if (buf[k] != 1234.5f) ok = 0;
  }
  return ok;
}

static int check_s16(void (*gen)(short *, int), const short *pattern, int dc, short *buf) {
  int ok = 1;
  for (int n = step_of(dc); n <= SIZE; n += step_of(dc)) {
    for (int k = 0; k < 2 * SIZE + GUARD; k++) buf[k] = 12345;
    gen(buf, n);
    for (int k = 0; k < 2 * n; k++)
      if (buf[k] != pattern[k % 8]) ok = 0;
    for (int k = 2 * n; k < 2 * SIZE + GUARD; k++)
      if (buf[k] != 12345) ok = 0;
  }
  return ok;
}

/* gen_a and gen_b write the same bits, and nothing else, at every length */
static int same_f(void (*gen_a)(float *, int), void (*gen_b)(float *, int), int dc, float *a, float *b) {
  int ok = 1;
  for (int n = step_of(dc); n <= SIZE; n += step_of(dc)) {
    for (int k = 0; k < 2 * SIZE + GUARD; k++) a[k] = b[k] = 1234.5f;
    gen_a(a, n);
    gen_b(b, n);
    if (memcmp(a, b, (2 * SIZE + GUARD) * sizeof(float)) != 0) ok = 0;
  }
  return ok;
}

static int same_s16(void (*gen_a)(short *, int), void (*gen_b)(short *, int), int dc, short *a, short *b) {
  int ok = 1;
  for (int n = step_of(dc); n <= SIZE; n += step_of(dc)) {
    for (int k = 0; k < 2 * SIZE + GUARD; k++) a[k] = b[k] = 12345;
    gen_a(a, n);
    gen_b(b, n);
    if (memcmp(a, b, (2 * SIZE + GUARD) * sizeof(short)) != 0) ok = 0;
  }
  return ok;
}

int pfdsp_test_carrier(const struct pfdsp_carrier_table *f, const char *variant) {
  float *bf = (float *)malloc((2 * SIZE + GUARD) * sizeof(float));
  short *bs = (short *)malloc((2 * SIZE + GUARD) * sizeof(short));
  int failures = 0;
  if (!bf || !bs) {
    free(bf);
    free(bs);
    return -1;
  }
  failures += pfdsp_test_check(variant, "generate_dc_f", check_f(f->generate_dc_f, dc_f, 1, bf));
  failures += pfdsp_test_check(variant, "generate_dc_s16", check_s16(f->generate_dc_s16, dc_s16, 1, bs));
  failures += pfdsp_test_check(variant, "generate_pos_fs4_f", check_f(f->generate_pos_fs4_f, pos_fs4_f, 0, bf));
  failures +=
      pfdsp_test_check(variant, "generate_pos_fs4_s16", check_s16(f->generate_pos_fs4_s16, pos_fs4_s16, 0, bs));
  failures += pfdsp_test_check(variant, "generate_neg_fs4_f", check_f(f->generate_neg_fs4_f, neg_fs4_f, 0, bf));
  failures +=
      pfdsp_test_check(variant, "generate_neg_fs4_s16", check_s16(f->generate_neg_fs4_s16, neg_fs4_s16, 0, bs));
  failures += pfdsp_test_check(variant, "generate_dc_pos_fs4_s16",
                               check_s16(f->generate_dc_pos_fs4_s16, dc_pos_fs4_s16, 0, bs));
  failures += pfdsp_test_check(variant, "generate_dc_neg_fs4_s16",
                               check_s16(f->generate_dc_neg_fs4_s16, dc_neg_fs4_s16, 0, bs));
  failures += pfdsp_test_check(variant, "generate_pos_neg_fs4_s16",
                               check_s16(f->generate_pos_neg_fs4_s16, pos_neg_fs4_s16, 0, bs));
  failures += pfdsp_test_check(variant, "generate_dc_pos_neg_fs4_s16",
                               check_s16(f->generate_dc_pos_neg_fs4_s16, dc_pos_neg_fs4_s16, 0, bs));
  failures += pfdsp_test_check(variant, "generate_pos_neg_fs2_s16",
                               check_s16(f->generate_pos_neg_fs2_s16, pos_neg_fs2_s16, 0, bs));
  failures += pfdsp_test_check(variant, "generate_dc_pos_neg_fs2_s16",
                               check_s16(f->generate_dc_pos_neg_fs2_s16, dc_pos_neg_fs2_s16, 0, bs));
  free(bf);
  free(bs);
  return failures;
}

int pfdsp_test_carrier_same(const struct pfdsp_carrier_table *a, const struct pfdsp_carrier_table *b,
                            const char *variant, const char *what) {
  float *fa = (float *)malloc((2 * SIZE + GUARD) * sizeof(float));
  float *fb = (float *)malloc((2 * SIZE + GUARD) * sizeof(float));
  short *sa = (short *)malloc((2 * SIZE + GUARD) * sizeof(short));
  short *sb = (short *)malloc((2 * SIZE + GUARD) * sizeof(short));
  int ok = 1, r;
  if (!fa || !fb || !sa || !sb) {
    r = -1;
    goto done;
  }
  ok &= same_f(a->generate_dc_f, b->generate_dc_f, 1, fa, fb);
  ok &= same_s16(a->generate_dc_s16, b->generate_dc_s16, 1, sa, sb);
  ok &= same_f(a->generate_pos_fs4_f, b->generate_pos_fs4_f, 0, fa, fb);
  ok &= same_s16(a->generate_pos_fs4_s16, b->generate_pos_fs4_s16, 0, sa, sb);
  ok &= same_f(a->generate_neg_fs4_f, b->generate_neg_fs4_f, 0, fa, fb);
  ok &= same_s16(a->generate_neg_fs4_s16, b->generate_neg_fs4_s16, 0, sa, sb);
  ok &= same_s16(a->generate_dc_pos_fs4_s16, b->generate_dc_pos_fs4_s16, 0, sa, sb);
  ok &= same_s16(a->generate_dc_neg_fs4_s16, b->generate_dc_neg_fs4_s16, 0, sa, sb);
  ok &= same_s16(a->generate_pos_neg_fs4_s16, b->generate_pos_neg_fs4_s16, 0, sa, sb);
  ok &= same_s16(a->generate_dc_pos_neg_fs4_s16, b->generate_dc_pos_neg_fs4_s16, 0, sa, sb);
  ok &= same_s16(a->generate_pos_neg_fs2_s16, b->generate_pos_neg_fs2_s16, 0, sa, sb);
  ok &= same_s16(a->generate_dc_pos_neg_fs2_s16, b->generate_dc_pos_neg_fs2_s16, 0, sa, sb);
  r = pfdsp_test_check(variant, what, ok);
done:
  free(fa);
  free(fb);
  free(sa);
  free(sb);
  return r;
}
