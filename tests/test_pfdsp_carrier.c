/* tests/test_pfdsp_carrier.c -- test_pfdsp's checks of pf_carrier.h: the
 * generators of fixed carriers (dc, +-fs/4, fs/2), which write the same 4
 * complex samples over and over. They must write exactly these, and
 * nothing beyond 2 * size values.
 *
 * The patterns are what the functions write, which is the sum their names
 * say (a = 127/128 in float, 32767 in int16; m = 32767 / 2 for sums), but
 * for generate_pos_neg_fs4_s16 and generate_dc_pos_neg_fs4_s16: pos + neg
 * fs/4 is 2*m*cos(pi*n/2), real, where these write other values (their
 * comments neither agree with them). They are checked as they are. */
#include "pffft/pf_carrier.h"

#include "test_pfdsp.h"

#include <stdlib.h>
#include <string.h>

struct pfdsp_test_carrier_fns {
  void (*generate_dc_f)(float *, int);
  void (*generate_dc_s16)(short *, int);
  void (*generate_pos_fs4_f)(float *, int);
  void (*generate_pos_fs4_s16)(short *, int);
  void (*generate_neg_fs4_f)(float *, int);
  void (*generate_neg_fs4_s16)(short *, int);
  void (*generate_dc_pos_fs4_s16)(short *, int);
  void (*generate_dc_neg_fs4_s16)(short *, int);
  void (*generate_pos_neg_fs4_s16)(short *, int);
  void (*generate_dc_pos_neg_fs4_s16)(short *, int);
  void (*generate_pos_neg_fs2_s16)(short *, int);
  void (*generate_dc_pos_neg_fs2_s16)(short *, int);
};

const pfdsp_test_carrier_fns *pfdsp_test_carrier_public(void) {
  static pfdsp_test_carrier_fns f; /* filled at run time, see test_pfdsp_mixer.c */
  f.generate_dc_f = generate_dc_f;
  f.generate_dc_s16 = generate_dc_s16;
  f.generate_pos_fs4_f = generate_pos_fs4_f;
  f.generate_pos_fs4_s16 = generate_pos_fs4_s16;
  f.generate_neg_fs4_f = generate_neg_fs4_f;
  f.generate_neg_fs4_s16 = generate_neg_fs4_s16;
  f.generate_dc_pos_fs4_s16 = generate_dc_pos_fs4_s16;
  f.generate_dc_neg_fs4_s16 = generate_dc_neg_fs4_s16;
  f.generate_pos_neg_fs4_s16 = generate_pos_neg_fs4_s16;
  f.generate_dc_pos_neg_fs4_s16 = generate_dc_pos_neg_fs4_s16;
  f.generate_pos_neg_fs2_s16 = generate_pos_neg_fs2_s16;
  f.generate_dc_pos_neg_fs2_s16 = generate_dc_pos_neg_fs2_s16;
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
static const short pos_neg_fs4_s16[8] = {M, -M, -M, M, -M, M, M, -M};      /* as written */
static const short dc_pos_neg_fs4_s16[8] = {2 * M, -M, 0, M, 0, M, 2 * M, -M}; /* as written */
static const short pos_neg_fs2_s16[8] = {M, 0, -M, 0, M, 0, -M, 0};
static const short dc_pos_neg_fs2_s16[8] = {M, M, -M, M, M, M, -M, M}; /* dc = i*m */

#define SIZE 64  /* complex samples, a multiple of 4 */
#define GUARD 16 /* values after them that must stay */

static int check_f(void (*gen)(float *, int), const float *pattern, float *buf) {
  int ok = 1;
  for (int k = 0; k < 2 * SIZE + GUARD; k++) buf[k] = 1234.5f;
  gen(buf, SIZE);
  for (int k = 0; k < 2 * SIZE; k++)
    if (memcmp(&buf[k], &pattern[k % 8], sizeof(float)) != 0) ok = 0;
  for (int k = 2 * SIZE; k < 2 * SIZE + GUARD; k++)
    if (buf[k] != 1234.5f) ok = 0;
  return ok;
}

static int check_s16(void (*gen)(short *, int), const short *pattern, short *buf) {
  int ok = 1;
  for (int k = 0; k < 2 * SIZE + GUARD; k++) buf[k] = 12345;
  gen(buf, SIZE);
  for (int k = 0; k < 2 * SIZE; k++)
    if (buf[k] != pattern[k % 8]) ok = 0;
  for (int k = 2 * SIZE; k < 2 * SIZE + GUARD; k++)
    if (buf[k] != 12345) ok = 0;
  return ok;
}

int pfdsp_test_carrier(const pfdsp_test_carrier_fns *f, const char *variant) {
  float *bf = (float *)malloc((2 * SIZE + GUARD) * sizeof(float));
  short *bs = (short *)malloc((2 * SIZE + GUARD) * sizeof(short));
  int failures = 0;
  if (!bf || !bs) {
    free(bf);
    free(bs);
    return -1;
  }
  failures += pfdsp_test_check(variant, "generate_dc_f", check_f(f->generate_dc_f, dc_f, bf));
  failures += pfdsp_test_check(variant, "generate_dc_s16", check_s16(f->generate_dc_s16, dc_s16, bs));
  failures += pfdsp_test_check(variant, "generate_pos_fs4_f", check_f(f->generate_pos_fs4_f, pos_fs4_f, bf));
  failures +=
      pfdsp_test_check(variant, "generate_pos_fs4_s16", check_s16(f->generate_pos_fs4_s16, pos_fs4_s16, bs));
  failures += pfdsp_test_check(variant, "generate_neg_fs4_f", check_f(f->generate_neg_fs4_f, neg_fs4_f, bf));
  failures +=
      pfdsp_test_check(variant, "generate_neg_fs4_s16", check_s16(f->generate_neg_fs4_s16, neg_fs4_s16, bs));
  failures += pfdsp_test_check(variant, "generate_dc_pos_fs4_s16",
                               check_s16(f->generate_dc_pos_fs4_s16, dc_pos_fs4_s16, bs));
  failures += pfdsp_test_check(variant, "generate_dc_neg_fs4_s16",
                               check_s16(f->generate_dc_neg_fs4_s16, dc_neg_fs4_s16, bs));
  failures += pfdsp_test_check(variant, "generate_pos_neg_fs4_s16",
                               check_s16(f->generate_pos_neg_fs4_s16, pos_neg_fs4_s16, bs));
  failures += pfdsp_test_check(variant, "generate_dc_pos_neg_fs4_s16",
                               check_s16(f->generate_dc_pos_neg_fs4_s16, dc_pos_neg_fs4_s16, bs));
  failures += pfdsp_test_check(variant, "generate_pos_neg_fs2_s16",
                               check_s16(f->generate_pos_neg_fs2_s16, pos_neg_fs2_s16, bs));
  failures += pfdsp_test_check(variant, "generate_dc_pos_neg_fs2_s16",
                               check_s16(f->generate_dc_pos_neg_fs2_s16, dc_pos_neg_fs2_s16, bs));
  free(bf);
  free(bs);
  return failures;
}
