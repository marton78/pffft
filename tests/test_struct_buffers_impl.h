/* The cases of test_struct_buffers, for one precision. The includer defines
   SB_R (float or double), SB_API(name) (pffft_name or pffftd_name),
   SB_SETUP (PFFFT_Setup or PFFFTD_Setup) and SB_NAME(name), which gives
   this precision's copy of a name of its own.

   Each case hands pffft a buffer that is a member of the caller's struct,
   or an array of the caller's structs, and compares what comes out, bit by
   bit, with the same call on plain buffers of SB_R. The callers cast
   nothing. They are kept out of line, as callers
   in a program are, and read the outputs at fixed indices, as the
   reproductions of the bug do: that is where GCC forwarded old values. */

#define SB_N 64      /* a short transform */
#define SB_NS 16384  /* a transform split into blocks, with the tuning below */

typedef struct { SB_ALIGN SB_R x[SB_N]; } SB_NAME(sb_buf);
typedef struct { SB_ALIGN SB_R x[SB_NS]; } SB_NAME(sb_buf_split);
typedef struct { SB_R re, im; } SB_NAME(sb_cpx);

static SB_NAME(sb_buf) SB_NAME(sb_g_in);     /* input signal */
static SB_NAME(sb_buf) SB_NAME(sb_g_spec);   /* an unordered spectrum of it */
static SB_NAME(sb_buf_split) SB_NAME(sb_g_in_split);
static SB_ALIGN SB_NAME(sb_cpx) SB_NAME(sb_g_cpx)[SB_N / 2];

/* the outputs at these indices go into a result of 3 values */
#define SB_PICK(o) do { res[0] = (o)[2]; res[1] = (o)[5]; res[2] = (o)[6]; } while (0)

/* input side: a copy of the caller's struct, handed to pffft and then dead
   (GCC removed the copy as a dead store) */
static NOINLINE void SB_NAME(sb_in_zreorder)(SB_SETUP *s, SB_R *out) {
  SB_NAME(sb_buf) in = SB_NAME(sb_g_spec);
  SB_API(zreorder)(s, in.x, out, PFFFT_FORWARD);
}
static NOINLINE void SB_NAME(sb_in_zconvolve_accumulate)(SB_SETUP *s, SB_R *out) {
  SB_NAME(sb_buf) a = SB_NAME(sb_g_spec);
  SB_API(zconvolve_accumulate)(s, a.x, a.x, out, 1);
}
static NOINLINE void SB_NAME(sb_in_zconvolve_scale)(SB_SETUP *s, SB_R *out) {
  SB_NAME(sb_buf) a = SB_NAME(sb_g_spec);
  SB_API(zconvolve_scale)(s, a.x, a.x, out, 1);
}
static NOINLINE void SB_NAME(sb_in_transform_ordered)(SB_SETUP *s, SB_R *out) {
  SB_NAME(sb_buf) in = SB_NAME(sb_g_in);
  SB_API(transform_ordered)(s, in.x, out, NULL, PFFFT_FORWARD);
}

/* output side: the caller's struct, zero-filled, written by pffft (GCC
   read the zeros back) */
static NOINLINE void SB_NAME(sb_out_zreorder)(SB_SETUP *s, SB_R *res) {
  SB_NAME(sb_buf) out = {{0}};
  SB_API(zreorder)(s, SB_NAME(sb_g_spec).x, out.x, PFFFT_FORWARD);
  SB_PICK(out.x);
}
static NOINLINE void SB_NAME(sb_out_zconvolve_accumulate)(SB_SETUP *s, SB_R *res) {
  SB_NAME(sb_buf) out = {{0}};
  SB_API(zconvolve_accumulate)(s, SB_NAME(sb_g_spec).x, SB_NAME(sb_g_spec).x, out.x, 1);
  SB_PICK(out.x);
}
static NOINLINE void SB_NAME(sb_out_zconvolve_scale)(SB_SETUP *s, SB_R *res) {
  SB_NAME(sb_buf) out = {{0}};
  SB_API(zconvolve_scale)(s, SB_NAME(sb_g_spec).x, SB_NAME(sb_g_spec).x, out.x, 1);
  SB_PICK(out.x);
}
static NOINLINE void SB_NAME(sb_out_transform)(SB_SETUP *s, SB_R *res) {
  SB_NAME(sb_buf) out = {{0}};
  SB_API(transform)(s, SB_NAME(sb_g_in).x, out.x, NULL, PFFFT_FORWARD);
  SB_PICK(out.x);
}
static NOINLINE void SB_NAME(sb_out_transform_ordered)(SB_SETUP *s, SB_R *res) {
  SB_NAME(sb_buf) out = {{0}};
  SB_API(transform_ordered)(s, SB_NAME(sb_g_in).x, out.x, NULL, PFFFT_FORWARD);
  SB_PICK(out.x);
}
/* a complex transform of an array of {re, im} structs, into another one */
static NOINLINE void SB_NAME(sb_out_complex)(SB_SETUP *s, SB_R *res) {
  SB_ALIGN SB_NAME(sb_cpx) out[SB_N / 2] = {{0, 0}};
  SB_API(transform_ordered)(s, &SB_NAME(sb_g_cpx)[0].re, &out[0].re, NULL, PFFFT_FORWARD);
  res[0] = out[1].re; res[1] = out[2].im; res[2] = out[3].re;
}
/* a real transform split into blocks, both sides (static: the buffers are
   too large for the stacks of some targets). The input side cannot show
   the bug, a store to a static not being dead; it is there for coverage */
static NOINLINE void SB_NAME(sb_out_split)(SB_SETUP *s, SB_R *res) {
  static SB_NAME(sb_buf_split) out;
  SB_NAME(sb_buf_split) *o = &out;
  memset(o, 0, sizeof *o);
  SB_API(transform_ordered)(s, SB_NAME(sb_g_in_split).x, o->x, NULL, PFFFT_FORWARD);
  SB_PICK(o->x);
}
static NOINLINE void SB_NAME(sb_in_split)(SB_SETUP *s, SB_R *out) {
  static SB_NAME(sb_buf_split) in;
  in = SB_NAME(sb_g_in_split);
  SB_API(transform_ordered)(s, in.x, out, NULL, PFFFT_FORWARD);
}

/* compares n values bit by bit; prints and counts a mismatch */
static int SB_NAME(sb_check)(const char *name, const SB_R *got, const SB_R *want, int n) {
  int i, bad = 0;
  for (i = 0; i < n; ++i)
    bad += memcmp(&got[i], &want[i], sizeof(SB_R)) != 0;
  printf("%-8s %-28s %s", SB_PREC_NAME, name, bad ? "WRONG" : "ok");
  if (bad)
    printf(": %d of %d values differ", bad, n);
  printf("\n");
  return bad != 0;
}

static int SB_NAME(sb_run)(void) {
  SB_SETUP *s = SB_API(new_setup)(SB_N, PFFFT_REAL);
  SB_SETUP *sc = SB_API(new_setup)(SB_N / 2, PFFFT_COMPLEX);
  SB_SETUP *ss;
  pffft_tuning_t t;
  SB_R *a = (SB_R *)SB_API(aligned_malloc)(SB_NS * sizeof(SB_R));
  SB_R *b = (SB_R *)SB_API(aligned_malloc)(SB_NS * sizeof(SB_R));
  SB_R *want = (SB_R *)SB_API(aligned_malloc)(SB_NS * sizeof(SB_R));
  SB_R *got = (SB_R *)SB_API(aligned_malloc)(SB_NS * sizeof(SB_R));
  SB_R res[3];
  int i, errors = 0;

  /* split from 16 KiB on: SB_NS values are 64 or 128 KiB */
  SB_API(default_tuning)(&t, sizeof t);
  t.split_max_real = t.split_max_complex = 16384;
  ss = SB_API(new_setup_tuned)(SB_NS, PFFFT_REAL, &t);
  if (!s || !sc || !ss || !a || !b || !want || !got) {
    printf("%s: setup or allocation failed\n", SB_PREC_NAME);
    return 1;
  }
  for (i = 0; i < SB_N; ++i)
    SB_NAME(sb_g_in).x[i] = (SB_R)((i * 7) % 5) - (SB_R)1.5;
  for (i = 0; i < SB_N / 2; ++i) {
    SB_NAME(sb_g_cpx)[i].re = (SB_R)(i % 11) - 5;
    SB_NAME(sb_g_cpx)[i].im = (SB_R)((3 * i) % 7) - 3;
  }
  for (i = 0; i < SB_NS; ++i)
    SB_NAME(sb_g_in_split).x[i] = (SB_R)((i * 13) % 17) - 8;
  SB_API(transform)(s, SB_NAME(sb_g_in).x, SB_NAME(sb_g_spec).x, NULL, PFFFT_FORWARD);

#define SB_IN_CASE(name, ref_call)                                   \
  do {                                                               \
    memcpy(a, SB_NAME(sb_g_spec).x, sizeof SB_NAME(sb_g_spec));      \
    memcpy(b, SB_NAME(sb_g_in).x, sizeof SB_NAME(sb_g_in));          \
    memset(want, 0, SB_N * sizeof(SB_R));                            \
    memset(got, 0, SB_N * sizeof(SB_R));                             \
    ref_call;                                                        \
    SB_NAME(sb_in_##name)(s, got);                                   \
    errors += SB_NAME(sb_check)("input  " #name, got, want, SB_N);   \
  } while (0)
#define SB_OUT_CASE(name, setup, ref_call)                           \
  do {                                                               \
    SB_R w[3];                                                       \
    memset(want, 0, SB_NS * sizeof(SB_R));                           \
    ref_call;                                                        \
    w[0] = want[2]; w[1] = want[5]; w[2] = want[6];                  \
    SB_NAME(sb_out_##name)(setup, res);                              \
    errors += SB_NAME(sb_check)("output " #name, res, w, 3);         \
  } while (0)

  SB_IN_CASE(zreorder, SB_API(zreorder)(s, a, want, PFFFT_FORWARD));
  SB_IN_CASE(zconvolve_accumulate, SB_API(zconvolve_accumulate)(s, a, a, want, 1));
  SB_IN_CASE(zconvolve_scale, SB_API(zconvolve_scale)(s, a, a, want, 1));
  SB_IN_CASE(transform_ordered, SB_API(transform_ordered)(s, b, want, NULL, PFFFT_FORWARD));

  memcpy(a, SB_NAME(sb_g_spec).x, sizeof SB_NAME(sb_g_spec));
  memcpy(b, SB_NAME(sb_g_in).x, sizeof SB_NAME(sb_g_in));
  SB_OUT_CASE(zreorder, s, SB_API(zreorder)(s, a, want, PFFFT_FORWARD));
  SB_OUT_CASE(zconvolve_accumulate, s, SB_API(zconvolve_accumulate)(s, a, a, want, 1));
  SB_OUT_CASE(zconvolve_scale, s, SB_API(zconvolve_scale)(s, a, a, want, 1));
  SB_OUT_CASE(transform, s, SB_API(transform)(s, b, want, NULL, PFFFT_FORWARD));
  SB_OUT_CASE(transform_ordered, s, SB_API(transform_ordered)(s, b, want, NULL, PFFFT_FORWARD));
  /* sb_out_complex picks out[1].re, out[2].im, out[3].re: values 2, 5, 6 */
  memcpy(b, SB_NAME(sb_g_cpx), sizeof SB_NAME(sb_g_cpx));
  SB_OUT_CASE(complex, sc, SB_API(transform_ordered)(sc, b, want, NULL, PFFFT_FORWARD));
  memcpy(b, SB_NAME(sb_g_in_split).x, sizeof SB_NAME(sb_g_in_split));
  SB_OUT_CASE(split, ss, SB_API(transform_ordered)(ss, b, want, NULL, PFFFT_FORWARD));
  memset(want, 0, SB_NS * sizeof(SB_R));
  memset(got, 0, SB_NS * sizeof(SB_R));
  SB_API(transform_ordered)(ss, b, want, NULL, PFFFT_FORWARD);
  SB_NAME(sb_in_split)(ss, got);
  errors += SB_NAME(sb_check)("input  split", got, want, SB_NS);
#undef SB_IN_CASE
#undef SB_OUT_CASE

  SB_API(aligned_free)(a); SB_API(aligned_free)(b);
  SB_API(aligned_free)(want); SB_API(aligned_free)(got);
  SB_API(destroy_setup)(s); SB_API(destroy_setup)(sc); SB_API(destroy_setup)(ss);
  return errors;
}

#undef SB_N
#undef SB_NS
#undef SB_PICK
