/* The cases of test_struct_buffers, for one precision. The includer defines
   SB_R (float or double), SB_API(name) (pffft_name or pffftd_name),
   SB_SETUP (PFFFT_Setup or PFFFTD_Setup) and SB_NAME(name), which gives
   this precision's copy of a name of its own. The includer can be C++ or C.
   In C, the cases with std::complex are left out.

   Each case hands pffft a buffer that is a member of the caller's struct,
   or an array of the caller's structs, and compares what comes out, bit by
   bit, with the same call on plain buffers of SB_R. All outputs are zero
   before the call. The expected values are not (sb_check), so a call that
   writes nothing fails too. The callers cast
   nothing but arrays of std::complex, which C++ lets them access as arrays
   of SB_R. They are kept out of line, as callers in a program are, and
   read the outputs at fixed indices: that is where GCC forwards the old
   values if the vector types lack may_alias. */

#define SB_N 64      /* a short transform */
#define SB_NS 16384  /* a transform split into blocks, with the tuning below */

#ifdef __cplusplus
#  define SB_ISFINITE(x) std::isfinite(x)
#else
#  define SB_ISFINITE(x) isfinite(x)
#endif

typedef struct { SB_ALIGN SB_R x[SB_N]; } SB_NAME(sb_buf);
typedef struct { SB_ALIGN SB_R x[SB_NS]; } SB_NAME(sb_buf_split);
typedef struct { SB_R re, im; } SB_NAME(sb_cpx);

static SB_NAME(sb_buf) SB_NAME(sb_g_in);     /* input signal */
static SB_NAME(sb_buf) SB_NAME(sb_g_spec);   /* an unordered spectrum of it */
static SB_NAME(sb_buf) SB_NAME(sb_g_filter); /* the spectrum, converted by zconvert_zp() */
static SB_NAME(sb_buf_split) SB_NAME(sb_g_in_split);
static SB_ALIGN SB_NAME(sb_cpx) SB_NAME(sb_g_cpx)[SB_N / 2];
/* not 0 if a call of zconvert_zp() or zconvolve_zp() has failed */
static int SB_NAME(sb_g_status);

/* the outputs at these indices go into a result of 3 values */
#define SB_PICK(o) do { res[0] = (o)[2]; res[1] = (o)[5]; res[2] = (o)[6]; } while (0)

/* input side: a copy of the caller's struct, handed to pffft and then dead
   (without may_alias GCC removes the copy as a dead store) */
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

/* output side: the caller's struct, zero-filled, written by pffft (without
   may_alias GCC reads the zeros back) */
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
   too large for the stacks of some targets). The input side cannot fail as
   the others do, a store to a static not being dead; it is there for coverage */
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

/* The lanes that pffft stores one at a time into the caller's buffer,
   through its PF_OPS::Union (SB_L floats per vector): lane 0 of vectors 0 to
   7 at the end of a forward real transform, vectors 0 and N/SB_L - 1 whole
   at the start of a backward one, lane 0 of vectors 0 and 1 in the
   convolutions, vector 1 in zconvolve_zp. SB_PICK_LANES reads 0, 1, SB_L,
   SB_L + 1, 7*SB_L and SB_N - 1, which every one of these calls writes in
   part. */
#ifdef TEST_STRUCT_BUFFERS_UNITY
#  define SB_L SIMD_SZ
#else
#  define SB_L SB_API(simd_size)()
#endif
#define SB_NLANES 6

#define SB_PICK_LANES(o)                                                      \
  do {                                                                        \
    res[0] = (o)[0]; res[1] = (o)[1]; res[2] = (o)[SB_L];                     \
    res[3] = (o)[SB_L + 1]; res[4] = (o)[7 * SB_L]; res[5] = (o)[SB_N - 1];   \
  } while (0)

/* the same of an array of complex numbers holding SB_N values */
#define SB_PICK_LANES_C(c, re, im)                                            \
  do {                                                                        \
    res[0] = (c)[0].re; res[1] = (c)[0].im;                                   \
    res[2] = (SB_L % 2) ? (c)[SB_L / 2].im : (c)[SB_L / 2].re;                \
    res[3] = (SB_L % 2) ? (c)[(SB_L + 1) / 2].re : (c)[SB_L / 2].im;          \
    res[4] = (SB_L % 2) ? (c)[7 * SB_L / 2].im : (c)[7 * SB_L / 2].re;        \
    res[5] = (c)[SB_N / 2 - 1].im;                                            \
  } while (0)

#define SB_CPLX_RE real()
#define SB_CPLX_IM imag()
static NOINLINE void SB_NAME(sb_lanes_forward)(SB_SETUP *s, SB_R *res) {
  SB_NAME(sb_buf) out = {{0}};
  SB_API(transform)(s, SB_NAME(sb_g_in).x, out.x, NULL, PFFFT_FORWARD);
  SB_PICK_LANES(out.x);
}
static NOINLINE void SB_NAME(sb_lanes_backward)(SB_SETUP *s, SB_R *res) {
  SB_NAME(sb_buf) out = {{0}};
  SB_API(transform)(s, SB_NAME(sb_g_spec).x, out.x, NULL, PFFFT_BACKWARD);
  SB_PICK_LANES(out.x);
}
static NOINLINE void SB_NAME(sb_lanes_backward_ordered)(SB_SETUP *s, SB_R *res) {
  SB_NAME(sb_buf) out = {{0}};
  SB_API(transform_ordered)(s, SB_NAME(sb_g_in).x, out.x, NULL, PFFFT_BACKWARD);
  SB_PICK_LANES(out.x);
}
static NOINLINE void SB_NAME(sb_lanes_zconvolve_accumulate)(SB_SETUP *s, SB_R *res) {
  SB_NAME(sb_buf) out = {{0}};
  SB_API(zconvolve_accumulate)(s, SB_NAME(sb_g_spec).x, SB_NAME(sb_g_spec).x, out.x, 1);
  SB_PICK_LANES(out.x);
}
static NOINLINE void SB_NAME(sb_lanes_zconvolve_scale)(SB_SETUP *s, SB_R *res) {
  SB_NAME(sb_buf) out = {{0}};
  SB_API(zconvolve_scale)(s, SB_NAME(sb_g_spec).x, SB_NAME(sb_g_spec).x, out.x, 1);
  SB_PICK_LANES(out.x);
}
static NOINLINE void SB_NAME(sb_lanes_zconvolve)(SB_SETUP *s, SB_R *res) {
  SB_NAME(sb_buf) out = {{0}};
  SB_API(zconvolve)(s, SB_NAME(sb_g_spec).x, SB_NAME(sb_g_spec).x, out.x);
  SB_PICK_LANES(out.x);
}
static NOINLINE void SB_NAME(sb_lanes_zconvert_zp)(SB_SETUP *s, SB_R *res) {
  SB_NAME(sb_buf) out = {{0}};
  SB_NAME(sb_g_status) |= SB_API(zconvert_zp)(s, SB_NAME(sb_g_spec).x, out.x, 1);
  SB_PICK_LANES(out.x);
}
static NOINLINE void SB_NAME(sb_lanes_zconvolve_zp)(SB_SETUP *s, SB_R *res) {
  SB_NAME(sb_buf) out = {{0}};
  SB_NAME(sb_g_status) |= SB_API(zconvolve_zp)(s, SB_NAME(sb_g_spec).x, SB_NAME(sb_g_filter).x, out.x);
  SB_PICK_LANES(out.x);
}
/* outputs that are arrays of std::complex and of {re, im} structs */
#ifdef __cplusplus
static NOINLINE void SB_NAME(sb_lanes_forward_complex)(SB_SETUP *s, SB_R *res) {
  SB_ALIGN std::complex<SB_R> out[SB_N / 2] = {};
  SB_API(transform)(s, SB_NAME(sb_g_in).x, reinterpret_cast<SB_R *>(out), NULL, PFFFT_FORWARD);
  SB_PICK_LANES_C(out, SB_CPLX_RE, SB_CPLX_IM);
}
static NOINLINE void SB_NAME(sb_lanes_zconvolve_accumulate_complex)(SB_SETUP *s, SB_R *res) {
  SB_ALIGN std::complex<SB_R> out[SB_N / 2] = {};
  SB_API(zconvolve_accumulate)(s, SB_NAME(sb_g_spec).x, SB_NAME(sb_g_spec).x,
                               reinterpret_cast<SB_R *>(out), 1);
  SB_PICK_LANES_C(out, SB_CPLX_RE, SB_CPLX_IM);
}
static NOINLINE void SB_NAME(sb_lanes_zconvolve_zp_complex)(SB_SETUP *s, SB_R *res) {
  SB_ALIGN std::complex<SB_R> out[SB_N / 2] = {};
  SB_NAME(sb_g_status) |= SB_API(zconvolve_zp)(s, SB_NAME(sb_g_spec).x, SB_NAME(sb_g_filter).x,
                                               reinterpret_cast<SB_R *>(out));
  SB_PICK_LANES_C(out, SB_CPLX_RE, SB_CPLX_IM);
}
#endif
static NOINLINE void SB_NAME(sb_lanes_zconvert_zp_cpx)(SB_SETUP *s, SB_R *res) {
  SB_ALIGN SB_NAME(sb_cpx) out[SB_N / 2] = {{0, 0}};
  SB_NAME(sb_g_status) |= SB_API(zconvert_zp)(s, SB_NAME(sb_g_spec).x, &out[0].re, 1);
  SB_PICK_LANES_C(out, re, im);
}
#ifdef TEST_STRUCT_BUFFERS_UNITY
/* A store into one lane of the caller's buffer through the backend's
   PF_OPS::Union, alone in a function that is not inlined: with no may_alias
   on the union, GCC reads the caller's zeros back after the call, from what
   it records of the callee's stores. pffft's functions also store whole
   vectors into the buffers, which can hide that error. */
static NOINLINE void SB_NAME(sb_lane_store)(SB_R *out, SB_R x) {
  ((PF_OPS::Union *)out)[1].f[0] = x;
}
static NOINLINE SB_R SB_NAME(sb_lane_struct)(SB_R x) {
  SB_NAME(sb_buf) out = {{0}};
  SB_NAME(sb_lane_store)(out.x, x);
  return out.x[SIMD_SZ];
}
static NOINLINE SB_R SB_NAME(sb_lane_complex)(SB_R x) {
  SB_ALIGN std::complex<SB_R> out[SB_N / 2] = {};
  SB_NAME(sb_lane_store)(reinterpret_cast<SB_R *>(out), x);
  return SIMD_SZ % 2 ? out[SIMD_SZ / 2].imag() : out[SIMD_SZ / 2].real();
}
#endif
/* Compares n values bit by bit, prints the result and returns 1 if the case
   fails. The expected values must be finite. The number of zeros among them
   must be the parameter zeros: an output starts as 0, so an expected 0 does
   not show whether the output was written. */
static int SB_NAME(sb_check)(const char *name, const SB_R *got, const SB_R *want, int n, int zeros) {
  int i, bad = 0, not_finite = 0, status = SB_NAME(sb_g_status);
  for (i = 0; i < n; ++i) {
    bad += memcmp(&got[i], &want[i], sizeof(SB_R)) != 0;
    not_finite += !SB_ISFINITE(want[i]);
    zeros -= want[i] == 0;
  }
  SB_NAME(sb_g_status) = 0;
  printf("%-8s %-28s %s", SB_PREC_NAME, name, bad || not_finite || zeros || status ? "WRONG" : "ok");
  if (bad)
    printf(": %d of %d values differ", bad, n);
  if (not_finite)
    printf(": %d of %d expected values are not finite", not_finite, n);
  if (zeros)
    printf(": %d expected values are 0 %s", zeros < 0 ? -zeros : zeros, zeros < 0 ? "too many" : "too few");
  if (status)
    printf(": a call returned an error");
  printf("\n");
  return bad || not_finite || zeros || status;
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
  SB_NAME(sb_g_status) = SB_API(zconvert_zp)(s, SB_NAME(sb_g_spec).x, SB_NAME(sb_g_filter).x, 1);

#define SB_IN_CASE(name, ref_call)                                   \
  do {                                                               \
    memcpy(a, SB_NAME(sb_g_spec).x, sizeof SB_NAME(sb_g_spec));      \
    memcpy(b, SB_NAME(sb_g_in).x, sizeof SB_NAME(sb_g_in));          \
    memset(want, 0, SB_N * sizeof(SB_R));                            \
    memset(got, 0, SB_N * sizeof(SB_R));                             \
    ref_call;                                                        \
    SB_NAME(sb_in_##name)(s, got);                                   \
    errors += SB_NAME(sb_check)("input  " #name, got, want, SB_N, 0); \
  } while (0)

#define SB_OUT_CASE(name, setup, ref_call)                           \
  do {                                                               \
    SB_R w[3];                                                       \
    memset(want, 0, SB_NS * sizeof(SB_R));                           \
    ref_call;                                                        \
    w[0] = want[2]; w[1] = want[5]; w[2] = want[6];                  \
    SB_NAME(sb_out_##name)(setup, res);                              \
    errors += SB_NAME(sb_check)("output " #name, res, w, 3, 0);      \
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

/* zeros: how many of the values are 0 by definition */
#define SB_LANE_CASE(name, zeros, ref_call)                          \
  do {                                                               \
    SB_R w[SB_NLANES], r[SB_NLANES];                                 \
    SB_R *res = w;                                                   \
    memset(want, 0, SB_NS * sizeof(SB_R));                           \
    ref_call;                                                        \
    SB_PICK_LANES(want);                                             \
    SB_NAME(sb_lanes_##name)(s, r);                                  \
    errors += SB_NAME(sb_check)("lanes  " #name, r, w, SB_NLANES, zeros); \
  } while (0)

  memcpy(a, SB_NAME(sb_g_spec).x, sizeof SB_NAME(sb_g_spec));
  memcpy(b, SB_NAME(sb_g_in).x, sizeof SB_NAME(sb_g_in));
  /* zconvert_zp() writes 0 for the imaginary parts. SB_PICK_LANES reads
     so many of them: with SIMD in vectors 1 (lane 1), 7 and 15, else
     value 2. */
#define SB_ZP_ZEROS (SB_L > 1 ? 3 : 1)
  SB_LANE_CASE(forward, 0, SB_API(transform)(s, b, want, NULL, PFFFT_FORWARD));
  SB_LANE_CASE(backward, 0, SB_API(transform)(s, a, want, NULL, PFFFT_BACKWARD));
  SB_LANE_CASE(backward_ordered, 0, SB_API(transform_ordered)(s, b, want, NULL, PFFFT_BACKWARD));
  SB_LANE_CASE(zconvolve_accumulate, 0, SB_API(zconvolve_accumulate)(s, a, a, want, 1));
  SB_LANE_CASE(zconvolve_scale, 0, SB_API(zconvolve_scale)(s, a, a, want, 1));
  SB_LANE_CASE(zconvolve, 0, SB_API(zconvolve)(s, a, a, want));
  SB_LANE_CASE(zconvert_zp, SB_ZP_ZEROS, SB_NAME(sb_g_status) |= SB_API(zconvert_zp)(s, a, want, 1));
  SB_LANE_CASE(zconvolve_zp, 0, SB_NAME(sb_g_status) |= SB_API(zconvolve_zp)(s, a, SB_NAME(sb_g_filter).x, want));
#ifdef __cplusplus
  SB_LANE_CASE(forward_complex, 0, SB_API(transform)(s, b, want, NULL, PFFFT_FORWARD));
  SB_LANE_CASE(zconvolve_accumulate_complex, 0, SB_API(zconvolve_accumulate)(s, a, a, want, 1));
  SB_LANE_CASE(zconvolve_zp_complex, 0, SB_NAME(sb_g_status) |= SB_API(zconvolve_zp)(s, a, SB_NAME(sb_g_filter).x, want));
#endif
  SB_LANE_CASE(zconvert_zp_cpx, SB_ZP_ZEROS, SB_NAME(sb_g_status) |= SB_API(zconvert_zp)(s, a, want, 1));
#undef SB_LANE_CASE
#undef SB_ZP_ZEROS
#ifdef TEST_STRUCT_BUFFERS_UNITY
  {
    const SB_R x = (SB_R)SB_N / 7; /* any value but the zeros */
    SB_R r[2] = {SB_NAME(sb_lane_struct)(x), SB_NAME(sb_lane_complex)(x)};
    SB_R w[2] = {x, x};
    errors += SB_NAME(sb_check)("lanes  one lane store", r, w, 2, 0);
  }
#endif
  /* sb_out_complex picks out[1].re, out[2].im, out[3].re: values 2, 5, 6 */
  memcpy(b, SB_NAME(sb_g_cpx), sizeof SB_NAME(sb_g_cpx));
  SB_OUT_CASE(complex, sc, SB_API(transform_ordered)(sc, b, want, NULL, PFFFT_FORWARD));
  memcpy(b, SB_NAME(sb_g_in_split).x, sizeof SB_NAME(sb_g_in_split));
  SB_OUT_CASE(split, ss, SB_API(transform_ordered)(ss, b, want, NULL, PFFFT_FORWARD));
  memset(want, 0, SB_NS * sizeof(SB_R));
  memset(got, 0, SB_NS * sizeof(SB_R));
  SB_API(transform_ordered)(ss, b, want, NULL, PFFFT_FORWARD);
  SB_NAME(sb_in_split)(ss, got);
  errors += SB_NAME(sb_check)("input  split", got, want, SB_NS, 0);
#undef SB_IN_CASE
#undef SB_OUT_CASE

  SB_API(aligned_free)(a); SB_API(aligned_free)(b);
  SB_API(aligned_free)(want); SB_API(aligned_free)(got);
  SB_API(destroy_setup)(s); SB_API(destroy_setup)(sc); SB_API(destroy_setup)(ss);
  return errors;
}

#undef SB_N
#undef SB_NS
#undef SB_ISFINITE
#undef SB_PICK
#undef SB_L
#undef SB_NLANES
#undef SB_PICK_LANES
#undef SB_PICK_LANES_C
#undef SB_CPLX_RE
#undef SB_CPLX_IM
