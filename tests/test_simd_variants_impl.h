/* One precision of test_simd_variants.c: included with SV_* set to the
   pffft_ or the pffftd_ names. Returns the number of failures. */
static int SV_FN(const char *prec, int expect_count, const char *expect_default) {
  static const int sizes[] = {32, 64, 96, 128, 480, 1024, 2400, 16384};
  /* Static, so it needs no memset. On the POWER5+ that qemu emulates, the memset of glibc leaves
     some bytes as they were. */
  static pffft_tuning_t zeroed;
  int n, k, a, b, i, failed = 0, nrun = 0, run[16];
  size_t arch_len;
  const char *def;
  SV_SETUP *s;
  pffft_tuning_t t;
  for (n = 0; SV(variant_name)(n + 1); n++) {}
  printf("%s: %d variant%s:", prec, n, n == 1 ? "" : "s");
  for (k = 1; k <= n; k++) printf(" %d=%s", k, SV(variant_name)(k));
  if (n < 1 || n > 15 || SV(variant_name)(0) || SV(variant_name)(-1)) {
    printf("\nFAILED: %s: no variants, too many, or a name for k < 1\n", prec);
    return 1;
  }
  if (expect_count && n != expect_count) {
    printf("\nFAILED: %s: %d variants, expected %d\n", prec, n, expect_count);
    failed++;
  }
  /* the default: default_variant() names it, simd_arch() its backend (the
     name up to a /), new_setup() runs it, and default_tuning() asks for it
     with variant 0 (the best this CPU runs) */
  SV(default_tuning)(&t, sizeof t);
  def = SV(default_variant)();
  for (k = 1; k <= n && strcmp(SV(variant_name)(k), def) != 0; k++) {}
  printf("; default %d (%s)", k, def);
  if (k > n) {
    printf("\nFAILED: %s: default_variant() names %s, which is not built in\n", prec, def);
    failed++;
  }
  arch_len = strlen(SV(simd_arch)());
  if (strncmp(def, SV(simd_arch)(), arch_len) != 0 || (def[arch_len] != 0 && def[arch_len] != '/')) {
    printf("\nFAILED: %s: simd_arch() gives %s, not the backend of %s\n", prec, SV(simd_arch)(), def);
    failed++;
  }
  if (t.variant != 0) {
    printf("\nFAILED: %s: default_tuning() gives variant %d, not 0\n", prec, t.variant);
    failed++;
  }
  s = SV(new_setup)(64, PFFFT_REAL);
  if (!s || strcmp(SV(variant_in_use)(s), def) != 0) {
    printf("\nFAILED: %s: new_setup() does not run %s\n", prec, def);
    failed++;
  }
  SV(destroy_setup)(s);
  if (expect_default && strcmp(def, expect_default) != 0) {
    printf("\nFAILED: %s: this CPU gets %s, expected %s\n", prec, def, expect_default);
    failed++;
  }
  /* the variants this CPU runs; the first (the baseline) runs everywhere */
  for (k = 1; k <= n; k++) {
    t.variant = k;
    s = SV(new_setup_tuned)(64, PFFFT_REAL, &t);
    if (s && strcmp(SV(variant_in_use)(s), SV(variant_name)(k)) != 0) {
      printf("\nFAILED: %s: variant=%d runs %s\n", prec, k, SV(variant_in_use)(s));
      failed++;
    }
    if (s) run[nrun++] = k;
    else if (k == 1) {
      printf("\nFAILED: %s: no setup of the baseline variant\n", prec);
      failed++;
    }
    SV(destroy_setup)(s);
  }
  printf("; this CPU runs");
  for (i = 0; i < nrun; i++) printf(" %d", run[i]);
  printf("\n");
  /* simd = 0 asks for the best variant this CPU runs: the last it runs, the
     default; so does a tuning that is all zero but its size */
  if (nrun > 0 && strcmp(SV(variant_name)(run[nrun - 1]), def) != 0) {
    printf("FAILED: %s: the default %s is not the best variant this CPU runs (%s)\n", prec, def,
           SV(variant_name)(run[nrun - 1]));
    failed++;
  }
  zeroed.size = sizeof zeroed;
  s = SV(new_setup_tuned)(64, PFFFT_REAL, &zeroed);
  if (!s || strcmp(SV(variant_in_use)(s), def) != 0) {
    printf("FAILED: %s: variant=0 does not run the default %s\n", prec, def);
    failed++;
  }
  SV(destroy_setup)(s);
  SV(default_tuning)(&t, sizeof t);
  /* every variant computes the same ordered spectra: one of one variant goes
     back with another, and they agree to rounding (unordered ones need not:
     their layout is the setup's own) */
  for (i = 0; i < (int)(sizeof sizes / sizeof sizes[0]); i++) {
    int cplx;
    for (cplx = 0; cplx < 2; cplx++) {
      int N = sizes[i], len = cplx ? 2 * N : N, j;
      SV_SCALAR *x, *y[16], *z, *w;
      SV_SETUP *st[16];
      double tol = sizeof(SV_SCALAR) == 4 ? 1e-4 : 1e-12;
      if (!SV(is_valid_size)(N, cplx ? PFFFT_COMPLEX : PFFFT_REAL)) continue;
      x = (SV_SCALAR *)SV(aligned_malloc)(len * sizeof(SV_SCALAR));
      z = (SV_SCALAR *)SV(aligned_malloc)(len * sizeof(SV_SCALAR));
      w = (SV_SCALAR *)SV(aligned_malloc)(len * sizeof(SV_SCALAR));
      for (j = 0; j < len; j++) x[j] = (SV_SCALAR)(((j * 7919) % 1009) / 1009.0 - 0.5);
      for (a = 0; a < nrun; a++) {
        t.variant = run[a];
        st[a] = SV(new_setup_tuned)(N, cplx ? PFFFT_COMPLEX : PFFFT_REAL, &t);
        y[a] = (SV_SCALAR *)SV(aligned_malloc)(len * sizeof(SV_SCALAR));
        SV(transform_ordered)(st[a], x, y[a], w, PFFFT_FORWARD);
      }
      for (a = 0; a < nrun; a++) {
        for (b = 0; b < nrun; b++) {
          double err = 0, ref = 0;
          SV(transform_ordered)(st[b], y[a], z, w, PFFFT_BACKWARD);
          for (j = 0; j < len; j++) {
            double d = z[j] - (double)N * x[j];
            err += d * d;
            ref += (double)N * x[j] * (double)N * x[j];
          }
          if (!(err <= tol * tol * ref)) {
            printf("FAILED: %s %s N=%d: forward with %s, backward with %s: error %.3g\n", prec,
                   cplx ? "cplx" : "real", N, SV(variant_name)(run[a]), SV(variant_name)(run[b]),
                   sqrt(err / ref));
            failed++;
          }
          err = ref = 0;
          for (j = 0; j < len; j++) {
            double d = (double)y[a][j] - y[b][j];
            err += d * d;
            ref += (double)y[b][j] * y[b][j];
          }
          if (!(err <= tol * tol * ref)) {
            printf("FAILED: %s %s N=%d: the spectra of %s and %s differ by %.3g\n", prec, cplx ? "cplx" : "real", N,
                   SV(variant_name)(run[a]), SV(variant_name)(run[b]), sqrt(err / ref));
            failed++;
          }
        }
      }
      for (a = 0; a < nrun; a++) {
        SV(destroy_setup)(st[a]);
        SV(aligned_free)(y[a]);
      }
      SV(aligned_free)(x);
      SV(aligned_free)(z);
      SV(aligned_free)(w);
    }
  }
  return failed;
}
