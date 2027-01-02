/* One precision of test_named_lengths.c, included with NL(name) the pffft_ or the pffftd_ names. */

/* Checks what the library says about the length n. Returns the number of failures. */
static int NL(check_length)(int n, int cplx) {
  const pffft_transform_t kind = kinds[cplx];
  const int expected = is_named(n, cplx), valid = NL(is_valid_size)(n, kind);
  const int above = NL(nearest_transform_size)(n, kind, 1);
  const int below = NL(nearest_transform_size)(n, kind, 0);
  int failed = 0;
  if (valid != expected || above != nearest_named(n, cplx, 1) ||
      below != nearest_named(n, cplx, 0)) {
    printf(NL_PRECISION ", %s %d: valid %d, next length above %d, below %d\n", kind_names[cplx], n,
           valid, above, below);
    ++failed;
  }
  if (n <= LONGEST) {
    pffft_tuning_t t;
    NL_SETUP *s = NL(new_setup)(n, kind), *tuned;
    NL(default_tuning)(&t, sizeof t);
    tuned = NL(new_setup_tuned)(n, kind, &t);
    if (!s != !expected || !tuned != !expected) {
      printf(NL_PRECISION ", %s %d: %s setup, %s tuned setup\n", kind_names[cplx], n,
             s ? "a" : "no", tuned ? "a" : "no");
      ++failed;
    }
    NL(destroy_setup)(s);
    NL(destroy_setup)(tuned);
  }
  return failed;
}

static int NL(check_lengths)(void) {
  static const int others[] = {INT_MIN, LONGEST - 1, LONGEST, LONGEST + 1, INT_MAX};
  int failed = 0;
  for (int cplx = 0; cplx <= 1; ++cplx) {
    for (int n = -64; n <= 20000; ++n) failed += NL(check_length)(n, cplx);
    for (int i = 0; i < num_named[cplx]; ++i)
      for (int d = -32; d <= 32; ++d) failed += NL(check_length)(named[cplx][i] + d, cplx);
    for (int i = 0; i < (int)(sizeof others / sizeof others[0]); ++i)
      failed += NL(check_length)(others[i], cplx);
  }
  return failed;
}

/* The size of the difference of x and factor * y, relative to x. */
static double NL(difference)(const NL_SCALAR *x, const NL_SCALAR *y, double factor, int len) {
  double diff = 0, size = 0;
  for (int i = 0; i < len; ++i) {
    const double d = x[i] - factor * y[i];
    diff += d * d;
    size += (double)x[i] * x[i];
  }
  return sqrt(diff / size);
}

/* Compares a setup with the default one of the same length. a[0] and a[1] are the input, the others
   are arrays of the same length. Returns the number of failures. */
static int NL(check_tuned)(const NL_SETUP *s, const NL_SETUP *expected, NL_SCALAR *const *a, int n,
                           int cplx, const char *what) {
  static const char *const names[] = {"forward", "backward", "zreorder", "convolution", "round trip"};
  const int len = n * (cplx + 1);
  double diff[5];
  /* without a work array, a transform takes as much memory from the stack */
  NL_SCALAR *work = sizeof(NL_SCALAR) * (size_t)len <= 256 * 1024 ? NULL : a[5];
  int failed = 0;
  NL(transform_ordered)(expected, a[0], a[2], a[5], PFFFT_FORWARD);
  NL(transform_ordered)(s, a[0], a[3], a[5], PFFFT_FORWARD);
  diff[0] = NL(difference)(a[2], a[3], 1, len);
  NL(transform_ordered)(expected, a[0], a[2], a[5], PFFFT_BACKWARD);
  NL(transform_ordered)(s, a[0], a[3], work, PFFFT_BACKWARD);
  diff[1] = NL(difference)(a[2], a[3], 1, len);
  NL(transform)(s, a[0], a[2], work, PFFFT_FORWARD);
  NL(zreorder)(s, a[2], a[3], PFFFT_FORWARD);
  NL(transform_ordered)(s, a[0], a[4], a[5], PFFFT_FORWARD);
  diff[2] = NL(difference)(a[4], a[3], 1, len);
  for (int k = 0; k < 2; ++k) { /* the convolution of a[0] and a[1], to a[2] and a[3] */
    const NL_SETUP *setup = k ? s : expected;
    NL(transform)(setup, a[0], a[4], a[5], PFFFT_FORWARD);
    NL(transform)(setup, a[1], a[5], a[2 + k], PFFFT_FORWARD);
    NL(zconvolve_scale)(setup, a[4], a[5], a[2 + k], (NL_SCALAR)1 / n);
    NL(zconvolve_accumulate)(setup, a[4], a[5], a[2 + k], (NL_SCALAR)1 / n);
    NL(transform)(setup, a[2 + k], a[2 + k], a[5], PFFFT_BACKWARD);
  }
  diff[3] = NL(difference)(a[2], a[3], 1, len);
  NL(transform)(s, a[0], a[2], a[5], PFFFT_FORWARD);
  NL(transform)(s, a[2], a[2], a[5], PFFFT_BACKWARD);
  diff[4] = NL(difference)(a[0], a[2], 1.0 / n, len);
  for (int k = 0; k < 5; ++k) {
    if (diff[k] < NL_TOLERANCE) continue;
    printf(NL_PRECISION ", %s %d, %s, %s, %s: wrong by %g\n", kind_names[cplx], n,
           NL(variant_in_use)(s), what, names[k], diff[k]);
    ++failed;
  }
  return failed;
}

/* Calls a function for each named length. The arrays have its size, and the first two have random
   numbers. Returns the sum of the results. */
static int NL(for_each_length)(int (*function)(int n, int cplx, NL_SCALAR *const *a)) {
  int sum = 0;
  for (int cplx = 0; cplx <= 1; ++cplx) {
    for (int i = 0; i < num_named[cplx]; ++i) {
      const int n = named[cplx][i], len = n * (cplx + 1);
      NL_SCALAR *a[6];
      for (int k = 0; k < 6; ++k) a[k] = (NL_SCALAR *)allocate(sizeof(NL_SCALAR) * (size_t)len);
      for (int j = 0; j < 2 * len; ++j) a[j / len][j % len] = (NL_SCALAR)next_random();
      sum += function(n, cplx, a);
      for (int k = 0; k < 6; ++k) pffft_aligned_free(a[k]);
    }
  }
  return sum;
}

/* A setup for one of the variants. Returns NULL if this CPU cannot run the variant. */
static NL_SETUP *NL(variant_setup)(int n, int cplx, int variant, const tuning_change *change) {
  pffft_tuning_t t;
  NL(default_tuning)(&t, sizeof t);
  if (change) change_tuning(&t, change);
  t.variant = variant;
  return NL(new_setup_tuned)(n, kinds[cplx], &t);
}

static int NL(check_tunings)(int n, int cplx, NL_SCALAR *const *a) {
  int failed = 0, setups = 0;
  for (int variant = 1; NL(variant_name)(variant); ++variant) {
    NL_SETUP *expected = NL(variant_setup)(n, cplx, variant, NULL);
    if (!expected) continue;
    for (int c = 0; c < NCHANGES; ++c) {
      NL_SETUP *s = NL(variant_setup)(n, cplx, variant, &changes[c]);
      if (s) failed += NL(check_tuned)(s, expected, a, n, cplx, changes[c].name);
      else ++failed;
      NL(destroy_setup)(s);
      ++setups;
    }
    NL(destroy_setup)(expected);
  }
  if (setups) return failed;
  printf(NL_PRECISION ", %s %d: no setup\n", kind_names[cplx], n);
  return failed + 1;
}

static int NL(check_named_lengths)(void) {
  const int failed = NL(check_lengths)() + NL(for_each_length)(NL(check_tunings));
  printf(NL_PRECISION ": %d real and %d complex lengths, %d failures\n", num_named[0], num_named[1],
         failed);
  return failed;
}

/* Prints a hash of each result of a setup. Only arrays of up to 256 KiB are transformed without a
   work array, as such a transform takes as much memory from the stack. */
static int NL(print_length)(int n, int cplx, NL_SCALAR *const *a) {
  const size_t bytes = sizeof(NL_SCALAR) * (size_t)n * (size_t)(cplx + 1);
  const NL_SCALAR *x = a[0], *z = a[1];
  NL_SCALAR *y = a[2], *w = a[3], *work = a[5];
  for (int variant = 1; NL(variant_name)(variant); ++variant) {
    NL_SETUP *s = NL(variant_setup)(n, cplx, variant, NULL);
    if (!s) continue;
    printf(NL_PRECISION " %s %d, %s:", kind_names[cplx], n, NL(variant_name)(variant));
    /* bit 0: backward; bit 1: ordered; bit 2: in place; bit 3: without a work array */
    for (int form = 0; form < 16; ++form) {
      const pffft_direction_t direction = form & 1 ? PFFFT_BACKWARD : PFFFT_FORWARD;
      const NL_SCALAR *in = form & 4 ? y : x;
      NL_SCALAR *given = form & 8 && bytes <= 256 * 1024 ? NULL : work;
      memcpy(y, x, bytes);
      if (form & 2) NL(transform_ordered)(s, in, y, given, direction);
      else NL(transform)(s, in, y, given, direction);
      printf(" %016llx", (unsigned long long)hash(y, bytes));
    }
    for (int form = 0; form < 2; ++form) {
      NL(zreorder)(s, x, y, form ? PFFFT_BACKWARD : PFFFT_FORWARD);
      printf(" %016llx", (unsigned long long)hash(y, bytes));
    }
    memcpy(y, x, bytes);
    NL(zconvolve_accumulate)(s, x, z, y, (NL_SCALAR)0.3);
    printf(" %016llx", (unsigned long long)hash(y, bytes));
    NL(zconvolve_scale)(s, x, z, y, (NL_SCALAR)0.3);
    printf(" %016llx", (unsigned long long)hash(y, bytes));
    if (!cplx && NL(zconvert_zp)(s, z, w, (NL_SCALAR)0.3)) {
      NL(zconvolve_zp)(s, x, w, y);
      printf(" %016llx %016llx", (unsigned long long)hash(w, bytes),
             (unsigned long long)hash(y, bytes));
    }
    printf("\n");
    NL(destroy_setup)(s);
  }
  return 0;
}

static int NL(print_bits)(void) { return NL(for_each_length)(NL(print_length)); }
