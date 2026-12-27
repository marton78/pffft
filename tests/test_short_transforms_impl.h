/* One precision of test_short_transforms.c, included with SH(name) the pffft_ or the pffftd_ names,
   and SH_ALIGN the alignment in bytes that the transforms need at most. */

typedef struct SH(arrays) {
  SH_SCALAR *input, *expected, *output, *work, *unwritten;
  size_t bytes;
} SH(arrays);

/* An array that is aligned to SH_ALIGN bytes, but not to more. There is room for a vector before
   and after it. */
static SH_SCALAR *SH(new_array)(size_t bytes) {
  char *p = (char *)SH(aligned_malloc)(bytes + 2 * SH_ALIGN);
  if (!p) {
    printf("out of memory\n");
    exit(1);
  }
  return (SH_SCALAR *)(p + SH_ALIGN);
}
static void SH(free_array)(SH_SCALAR *a) { SH(aligned_free)((char *)a - SH_ALIGN); }

/* All transforms of the setup s against those of `general`. Returns the number of failures.
   *own: whether s has functions of its own: no transform of s wrote to the work array, but all of
   `general` did. */
static int SH(check_setup)(const SH_SETUP *s, const SH_SETUP *general, const SH(arrays) *a,
                           const char *what, int *own) {
  int failed = 0;
  *own = 1;
  for (int form = 0; form < 16; ++form) {
    const int ordered = form & 1, in_place = form & 4, with_work = form & 8;
    const pffft_direction_t direction = form & 2 ? PFFFT_BACKWARD : PFFFT_FORWARD;
    void (*transform)(const SH_SETUP *, const SH_SCALAR *, SH_SCALAR *, SH_SCALAR *,
                      pffft_direction_t) = ordered ? SH(transform_ordered) : SH(transform);
    const SH_SCALAR *input = in_place ? a->output : a->input;

    memcpy(a->work, a->unwritten, a->bytes);
    transform(general, a->input, a->expected, a->work, direction);
    if (memcmp(a->work, a->unwritten, a->bytes) == 0) *own = 0;
    memcpy(a->work, a->unwritten, a->bytes);
    memcpy(a->output, a->input, a->bytes);
    transform(s, input, a->output, with_work ? a->work : NULL, direction);
    if (with_work && memcmp(a->work, a->unwritten, a->bytes) != 0) *own = 0;
    if (memcmp(a->output, a->expected, a->bytes) != 0) {
      printf("\n%s, %s%s, %s, work %s: other bits than the general code", what,
             ordered ? "ordered " : "", direction == PFFFT_FORWARD ? "forward" : "backward",
             in_place ? "in place" : "out of place", with_work ? "given" : "NULL");
      ++failed;
    }
  }
  return failed;
}

/* All lengths and variants. Returns the number of failures. */
static int SH(check_short)(const char *precision) {
  int failed = 0, setups = 0;
  for (int variant = 1; SH(variant_name)(variant); ++variant) {
    for (int cplx = 0; cplx <= 1; ++cplx) {
      const pffft_transform_t transform = cplx ? PFFFT_COMPLEX : PFFFT_REAL;
      const char *kind = cplx ? "complex" : "real";
      printf("%s %s, %s, functions of their own:", precision, SH(variant_name)(variant), kind);
      for (int n = 1; n <= MAX_LENGTH; ++n) {
        const size_t len = (size_t)n * (cplx ? 2 : 1), bytes = len * sizeof(SH_SCALAR);
        pffft_tuning_t t;
        SH_SETUP *s, *general;
        SH(arrays) a;
        SH_SCALAR *copy;
        char what[80];
        int own;
        if (!SH(is_valid_size)(n, transform)) continue;
        SH(default_tuning)(&t, sizeof t);
        t.variant = variant;
        s = SH(new_setup_tuned)(n, transform, &t);
        t.prefetch_min_real = t.prefetch_min_complex = 0;
        t.whole_lines_min_real = t.whole_lines_min_complex = 0;
        general = SH(new_setup_tuned)(n, transform, &t);
        if (!s || !general) break; /* this CPU cannot run the variant */

        a.bytes = bytes;
        a.input = SH(new_array)(bytes);
        a.expected = SH(new_array)(bytes);
        a.output = SH(new_array)(bytes);
        a.work = SH(new_array)(bytes);
        a.unwritten = SH(new_array)(bytes);
        copy = SH(new_array)(bytes);
        for (size_t k = 0; k < len; ++k) {
          a.input[k] = (SH_SCALAR)(((unsigned)k * 7919u + 13u) % 1009u) / 1009 - (SH_SCALAR)0.5;
          a.unwritten[k] = 12345;
        }
        memcpy(copy, a.input, bytes);

        snprintf(what, sizeof what, "%s %s, %s %d", precision, SH(variant_name)(variant), kind, n);
        failed += SH(check_setup)(s, general, &a, what, &own);
        if (own) printf(" %d", n);
        /* each table has complex 16. Without this check, a setup that never takes the functions would
           pass, and so would a `general` that takes them. */
        if (cplx && n == 16 && !own && expect_functions(SH(variant_name)(variant))) {
          printf("\n%s: no function of its own", what);
          ++failed;
        }
        if (memcmp(copy, a.input, bytes) != 0) {
          printf("\n%s: a transform out of place changed its input", what);
          ++failed;
        }

        SH(free_array)(a.input);
        SH(free_array)(a.expected);
        SH(free_array)(a.output);
        SH(free_array)(a.work);
        SH(free_array)(a.unwritten);
        SH(free_array)(copy);
        SH(destroy_setup)(s);
        SH(destroy_setup)(general);
        ++setups;
      }
      printf("\n");
    }
  }
  if (!setups) {
    printf("%s: no setups\n", precision);
    ++failed;
  }
  return failed;
}
