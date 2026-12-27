/* One precision of test_in_place.c, included with IP(name) the pffft_ or the pffftd_ names. */

/* The four transforms of a setup: each out of place and in place, with the work array and without
   it. Returns the number of those whose bits are not the bits of the transform out of place with
   the work array. a[0] is the input, a[1] to a[3] are other arrays of the same length. */
static int IP(check_setup)(const IP_SETUP *s, IP_SCALAR *const *a, size_t bytes, const char *what,
                           int n, const char *kind) {
  IP_SCALAR *expected = a[1], *y = a[2];
  int failed = 0;
  for (int ordered = 0; ordered <= 1; ++ordered) {
    void (*transform)(const IP_SETUP *, const IP_SCALAR *, IP_SCALAR *, IP_SCALAR *,
                      pffft_direction_t) = ordered ? IP(transform_ordered) : IP(transform);
    for (int backward = 0; backward <= 1; ++backward) {
      const pffft_direction_t direction = backward ? PFFFT_BACKWARD : PFFFT_FORWARD;
      transform(s, a[0], expected, a[3], direction);
      for (int form = 0; form < 3; ++form) {
        /* out of place without work, in place with work, in place without work */
        const int in_place = form != 0, with_work = form == 1;
        memcpy(y, a[0], bytes);
        memset(a[3], 0xff, bytes); /* NaN: a transform must not read the work array first */
        transform(s, in_place ? y : a[0], y, with_work ? a[3] : NULL, direction);
        if (memcmp(y, expected, bytes) == 0) continue;
        printf("%s %s %d, %s, %s%s, %s, work %s: other bits than out of place with work\n", what,
               kind, n, IP(variant_in_use)(s), ordered ? "ordered " : "",
               backward ? "backward" : "forward", in_place ? "in place" : "out of place",
               with_work ? "given" : "NULL");
        ++failed;
      }
    }
  }
  return failed;
}

/* All lengths, tunings and variants. Returns the number of failures. */
static int IP(check_in_place)(const char *precision) {
  int failed = 0, setups = 0;
  IP_SCALAR *a[4];
  for (int cplx = 0; cplx <= 1; ++cplx) {
    const pffft_transform_t transform = cplx ? PFFFT_COMPLEX : PFFFT_REAL;
    for (int n = 1; n <= MAX_LENGTH; ++n) {
      const size_t len = (size_t)n * (cplx ? 2 : 1), bytes = len * sizeof(IP_SCALAR);
      if (!IP(is_valid_size)(n, transform)) continue;
      for (int k = 0; k < 4; ++k) {
        a[k] = (IP_SCALAR *)IP(aligned_malloc)(bytes);
        if (!a[k]) {
          printf("out of memory\n");
          exit(1);
        }
      }
      for (size_t k = 0; k < len; ++k)
        a[0][k] = (IP_SCALAR)(((unsigned)k * 7919u + 13u) % 1009u) / 1009 - (IP_SCALAR)0.5;
      for (int variant = 1; IP(variant_name)(variant); ++variant) {
        for (int c = 0; c < NCHANGES; ++c) {
          char what[80];
          pffft_tuning_t t;
          IP_SETUP *s;
          IP(default_tuning)(&t, sizeof t);
          change_tuning(&t, &changes[c], variant);
          s = IP(new_setup_tuned)(n, transform, &t);
          if (!s) continue; /* this CPU cannot run the variant */
          snprintf(what, sizeof what, "%s, %s:", precision, changes[c].name);
          failed += IP(check_setup)(s, a, bytes, what, n, cplx ? "complex" : "real");
          IP(destroy_setup)(s);
          ++setups;
        }
      }
      for (int k = 0; k < 4; ++k) IP(aligned_free)(a[k]);
    }
  }
  printf("%s: %d setups\n", precision, setups);
  if (!setups) ++failed;
  return failed;
}
