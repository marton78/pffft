/* One precision of test_pffft_align16.c, included with AL(name) the pffft_
   or the pffftd_ names. Returns the number of failures; adds to *tested the
   variants it tested. any16: every variant takes 16-byte buffers (float). */


/* allocates n scalars at off bytes past a 64-byte boundary */
static AL_SCALAR *AL(al16_alloc)(size_t n, int off) {
  char *p = (char *)AL(aligned_malloc)(n * sizeof(AL_SCALAR) + 128);
  return p ? (AL_SCALAR *)(p + off) : NULL;
}
static void AL(al16_free)(AL_SCALAR *p, int off) {
  if (p) AL(aligned_free)((char *)p - off);
}

/* all the calls on buffers at off, the results into res[NOPS] */
static void AL(al16_pass)(AL_SETUP *s, int n, int cplx, int off, int nullwork, AL_SCALAR **res) {
  int len = cplx ? 2 * n : n, k;
  size_t bytes = (size_t)len * sizeof(AL_SCALAR);
  AL_SCALAR *x = AL(al16_alloc)(len, off), *y = AL(al16_alloc)(len, off), *z = AL(al16_alloc)(len, off);
  AL_SCALAR *h = AL(al16_alloc)(len, off), *w = nullwork ? NULL : AL(al16_alloc)(len, off);
  if (!x || !y || !z || !h || (!nullwork && !w)) {
    printf("FAILED: out of memory at n=%d\n", n);
    exit(1);
  }
  for (k = 0; k < len; ++k) {
    x[k] = (AL_SCALAR)(((unsigned)k * 7919u) % 1000u) / 1000 - (AL_SCALAR)0.5;
    h[k] = (AL_SCALAR)(((unsigned)k * 104729u) % 977u) / 977 - (AL_SCALAR)0.5;
  }
  AL(transform)(s, x, y, w, PFFFT_FORWARD); memcpy(res[0], y, bytes);
  memcpy(z, y, bytes);
  AL(transform)(s, z, y, w, PFFFT_BACKWARD); memcpy(res[1], y, bytes);
  AL(transform_ordered)(s, x, y, w, PFFFT_FORWARD); memcpy(res[2], y, bytes);
  memcpy(z, y, bytes);
  AL(transform_ordered)(s, z, y, w, PFFFT_BACKWARD); memcpy(res[3], y, bytes);
  memcpy(y, x, bytes);
  AL(transform_ordered)(s, y, y, w, PFFFT_FORWARD); memcpy(res[4], y, bytes); /* in place */
  AL(transform)(s, x, z, w, PFFFT_FORWARD);
  AL(zreorder)(s, z, y, PFFFT_FORWARD); memcpy(res[5], y, bytes);
  memcpy(x, y, bytes);
  AL(zreorder)(s, x, y, PFFFT_BACKWARD); memcpy(res[6], y, bytes);
  AL(transform)(s, h, x, w, PFFFT_FORWARD); /* x and z: two unordered spectra */
  memset(y, 0, bytes);
  AL(zconvolve_accumulate)(s, x, z, y, (AL_SCALAR)0.5); memcpy(res[7], y, bytes);
  AL(zconvolve_scale)(s, x, z, y, (AL_SCALAR)0.5); memcpy(res[8], y, bytes);
  AL(zconvolve)(s, x, z, y); memcpy(res[9], y, bytes);
  memset(y, 0, bytes);
  if (!cplx && AL(zconvert_zp)(s, z, h, (AL_SCALAR)0.25) == 0) AL(zconvolve_zp)(s, x, h, y);
  memcpy(res[10], y, bytes);
  AL(al16_free)(x, off); AL(al16_free)(y, off); AL(al16_free)(z, off); AL(al16_free)(h, off); AL(al16_free)(w, off);
}

static int AL_FN(const char *prec, int any16, int *tested) {
  /* x86-64, where the AVX variant takes them: up to sizes that split by
     default too; elsewhere short ones (the split tuning below splits them) */
  static const int sizes[] = {32, 64, 96, 160, 480, 1024, 4000
#if defined(__x86_64__) || defined(_M_X64)
    , 960, 1920, 65536, 100000, 1048576
#endif
  };
  /* the offsets past a 64-byte boundary: 16, and on 32-bit Arm 8 for
     float, the alignment its NEON and Helium vectors have and its contract there */
  static const int offs[] = {16
#if defined(__arm__) && !defined(__aarch64__)
    , 8
#endif
  };
  const int noffs = any16 ? (int)(sizeof offs / sizeof offs[0]) : 1;
  int failed = 0, k, i, c, split, op, mode, o;
  for (k = 1; AL(variant_name)(k); k++) {
    const char *name = AL(variant_name)(k);
    pffft_tuning_t t;
    /* double: SSE2, and every variant above the baseline of a build that
       dispatches (their AVX vectors are aligned to 16 bytes); not an AVX
       baseline, which needs 32 */
    if (!any16 && k == 1 && strcmp(name, "SSE2") != 0) {
      printf("%s variant %d (%s): needs 32-byte buffers, not tested\n", prec, k, name);
      continue;
    }
    AL(default_tuning)(&t, sizeof t);
    t.variant = k;
    {
      AL_SETUP *probe = AL(new_setup_tuned)(64, PFFFT_REAL, &t);
      if (!probe) {
        printf("%s variant %d (%s): this CPU cannot run it\n", prec, k, name);
        continue;
      }
      AL(destroy_setup)(probe);
    }
    for (split = 0; split < 2; split++) {
      if (split) t.split_max_real = t.split_max_complex = 1024;
      for (c = 0; c < 2; c++) {
        for (i = 0; i < (int)(sizeof sizes / sizeof sizes[0]); i++) {
          int n = sizes[i], len = c ? 2 * n : n;
          AL_SCALAR *ref[NOPS], *got[NOPS];
          AL_SETUP *s;
          if (!AL(is_valid_size)(n, c ? PFFFT_COMPLEX : PFFFT_REAL)) continue;
          printf("%s %s %s n=%d%s\n", prec, name, c ? "cplx" : "real", n, split ? " split" : "");
          s = AL(new_setup_tuned)(n, c ? PFFFT_COMPLEX : PFFFT_REAL, &t);
          for (op = 0; op < NOPS; op++) {
            ref[op] = (AL_SCALAR *)calloc((size_t)len, sizeof(AL_SCALAR));
            got[op] = (AL_SCALAR *)calloc((size_t)len, sizeof(AL_SCALAR));
            if (!ref[op] || !got[op]) {
              printf("FAILED: out of memory at n=%d\n", n);
              exit(1);
            }
          }
          AL(al16_pass)(s, n, c, 0, 0, ref);
          for (o = 0; o < noffs; o++) {
            /* work=NULL puts the scratch on the stack: up to 256 KiB */
            for (mode = 0; mode < (len * (int)sizeof(AL_SCALAR) <= 262144 ? 2 : 1); mode++) {
              AL(al16_pass)(s, n, c, offs[o], mode, got);
              for (op = 0; op < NOPS; op++) {
                if (memcmp(ref[op], got[op], (size_t)len * sizeof(AL_SCALAR)) != 0) {
                  printf("FAILED: %s %s %s n=%d%s: call %d differs on %d-byte buffers%s\n", prec, name,
                         c ? "cplx" : "real", n, split ? " split" : "", op, offs[o], mode ? " (work NULL)" : "");
                  failed++;
                }
              }
            }
          }
          for (op = 0; op < NOPS; op++) {
            free(ref[op]);
            free(got[op]);
          }
          AL(destroy_setup)(s);
        }
      }
    }
    printf("%s variant %d (%s): buffers aligned to %s bytes give the same bits\n", prec, k, name,
           noffs > 1 ? "16 and 8" : "16");
    (*tested)++;
  }
  return failed;
}
