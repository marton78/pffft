/* One precision of test_pffft_align16.c, included with AL(name) the pffft_
   or the pffftd_ names. Returns the number of failures; adds to *tested the
   variants it tested. */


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

static int AL_FN(const char *prec, int is_float, int *tested) {
  /* x86-64, where the AVX variant takes them: up to sizes that split by
     default too; elsewhere short ones (the split tuning below splits them).
     288 and 1152 run the passes of radix 3. The first seven have functions of
     their own on some targets (src/fft/short_lengths.hpp). */
  static const int sizes[] = {16, 32, 48, 64, 96, 128, 256, 160, 288, 480, 1024, 1152, 4000
#if defined(__x86_64__) || defined(_M_X64)
    , 960, 1920, 65536, 100000, 1048576
#endif
  };
  int failed = 0, k, i, c, tuning, op, mode, off;
  for (k = 1; AL(variant_name)(k); k++) {
    const char *name = AL(variant_name)(k);
    const int smallest = smallest_align(name, k, is_float);
    pffft_tuning_t t;
    if (smallest > 16) {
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
    /* 0: the default tuning; 1: the transforms split at 1 KiB; 2: they never split, and every
       size runs the kernels that store whole cache lines */
    for (tuning = 0; tuning < 3; tuning++) {
      const char *what = tuning == 1 ? " split" : tuning == 2 ? " whole lines" : "";
      if (tuning == 1) t.split_max_real = t.split_max_complex = 1024;
      if (tuning == 2) {
        t.split_max_real = t.split_max_complex = (size_t)-1;
        t.whole_lines_min_real = t.whole_lines_min_complex = 0;
      }
      for (c = 0; c < 2; c++) {
        for (i = 0; i < (int)(sizeof sizes / sizeof sizes[0]); i++) {
          int n = sizes[i], len = c ? 2 * n : n;
          AL_SCALAR *ref[NOPS], *got[NOPS];
          AL_SETUP *s;
          if (!AL(is_valid_size)(n, c ? PFFFT_COMPLEX : PFFFT_REAL)) continue;
          if (tuning == 2 && n > 4000) continue; /* the short ones run all these kernels */
          printf("%s %s %s n=%d%s\n", prec, name, c ? "cplx" : "real", n, what);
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
          /* off: the distance of the buffers from a 64-byte boundary, in bytes */
          for (off = 16; off >= smallest; off /= 2) {
            /* mode 1: work is NULL, and the scratch is on the stack */
            for (mode = 0; mode < (len * (int)sizeof(AL_SCALAR) <= MAX_STACK_BYTES ? 2 : 1); mode++) {
              AL(al16_pass)(s, n, c, off, mode, got);
              for (op = 0; op < NOPS; op++) {
                if (memcmp(ref[op], got[op], (size_t)len * sizeof(AL_SCALAR)) != 0) {
                  printf("FAILED: %s %s %s n=%d%s: call %d differs on %d-byte buffers%s\n", prec, name,
                         c ? "cplx" : "real", n, what, op, off, mode ? " (work NULL)" : "");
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
           smallest == 4 ? "16, 8 and 4" : smallest == 8 ? "16 and 8" : "16");
    (*tested)++;
  }
  return failed;
}
