/* The setup functions return NULL, and free what they allocated, when an
   allocation fails. The library's sources are compiled into this program with
   malloc and free replaced, so that any one allocation can be made to fail:
   the C ones here, pffft.cpp, which is C++, in test_alloc_fail_pffft.cpp. */

/* The aligned allocators and pffastconv_new_setup() also return NULL for a size
   that is too large, without an allocation. */

/* before the #defines below, which must rename only the library's calls */
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include "test_alloc_fail.h"

static int fail_at; /* the allocation that fails, counted from 1; 0: none */
static int calls;   /* allocations so far */
static int live;    /* blocks allocated and not freed */

void *test_malloc(size_t n) {
  void *p;
  if (++calls == fail_at) return NULL;
  p = malloc(n);
  if (p) ++live;
  return p;
}

void test_free(void *p) {
  if (p) --live;
  free(p);
}

#define malloc test_malloc
#define free test_free
#define PFFFT_COMMON_NO_DOUBLE /* only pffft.cpp (test_alloc_fail_pffft.cpp) */
#include "pffft_common.c"
#include "pffastconv.c"
#undef malloc
#undef free

/* Makes each allocation of new_setup() fail in turn, until one call needs no
   more allocations than it got. Returns the number of failures. */
static int test(const char *name, void *(*new_setup)(void), void (*destroy)(void *)) {
  int errors = 0;
  for (fail_at = 1; ; ++fail_at) {
    void *s;
    calls = 0;
    live = 0;
    s = new_setup();
    if (calls < fail_at) {
      if (!s) { printf("%s: NULL without a failed allocation\n", name); ++errors; }
      destroy(s);
      if (live) { printf("%s: %d blocks left after destroy\n", name, live); ++errors; }
      printf("%s: %d allocations, each failed in turn\n", name, fail_at - 1);
      return errors;
    }
    if (s) { printf("%s: allocation %d failed, but it returned a setup\n", name, fail_at); ++errors; destroy(s); }
    if (live) { printf("%s: allocation %d failed, %d blocks leaked\n", name, fail_at, live); ++errors; }
  }
}

static void *new_real(void) { return pffft_new_setup(1024, PFFFT_REAL); }
static void *new_complex(void) { return pffft_new_setup(1024, PFFFT_COMPLEX); }
/* a caller's own tuning */
static void *new_tuned(void) {
  pffft_tuning_t t;
  pffft_default_tuning(&t, sizeof t);
  t.split_max_real = 1024;
  return pffft_new_setup_tuned(4096, PFFFT_REAL, &t);
}
static void destroy_pffft(void *s) { pffft_destroy_setup((PFFFT_Setup *)s); }

static void *new_conv(void) {
  static const float h[8] = { 1 };
  int blockLen = 64;
  return pffastconv_new_setup(h, 8, &blockLen, 0);
}
static void destroy_conv(void *s) { pffastconv_destroy_setup((PFFASTCONV_Setup *)s); }

/* sizes that the library must reject before it allocates */
static int test_too_large(void) {
  static const float h[1] = { 1 };
  static const int all_flags[3] = { 0, PFFASTCONV_CPLX_INP_OUT, PFFASTCONV_CPLX_INP_OUT | PFFASTCONV_CPLX_SINGLE_FFT };
  int errors = 0;
  size_t less;
  int f;
  fail_at = 0;
  calls = 0;
  for (less = 0; less < EXTRA_BYTES_FOR_ALIGNMENT_AND_A_POINTER; ++less) {
    void *p = pffft_aligned_malloc(SIZE_MAX - less);
    if (p) { printf("pffft_aligned_malloc(SIZE_MAX - %d) returned a block\n", (int)less); ++errors; pffft_aligned_free(p); }
  }
  for (f = 0; f < 3; ++f) {
    static const int lengths[3] = { (1 << 26) + 1, 1 << 30, INT_MAX };
    int k;
    for (k = 0; k < 3; ++k) {
      int blockLen = lengths[k];
      if (pffastconv_new_setup(h, 1, &blockLen, all_flags[f])) { printf("pffastconv_new_setup: block length %d accepted\n", lengths[k]); ++errors; }
      /* the filter is not read */
      blockLen = 64;
      if (pffastconv_new_setup(h, lengths[k], &blockLen, all_flags[f])) { printf("pffastconv_new_setup: filter length %d accepted\n", lengths[k]); ++errors; }
    }
  }
  if (calls) { printf("too large sizes: %d allocations\n", calls); ++errors; }
  return errors;
}

int main(void) {
  int errors = 0;
  errors += test("pffft_new_setup real", new_real, destroy_pffft);
  errors += test("pffft_new_setup complex", new_complex, destroy_pffft);
  errors += test("pffft_new_setup_tuned", new_tuned, destroy_pffft);
  errors += test("pffastconv_new_setup", new_conv, destroy_conv);
  errors += test_too_large();
  printf("%s\n", errors ? "FAILED" : "passed");
  return errors ? 1 : 0;
}
