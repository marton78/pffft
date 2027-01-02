/* benchmarks/double_double.h -- double-double arithmetic for reference values:
 * a value is hi + lo, |lo| <= half an ulp of hi, about 106 bits. After Dekker
 * and Knuth; Bailey's QD library has the same operations. The error-free
 * products need a fused multiply-add where the target has one, and Dekker's
 * splitting elsewhere.
 *
 * For accuracy.c and tests/test_twiddles.cpp: C99 and C++.
 */
#ifndef DOUBLE_DOUBLE_H
#define DOUBLE_DOUBLE_H

#include <math.h>
#include <stddef.h>

typedef struct dd {
  double hi, lo;
} dd;

typedef struct cdd {
  dd re, im;
} cdd;

static inline dd dd_make(double hi, double lo) {
  dd r;
  r.hi = hi;
  r.lo = lo;
  return r;
}

/* a + b exactly, |a| >= |b| */
static inline dd quick_two_sum(double a, double b) {
  double s = a + b;
  return dd_make(s, b - (s - a));
}

/* a + b exactly */
static inline dd two_sum(double a, double b) {
  double s = a + b, bb = s - a;
  return dd_make(s, (a - (s - bb)) + (b - bb));
}

/* a * b exactly */
static inline dd two_prod(double a, double b) {
  double p = a * b;
#if defined(FP_FAST_FMA)
  return dd_make(p, fma(a, b, -p));
#else
  const double split = 134217729.0; /* 2^27 + 1 */
  double t = split * a, ah = t - (t - a), al = a - ah;
  double u = split * b, bh = u - (u - b), bl = b - bh;
  return dd_make(p, ((ah * bh - p) + ah * bl + al * bh) + al * bl);
#endif
}

static inline dd dd_add(dd a, dd b) {
  dd s = two_sum(a.hi, b.hi), t = two_sum(a.lo, b.lo);
  s.lo += t.hi;
  s = quick_two_sum(s.hi, s.lo);
  s.lo += t.lo;
  return quick_two_sum(s.hi, s.lo);
}

static inline dd dd_neg(dd a) {
  return dd_make(-a.hi, -a.lo);
}

static inline dd dd_sub(dd a, dd b) {
  return dd_add(a, dd_neg(b));
}

static inline dd dd_mul(dd a, dd b) {
  dd p = two_prod(a.hi, b.hi);
  p.lo += a.hi * b.lo + a.lo * b.hi;
  return quick_two_sum(p.hi, p.lo);
}

static inline dd dd_div_d(dd a, double b) {
  double q1 = a.hi / b;
  dd p = two_prod(q1, b), s = two_sum(a.hi, -p.hi);
  s.lo += a.lo - p.lo;
  return quick_two_sum(q1, (s.hi + s.lo) / b);
}

static inline cdd cdd_add(cdd a, cdd b) {
  cdd r;
  r.re = dd_add(a.re, b.re);
  r.im = dd_add(a.im, b.im);
  return r;
}

static inline cdd cdd_sub(cdd a, cdd b) {
  cdd r;
  r.re = dd_sub(a.re, b.re);
  r.im = dd_sub(a.im, b.im);
  return r;
}

static inline cdd cdd_mul(cdd a, cdd b) {
  cdd r;
  r.re = dd_sub(dd_mul(a.re, b.re), dd_mul(a.im, b.im));
  r.im = dd_add(dd_mul(a.re, b.im), dd_mul(a.im, b.re));
  return r;
}

/* a * (sign * i) */
static inline cdd cdd_mul_i(cdd a, int sign) {
  cdd r;
  r.re = sign > 0 ? dd_neg(a.im) : a.im;
  r.im = sign > 0 ? a.re : dd_neg(a.re);
  return r;
}

/* cos and sin of x, 0 <= x < 7, by their series */
static inline void dd_sincos(dd x, dd *c, dd *s) {
  dd x2 = dd_mul(x, x), ts = x, tc = dd_make(1, 0);
  int k;
  *s = ts;
  *c = tc;
  for (k = 1; k < 200; k += 2) {
    ts = dd_div_d(dd_mul(ts, x2), -(double)(k + 1) * (k + 2));
    tc = dd_div_d(dd_mul(tc, x2), -(double)k * (k + 1));
    *s = dd_add(*s, ts);
    *c = dd_add(*c, tc);
    if (fabs(ts.hi) < 1e-36 && fabs(tc.hi) < 1e-36) break;
  }
}

/* 2 pi j / n in double-double, for 0 <= j <= n */
static inline dd dd_angle(size_t j, size_t n) {
  static const dd two_pi = {6.283185307179586232, 2.449293598294706e-16};
  return dd_div_d(dd_mul(two_pi, dd_make((double)j, 0)), (double)n);
}

#endif /* DOUBLE_DOUBLE_H */
