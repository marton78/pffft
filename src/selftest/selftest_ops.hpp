// Copyright (c) 2026 Marton Danoczy
// SPDX-License-Identifier: NCL

// Internal: the operations of the SIMD backend (VNMADD, Wide::add, ...) that the
// self-test in selftest_simd.hpp does not cover otherwise, on numbered
// lanes: with four lanes the rest of them, with eight all; the wide ones and
// the pairs where the backend has them, but not the prefetch, which has no
// result.

#ifndef PFFFT_SELFTEST_SELFTEST_OPS_HPP
#define PFFFT_SELFTEST_SELFTEST_OPS_HPP

#include "../fft/layout.hpp"
#include "../pffft_config.h"
#include "../simd/pf_backend.h"

#include <cstdio>

namespace {

template <class L> struct OpsTest
{
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Union  = Union_t<L>;
  using Scalar = Scalar_t<L>;

  // the number of lanes that are wrong; a line on stderr for each
  int errors()
  {
    // volatile, so that the operations run: the compiler would compute the
    // results of constants itself
    const volatile Scalar one = 1;
    x[0]                      = one;
    for (int k = 1; k < 8 * L::lanes; ++k) x[k] = x[k - 1] + one;
    // x is aligned to 64 bytes
    bool wrong = false;
    for (int k = 0; k <= 64; ++k)
      wrong =
          wrong || VALIGNED(reinterpret_cast<const char*>(x) + k) != (k % Ops::buffer_align == 0);
    if (wrong) {
      fprintf(stderr, "VALIGNED is wrong\n");
      ++numErrs;
    }
    if constexpr (L::lanes == 4) four_lanes();
    else eight_lanes();
    if constexpr (L::load_by_pairs) pairs();
    if constexpr (L::has_wide) wide();
    return numErrs;
  }

  // lane k of op's result; some backends' division and square root are not
  // exact
  NEVER_INLINE(void) expect(const char* op, int k, Scalar got, int want)
  {
    const Scalar d = got - Scalar(want);
    if (!(d * d < x[0] / x[31])) {
      fprintf(stderr, "%s: lane %d is %f, expected %d\n", op, k, got, want);
      ++numErrs;
    }
  }

  // the first n lanes of op's result
  NEVER_INLINE(void) expect(const char* op, const Scalar* got, const int* want, int n)
  {
    for (int k = 0; k < n; ++k) expect(op, k, got[k], want[k]);
  }

  template <int N> void expect(const char* op, const Scalar* got, const int (&want)[N])
  {
    expect(op, got, want, N);
  }

  template <int N> void expect(const char* op, Vec v, const int (&want)[N])
  {
    static_assert(N == L::lanes, "one expected value for each lane");
    expect_vector(op, v, want);
  }

  // Out of line, so that the operation has to give a whole vector. In line, the
  // compiler takes the lanes from where they are before it puts them together,
  // and an error of that step stays hidden.
  NEVER_INLINE(void) expect_vector(const char* op, const Vec& v, const int* want)
  {
    Union u;
    u.v = v;
    expect(op, u.f, want, L::lanes);
  }

  void four_lanes()
  {
    const Vec a = VLOAD_ALIGNED(x), b = VLOAD_ALIGNED(x + 4), c = VLOAD_ALIGNED(x + 8);
    expect("VLOAD_ALIGNED", b, {5, 6, 7, 8});
    expect("VLOAD_UNALIGNED", VLOAD_UNALIGNED(x + 1), {2, 3, 4, 5});
    expect("VNMADD", VNMADD(a, b, c), {4, -2, -10, -20});
    expect("VSET_LANE0", VSET_LANE0(a, x[8]), {9, 2, 3, 4});
    expect("VSWAPHL", VSWAPHL(a, b), {5, 6, 3, 4});
    expect("VREV_S", VREV_S(a), {4, 3, 2, 1});
    expect("VREV_C", VREV_C(a), {3, 4, 1, 2});
#ifndef PFFFT_PRECISION_DOUBLE
    VSTORE_UNALIGNED(out + 1, a);
    expect("VSTORE_UNALIGNED", out + 1, {1, 2, 3, 4});
    expect("VDIV", VDIV(VMUL(a, b), b), {1, 2, 3, 4});
    expect("VSQRT", VSQRT(VMUL(b, b)), {5, 6, 7, 8});
#endif
  }

  void eight_lanes()
  {
    const Vec a = VLOAD_ALIGNED(x), b = VLOAD_ALIGNED(x + 8), c = VLOAD_ALIGNED(x + 16);
    expect("VLOAD_ALIGNED", b, {9, 10, 11, 12, 13, 14, 15, 16});
    expect("VLOAD_UNALIGNED", VLOAD_UNALIGNED(x + 1), {2, 3, 4, 5, 6, 7, 8, 9});
    expect("VZERO", VZERO(), {0, 0, 0, 0, 0, 0, 0, 0});
    expect("LD_PS1", LD_PS1(x[4]), {5, 5, 5, 5, 5, 5, 5, 5});
    expect("VADD", VADD(a, b), {10, 12, 14, 16, 18, 20, 22, 24});
    expect("VSUB", VSUB(VADD(a, a), b), {-7, -6, -5, -4, -3, -2, -1, 0});
    expect("VMUL", VMUL(a, b), {9, 20, 33, 48, 65, 84, 105, 128});
    expect("VMADD", VMADD(a, b, c), {26, 38, 52, 68, 86, 106, 128, 152});
    expect("VNMADD", VNMADD(a, b, c), {8, -2, -14, -28, -44, -62, -82, -104});

    Vec p, q;
    if constexpr (!L::interleaved_access) {  // else the backend does not have these
      expect("VSWAPHL", VSWAPHL(a, b), {9, 10, 11, 12, 5, 6, 7, 8});
      INTERLEAVE2(a, b, p, q);
      expect("INTERLEAVE2 lo", p, {1, 9, 2, 10, 3, 11, 4, 12});
      expect("INTERLEAVE2 hi", q, {5, 13, 6, 14, 7, 15, 8, 16});
      UNINTERLEAVE2(a, b, p, q);
      expect("UNINTERLEAVE2 even", p, {1, 3, 5, 7, 9, 11, 13, 15});
      expect("UNINTERLEAVE2 odd", q, {2, 4, 6, 8, 10, 12, 14, 16});
    }
    Vec two[2];
    INTERLEAVE2_AT(a, b, two, 0);
    expect("INTERLEAVE2_AT lo", two[0], {1, 9, 2, 10, 3, 11, 4, 12});
    expect("INTERLEAVE2_AT hi", two[1], {5, 13, 6, 14, 7, 15, 8, 16});
    UNINTERLEAVE2_AT(two, 0, p, q);
    expect("UNINTERLEAVE2_AT even", p, {1, 2, 3, 4, 5, 6, 7, 8});
    expect("UNINTERLEAVE2_AT odd", q, {9, 10, 11, 12, 13, 14, 15, 16});

    Vec rows[16], back[16], r[8];  // 8 rows, one vector apart
    for (int s = 0; s < 8; ++s) rows[2 * s] = VLOAD_ALIGNED(x + 8 * s);
    VLOAD_TRANSPOSE8(rows, 2, r[0], r[1], r[2], r[3], r[4], r[5], r[6], r[7]);
    for (int s = 0; s < 8; ++s)
      for (int k = 0; k < 8; ++k) expect("VLOAD_TRANSPOSE8", k, lane(r[s], k), 8 * k + s + 1);
    VSTORE_TRANSPOSE8(back, 2, r[0], r[1], r[2], r[3], r[4], r[5], r[6], r[7]);
    for (int s = 0; s < 8; ++s)
      for (int k = 0; k < 8; ++k)
        expect("VSTORE_TRANSPOSE8", k, lane(back[2 * s], k), 8 * s + k + 1);
    if constexpr (L::has_real) eight_lanes_real();
  }

  // what the steps of the real transforms with eight lanes need (steps_real8.hpp)
  void eight_lanes_real()
  {
    expect("shift_in", Ops::shift_in(VLOAD_ALIGNED(x), x[8]), {2, 3, 4, 5, 6, 7, 8, 9});
    Vec p, q;
    Ops::template load_pairs<false>(x + 2, p, q);
    expect("load_pairs first", p, {3, 5, 7, 9, 11, 13, 15, 17});
    expect("load_pairs second", q, {4, 6, 8, 10, 12, 14, 16, 18});
    Ops::template load_pairs<true>(x + 2, p, q);
    expect("load_pairs reversed, first", p, {17, 15, 13, 11, 9, 7, 5, 3});
    expect("load_pairs reversed, second", q, {18, 16, 14, 12, 10, 8, 6, 4});
    store_pairs<0>();
    store_pairs<1>();
    store_pairs<2>();
    store_pairs<3>();
    store_pairs<4>();
    store_pairs<5>();
    store_pairs<6>();
    store_pairs<7>();
    block8<false>();
    block8<true>();
  }

  template <int Group> void store_pairs()
  {
    const Vec                        a = VLOAD_ALIGNED(x), b = VLOAD_ALIGNED(x + 8);
    alignas(Ops::stack_align) Scalar y[18];
    Ops::template store_pairs<Group, false>(y + 2, a, b);
    expect("store_pairs", y + 2, {1, 9, 2, 10, 3, 11, 4, 12, 5, 13, 6, 14, 7, 15, 8, 16});
    Ops::template store_pairs<Group, true>(y + 2, a, b);
    expect("store_pairs reversed", y + 2, {8, 16, 7, 15, 6, 14, 5, 13, 4, 12, 3, 11, 2, 10, 1, 9});
  }

  template <bool From1> void block8()
  {
    struct
    {
      Vec r0, i0, r1, i1, r2, i2, r3, i3, r4, i4, r5, i5, r6, i6, r7, i7;
    } b;

    Vec rows[16], back[16];
    for (int s = 0; s < 16; ++s) {
      rows[s] = VADD(VLOAD_ALIGNED(x + 8 * (s % 8)), LD_PS1(Scalar(s / 8 * 64)));
      back[s] = VZERO();
    }
    Ops::template load_block8<From1>(rows, b);
    const Vec* column = &b.r0;
    for (int s = 0; s < 16; ++s)
      for (int k = 0; k < 8; ++k) {
        const int row = 2 * k + s % 2;
        expect("load_block8", k, lane(column[s], k), From1 && k == 0 ? 0 : 8 * row + s / 2 + 1);
      }
    Ops::template store_block8<From1>(back, b);
    for (int s = 0; s < 16; ++s)
      for (int k = 0; k < 8; ++k)
        expect("store_block8", k, lane(back[s], k), From1 && s < 2 ? 0 : 8 * s + k + 1);
  }

  static Scalar lane(Vec v, int k)
  {
    Union u;
    u.v = v;
    return u.f[k];
  }

  void pairs()
  {
    const Vec a = VLOAD_ALIGNED(x), b = VLOAD_ALIGNED(x + 4);
    Vec       p, q;
    Ops::pairs(a, b, p, q);
    expect("pairs lo", p, {1, 5, 3, 7});
    expect("pairs hi", q, {2, 6, 4, 8});
    Ops::store_pair_lo(out, a);
    expect("store_pair_lo", out, {1, 2});
    Ops::store_pair_hi(out, a);
    expect("store_pair_hi", out, {3, 4});
    expect("load_pairs", Ops::load_pairs(x + 6, x + 2), {7, 8, 3, 4});
  }

  void wide()
  {
    using Wide = Wide_t<L>;

    const Scalar *const a = x, *const b = x + 8, *const c = x + 16;
    Wide::store(out + 1, Wide::load(x + 1));
    expect("Wide::load, Wide::store", out + 1, {2, 3, 4, 5, 6, 7, 8, 9});
    Wide::store(out, Wide::add(Wide::load(a), Wide::load(b)));
    expect("Wide::add", out, {10, 12, 14, 16, 18, 20, 22, 24});
    Wide::store(out, Wide::sub(Wide::load(b), Wide::load(a)));
    expect("Wide::sub", out, {8, 8, 8, 8, 8, 8, 8, 8});
    Wide::store(out, Wide::mul(Wide::load(a), Wide::load(b)));
    expect("Wide::mul", out, {9, 20, 33, 48, 65, 84, 105, 128});
    Wide::store(out, Wide::madd(Wide::load(a), Wide::load(b), Wide::load(c)));
    expect("Wide::madd", out, {26, 38, 52, 68, 86, 106, 128, 152});
    Wide::store(out, Wide::msub(Wide::load(a), Wide::load(b), Wide::load(c)));
    expect("Wide::msub", out, {-8, 2, 14, 28, 44, 62, 82, 104});
    Wide::store(out, Wide::nmadd(Wide::load(a), Wide::load(b), Wide::load(c)));
    expect("Wide::nmadd", out, {8, -2, -14, -28, -44, -62, -82, -104});
    Wide::store(out, Wide::load1(x + 4));
    expect("Wide::load1", out, {5, 5, 5, 5, 5, 5, 5, 5});
    Wide::store(out, Wide::set1(x[5]));
    expect("Wide::set1", out, {6, 6, 6, 6, 6, 6, 6, 6});
    Wide::store(out, Wide::lohi(Wide::load(a), Wide::load(b)));
    expect("Wide::lohi", out, {1, 2, 3, 4, 13, 14, 15, 16});
    Wide::store(out, Wide::hilo(Wide::load(a), Wide::load(b)));
    expect("Wide::hilo", out, {5, 6, 7, 8, 9, 10, 11, 12});
    Wide::store(out, Wide::swap(Wide::load(a)));
    expect("Wide::swap", out, {5, 6, 7, 8, 1, 2, 3, 4});
    Wide::store(out, Wide::permute(Wide::load(a), Wide::interleave_index()));
    expect("Wide::permute", out, {1, 5, 2, 6, 3, 7, 4, 8});

    const Vec lo = VLOAD_ALIGNED(x), hi = VLOAD_ALIGNED(x + 12);
    Wide::store(out, Wide::load2(&lo, &hi));
    expect("Wide::load2", out, {1, 2, 3, 4, 13, 14, 15, 16});
    Vec p, q;
    Wide::store2(&p, &q, Wide::load(x));
    expect("Wide::store2 lo", p, {1, 2, 3, 4});
    expect("Wide::store2 hi", q, {5, 6, 7, 8});
  }

  int numErrs = 0;
  alignas(64) Scalar x[8 * L::lanes];  // 1, 2, 3, ..
  alignas(64) Scalar out[16];
};

}  // namespace

#endif  // PFFFT_SELFTEST_SELFTEST_OPS_HPP
