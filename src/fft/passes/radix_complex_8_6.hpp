// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief The complex passes of radix 8 and 6: `CplxPass<L, 8>` and `CplxPass<L, 6>`.

These two passes are always the last ones of a transform. `factorize_complex()` (`factors.hpp`) uses
the factor 8 or 6 at most once and puts it at the end. In the last pass, each row is only one
complex element. `ido` counts vectors, so it is 2. All twiddles are 1, so these passes do not
multiply by twiddles and ignore the argument `wa`. All distances in the input are constants: row j
of a block is at `cc + 2*j`.

`passes.hpp` calls the function `call()` of a struct, or `backward_interleaved()` for a backward
transform that needs its output interleaved. The comment of `CplxPass` in `radix.hpp` describes
these functions and `body()`. `radix_complex_2_to_5.hpp` has the passes with twiddles, and the
formula of a complex butterfly.

The output has 8 or 6 legs. Each step of the loops takes one block, 8 or 6 elements in a row, and
writes one element to each leg. The legs are `leg_size` vectors apart.

Both passes have the same kernels, for each set of the flags `PASS_PREFETCH` and `PASS_RE_IM_8`
(radix 8) or `PASS_RE_IM_6` (radix 6). With `PASS_RE_IM_*`, a 256-bit register holds one element,
[re | im] (`butterflies.hpp`). Only layouts with `L::has_wide` have these kernels.

`butterflies.hpp` explains rows, blocks and legs and the names of the variables. It also has
`store_element()`, `add_signed()` and `sub_signed()`, and the functions `wide_...()`.
`pass_policy.hpp` has the flags, `with_flags()` and the functions for prefetches. The macros, such
as `VADD`, compute with whole vectors. `simd/pf_ops.h` defines them. For example, `VMADD(a,b,c)` is
`a*b+c`, and `VNMADD(a,b,c)` is `c-a*b`.
*/

#ifndef PFFFT_FFT_PASSES_RADIX_COMPLEX_8_6_HPP
#define PFFFT_FFT_PASSES_RADIX_COMPLEX_8_6_HPP

#include "../../pffft_config.h"
#include "../../simd/pf_backend.h"
#include "../direction.hpp"
#include "../layout.hpp"
#include "../math_constants.hpp"
#include "butterflies.hpp"
#include "pass_policy.hpp"
#include "radix.hpp"

#include <cassert>
#include <cstddef>

namespace {
/**
The complex pass of radix 8, without twiddles.

The butterfly computes the DFT of 8 values, x0 to x7, by two DFTs of 4 values:

    W = exp(sign * 2*pi*i/8),  sign = -1 (forward) or +1 (backward)
    outputs 0, 2, 4, 6    the DFT of  x0+x4,  x1+x5,      x2+x6,        x3+x7
    outputs 1, 3, 5, 7    the DFT of  x0-x4, (x1-x5)*W,  (x2-x6)*W^2,  (x3-x7)*W^3

W^2 is sign*i. The multiplication by it needs no product. The real and the imaginary part of W and
of W^3 are K8 or -K8, with K8 = cos(pi/4) = 1/sqrt(2). So a multiplication by W or W^3 takes only
two products of vectors, and not four. This is possible because the direction is a template argument
of `body()`.

@tparam L  the layout
*/
template <class L> struct CplxPass<L, 8>
{
  using Ops     = Ops_t<L>;
  using Vec     = Vec_t<L>;
  using Reg     = Reg_t<L>;
  using Scalar  = Scalar_t<L>;
  using Wide    = Wide_t<L>;
  using WideVec = WideVec_t<L>;

  /**
  Whether the loop fuses the products by K8 with the additions that follow (FMA instructions).

  This saves one rounding for each odd output, and only the layouts with eight lanes do it. They
  need it for their accuracy: at the powers of 4, eight lanes have a pass of radix 8 where four
  lanes have none. For double, eight lanes would be less accurate there (docs/accuracy.md, "Eight
  lanes"). All CPUs that run eight lanes have FMA instructions.
  */
  static constexpr bool fused = L::lanes == 8;

  /**
  The loop over the blocks.

  @tparam F            the flags: `PASS_PREFETCH` and `PASS_RE_IM_8` have an effect
  @tparam D            the direction of the transform
  @tparam Interleaved  whether the output is interleaved
  @param l1            the number of blocks
  @param cc, ch        the input and the output

  The loop for `PASS_RE_IM_8` has a second version, which prefetches the output for writing. An
  iteration writes 8 lines, `leg_size` vectors apart. If this distance is a multiple of
  `Wide::l1_way_bytes`, the size of one way of the L1 data cache, the 8 lines belong to the same set
  of the cache. Together with a line that the iteration reads, these can be more lines than the set
  has room for: the L1 cache of AMD Zen 3 and Zen 4 has 8 ways. So at these distances, the loop
  prefetches each output line for writing, one line ahead (docs/tuning.md, "256-bit elements").

  These prefetches depend on `prefetch_code` and not on `L::prefetch`. So `PFFFT_DISABLE_PREFETCH`
  and `PFFFT_DISABLE_LONG_TRANSFORMS` remove them (an array with such distances has 32 KiB or more).
  But a build for AMD Zen keeps them. Such a build has none of the prefetches for `PASS_PREFETCH`,
  which do not help on Zen. But the prefetches here help on Zen 4.
  */
  template <int F, Direction D, bool Interleaved>
  static ALWAYS_INLINE(void) body(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    const int leg_size = 2 * l1;
    if constexpr ((F & PASS_RE_IM_8) != 0) {
      if (prefetch_code && size_t(leg_size) * sizeof(Vec) % Wide::l1_way_bytes == 0) {
        for (int k = 0; k < leg_size; k += 2, cc += 16, ch += 2) {
          if (F & PASS_PREFETCH) prefetch_rows<L, 8>(ch, leg_size);
          prefetch_rows_to_write<L, 8>(ch + 4, leg_size);
          bfly_ri<D, Interleaved>(cc, ch, leg_size);
        }
        return;
      }
      for (int k = 0; k < leg_size; k += 2, cc += 16, ch += 2) {
        if (F & PASS_PREFETCH) prefetch_rows<L, 8>(ch, leg_size);
        bfly_ri<D, Interleaved>(cc, ch, leg_size);
      }
      return;
    }
    static const Scalar           K8  = Scalar(M_SQRT1_2);  // cos(pi/4) = sin(pi/4) = 1/sqrt(2)
    [[maybe_unused]] const Scalar nK8 = -K8;
    for (int k = 0; k < leg_size; k += 2, cc += 16, ch += 2) {
      if (F & PASS_PREFETCH) prefetch_rows<L, 8>(ch, leg_size);
      // The block: cc[2*j] has the real parts of row j, cc[2*j+1] the imaginary parts.
      const Reg x0r = cc[0], x0i = cc[1];
      const Reg x1r = cc[2], x1i = cc[3];
      const Reg x2r = cc[4], x2i = cc[5];
      const Reg x3r = cc[6], x3i = cc[7];
      const Reg x4r = cc[8], x4i = cc[9];
      const Reg x5r = cc[10], x5i = cc[11];
      const Reg x6r = cc[12], x6i = cc[13];
      const Reg x7r = cc[14], x7i = cc[15];

      // Step 1: the sums s and the differences d of the inputs j and j+4
      const Reg s0r = VADD(x0r, x4r), s0i = VADD(x0i, x4i);
      const Reg s1r = VADD(x1r, x5r), s1i = VADD(x1i, x5i);
      const Reg s2r = VADD(x2r, x6r), s2i = VADD(x2i, x6i);
      const Reg s3r = VADD(x3r, x7r), s3i = VADD(x3i, x7i);
      const Reg d0r = VSUB(x0r, x4r), d0i = VSUB(x0i, x4i);
      const Reg d1r = VSUB(x1r, x5r), d1i = VSUB(x1i, x5i);
      const Reg d2r = VSUB(x2r, x6r), d2i = VSUB(x2i, x6i);
      const Reg d3r = VSUB(x3r, x7r), d3i = VSUB(x3i, x7i);

      // Step 2: multiply the differences by powers of W
      //     e1 = d1 * W,    W   = K8 * (1 + sign*i)
      //     e3 = d3 * W^3,  W^3 = -K8 * (1 - sign*i)
      // Step 4 multiplies d2 by W^2 = sign*i. If fused is true, e1 and e3 still lack the factors K8
      // and -K8.
      Reg e1r = sub_signed<L, D>(d1r, d1i), e1i = add_signed<L, D>(d1i, d1r);
      Reg e3r = add_signed<L, D>(d3r, d3i), e3i = sub_signed<L, D>(d3i, d3r);
      if constexpr (!fused) {
        e1r = VMUL(LD_PS1(K8), e1r);
        e1i = VMUL(LD_PS1(K8), e1i);
        e3r = VMUL(LD_PS1(nK8), e3r);
        e3i = VMUL(LD_PS1(nK8), e3i);
      }

      // Step 3: the DFT of the sums gives the outputs 0, 2, 4 and 6
      {
        const Reg t1r = VSUB(s0r, s2r), t1i = VSUB(s0i, s2i);
        const Reg t2r = VADD(s0r, s2r), t2i = VADD(s0i, s2i);
        // t4 = i * (s1 - s3). add_signed() and sub_signed() below apply the sign.
        const Reg t4i = VSUB(s1r, s3r);
        const Reg t4r = VSUB(s3i, s1i);
        const Reg t3r = VADD(s1r, s3r), t3i = VADD(s1i, s3i);

        store_element<L, Interleaved>(ch, 0, VADD(t2r, t3r), VADD(t2i, t3i));
        store_element<L, Interleaved>(ch, 2 * leg_size, add_signed<L, D>(t1r, t4r),
                                      add_signed<L, D>(t1i, t4i));
        store_element<L, Interleaved>(ch, 4 * leg_size, VSUB(t2r, t3r), VSUB(t2i, t3i));
        store_element<L, Interleaved>(ch, 6 * leg_size, sub_signed<L, D>(t1r, t4r),
                                      sub_signed<L, D>(t1i, t4i));
      }

      // Step 4: the DFT of d0, e1, d2 * sign*i and e3 gives the outputs 1, 3, 5 and 7
      {
        // t1 = d0 - d2 * sign*i and t2 = d0 + d2 * sign*i, where d2 * sign*i has the real part
        // -sign*d2i and the imaginary part sign*d2r
        const Reg t1r = add_signed<L, D>(d0r, d2i), t1i = sub_signed<L, D>(d0i, d2r);
        const Reg t2r = sub_signed<L, D>(d0r, d2i), t2i = add_signed<L, D>(d0i, d2r);
        if constexpr (fused) {
          // Here the factors K8 of e1 and -K8 of e3 come in. The values t3 and t4 of the other
          // branch are t3 = K8*(er + i*ei) and t4 = K8*(-ai + i*ar).
          const Reg k_ = LD_PS1(K8);
          const Reg er = VSUB(e1r, e3r), ei = VSUB(e1i, e3i);
          const Reg ar = VADD(e1r, e3r), ai = VADD(e1i, e3i);
          store_element<L, Interleaved>(ch, leg_size, VMADD(er, k_, t2r), VMADD(ei, k_, t2i));
          store_element<L, Interleaved>(ch, 5 * leg_size, VNMADD(er, k_, t2r), VNMADD(ei, k_, t2i));
          if constexpr (D == PFFFT_FORWARD) {
            store_element<L, Interleaved>(ch, 3 * leg_size, VMADD(ai, k_, t1r),
                                          VNMADD(ar, k_, t1i));
            store_element<L, Interleaved>(ch, 7 * leg_size, VNMADD(ai, k_, t1r),
                                          VMADD(ar, k_, t1i));
          } else {
            store_element<L, Interleaved>(ch, 3 * leg_size, VNMADD(ai, k_, t1r),
                                          VMADD(ar, k_, t1i));
            store_element<L, Interleaved>(ch, 7 * leg_size, VMADD(ai, k_, t1r),
                                          VNMADD(ar, k_, t1i));
          }
        } else {
          // t4 = i * (e1 - e3), as in step 3
          const Reg t4i = VSUB(e1r, e3r);
          const Reg t4r = VSUB(e3i, e1i);
          const Reg t3r = VADD(e1r, e3r), t3i = VADD(e1i, e3i);

          store_element<L, Interleaved>(ch, leg_size, VADD(t2r, t3r), VADD(t2i, t3i));
          store_element<L, Interleaved>(ch, 3 * leg_size, add_signed<L, D>(t1r, t4r),
                                        add_signed<L, D>(t1i, t4i));
          store_element<L, Interleaved>(ch, 5 * leg_size, VSUB(t2r, t3r), VSUB(t2i, t3i));
          store_element<L, Interleaved>(ch, 7 * leg_size, sub_signed<L, D>(t1r, t4r),
                                        sub_signed<L, D>(t1i, t4i));
        }
      }
    }
  }

  /// The kernel for both directions.
  /// @tparam F      the flags: any set of `PASS_PREFETCH` and `PASS_RE_IM_8`
  /// @param l1      the number of blocks
  /// @param cc, ch  the input and the output
  /// @param sign    the sign of the transform
  template <int F>
  static PF_ALIGN_STACK NEVER_INLINE(void) passf8(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                                  Scalar sign)
  {
    if (sign < 0) {
      body<F, PFFFT_FORWARD, false>(l1, cc, ch);
    } else {
      body<F, PFFFT_BACKWARD, false>(l1, cc, ch);
    }
  }

  /// The kernel for a backward transform with interleaved output. It has the loops for all flags
  /// inside, as `CplxPass<L, 4>::passb4_interleaved()`.
  /// @param l1      the number of blocks
  /// @param cc, ch  the input and the output
  /// @param flags   the flags of the pass
  static PF_ALIGN_STACK NEVER_INLINE(void) passb8_interleaved(int l1, const Vec* RESTRICT cc,
                                                              Vec* RESTRICT ch, int flags)
  {
    with_flags<L, 0, PASS_RE_IM_8 | PASS_PREFETCH>(
        flags, [&](auto F) ALWAYS_INLINE_LAMBDA { body<F, PFFFT_BACKWARD, true>(l1, cc, ch); });
  }

  /// Runs the pass, with the kernel for its flags. There are no twiddles.
  /// @param flags      the flags of the pass
  /// @param ido        the vectors in a row, always 2
  /// @param l1         the number of blocks
  /// @param cc, ch     the input and the output
  /// @param sign       the sign of the transform, from `sign_of()`
  static ALWAYS_INLINE(void) call(int flags, [[maybe_unused]] int ido, int l1,
                                  const Vec* RESTRICT cc, Vec* RESTRICT ch, const Scalar* /* wa */,
                                  int sign)
  {
    assert(ido == 2);
    with_flags<L, 0, PASS_RE_IM_8 | PASS_PREFETCH>(
        flags, [&](auto F) ALWAYS_INLINE_LAMBDA { passf8<F>(l1, cc, ch, sign); });
  }

  /// Runs the pass of a backward transform and stores the output interleaved.
  /// @param flags   the flags of the pass
  /// @param l1      the number of blocks
  /// @param cc, ch  the input and the output
  static ALWAYS_INLINE(void) backward_interleaved(int flags, int l1, const Vec* RESTRICT cc,
                                                  Vec* RESTRICT ch)
  {
    passb8_interleaved(l1, cc, ch, flags);
  }

private:
  /**
  One butterfly with [re | im] in each register: an iteration of the loop for `PASS_RE_IM_8`.

  The operations on each number are the same as in the other loop of `body()`, so the results have
  the same bits. The products by W, W^2 and W^3 add and subtract the two parts of an element. For
  this, the function takes the element v = [a | b] and the same element with its halves swapped, w =
  [b | a]. It computes the sum and the difference of the two:

      p = v + w = [a+b | b+a]        q = v - w = [a-b | b-a]

  Each result that is needed has the lower half of one of them and the upper half of the other.
  `Wide::lohi(p, q)` takes the lower half of p and the upper half of q.

  @tparam D            the direction of the transform
  @tparam Interleaved  whether the output is interleaved
  @param cc            the block: 8 rows of one element each
  @param ch            the output for leg 0
  @param leg_size      the distance of the legs, in vectors
  */
  template <Direction D, bool Interleaved>
  static ALWAYS_INLINE(void) bfly_ri(const Vec* RESTRICT cc, Vec* RESTRICT ch, int leg_size)
  {
    static const Scalar K8  = Scalar(M_SQRT1_2);
    const WideVec       yK8 = Wide::set1(K8), ynK8 = Wide::set1(-K8);
    const WideVec       x0 = Wide::load(cc), x1 = Wide::load(cc + 2), x2 = Wide::load(cc + 4),
                        x3 = Wide::load(cc + 6);
    const WideVec       x4 = Wide::load(cc + 8), x5 = Wide::load(cc + 10), x6 = Wide::load(cc + 12),
                        x7 = Wide::load(cc + 14);
    const WideVec       s0 = Wide::add(x0, x4), s1 = Wide::add(x1, x5), s2 = Wide::add(x2, x6),
                        s3 = Wide::add(x3, x7);
    WideVec             d0 = Wide::sub(x0, x4), d1 = Wide::sub(x1, x5), d2 = Wide::sub(x2, x6),
                        d3 = Wide::sub(x3, x7);
    // The names s, d and t are those of body().
    {  // d1 = [a | b] times W: K8*[a+b | b-a] (forward) or K8*[a-b | b+a] (backward)
      const WideVec w = Wide::swap(d1), p = Wide::add(d1, w), q = Wide::sub(d1, w);
      d1 = Wide::mul(yK8, D == PFFFT_FORWARD ? Wide::lohi(p, q) : Wide::lohi(q, p));
    }
    {  // d3 = [a | b] times W^3: -K8*[a-b | b+a] (forward) or -K8*[a+b | b-a] (backward)
      const WideVec w = Wide::swap(d3), p = Wide::add(d3, w), q = Wide::sub(d3, w);
      d3 = Wide::mul(ynK8, D == PFFFT_FORWARD ? Wide::lohi(q, p) : Wide::lohi(p, q));
    }
    {  // the DFT of the sums gives the outputs 0, 2, 4 and 6
      const WideVec t1 = Wide::sub(s0, s2), t2 = Wide::add(s0, s2), t3 = Wide::add(s1, s3),
                    t4 = wide_sub_times_i<L>(s1, s3);
      wide_store_element<L, Interleaved>(ch, 0, Wide::add(t2, t3));
      wide_store_element<L, Interleaved>(ch, 2 * leg_size, wide_add_signed<L, D>(t1, t4));
      wide_store_element<L, Interleaved>(ch, 4 * leg_size, Wide::sub(t2, t3));
      wide_store_element<L, Interleaved>(ch, 6 * leg_size, wide_sub_signed<L, D>(t1, t4));
    }
    {  // The DFT of the differences gives the outputs 1, 3, 5 and 7. t1 = d0 - d2 * sign*i and
       // t2 = d0 + d2 * sign*i consist of the halves of
       //     p = d0 + w = [d0r+d2i | d0i+d2r],  q = d0 - w = [d0r-d2i | d0i-d2r]
      const WideVec w = Wide::swap(d2), p = Wide::add(d0, w), q = Wide::sub(d0, w);
      const WideVec t1 = D == PFFFT_FORWARD ? Wide::lohi(q, p) : Wide::lohi(p, q);
      const WideVec t2 = D == PFFFT_FORWARD ? Wide::lohi(p, q) : Wide::lohi(q, p);
      const WideVec t3 = Wide::add(d1, d3), t4 = wide_sub_times_i<L>(d1, d3);
      wide_store_element<L, Interleaved>(ch, leg_size, Wide::add(t2, t3));
      wide_store_element<L, Interleaved>(ch, 3 * leg_size, wide_add_signed<L, D>(t1, t4));
      wide_store_element<L, Interleaved>(ch, 5 * leg_size, Wide::sub(t2, t3));
      wide_store_element<L, Interleaved>(ch, 7 * leg_size, wide_sub_signed<L, D>(t1, t4));
    }
  }
};

/**
The complex pass of radix 6, without twiddles.

The butterfly computes the DFT of 6 values, x0 to x5, from DFTs of 2 and of 3 values. 2 and 3 have
no common factor, so no twiddles are necessary between the two (the Good-Thomas method). The indices
of the inputs and outputs must be mapped in this way, with n1 and m1 = 0 or 1, n2 and m2 = 0, 1 or
2:

    input   n = 3*n1 + 2*n2  (mod 6)
    output  m  with  m mod 2 = m1  and  m mod 3 = m2

The factors of the DFT, w6 = exp(sign * 2*pi*i/6) and its powers, then split into those of the two
shorter DFTs, with w3 = exp(sign * 2*pi*i/3):

    w6^(n*m) = (-1)^(n1*m1) * w3^(n2*m2)

So the DFT of 6 values splits into two steps:

1. DFTs of the pairs (x0, x3), (x2, x5) and (x4, x1): their sums and their differences
2. a DFT of the three sums (m1 = 0), which gives the outputs 0, 4 and 2, and a DFT of the three
   differences (m1 = 1), which gives the outputs 3, 1 and 5

One butterfly takes 32 additions of vectors, 4 products with an addition (`VMADD`) and 4 products
for its 6 elements. The butterfly of radix 8 takes 52 additions and 4 products for 8 elements.

@tparam L  the layout
*/
template <class L> struct CplxPass<L, 6>
{
  using Ops     = Ops_t<L>;
  using Vec     = Vec_t<L>;
  using Reg     = Reg_t<L>;
  using Scalar  = Scalar_t<L>;
  using Wide    = Wide_t<L>;
  using WideVec = WideVec_t<L>;

  /**
  A DFT of 3 values, whose outputs are three outputs of the pass. `taur` and `taui` are the cosine
  and the sine of 2*pi/3. The function computes

      c = x0 + taur*(x1 + x2),    u = taui*(x1 - x2)
      output 0:  x0 + x1 + x2
      output 1:  c + sign*i*u
      output 2:  c - sign*i*u

  @tparam D            the direction of the transform
  @tparam Interleaved  whether the output is interleaved
  @param x0r, x0i      the first value: real and imaginary parts
  @param x1r, x1i      the second value
  @param x2r, x2i      the third value
  @param ch            the output of the pass for leg 0
  @param leg_size      the distance of the legs, in vectors
  @param m0, m1, m2    the legs for the outputs 0, 1 and 2
  */
  template <Direction D, bool Interleaved>
  static ALWAYS_INLINE(void) dft3(Arg_t<L> x0r, Arg_t<L> x0i, Arg_t<L> x1r, Arg_t<L> x1i,
                                  Arg_t<L> x2r, Arg_t<L> x2i, Vec* RESTRICT ch, int leg_size,
                                  const int m0, const int m1, const int m2)
  {
    static const Scalar taur = Scalar(-0.5);                    // cos(2*pi/3)
    static const Scalar taui = Scalar(0.86602540378443864676);  // sin(2*pi/3) = sqrt(3)/2
    const Reg           tr = VADD(x1r, x2r), ti = VADD(x1i, x2i);
    const Reg           cr = SVMADD(taur, tr, x0r), ci = SVMADD(taur, ti, x0i);
    const Reg           ur = SVMUL(taui, VSUB(x1r, x2r)), ui = SVMUL(taui, VSUB(x1i, x2i));
    store_element<L, Interleaved>(ch, m0 * leg_size, VADD(x0r, tr), VADD(x0i, ti));
    store_element<L, Interleaved>(ch, m1 * leg_size, sub_signed<L, D>(cr, ui),
                                  add_signed<L, D>(ci, ur));
    store_element<L, Interleaved>(ch, m2 * leg_size, add_signed<L, D>(cr, ui),
                                  sub_signed<L, D>(ci, ur));
  }

  /// The loop over the blocks.
  /// @tparam F            the flags: `PASS_PREFETCH` and `PASS_RE_IM_6` have an effect
  /// @tparam D            the direction of the transform
  /// @tparam Interleaved  whether the output is interleaved
  /// @param l1            the number of blocks
  /// @param cc, ch        the input and the output
  template <int F, Direction D, bool Interleaved>
  static ALWAYS_INLINE(void) body(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    if constexpr ((F & PASS_RE_IM_6) != 0) {
      body_ri<F, D, Interleaved>(l1, cc, ch);
      return;
    }
    const int leg_size = 2 * l1;
    for (int k = 0; k < leg_size; k += 2, cc += 12, ch += 2) {
      if (F & PASS_PREFETCH) prefetch_rows<L, 6>(ch, leg_size);
      // The block: cc[2*j] has the real parts of row j, cc[2*j+1] the imaginary parts.
      const Reg x0r = cc[0], x0i = cc[1];
      const Reg x1r = cc[2], x1i = cc[3];
      const Reg x2r = cc[4], x2i = cc[5];
      const Reg x3r = cc[6], x3i = cc[7];
      const Reg x4r = cc[8], x4i = cc[9];
      const Reg x5r = cc[10], x5i = cc[11];

      // the sums s and the differences d of the pairs (x0, x3), (x2, x5), (x4, x1)
      const Reg s0r = VADD(x0r, x3r), s0i = VADD(x0i, x3i);
      const Reg s1r = VADD(x2r, x5r), s1i = VADD(x2i, x5i);
      const Reg s2r = VADD(x4r, x1r), s2i = VADD(x4i, x1i);
      const Reg d0r = VSUB(x0r, x3r), d0i = VSUB(x0i, x3i);
      const Reg d1r = VSUB(x2r, x5r), d1i = VSUB(x2i, x5i);
      const Reg d2r = VSUB(x4r, x1r), d2i = VSUB(x4i, x1i);

      // The DFT of the sums gives the outputs 0, 4, 2, that of the differences 3, 1, 5.
      dft3<D, Interleaved>(s0r, s0i, s1r, s1i, s2r, s2i, ch, leg_size, 0, 4, 2);
      dft3<D, Interleaved>(d0r, d0i, d1r, d1i, d2r, d2i, ch, leg_size, 3, 1, 5);
    }
  }

  /// The kernel for both directions.
  /// @tparam F      the flags: any set of `PASS_PREFETCH` and `PASS_RE_IM_6`
  /// @param l1      the number of blocks
  /// @param cc, ch  the input and the output
  /// @param sign    the sign of the transform
  template <int F>
  static NEVER_INLINE(void) passf6(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch, Scalar sign)
  {
    if (sign < 0) {
      body<F, PFFFT_FORWARD, false>(l1, cc, ch);
    } else {
      body<F, PFFFT_BACKWARD, false>(l1, cc, ch);
    }
  }

  /// The kernel for a backward transform with interleaved output. It has the loops for all flags
  /// inside, as `CplxPass<L, 4>::passb4_interleaved()`.
  /// @param l1      the number of blocks
  /// @param cc, ch  the input and the output
  /// @param flags   the flags of the pass
  static NEVER_INLINE(void) passb6_interleaved(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch,
                                               int flags)
  {
    with_flags<L, 0, PASS_RE_IM_6 | PASS_PREFETCH>(
        flags, [&](auto F) ALWAYS_INLINE_LAMBDA { body<F, PFFFT_BACKWARD, true>(l1, cc, ch); });
  }

  /// Runs the pass, with the kernel for its flags. There are no twiddles.
  /// @param flags      the flags of the pass
  /// @param ido        the vectors in a row, always 2
  /// @param l1         the number of blocks
  /// @param cc, ch     the input and the output
  /// @param sign       the sign of the transform, from `sign_of()`
  static ALWAYS_INLINE(void) call(int flags, [[maybe_unused]] int ido, int l1,
                                  const Vec* RESTRICT cc, Vec* RESTRICT ch, const Scalar* /* wa */,
                                  int sign)
  {
    assert(ido == 2);
    with_flags<L, 0, PASS_RE_IM_6 | PASS_PREFETCH>(
        flags, [&](auto F) ALWAYS_INLINE_LAMBDA { passf6<F>(l1, cc, ch, sign); });
  }

  /// Runs the pass of a backward transform and stores the output interleaved.
  /// @param flags   the flags of the pass
  /// @param l1      the number of blocks
  /// @param cc, ch  the input and the output
  static ALWAYS_INLINE(void) backward_interleaved(int flags, int l1, const Vec* RESTRICT cc,
                                                  Vec* RESTRICT ch)
  {
    passb6_interleaved(l1, cc, ch, flags);
  }

private:
  /**
  `dft3()` with [re | im] in each register. c and u are the values in the comment of `dft3()`. With
  w = [ui | ur], which is u with its halves swapped, the outputs 1 and 2 consist of the halves of

      p = c + w = [cr+ui | ci+ur]        q = c - w = [cr-ui | ci-ur]

  @tparam D            the direction of the transform
  @tparam Interleaved  whether the output is interleaved
  @param x0, x1, x2    the three values
  @param ch            the output of the pass for leg 0
  @param leg_size      the distance of the legs, in vectors
  @param m0, m1, m2    the legs for the outputs 0, 1 and 2
  */
  template <Direction D, bool Interleaved>
  static ALWAYS_INLINE(void) dft3_ri(WideVec x0, WideVec x1, WideVec x2, Vec* RESTRICT ch,
                                     int leg_size, const int m0, const int m1, const int m2)
  {
    static const Scalar taur = Scalar(-0.5);
    static const Scalar taui = Scalar(0.86602540378443864676);
    const WideVec       t = Wide::add(x1, x2), c = Wide::madd(Wide::set1(taur), t, x0),
                        u = Wide::mul(Wide::set1(taui), Wide::sub(x1, x2));
    const WideVec       w = Wide::swap(u), p = Wide::add(c, w), q = Wide::sub(c, w);
    wide_store_element<L, Interleaved>(ch, m0 * leg_size, Wide::add(x0, t));
    wide_store_element<L, Interleaved>(ch, m1 * leg_size,
                                       D == PFFFT_FORWARD ? Wide::lohi(p, q) : Wide::lohi(q, p));
    wide_store_element<L, Interleaved>(ch, m2 * leg_size,
                                       D == PFFFT_FORWARD ? Wide::lohi(q, p) : Wide::lohi(p, q));
  }

  /// The loop of `body()` for `PASS_RE_IM_6`, with [re | im] in each register.
  /// @tparam F            the flags. Only `PASS_PREFETCH` has an effect here.
  /// @tparam D            the direction of the transform
  /// @tparam Interleaved  whether the output is interleaved
  /// @param l1            the number of blocks
  /// @param cc, ch        the input and the output
  template <int F, Direction D, bool Interleaved>
  static ALWAYS_INLINE(void) body_ri(int l1, const Vec* RESTRICT cc, Vec* RESTRICT ch)
  {
    const int leg_size = 2 * l1;
    for (int k = 0; k < leg_size; k += 2, cc += 12, ch += 2) {
      if (F & PASS_PREFETCH) prefetch_rows<L, 6>(ch, leg_size);
      const WideVec x0 = Wide::load(cc), x1 = Wide::load(cc + 2), x2 = Wide::load(cc + 4);
      const WideVec x3 = Wide::load(cc + 6), x4 = Wide::load(cc + 8), x5 = Wide::load(cc + 10);
      const WideVec s0 = Wide::add(x0, x3), s1 = Wide::add(x2, x5), s2 = Wide::add(x4, x1);
      const WideVec d0 = Wide::sub(x0, x3), d1 = Wide::sub(x2, x5), d2 = Wide::sub(x4, x1);
      // The DFT of the sums gives the outputs 0, 4, 2, that of the differences 3, 1, 5.
      dft3_ri<D, Interleaved>(s0, s1, s2, ch, leg_size, 0, 4, 2);
      dft3_ri<D, Interleaved>(d0, d1, d2, ch, leg_size, 3, 1, 5);
    }
  }
};
}  // namespace

#endif  // PFFFT_FFT_PASSES_RADIX_COMPLEX_8_6_HPP
