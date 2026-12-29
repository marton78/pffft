/* The 4x4 block of the step before the backward passes of a complex transform.

   Contract: A block belongs to a layout with four lanes. The results are those of the inverse of
   cplx_finalize_block, times 4.

   Needs: the layout (layout.hpp). split_top.hpp and steps_complex.hpp use the block.

   License: see pffft_priv_impl.hpp. */

namespace {
/* Whether the compiler targets an Apple CPU with the 64-bit Arm instructions */
#if defined(__APPLE__) && defined(__aarch64__)
constexpr bool apple_arm_target = true;
#else
constexpr bool apple_arm_target = false;
#endif

/* The eight vectors of a 4x4 block of the complex preprocess, the real and the imaginary parts of
   four elements. cplx_preprocess, cplx_reorder_preprocess and SplitTop::pre_group each load it in
   their own way. */
template <class L> struct PreprocessBlock
{
  using Ops = typename L::Ops;
  using Vec = typename L::Vec;
  using Reg = typename L::Reg;

  Reg r0, i0, r1, i1, r2, i2, r3, i3;

  ALWAYS_INLINE(void) load(const Vec* in)
  {
    r0 = in[0];
    i0 = in[1];
    r1 = in[2];
    i1 = in[3];
    r2 = in[4];
    i2 = in[5];
    r3 = in[6];
    i3 = in[7];
  }

  /* in place, with the six twiddles w of the block */
  ALWAYS_INLINE(void) preprocess(const Vec* w)
  {
    Reg sr0 = VADD(r0, r2), dr0 = VSUB(r0, r2);
    Reg sr1 = VADD(r1, r3), dr1 = VSUB(r1, r3);
    Reg si0 = VADD(i0, i2), di0 = VSUB(i0, i2);
    Reg si1 = VADD(i1, i3), di1 = VSUB(i1, i3);
    r0 = VADD(sr0, sr1);
    i0 = VADD(si0, si1);
    r1 = VSUB(dr0, di1);
    i1 = VADD(di0, dr1);
    r2 = VSUB(sr0, sr1);
    i2 = VSUB(si0, si1);
    r3 = VADD(dr0, di1);
    i3 = VSUB(di0, dr1);
    VCPLXMULCONJ(r1, i1, w[0], w[1]);
    VCPLXMULCONJ(r2, i2, w[2], w[3]);
    VCPLXMULCONJ(r3, i3, w[4], w[5]);
    VTRANSPOSE4(r0, r1, r2, r3);
    VTRANSPOSE4(i0, i1, i2, i3);
  }

  /* in_order: on Apple's CPUs, the compiler must keep the first four stores before the other four.
     Otherwise Clang stores the fifth and sixth vector first, which is slow on an M2. On other Arm
     CPUs, a fixed order is slower (docs/tuning.md). */
  ALWAYS_INLINE(void) store(Vec* out, bool in_order = false) const
  {
    out[0] = r0;
    out[1] = i0;
    out[2] = r1;
    out[3] = i1;
    if (in_order && apple_arm_target) __asm__ __volatile__("" ::: "memory");
    out[4] = r2;
    out[5] = i2;
    out[6] = r3;
    out[7] = i3;
  }
};
} /* namespace */
