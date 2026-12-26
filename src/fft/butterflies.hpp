/* What several kernels share:
   - additions with the sign of the transform (add_signed, sub_signed);
   - the store of an output that can be interleaved (store_element);
   - operations on two four-lane vectors in one register (wide_...).

   Contract: All functions are always inlined. A butterfly that several loops share is such a
   function too, in the struct of its pass (CplxPass<L, 3>::bfly).

   Needs: nothing from the files before it. The functions are templates of the layout L, which
   comes later (layout.hpp).

   License: see pffft_priv_impl.hpp. */

/*
  Names in the radix kernels. A pass of radix p has p*l1 rows of ido vectors on each of its two
  sides. One side has them as l1 blocks of p rows each, the other as p legs of l1 rows each. Row j
  of block k and row k of leg j belong together. The forward real passes read legs and write
  blocks, all other passes read blocks and write legs.

  In the real passes, a pair is the elements i-1 and i of a row, and the mirrored pair is the
  elements ic-1 and ic, with ic = ido - i. In the code, leg0 points to row k of leg 0 and block to
  block k, so row k of leg j is at leg0 + j*l1ido and row j of the block at block + j*ido. cc0, cc1,
  .. and ch0, ch1, .. point to such rows of the input and the output, x0, x1, .. and y0, y1, .. to
  their pairs. l1ido is l1*ido. The variable k mostly counts in steps of ido, so that row k of leg 0
  is at cc + k. Where a butterfly gets values and not pointers, x0, x1, .. are its inputs and y0,
  y1, .. its outputs.

  wa points to the twiddle block of a pass: ido scalars for leg 1, then ido for leg 2, and so on.
  wa1, wa2, .. point to the parts of these legs. The pass gives wa to call(), forward() or
  backward(), which give the kernels wa1, wa2, .. as separate arguments. If a kernel gets only wa
  and computes the others, GCC and Clang make many of the loops longer.

  The blocks in split_top.hpp and split.hpp are other ones, which those files define.
*/

namespace {
/* a + Sign*b and a - Sign*b as one addition or subtraction. Sign is the sign of the transform, -1
   (forward) or +1 (backward). */
template <class L, int Sign>
ALWAYS_INLINE(typename L::Reg) add_signed(typename L::Reg a, typename L::Reg b)
{
  using Ops [[maybe_unused]] = typename L::Ops;
  return Sign < 0 ? VSUB(a, b) : VADD(a, b);
}
template <class L, int Sign>
ALWAYS_INLINE(typename L::Reg) sub_signed(typename L::Reg a, typename L::Reg b)
{
  using Ops [[maybe_unused]] = typename L::Ops;
  return Sign < 0 ? VADD(a, b) : VSUB(a, b);
}

/* Stores one element of an output row at ch[at] and ch[at + 1]: the vector re of real parts and
   the vector im of imaginary parts. With Interleaved, the real and imaginary parts alternate, as
   the INTERLEAVE2 sweep after the backward complex transform writes them.
   The parameter is an index and not a pointer to the row: with a pointer, Clang gives the loop of
   passb8_il for arm64 more stack accesses in double precision. */
template <class L, bool Interleaved>
ALWAYS_INLINE(void) store_element(typename L::Vec* ch, int at, typename L::Reg re,
                                  typename L::Reg im)
{
  using Ops = typename L::Ops;
  if constexpr (Interleaved) {
    INTERLEAVE2(re, im, ch[at], ch[at + 1]);
  } else {
    ch[at]     = re;
    ch[at + 1] = im;
  }
}
} /* namespace */

/*
  Two four-lane vectors per register (L::wide). Where the SIMD backend has the struct Wide
  (simd/pf_ops.h), some passes hold two four-lane vectors in each 256-bit register. So far this is
  single precision on x86-64 with AVX2 and FMA. The flags PF_ROWS and PF_RI4, PF_RI6 and PF_RI8
  choose these kernels (pass_policy.hpp). PFFFT_DISABLE_WIDE builds without them.

  The data layout stays the four-lane one. Each kernel does the operations of the loop that it
  replaces, element by element, so the results have the same bits. That needs contraction within one
  expression only, as in this project's build (-ffp-contract=on). With -ffp-contract=fast, GCC fuses
  other products in the four-lane loops of radix 6 than in their [re | im] kernel, and the bits
  differ.

  There are two ways to pair the vectors:

  - Two rows per register, in a pass with twiddles: the same element of a row
    of block k and of block k+1, which share the twiddles. They lie ido or
    4*ido vectors apart, so each register is loaded as two halves (load2; on
    x86 a load and a vinsertf128 from memory) and stored as two (store2; a
    store and a vextractf128 to memory): no shuffles between registers. A pass
    with l1 == 1 has no second block.
  - [re | im], the two vectors of one complex element as they lie in
    memory, in the passes without twiddles (the last complex pass, ido == 1):
    256-bit loads and stores, and in radix 4 one shuffle per butterfly for
    the difference that is multiplied by i (radix 8 and 6 swap halves and
    blend a few more times). With twiddles, each complex multiply would need a
    swap and two blends to keep the bits.

  Two elements of one row in a register would be slower (docs/tuning.md).
*/
namespace {
/* add_signed and sub_signed for two vectors in one register */
template <class L, int Sign>
ALWAYS_INLINE(typename L::WideVec) wide_add_signed(typename L::WideVec a, typename L::WideVec b)
{
  return Sign < 0 ? L::Wide::sub(a, b) : L::Wide::add(a, b);
}
template <class L, int Sign>
ALWAYS_INLINE(typename L::WideVec) wide_sub_signed(typename L::WideVec a, typename L::WideVec b)
{
  return Sign < 0 ? L::Wide::add(a, b) : L::Wide::sub(a, b);
}

/* ar + i*ai times w[0] + Sign*i*w[1], with the bits of
   VCPLXMUL(ar, ai, LD_PS1(w[0]), LD_PS1(Sign*w[1])). For Sign == -1 the results are
   ar*w[0] + ai*w[1] and ai*w[0] - ar*w[1]. The products of ar are rounded, as there. */
template <class L, int Sign>
ALWAYS_INLINE(void) wide_cplxmul(typename L::WideVec& ar, typename L::WideVec& ai,
                                 const typename L::Scalar* w)
{
  using Wide                   = typename L::Wide;
  const typename L::WideVec wr = Wide::load1(w), wi = Wide::load1(w + 1);
  const typename L::WideVec ti = Wide::mul(ar, wi);
  if (Sign < 0) {
    ar = Wide::madd(ai, wi, Wide::mul(ar, wr));
    ai = Wide::msub(ai, wr, ti);
  } else {
    ar = Wide::nmadd(ai, wi, Wide::mul(ar, wr));
    ai = Wide::madd(ai, wr, ti);
  }
}

/* ar + i*ai times w[0] - i*w[1], with the bits of
   VCPLXMULCONJ(ar, ai, LD_PS1(w[0]), LD_PS1(w[1])) */
template <class L>
ALWAYS_INLINE(void) wide_cplxmulconj(typename L::WideVec& ar, typename L::WideVec& ai,
                                     const typename L::Scalar* w)
{
  using Wide                   = typename L::Wide;
  const typename L::WideVec wr = Wide::load1(w), wi = Wide::load1(w + 1);
  const typename L::WideVec tr = Wide::mul(ai, wi);
  ai                           = Wide::nmadd(ar, wi, Wide::mul(ai, wr));
  ar                           = Wide::madd(ar, wr, tr);
}

/* (x1 - x3)*i for two elements [re | im], as bfly2 of the complex radix 4 computes it:
   [x3i - x1i | x1r - x3r]. It takes the halves from both differences. Negating one difference would
   give -0 where the other one gives +0. */
template <class L>
ALWAYS_INLINE(typename L::WideVec) wide_sub_times_i(typename L::WideVec x1, typename L::WideVec x3)
{
  using Wide = typename L::Wide;
  return Wide::hilo(Wide::sub(x3, x1), Wide::sub(x1, x3));
}

/* store_element for an element in one register, v = [re | im] */
template <class L, bool Interleaved>
ALWAYS_INLINE(void) wide_store_element(typename L::Vec* ch, int at, typename L::WideVec v)
{
  using Wide = typename L::Wide;
  if constexpr (Interleaved) Wide::store(ch + at, Wide::permute(v, Wide::interleave_index()));
  else Wide::store(ch + at, v);
}
} /* namespace */

/* The row kernels step a few pointers and address the rest of their streams from them with a
   stride. Clang rewrites that (loop strength reduction): each stream gets a base register, and all
   share an index. x86-64 does not have enough registers for this. Clang then reloads bases from the
   stack and rotates them through many moves per step. keep_pointers() prevents the rewriting. Its
   empty asm statements have the stepped pointers as inputs and outputs, so the compiler has to keep
   them. GCC keeps them anyway. */
namespace {
template <class P> ALWAYS_INLINE(void) keep_pointer([[maybe_unused]] P*& p)
{
#if defined(__clang__)
  __asm__("" : "+r"(p));
#endif
}
template <class... P> ALWAYS_INLINE(void) keep_pointers(P*&... p) { (keep_pointer(p), ...); }
} /* namespace */

/* The real row kernels (radf4, radb4) are left out with GCC: its code for them is slower than its
   four-lane loops, but Clang's is faster (docs/tuning.md). GCC's complex row kernels are faster
   too, and stay. PFFFT_WIDE_REAL_ROWS 0 leaves out only the real row kernels: radf4 and radb4 then
   have no row variants, and wide_rows_min_real and wide_rows_max_real do nothing. */
#ifndef PFFFT_WIDE_REAL_ROWS
#  if defined(__GNUC__) && !defined(__clang__)
#    define PFFFT_WIDE_REAL_ROWS 0
#  else
#    define PFFFT_WIDE_REAL_ROWS 1
#  endif
#endif
