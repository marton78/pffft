/* zreorder: from the internal order of a transform's output to the canonical order, and back.

   Contract: The input and the output of zreorder are different arrays. Only with one lane they can
   be the same.

   Needs: the layout (layout.hpp), Setup (setup.hpp), RealSteps8 (steps_real8.hpp).

   License: see pffft_priv_impl.hpp. */

namespace {

/* How often the compiler unrolls the loop over the lanes in zreorder. 8 unrolls the loop
   completely. For double with NEON and WebAssembly a vector is two registers, and the loop must
   not be unrolled: long transforms would be slower (docs/tuning.md). GCC does not accept a constant
   of the template in the pragma, so this one is outside. */
constexpr int reorder_unroll = PF_OPS_ARITHMETIC == PF_ARITHMETIC_HALVES ? 1 : 8;

/* zreorder for a layout */
template <class L> struct Reorder
{
  using Ops    = typename L::Ops;
  using Vec    = typename L::Vec;
  using Reg    = typename L::Reg;
  using Scalar = typename L::Scalar;

  static constexpr int lanes = L::lanes;

  /* Eight complex numbers in the order 0 1 2 3 4 5 6 7 become 0 7 6 5 4 3 2 1, any other count n of
     them 0 n-1 ... 2 1. The input is N groups of four, in_stride vectors apart, each a vector of
     real parts and one of imaginary parts. The output is pairs [re im], two per vector, and is
     written from its end out down. */
  static void reversed_copy(ptrdiff_t N, const Vec* in, int in_stride, Vec* out)
  {
    Reg first, before; /* the pairs 0 1 of the input; the last two pairs of the group before */
    INTERLEAVE2(in[0], in[1], first, before);
    *--out = VSWAPHL(first, before); /* VSWAPHL([a b], [c d]) is [c b] */
    for (ptrdiff_t k = 1; k < N; ++k) {
      Reg lo, hi;
      in += in_stride;
      INTERLEAVE2(in[0], in[1], lo, hi);
      *--out = VSWAPHL(before, lo);
      *--out = VSWAPHL(lo, hi);
      before = hi;
    }
    *--out = VSWAPHL(before, first);
  }

  /* The inverse of reversed_copy: N groups of four complex numbers, read from in up and written
     out_stride vectors apart. The first group written is the last one in the order of the numbers,
     so out is its address and out_stride is negative. */
  static void unreversed_copy(ptrdiff_t N, const Vec* in, Vec* out, int out_stride)
  {
    Reg first = *in++, before = first; /* before: the vector before the two of this group */
    for (ptrdiff_t k = 1; k < N; ++k) {
      Reg lo = *in++, hi = *in++;
      before = VSWAPHL(before, lo);
      lo     = VSWAPHL(lo, hi);
      UNINTERLEAVE2(lo, before, out[0], out[1]);
      out    += out_stride;
      before  = hi;
    }
    Reg lo = *in;
    before = VSWAPHL(before, lo);
    lo     = VSWAPHL(lo, first);
    UNINTERLEAVE2(lo, before, out[0], out[1]);
  }

  /* zreorder without vectors (L::zreorder_by_scalars). Both orders have four streams of groups. A
     group is four complex numbers. In the internal order, a block has one group of each stream, and
     a group is four real parts, then four imaginary parts. In the canonical order, one stream
     follows the other, and a group is four pairs [re im].

     move_stream moves one stream. The streams 1 and 3 of a real transform go down: the numbers
     0 1 2 ... n-1 of the internal order are the numbers 0 n-1 ... 2 1 of the canonical order. So
     number 0 of an output group comes from another input group than the numbers 1 to 3.

     The stores are volatile, so that the compiler keeps them in the order of the addresses, and
     does not make vectors of them. */
  template <bool forward, bool down>
  static ALWAYS_INLINE(void) move_stream(ptrdiff_t groups, const Scalar* in, Scalar* out)
  {
    constexpr int group = 2 * lanes, block = lanes * group;
    /* in the input: from a number to the next one, and from a real part to its imaginary part */
    constexpr int next = forward ? 1 : 2, imag = forward ? lanes : 1;

    const Scalar* before = in; /* down: the input group that has number 0 of the output group */
    for (ptrdiff_t k = 0; k < groups; ++k) {
      const Scalar*    from = in + (down ? groups - 1 - k : k) * (forward ? block : group);
      volatile Scalar* to   = out + k * (forward ? group : block);
#pragma GCC unroll 8
      for (int j = 0; j < group; ++j) {
        const int     i  = forward ? j / 2 : j % lanes;
        const bool    im = forward ? j % 2 == 1 : j >= lanes;
        const Scalar* re = !down ? from + next * i : i == 0 ? before : from + next * (lanes - i);
        to[j]            = re[im ? imag : 0];
      }
      before = from;
    }
  }
  template <bool forward>
  static ALWAYS_INLINE(void) move_streams(bool real, ptrdiff_t blocks, const Scalar* in,
                                          Scalar* out)
  {
    static_assert(lanes == 4, "eight lanes have another internal order");
    const ptrdiff_t group = 2 * lanes, stream = blocks * group;
    for (int s = 0; s < 4; ++s) {
      const Scalar* from = in + s * (forward ? group : stream);
      Scalar*       to   = out + s * (forward ? stream : group);
      if (real && s % 2 == 1) move_stream<forward, true>(blocks, from, to);
      else move_stream<forward, false>(blocks, from, to);
    }
  }

  static ALWAYS_INLINE(void) zreorder(const Setup<L>* setup, const Scalar* in, Scalar* out,
                                      pffft_direction_t direction)
  {
    if constexpr (lanes == 1) {
      const int N = setup->head.N;
      if (setup->transform == PFFFT_COMPLEX) {
        for (int k = 0; k < 2 * N; ++k) out[k] = in[k];
        return;
      } else if (direction == PFFFT_FORWARD) {
        Scalar x_N = in[N - 1];
        for (int k = N - 1; k > 1; --k) out[k] = in[k - 1];
        out[0] = in[0];
        out[1] = x_N;
      } else {
        Scalar x_N = in[1];
        for (int k = 1; k < N - 1; ++k) out[k] = in[k + 1];
        out[0]     = in[0];
        out[N - 1] = x_N;
      }
    } else {
      /* The blocks of the internal order. The division is unsigned, and the count has the size of a
         pointer: so the compiler needs fewer instructions before the loops. For short transforms
         this matters. */
      const ptrdiff_t blocks = (unsigned) setup->Ncvec / lanes;
      const Vec*      vin    = (const Vec*) in;
      Vec*            vout   = (Vec*) out;
      assert(in != out && VALIGNED(in) && VALIGNED(out));
      if constexpr (L::zreorder_by_scalars) {
        const bool real = setup->transform == PFFFT_REAL;
        if (direction == PFFFT_FORWARD) move_streams<true>(real, blocks, in, out);
        else move_streams<false>(real, blocks, in, out);
        return;
      }
      if (L::has_real && setup->transform == PFFFT_REAL) {
        if constexpr (L::has_real && lanes == 8) {
          RealSteps8<L>::zreorder(blocks, vin, vout, direction, setup->whole_lines());
        } else if constexpr (L::has_real) {
          /* The canonical order has four streams of a quarter each. Two vectors of every block of
             eight belong to each. Streams 0 and 2 go up with k, streams 1 and 3 go down. */
          const ptrdiff_t quarter = 2 * blocks;
          if (direction == PFFFT_FORWARD) {
            Vec *stream0 = vout, *stream2 = vout + 2 * quarter;
            for (ptrdiff_t k = 0; k < blocks; ++k) {
              const Vec* block = vin + L::block_vecs * k;
              INTERLEAVE2(block[0], block[1], stream0[2 * k], stream0[2 * k + 1]);
              INTERLEAVE2(block[4], block[5], stream2[2 * k], stream2[2 * k + 1]);
            }
            Vec *end1 = vout + 2 * quarter, *end3 = vout + 4 * quarter;
            reversed_copy(blocks, vin + 2, L::block_vecs, end1);
            reversed_copy(blocks, vin + 6, L::block_vecs, end3);
          } else {
            const Vec *stream0 = vin, *stream1 = vin + quarter;
            const Vec *stream2 = vin + 2 * quarter, *stream3 = vin + 3 * quarter;
            for (ptrdiff_t k = 0; k < blocks; ++k) {
              Vec* block = vout + L::block_vecs * k;
              UNINTERLEAVE2(stream0[2 * k], stream0[2 * k + 1], block[0], block[1]);
              UNINTERLEAVE2(stream2[2 * k], stream2[2 * k + 1], block[4], block[5]);
            }
            Vec* last_block = vout + L::block_vecs * (blocks - 1);
            unreversed_copy(blocks, stream1, last_block + 2, -L::block_vecs);
            unreversed_copy(blocks, stream3, last_block + 6, -L::block_vecs);
          }
        }
      } else {
        /* Element q of block k in the internal order is element k + q * blocks in the canonical
           one. The results go through a and b, so that the compiler stores them in the order of the
           addresses, which is faster (docs/tuning.md). */
        auto move_element = [&](ptrdiff_t k, int q) ALWAYS_INLINE_LAMBDA {
          const ptrdiff_t i = lanes * k + q, c = k + q * blocks; /* internal, canonical */
          Reg             a, b;
          if constexpr (L::interleaved_access) { /* one instruction, so there is no order */
            if (direction == PFFFT_FORWARD)
              Ops::store_interleaved(vout + 2 * c, vin[2 * i], vin[2 * i + 1]);
            else Ops::load_interleaved(vin + 2 * c, vout[2 * i], vout[2 * i + 1]);
          } else if (direction == PFFFT_FORWARD) {
            INTERLEAVE2(vin[2 * i], vin[2 * i + 1], a, b);
            vout[2 * c]     = a;
            vout[2 * c + 1] = b;
          } else {
            UNINTERLEAVE2(vin[2 * c], vin[2 * c + 1], a, b);
            vout[2 * i]     = a;
            vout[2 * i + 1] = b;
          }
        };
        if constexpr (L::interleaved_access) {
          /* The loop below reads eight streams at a time in the backward direction. For arrays of
             more than 32 KiB, reading one stream after the other is faster (docs/tuning.md). */
          if (direction == PFFFT_BACKWARD && L::block_vecs * blocks * sizeof(Vec) > 32768) {
            for (int q = 0; q < lanes; ++q)
              for (ptrdiff_t k = 0; k < blocks; ++k) move_element(k, q);
            return;
          }
        }
        for (ptrdiff_t k = 0; k < blocks; ++k) {
#pragma GCC unroll reorder_unroll
          for (int q = 0; q < lanes; ++q) move_element(k, q);
        }
      }
    }
  }
};

} /* namespace */
