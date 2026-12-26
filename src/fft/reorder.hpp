/* zreorder: from the internal order of a transform's output to the canonical order, and back.

   Contract: The input and the output are different arrays.

   Needs: Fft.

   License: see pffft_priv_impl.hpp. */

/* Eight complex numbers in the order 0 1 2 3 4 5 6 7 become 0 7 6 5 4 3 2 1, any other count n of
   them 0 n-1 ... 2 1. The input is N groups of four, in_stride vectors apart, each a vector of real
   parts and one of imaginary parts. The output is pairs [re im], two per vector, and is written
   from its end out down. */
template <class L>
void Fft<L>::reversed_copy(int N, const Vec* in, int in_stride, Vec* out)
{
  Reg first, before; /* the pairs 0 1 of the input; the last two pairs of the group before */
  INTERLEAVE2(in[0], in[1], first, before);
  *--out = VSWAPHL(first, before); /* VSWAPHL([a b], [c d]) is [c b] */
  for (int k = 1; k < N; ++k) {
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
   out_stride vectors apart. The first group written is the last one in the order of the numbers, so
   out is its address and out_stride is negative. */
template <class L>
void Fft<L>::unreversed_copy(int N, const Vec* in, Vec* out, int out_stride)
{
  Reg first = *in++, before = first; /* before: the vector before the two of this group */
  for (int k = 1; k < N; ++k) {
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

template <class L>
void Fft<L>::zreorder(const Setup<L>* setup, const Scalar* in, Scalar* out,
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
    const int  Ncvec = setup->Ncvec;
    const int  dk    = Ncvec / lanes; /* the number of blocks of the internal order */
    const Vec* vin   = (const Vec*) in;
    Vec*       vout  = (Vec*) out;
    assert(in != out && VALIGNED(in) && VALIGNED(out));
    if (L::has_real && setup->transform == PFFFT_REAL) {
      if constexpr (L::has_real) {
        /* The canonical order has four streams of a quarter each. Two vectors of every block of
           eight belong to each. Streams 0 and 2 go up with k, streams 1 and 3 go down. */
        const int quarter = 2 * dk;
        if (direction == PFFFT_FORWARD) {
          Vec *stream0 = vout, *stream2 = vout + 2 * quarter;
          for (int k = 0; k < dk; ++k) {
            const Vec* block = vin + 8 * k;
            INTERLEAVE2(block[0], block[1], stream0[2 * k], stream0[2 * k + 1]);
            INTERLEAVE2(block[4], block[5], stream2[2 * k], stream2[2 * k + 1]);
          }
          Vec *end1 = vout + 2 * quarter, *end3 = vout + 4 * quarter;
          reversed_copy(dk, vin + 2, 8, end1);
          reversed_copy(dk, vin + 6, 8, end3);
        } else {
          const Vec *stream0 = vin, *stream1 = vin + quarter;
          const Vec *stream2 = vin + 2 * quarter, *stream3 = vin + 3 * quarter;
          for (int k = 0; k < dk; ++k) {
            Vec* block = vout + 8 * k;
            UNINTERLEAVE2(stream0[2 * k], stream0[2 * k + 1], block[0], block[1]);
            UNINTERLEAVE2(stream2[2 * k], stream2[2 * k + 1], block[4], block[5]);
          }
          Vec* last_block = vout + 8 * (dk - 1);
          unreversed_copy(dk, stream1, last_block + 2, -8);
          unreversed_copy(dk, stream3, last_block + 6, -8);
        }
      }
    } else {
      /* element q of block k of the internal order is element k + q * dk of the canonical one */
      for (int i = 0; i < Ncvec; ++i) {
        const int k = i / lanes, q = i % lanes, to = k + q * dk;
        if (direction == PFFFT_FORWARD)
          INTERLEAVE2(vin[2 * i], vin[2 * i + 1], vout[2 * to], vout[2 * to + 1]);
        else UNINTERLEAVE2(vin[2 * to], vin[2 * to + 1], vout[2 * i], vout[2 * i + 1]);
      }
    }
  }
}
