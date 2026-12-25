/* zreorder: from the internal order of a transform's output to the canonical order, and back.

   Contract: The input and the output are different arrays.

   Needs: Fft.

   License: see pffft_priv_impl.hpp. */

/* [0 0 1 2 3 4 5 6 7 8] -> [0 8 7 6 5 4 3 2 1] */
template <class L>
void Fft<L>::reversed_copy(int N, const Vec* in, int in_stride, Vec* out)
{
  Reg g0, g1;
  INTERLEAVE2(in[0], in[1], g0, g1);

  *--out = VSWAPHL(g0, g1); /* [g0l, g0h], [g1l g1h] -> [g1l, g0h] */
  for (int k = 1; k < N; ++k) {
    Reg h0, h1;
    in += in_stride;
    INTERLEAVE2(in[0], in[1], h0, h1);
    *--out = VSWAPHL(g1, h0);
    *--out = VSWAPHL(h0, h1);
    g1     = h1;
  }
  *--out = VSWAPHL(g1, g0);
}

template <class L>
void Fft<L>::unreversed_copy(int N, const Vec* in, Vec* out, int out_stride)
{
  Reg g0, g1, h0, h1;
  g0 = g1 = in[0];
  ++in;
  for (int k = 1; k < N; ++k) {
    h0 = *in++;
    h1 = *in++;
    g1 = VSWAPHL(g1, h0);
    h0 = VSWAPHL(h0, h1);
    UNINTERLEAVE2(h0, g1, out[0], out[1]);
    out += out_stride;
    g1   = h1;
  }
  h0 = *in++;
  h1 = g0;
  g1 = VSWAPHL(g1, h0);
  h0 = VSWAPHL(h0, h1);
  UNINTERLEAVE2(h0, g1, out[0], out[1]);
}

template <class L>
void Fft<L>::zreorder(const Setup* setup, const Scalar* in, Scalar* out,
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
    const int                  Ncvec = setup->Ncvec;
    [[maybe_unused]] const int N     = setup->head.N;
    const Vec*                 vin   = (const Vec*) in;
    Vec*                       vout  = (Vec*) out;
    assert(in != out && VALIGNED(in) && VALIGNED(out));
    if (has_real && setup->transform == PFFFT_REAL) {
      if constexpr (has_real) {
        int dk = N / 32;
        if (direction == PFFFT_FORWARD) {
          for (int k = 0; k < dk; ++k) {
            INTERLEAVE2(vin[k * 8 + 0], vin[k * 8 + 1], vout[2 * (0 * dk + k) + 0],
                        vout[2 * (0 * dk + k) + 1]);
            INTERLEAVE2(vin[k * 8 + 4], vin[k * 8 + 5], vout[2 * (2 * dk + k) + 0],
                        vout[2 * (2 * dk + k) + 1]);
          }
          reversed_copy(dk, vin + 2, 8, (Vec*) (out + N / 2));
          reversed_copy(dk, vin + 6, 8, (Vec*) (out + N));
        } else {
          for (int k = 0; k < dk; ++k) {
            UNINTERLEAVE2(vin[2 * (0 * dk + k) + 0], vin[2 * (0 * dk + k) + 1], vout[k * 8 + 0],
                          vout[k * 8 + 1]);
            UNINTERLEAVE2(vin[2 * (2 * dk + k) + 0], vin[2 * (2 * dk + k) + 1], vout[k * 8 + 4],
                          vout[k * 8 + 5]);
          }
          unreversed_copy(dk, (Vec*) (in + N / 4), (Vec*) (out + N - 6 * lanes), -8);
          unreversed_copy(dk, (Vec*) (in + 3 * N / 4), (Vec*) (out + N - 2 * lanes), -8);
        }
      }
    } else {
      if (direction == PFFFT_FORWARD) {
        for (int k = 0; k < Ncvec; ++k) {
          int kk = (k / lanes) + (k % lanes) * (Ncvec / lanes);
          INTERLEAVE2(vin[k * 2], vin[k * 2 + 1], vout[kk * 2], vout[kk * 2 + 1]);
        }
      } else {
        for (int k = 0; k < Ncvec; ++k) {
          int kk = (k / lanes) + (k % lanes) * (Ncvec / lanes);
          UNINTERLEAVE2(vin[kk * 2], vin[kk * 2 + 1], vout[k * 2], vout[k * 2 + 1]);
        }
      }
    }
  }
}
