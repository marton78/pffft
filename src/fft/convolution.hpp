/* The products of two spectra in the internal order: zconvolve and its variants, and
   zconvert_zp.

   Contract: All arrays can be the same one. The functions ..._zp are for real transforms only.

   Needs: Fft.

   License: see pffft_priv_impl.hpp. */

/* one step of the loop of the three convolutions below: two complex
   vectors of a and b, from vector K on, multiplied, and each product x, for
   vector j of ab, passed to STORE(j, x): ZCONV_ACCUMULATE (ab += x*scaling),
   ZCONV_SCALE (ab = x*scaling) or ZCONV_PLAIN (ab = x). It uses the
   caller's va, vb, vab and vscal by name. A macro for the reason and with
   the rules given in butterflies.hpp: one always-inline function for the
   three loops made a loop longer on MSVC (for x64 and arm64) whichever
   loop it took, since the loops count in different ways (the indices 2*i
   or k). */
#define ZCONV_STEP(K, ar, ai, br, bi, STORE) \
  ar = va[K + 0];                            \
  ai = va[K + 1];                            \
  br = vb[K + 0];                            \
  bi = vb[K + 1];                            \
  VCPLXMUL(ar, ai, br, bi);                  \
  STORE(K + 0, ar);                          \
  STORE(K + 1, ai);                          \
  ar = va[K + 2];                            \
  ai = va[K + 3];                            \
  br = vb[K + 2];                            \
  bi = vb[K + 3];                            \
  VCPLXMUL(ar, ai, br, bi);                  \
  STORE(K + 2, ar);                          \
  STORE(K + 3, ai)
#define ZCONV_ACCUMULATE(j, x) vab[j] = VMADD(x, vscal, vab[j])
#define ZCONV_SCALE(j, x)      vab[j] = VMUL(x, vscal)
#define ZCONV_PLAIN(j, x)      vab[j] = x

template <class L>
void Fft<L>::zconvolve_accumulate(const Setup* s, const Scalar* a, const Scalar* b, Scalar* ab,
                                  const Scalar& scaling)
{
  if constexpr (lanes == 1) {
    int NcvecMulTwo = 2 * s->Ncvec; /* int Ncvec = s->Ncvec; */
    int k;                          /* was i -- but always used "2*i" - except at for() */

    if (s->transform == PFFFT_REAL) {
      /* take care of the fftpack ordering */
      ab[0]               += a[0] * b[0] * scaling;
      ab[NcvecMulTwo - 1] += a[NcvecMulTwo - 1] * b[NcvecMulTwo - 1] * scaling;
      ++ab;
      ++a;
      ++b;
      NcvecMulTwo -= 2;
    }
    for (k = 0; k < NcvecMulTwo; k += 2) {
      Scalar ar, ai, br, bi;
      ar = a[k + 0];
      ai = a[k + 1];
      br = b[k + 0];
      bi = b[k + 1];
      VCPLXMUL(ar, ai, br, bi);
      ab[k + 0] += ar * scaling;
      ab[k + 1] += ai * scaling;
    }
  } else {
    int        Ncvec = s->Ncvec;
    const Vec* va    = (const Vec*) a;
    const Vec* vb    = (const Vec*) b;
    Vec*       vab   = (Vec*) ab;

    Scalar ar0, ai0, br0, bi0, abr0, abi0;
    Reg    vscal = LD_PS1(scaling);
    int    i;

    assert(VALIGNED(a) && VALIGNED(b) && VALIGNED(ab));
    ar0  = ((Union*) va)[0].f[0];
    ai0  = ((Union*) va)[1].f[0];
    br0  = ((Union*) vb)[0].f[0];
    bi0  = ((Union*) vb)[1].f[0];
    abr0 = ((Union*) vab)[0].f[0];
    abi0 = ((Union*) vab)[1].f[0];

    for (i = 0; i < Ncvec; i += 2) {
      Reg ar, ai, br, bi;
      ZCONV_STEP(2 * i, ar, ai, br, bi, ZCONV_ACCUMULATE);
    }
    if (s->transform == PFFFT_REAL) {
      ((Union*) vab)[0].f[0] = abr0 + ar0 * br0 * scaling;
      ((Union*) vab)[1].f[0] = abi0 + ai0 * bi0 * scaling;
    }
  }
}

template <class L>
void Fft<L>::zconvolve_scale(const Setup* s, const Scalar* a, const Scalar* b, Scalar* ab,
                             const Scalar& scaling)
{
  if constexpr (lanes == 1) {
    int NcvecMulTwo = 2 * s->Ncvec; /* int Ncvec = s->Ncvec; */
    int k;                          /* was i -- but always used "2*i" - except at for() */

    if (s->transform == PFFFT_REAL) {
      /* take care of the fftpack ordering */
      ab[0]               = a[0] * b[0] * scaling;
      ab[NcvecMulTwo - 1] = a[NcvecMulTwo - 1] * b[NcvecMulTwo - 1] * scaling;
      ++ab;
      ++a;
      ++b;
      NcvecMulTwo -= 2;
    }
    for (k = 0; k < NcvecMulTwo; k += 2) {
      Scalar ar, ai, br, bi;
      ar = a[k + 0];
      ai = a[k + 1];
      br = b[k + 0];
      bi = b[k + 1];
      VCPLXMUL(ar, ai, br, bi);
      ab[k + 0] = ar * scaling;
      ab[k + 1] = ai * scaling;
    }
  } else {
    Reg        vscal = LD_PS1(scaling);
    const Vec* va    = (const Vec*) a;
    const Vec* vb    = (const Vec*) b;
    Vec*       vab   = (Vec*) ab;
    Scalar     sar, sai, sbr, sbi;
    int        k; /* was i -- but always used "2*i" - except at for() */
    const int  NcvecMulTwo = 2 * s->Ncvec;

    assert(VALIGNED(a) && VALIGNED(b) && VALIGNED(ab));
    sar = ((Union*) va)[0].f[0];
    sai = ((Union*) va)[1].f[0];
    sbr = ((Union*) vb)[0].f[0];
    sbi = ((Union*) vb)[1].f[0];

    for (k = 0; k < NcvecMulTwo; k += 4) {
      Reg var, vai, vbr, vbi;
      ZCONV_STEP(k, var, vai, vbr, vbi, ZCONV_SCALE);
    }

    if (s->transform == PFFFT_REAL) {
      ((Union*) vab)[0].f[0] = sar * sbr * scaling;
      ((Union*) vab)[1].f[0] = sai * sbi * scaling;
    }
  }
}

template <class L>
void Fft<L>::zconvolve(const Setup* s, const Scalar* a, const Scalar* b, Scalar* ab)
{
  if constexpr (lanes == 1) {
    int NcvecMulTwo = 2 * s->Ncvec; /* int Ncvec = s->Ncvec; */
    int k;                          /* was i -- but always used "2*i" - except at for() */

    if (s->transform == PFFFT_REAL) {
      /* take care of the fftpack ordering */
      ab[0]               = a[0] * b[0];
      ab[NcvecMulTwo - 1] = a[NcvecMulTwo - 1] * b[NcvecMulTwo - 1];
      ++ab;
      ++a;
      ++b;
      NcvecMulTwo -= 2;
    }
    for (k = 0; k < NcvecMulTwo; k += 2) {
      Scalar ar, ai, br, bi;
      ar = a[k + 0];
      ai = a[k + 1];
      br = b[k + 0];
      bi = b[k + 1];
      VCPLXMUL(ar, ai, br, bi);
      ab[k + 0] = ar;
      ab[k + 1] = ai;
    }
  } else {
    const Vec* va  = (const Vec*) a;
    const Vec* vb  = (const Vec*) b;
    Vec*       vab = (Vec*) ab;
    Scalar     sar, sai, sbr, sbi;
    int        k; /* was i -- but always used "2*i" - except at for() */
    const int  NcvecMulTwo = 2 * s->Ncvec;

    assert(VALIGNED(a) && VALIGNED(b) && VALIGNED(ab));
    sar = ((Union*) va)[0].f[0];
    sai = ((Union*) va)[1].f[0];
    sbr = ((Union*) vb)[0].f[0];
    sbi = ((Union*) vb)[1].f[0];

    for (k = 0; k < NcvecMulTwo; k += 4) {
      Reg var, vai, vbr, vbi;
      ZCONV_STEP(k, var, vai, vbr, vbi, ZCONV_PLAIN);
    }

    if (s->transform == PFFFT_REAL) {
      ((Union*) vab)[0].f[0] = sar * sbr;
      ((Union*) vab)[1].f[0] = sai * sbi;
    }
  }
}

#undef ZCONV_STEP
#undef ZCONV_ACCUMULATE
#undef ZCONV_SCALE
#undef ZCONV_PLAIN

/* zconvert_zp and zconvolve_zp are for real transforms only, and return -1 for
   the setups of complex ones. */
template <class L>
int Fft<L>::zconvert_zp(const Setup* s, const Scalar* in, Scalar* out, Scalar scaling)
{
  if constexpr (lanes == 1) {
    int    k, N2 = s->Ncvec * 2;
    Scalar nscaling = scaling / (Scalar) s->head.N; /* unit-gain normalization */
    if (s->transform != PFFFT_REAL) return -1;
    out[0]      = in[0] * nscaling;
    out[N2 - 1] = in[N2 - 1] * nscaling;
    for (k = 1; k < s->Ncvec; ++k) {
      out[2 * k - 1] = in[2 * k - 1] * nscaling;
      out[2 * k]     = 0.f;
    }
    return 0;
  } else {
    int j, nv; /* number of simd vectors: alternating real/imag vector pairs */
    /* no RESTRICT: in may alias out by contract */
    const Vec* vin  = (const Vec*) in;
    Vec*       vout = (Vec*) out;
    Scalar     nscaling;
    Reg        vs;
    nv       = s->Ncvec * 2;
    nscaling = scaling / (Scalar) s->head.N; /* unit-gain normalization */
    vs       = LD_PS1(nscaling);
    if (s->transform != PFFFT_REAL) return -1;
    assert(VALIGNED(in) && VALIGNED(out));
    /*
      The unordered result of a forward real transform: the vectors with
      even indices hold the real parts of 4 coefficients each, and those with
      odd indices the imaginary parts. The first complex element is the
      exception. F(0) and the Nyquist coefficient F(N/2) are real and share
      this element:
      - lane 0 of vector 0 holds F(0);
      - lane 0 of vector 1 holds F(N/2).
      pffft_zconvolve_accumulate() multiplies these two separately, too.
      The zero-phase form has the real vectors and F(N/2), scaled, and zeros
      in place of the imaginary parts.

      The conversion applies a 1/N factor (times 'scaling'): with
      scaling == 1, transform(x, FORWARD) -> zconvolve_zp() ->
      transform(.., BACKWARD) yields the circular convolution of x
      with the filter at unit gain. */
    vout[0] = VMUL(vin[0], vs);
    {
      /* latch the scaled Nyquist coefficient before zeroing: with
         in == out the vector store below would destroy vin[1].f[0] */
      const Scalar nyquist    = ((const Union*) vin)[1].f[0] * nscaling;
      const Reg    vz         = VZERO();
      vout[1]                 = vz;
      ((Union*) vout)[1].f[0] = nyquist;
      for (j = 2; j < nv; j += 2) {
        vout[j]     = VMUL(vin[j], vs);
        vout[j + 1] = vz;
      }
    }
    return 0;
  }
}

template <class L>
int Fft<L>::zconvolve_zp(const Setup* s, const Scalar* x, const Scalar* hzp, Scalar* ab)
{
  if constexpr (lanes == 1) {
    int k, N2 = s->Ncvec * 2;
    if (s->transform != PFFFT_REAL) return -1;
    ab[0]      = x[0] * hzp[0];
    ab[N2 - 1] = x[N2 - 1] * hzp[N2 - 1];
    for (k = 1; k < N2 - 1; k += 2) {
      Scalar hr = hzp[k];
      ab[k]     = x[k] * hr;
      ab[k + 1] = x[k + 1] * hr;
    }
    return 0;
  } else {
    int j, np; /* number of real/imag vector pairs */
    /* no RESTRICT: any pair of pointers may alias by contract */
    const Vec* vx  = (const Vec*) x;
    const Vec* vh  = (const Vec*) hzp;
    Vec*       vab = (Vec*) ab;
    np             = s->Ncvec;
    if (s->transform != PFFFT_REAL) return -1;
    assert(VALIGNED(x) && VALIGNED(hzp) && VALIGNED(ab));
    /*
      with a zero-phase filter (imag vectors all zero):
      Y_re = X_re * H_re   and   Y_im = X_im * H_re.
      The first two vectors additionally carry the real DC and Nyquist
      coefficients in their f[0] lanes (see zconvert_zp), so that
      pair is finished scalar-wise, component-wise, exactly like
      zconvolve_accumulate() does. */
    {
      /* note: the Nyquist product reads hv1.f[0], not hv0.f[0] */
      Union xv1, hv0, hv1;
      xv1.v                  = vx[1];
      hv0.v                  = vh[0];
      hv1.v                  = vh[1];
      vab[0]                 = VMUL(vx[0], vh[0]);
      ((Union*) vab)[1].f[0] = xv1.f[0] * hv1.f[0];
      ((Union*) vab)[1].f[1] = xv1.f[1] * hv0.f[1];
      ((Union*) vab)[1].f[2] = xv1.f[2] * hv0.f[2];
      ((Union*) vab)[1].f[3] = xv1.f[3] * hv0.f[3];
    }
    for (j = 1; j < np; ++j) {
      Reg hr         = vh[2 * j];
      vab[2 * j]     = VMUL(vx[2 * j], hr);
      vab[2 * j + 1] = VMUL(vx[2 * j + 1], hr);
    }
    return 0;
  }
}
