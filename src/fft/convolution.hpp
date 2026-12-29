// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

// The products of two spectra in the internal order: zconvolve and its variants, and
// zconvert_zp.
//
// Contract: All arrays can be the same one. The functions ..._zp are for real transforms only.

#ifndef PFFFT_FFT_CONVOLUTION_HPP
#define PFFFT_FFT_CONVOLUTION_HPP

#include "../pffft_config.h"
#include "../simd/pf_backend.h"
#include "layout.hpp"
#include "pffft_types.h"
#include "setup.hpp"

#include <cassert>
#include <cstddef>

namespace {

// The products of two transforms. zconvolve_accumulate and zconvolve_scale take the factor by
// reference: the NEON backend reads the factor through a pointer, and GCC's stack protector
// guards a function that takes the address of a local variable. A parameter by value would become
// such a variable when the function is inlined.
template <class L> struct Convolution
{
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Reg    = Reg_t<L>;
  using Scalar = Scalar_t<L>;

  static constexpr int lanes = L::lanes;

  // what a convolution writes
  enum class Product {
    plain,       // ab = a * b
    scaled,      // ab = a * b * scaling
    accumulated  // ab = ab + a * b * scaling
  };

  // X(0) and X(N/2) of a real transform are real. This is the index of X(N/2) in the internal
  // order. With one lane, X(0) is the first scalar and X(N/2) the last one. With more lanes, the
  // two share a complex coefficient: X(0) is in lane 0 of the first vector, X(N/2) in lane 0 of the
  // second.
  static ALWAYS_INLINE(int) nyquist_index(const Setup<L>* s)
  {
    return lanes == 1 ? 2 * s->Ncvec - 1 : lanes;
  }

  // The product of two real coefficients
  template <Product P>
  static ALWAYS_INLINE(Scalar) multiply_real(Scalar a, Scalar b, const Scalar& ab, Scalar scaling)
  {
    if constexpr (P == Product::accumulated) return ab + a * b * scaling;
    else if constexpr (P == Product::scaled) return a * b * scaling;
    else return a * b;
  }

  // The products of the complex coefficients in one pair of vectors, the real parts and the
  // imaginary parts
  template <Product P>
  static ALWAYS_INLINE(void) multiply_pair(const Vec* a, const Vec* b, Vec* ab, Reg scaling)
  {
    Reg re = a[0], im = a[1], b_re = b[0], b_im = b[1];
    VCPLXMUL(re, im, b_re, b_im);
    if constexpr (P == Product::accumulated) {
      ab[0] = VMADD(re, scaling, ab[0]);
      ab[1] = VMADD(im, scaling, ab[1]);
    } else if constexpr (P == Product::scaled) {
      ab[0] = VMUL(re, scaling);
      ab[1] = VMUL(im, scaling);
    } else {
      ab[0] = re;
      ab[1] = im;
    }
  }

  // The code of zconvolve, zconvolve_scale and zconvolve_accumulate
  template <Product P>
  static ALWAYS_INLINE(void) multiply_spectra(const Setup<L>* s, const Scalar* a, const Scalar* b,
                                              Scalar* ab, const Scalar& scaling)
  {
    assert(VALIGNED(a) && VALIGNED(b) && VALIGNED(ab));
    const int  count = 2 * s->Ncvec;  // the vectors of a spectrum
    const bool real  = s->transform == PFFFT_REAL;

    // The products of X(0) and X(N/2), for a real transform. With more than one lane, the loop
    // below multiplies the two as if they were one complex coefficient, and these products replace
    // the result. They are computed before the loop, because the loop can write over a and b.
    const int    nyquist    = nyquist_index(s);
    const Scalar ab_dc      = multiply_real<P>(a[0], b[0], ab[0], scaling);
    const Scalar ab_nyquist = multiply_real<P>(a[nyquist], b[nyquist], ab[nyquist], scaling);

    const Vec* va     = as_vectors<L>(a);
    const Vec* vb     = as_vectors<L>(b);
    Vec*       vab    = as_vectors<L>(ab);
    const Reg  factor = LD_PS1(scaling);
    if constexpr (lanes == 1) {
      const int first = real ? 1 : 0;
      for (int k = first; k < count - first; k += 2)
        multiply_pair<P>(va + k, vb + k, vab + k, factor);
    } else {
      for (int k = 0; k < count; k += 4) {
        multiply_pair<P>(va + k, vb + k, vab + k, factor);
        multiply_pair<P>(va + k + 2, vb + k + 2, vab + k + 2, factor);
      }
    }
    if (real) {
      ab[0]       = ab_dc;
      ab[nyquist] = ab_nyquist;
    }
  }

  static ALWAYS_INLINE(void) zconvolve_accumulate(const Setup<L>* s, const Scalar* a,
                                                  const Scalar* b, Scalar* ab,
                                                  const Scalar& scaling)
  {
    multiply_spectra<Product::accumulated>(s, a, b, ab, scaling);
  }

  static ALWAYS_INLINE(void) zconvolve_scale(const Setup<L>* s, const Scalar* a, const Scalar* b,
                                             Scalar* ab, const Scalar& scaling)
  {
    multiply_spectra<Product::scaled>(s, a, b, ab, scaling);
  }

  static ALWAYS_INLINE(void) zconvolve(const Setup<L>* s, const Scalar* a, const Scalar* b,
                                       Scalar* ab)
  {
    static const Scalar one = 1;  // not used, but a temporary 1 would be on the stack
    multiply_spectra<Product::plain>(s, a, b, ab, one);
  }

  // zconvert_zp and zconvolve_zp are for real transforms only. For the setups of complex ones they
  // return -1.
  //
  // The spectrum H of a zero-phase filter is real. The zero-phase form is H in the internal order,
  // with zeros for the imaginary parts. H(N/2) stays at nyquist_index().

  // Converts a spectrum to the zero-phase form, and multiplies it by scaling / N. With scaling ==
  // 1, transform(x, FORWARD), zconvolve_zp and transform(.., BACKWARD) give the circular
  // convolution of x with the filter, at unit gain.
  static ALWAYS_INLINE(int) zconvert_zp(const Setup<L>* s, const Scalar* in, Scalar* out,
                                        Scalar scaling)
  {
    if (s->transform != PFFFT_REAL) return -1;
    assert(VALIGNED(in) && VALIGNED(out));
    const Scalar factor = scaling / Scalar(s->N);

    // computed before the loop, because the loop can write over in
    const int    nyquist     = nyquist_index(s);
    const Scalar out_dc      = in[0] * factor;
    const Scalar out_nyquist = in[nyquist] * factor;

    // with one lane, the pairs start after X(0)
    const int    first   = lanes == 1 ? 1 : 0;
    const size_t pairs   = s->Ncvec - first;
    const Vec*   vin     = as_vectors<L>(in) + first;
    Vec*         vout    = as_vectors<L>(out) + first;
    const Reg    vfactor = LD_PS1(factor), zero = VZERO();
    for (size_t j = 0; j < pairs; ++j) {
      vout[2 * j]     = VMUL(vin[2 * j], vfactor);
      vout[2 * j + 1] = zero;
    }
    if (lanes == 1) out[0] = out_dc;
    out[nyquist] = out_nyquist;
    return 0;
  }

  // ab = x * h, with h in the zero-phase form. The real part of h multiplies both parts of x.
  static ALWAYS_INLINE(int) zconvolve_zp(const Setup<L>* s, const Scalar* x, const Scalar* hzp,
                                         Scalar* ab)
  {
    if (s->transform != PFFFT_REAL) return -1;
    assert(VALIGNED(x) && VALIGNED(hzp) && VALIGNED(ab));

    // computed before the loop, because the loop can write over x and hzp
    const int    nyquist    = nyquist_index(s);
    const Scalar ab_dc      = x[0] * hzp[0];
    const Scalar ab_nyquist = x[nyquist] * hzp[nyquist];

    // with one lane, the pairs start after X(0)
    const int    first = lanes == 1 ? 1 : 0;
    const size_t pairs = s->Ncvec - first;
    const Vec*   vx    = as_vectors<L>(x) + first;
    const Vec*   vh    = as_vectors<L>(hzp) + first;
    Vec*         vab   = as_vectors<L>(ab) + first;
    for (size_t j = 0; j < pairs; ++j) {
      const Reg h_re = vh[2 * j];
      vab[2 * j]     = VMUL(vx[2 * j], h_re);
      vab[2 * j + 1] = VMUL(vx[2 * j + 1], h_re);
    }
    if (lanes == 1) ab[0] = ab_dc;
    ab[nyquist] = ab_nyquist;
    return 0;
  }
};

}  // namespace

#endif  // PFFFT_FFT_CONVOLUTION_HPP
