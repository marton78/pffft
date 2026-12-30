// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief `Convolution`: products of two spectra, for `pffft_zconvolve()` and the other convolution
functions of the C interface.

The spectrum of the circular convolution of two signals is the product of their spectra, number by
number. So a program can convolve two signals by two forward transforms, a function of this file and
a backward transform. The functions of the C interface (`api.hpp`) call the functions with the same
names here. The public header `pffft.h` describes them for the users.

All spectra are in the internal order. The order of the numbers does not matter for a product, if it
is the same in both spectra. So a program saves the time for the reordering. A spectrum consists of
pairs of vectors: a vector of real parts, then a vector of imaginary parts. The functions multiply
one pair after the other. With one lane, a vector is a single scalar.

In a real transform, F(0) and F(N/2) are an exception. These two numbers are real, and with more
than one lane they share the place of one complex number. So their products are computed separately.
`nyquist_index()` says where the two numbers are.

A zero-phase filter is symmetric around the time 0, so its spectrum is real. `zconvert_zp()`
prepares such a spectrum, and `zconvolve_zp()` multiplies by it. This takes only half as many
multiplications.

All arrays of a function can be the same array. docs/glossary.md explains the terms.
*/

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

/// The products of spectra for one layout.
///
/// `zconvolve_accumulate()` and `zconvolve_scale()` take the factor by reference. The backend for
/// NEON reads the factor through a pointer. A parameter by value would become a local variable when
/// the function is inlined, and GCC's stack protector adds a check to each function that takes the
/// address of a local variable.
///
/// @tparam L  the layout
template <class L> struct Convolution
{
  using Ops    = Ops_t<L>;
  using Vec    = Vec_t<L>;
  using Reg    = Reg_t<L>;
  using Scalar = Scalar_t<L>;

  static constexpr int lanes = L::lanes;

  /// What a product function writes to `ab`.
  enum class Product {
    plain,       ///< ab = a * b
    scaled,      ///< ab = a * b * scaling
    accumulated  ///< ab = ab + a * b * scaling
  };

  /// Says where F(N/2) is in the internal order of a real spectrum.
  ///
  /// F(0) is always the first scalar. With one lane, F(N/2) is the last scalar. With more lanes,
  /// F(0) is in lane 0 of the first vector, which has real parts. F(N/2) is in lane 0 of the second
  /// vector, in the place of the imaginary part of F(0).
  ///
  /// @param s  the setup
  /// @returns the place of F(N/2), counted in scalars from the start of the spectrum
  static ALWAYS_INLINE(int) nyquist_index(const Setup<L>* s)
  {
    return lanes == 1 ? 2 * s->Ncvec - 1 : lanes;
  }

  /// Multiplies two real numbers of the spectra, such as F(0) of both.
  /// @tparam P       what to compute
  /// @param a, b     the factors
  /// @param ab       the old value of the result. Only used if `P` is `Product::accumulated`.
  /// @param scaling  a third factor. Not used if `P` is `Product::plain`.
  /// @returns the new value of the result
  template <Product P>
  static ALWAYS_INLINE(Scalar) multiply_real(Scalar a, Scalar b, const Scalar& ab, Scalar scaling)
  {
    if constexpr (P == Product::accumulated) return ab + a * b * scaling;
    else if constexpr (P == Product::scaled) return a * b * scaling;
    else return a * b;
  }

  /// Multiplies the complex numbers in one pair of vectors.
  /// @tparam P       what to compute
  /// @param a, b     the factors: a vector of real parts, then a vector of imaginary parts
  /// @param ab       the result, in the same form
  /// @param scaling  a third factor, in all lanes. Not used if `P` is `Product::plain`.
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

  /// Multiplies two spectra. This is the code of `zconvolve()`, `zconvolve_scale()` and
  /// `zconvolve_accumulate()`.
  /// @tparam P       what to compute
  /// @param s        the setup
  /// @param a, b     the spectra
  /// @param ab       the result
  /// @param scaling  a third factor. Not used if `P` is `Product::plain`.
  template <Product P>
  static ALWAYS_INLINE(void) multiply_spectra(const Setup<L>* s, const Scalar* a, const Scalar* b,
                                              Scalar* ab, const Scalar& scaling)
  {
    assert(VALIGNED(a) && VALIGNED(b) && VALIGNED(ab));
    const int  count = 2 * s->Ncvec;  // the number of vectors in a spectrum
    const bool real  = s->transform == PFFFT_REAL;

    // The products of F(0) and F(N/2), for a real transform. With more than one lane, the loop
    // below multiplies the two as if they were one complex number, and at the end these products
    // replace its result. They are computed before the loop, because the loop can write over a and
    // b.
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

  /// Computes `ab += a * b * scaling`.
  /// @param s        the setup
  /// @param a, b     the spectra
  /// @param ab       the sum to which the product is added
  /// @param scaling  a factor for all numbers
  static ALWAYS_INLINE(void) zconvolve_accumulate(const Setup<L>* s, const Scalar* a,
                                                  const Scalar* b, Scalar* ab,
                                                  const Scalar& scaling)
  {
    multiply_spectra<Product::accumulated>(s, a, b, ab, scaling);
  }

  /// Computes `ab = a * b * scaling`.
  /// @param s        the setup
  /// @param a, b     the spectra
  /// @param ab       the product
  /// @param scaling  a factor for all numbers
  static ALWAYS_INLINE(void) zconvolve_scale(const Setup<L>* s, const Scalar* a, const Scalar* b,
                                             Scalar* ab, const Scalar& scaling)
  {
    multiply_spectra<Product::scaled>(s, a, b, ab, scaling);
  }

  /// Computes `ab = a * b`.
  /// @param s     the setup
  /// @param a, b  the spectra
  /// @param ab    the product
  static ALWAYS_INLINE(void) zconvolve(const Setup<L>* s, const Scalar* a, const Scalar* b,
                                       Scalar* ab)
  {
    static const Scalar one = 1;  // not used, but a temporary 1 would be on the stack
    multiply_spectra<Product::plain>(s, a, b, ab, one);
  }

  /**
  Prepares the spectrum of a zero-phase filter for `zconvolve_zp()`.

  The function multiplies the real parts by `scaling` / N, and sets the imaginary parts to zero.
  F(0) and F(N/2) are both real, and the function keeps and scales both. The result is in the
  internal order too.

  @param s        the setup. It must be for real transforms.
  @param in       the spectrum of the filter
  @param out      the result
  @param scaling  the factor. With 1, a forward transform, `zconvolve_zp()` and a backward transform
                  give the circular convolution of a signal with the filter, without another factor.
  @returns 0, or -1 if the setup is for complex transforms
  */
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

    // With one lane, F(0) is a scalar alone at the start, and the pairs come after it.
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

  /// Computes `ab = x * hzp`. The numbers of `hzp` are real. Each multiplies the real and the
  /// imaginary part of a number of `x`.
  /// @param s    the setup. It must be for real transforms.
  /// @param x    the spectrum of a signal
  /// @param hzp  a filter from `zconvert_zp()`
  /// @param ab   the product
  /// @returns 0, or -1 if the setup is for complex transforms
  static ALWAYS_INLINE(int) zconvolve_zp(const Setup<L>* s, const Scalar* x, const Scalar* hzp,
                                         Scalar* ab)
  {
    if (s->transform != PFFFT_REAL) return -1;
    assert(VALIGNED(x) && VALIGNED(hzp) && VALIGNED(ab));

    // computed before the loop, because the loop can write over x and hzp
    const int    nyquist    = nyquist_index(s);
    const Scalar ab_dc      = x[0] * hzp[0];
    const Scalar ab_nyquist = x[nyquist] * hzp[nyquist];

    // With one lane, the pairs come after F(0), as in zconvert_zp().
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
