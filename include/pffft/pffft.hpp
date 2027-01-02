/* Copyright (c) 2020  Dario Mambro ( dario.mambro@gmail.com )
   Copyright (c) 2020  Hayati Ayguen ( h_ayguen@web.de )

   Redistribution and use of the Software in source and binary forms,
   with or without modification, is permitted provided that the
   following conditions are met:

   - Neither the names of PFFFT, nor the names of its
   sponsors or contributors may be used to endorse or promote products
   derived from this Software without specific prior written permission.

   - Redistributions of source code must retain the above copyright
   notices, this list of conditions, and the disclaimer below.

   - Redistributions in binary form must reproduce the above copyright
   notice, this list of conditions, and the disclaimer below in the
   documentation and/or other materials provided with the
   distribution.

   THIS SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
   EXPRESS OR IMPLIED, INCLUDING, BUT NOT LIMITED TO THE WARRANTIES OF
   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
   NONINFRINGEMENT. IN NO EVENT SHALL THE CONTRIBUTORS OR COPYRIGHT
   HOLDERS BE LIABLE FOR ANY CLAIM, INDIRECT, INCIDENTAL, SPECIAL,
   EXEMPLARY, OR CONSEQUENTIAL DAMAGES OR OTHER LIABILITY, WHETHER IN AN
   ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
   CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS WITH THE
   SOFTWARE.
*/

/**
@file
@brief `pffft::Fft<T>`: the transforms of `pffft.h` and `pffft_double.h` as a C++ class.

An object of the class has the setup and the work array for transforms of one length, and frees both
at its end. For example:

    pffft::Fft<float> fft(1024);
    pffft::AlignedVector<float> x = fft.valueVector();
    pffft::AlignedVector<std::complex<float> > spectrum = fft.spectrumVector();
    // ... fill x ...
    fft.forward(x, spectrum);
    fft.inverse(spectrum, x);    // x is 1024 times the signal

This header works with C++98 and later. The library itself is compiled as C++17.

The header serves `float` and `std::complex<float>`. A program that defines `PFFFT_ENABLE_DOUBLE`
before the `#include` gets `double` and `std::complex<double>` instead. With `PFFFT_ENABLE_FLOAT`
defined too, it gets both precisions.

`pffft.h` describes the order of the data, the scaling, and the rules for arrays that overlap. They
are the same here. A spectrum in the canonical order is an ordered spectrum of `pffft.h`. A spectrum
in the internal layout is an unordered one.

The function descriptions use the names for `float`, such as `pffft_transform()`. For `double`, the
class calls the function with the prefix `pffftd_`, such as `pffftd_transform()`. The functions for
memory and for powers of 2 serve both precisions.
*/

#pragma once

#include <complex>
#include <vector>
#include <limits>
#include <new> // IWYU pragma: keep (placement new)
#include <cassert>
#include <cstddef>
#include <utility>

// Moving an object and `= delete` need C++11. MSVC 2015 has both, but does not raise __cplusplus.
#if (__cplusplus >= 201103L || (defined(_MSC_VER) && _MSC_VER >= 1900))
#define PFFFT_HPP_CXX11 1
#else
#define PFFFT_HPP_CXX11 0
#endif

// These headers must be included at global scope. The library is compiled as C++, too. In a
// namespace, the setup types would be other types than those of the library, and GCC reports that
// with link-time optimization (-Wodr).
#if defined(PFFFT_ENABLE_FLOAT) || ( !defined(PFFFT_ENABLE_FLOAT) && !defined(PFFFT_ENABLE_DOUBLE) )
#include "pffft.h"
#endif

#if defined(PFFFT_ENABLE_DOUBLE)
#include "pffft_double.h"
#endif

namespace pffft {

/// The kind of a transform: `::PFFFT_REAL` or `::PFFFT_COMPLEX`.
typedef ::pffft_transform_t TransformType;

/// The choices of a setup that depend on the CPU. `pffft_types.h` describes the fields.
typedef ::pffft_tuning_t Tuning;

/// What `Fft<T>` needs to know about the type `T`: the types `Scalar` and `Complex`, and the C
/// functions that do not take a setup.
///
/// Only the specializations below have members. There are four, for the two precisions and for real
/// and complex transforms. All have the same members.
///
/// @tparam T  the type of the signal
template<typename T> struct Types {};
#if defined(PFFFT_ENABLE_FLOAT) || ( !defined(PFFFT_ENABLE_FLOAT) && !defined(PFFFT_ENABLE_DOUBLE) )
template<> struct Types<float>  {
  typedef float  Scalar;
  typedef ::std::complex<Scalar> Complex;

  /// Calls `pffft_simd_size()`.
  /// @returns the number of lanes, 4 or 1
  static int simd_size() { return ::pffft_simd_size(); }

  /// Calls `pffft_simd_arch()`.
  /// @returns the name of the SIMD backend
  static const char * simd_arch() { return ::pffft_simd_arch(); }

  /// Calls `pffft_default_variant()`.
  /// @returns the name of the SIMD variant for this CPU
  static const char * default_variant() { return ::pffft_default_variant(); }

  /// Calls `pffft_variant_name()`.
  /// @param k  the number of a SIMD variant, from 1 on
  /// @returns its name, or NULL
  static const char * variant_name(int k) { return ::pffft_variant_name(k); }

  /// Calls `pffft_min_fft_size()`.
  /// @returns the shortest length of a real transform
  static int minFFtsize() { return pffft_min_fft_size(::PFFFT_REAL); }

  /// Calls `pffft_default_tuning()`.
  /// @param t  gets the default tuning for this CPU
  static void defaultTuning(Tuning* t) { ::pffft_default_tuning(t, sizeof *t); }

  /// Calls `pffft_is_valid_size()`.
  /// @param N  a length
  /// @returns whether a real transform can have this length
  static bool isValidSize(int N) { return pffft_is_valid_size(N, ::PFFFT_REAL); }

  /// Calls `pffft_nearest_transform_size()`.
  /// @param N       a length
  /// @param higher  the direction of the search
  /// @returns the nearest valid length of a real transform
  static int nearestTransformSize(int N, bool higher) { return pffft_nearest_transform_size(N, ::PFFFT_REAL, higher ? 1 : 0); }
};

template<> struct Types< ::std::complex<float> >  {
  typedef float  Scalar;
  typedef ::std::complex<float>  Complex;

  /// Calls `pffft_simd_size()`.
  /// @returns the number of lanes, 4 or 1
  static int simd_size() { return ::pffft_simd_size(); }

  /// Calls `pffft_simd_arch()`.
  /// @returns the name of the SIMD backend
  static const char * simd_arch() { return ::pffft_simd_arch(); }

  /// Calls `pffft_default_variant()`.
  /// @returns the name of the SIMD variant for this CPU
  static const char * default_variant() { return ::pffft_default_variant(); }

  /// Calls `pffft_variant_name()`.
  /// @param k  the number of a SIMD variant, from 1 on
  /// @returns its name, or NULL
  static const char * variant_name(int k) { return ::pffft_variant_name(k); }

  /// Calls `pffft_min_fft_size()`.
  /// @returns the shortest length of a complex transform
  static int minFFtsize() { return pffft_min_fft_size(::PFFFT_COMPLEX); }

  /// Calls `pffft_default_tuning()`.
  /// @param t  gets the default tuning for this CPU
  static void defaultTuning(Tuning* t) { ::pffft_default_tuning(t, sizeof *t); }

  /// Calls `pffft_is_valid_size()`.
  /// @param N  a length
  /// @returns whether a complex transform can have this length
  static bool isValidSize(int N) { return pffft_is_valid_size(N, ::PFFFT_COMPLEX); }

  /// Calls `pffft_nearest_transform_size()`.
  /// @param N       a length
  /// @param higher  the direction of the search
  /// @returns the nearest valid length of a complex transform
  static int nearestTransformSize(int N, bool higher) { return pffft_nearest_transform_size(N, ::PFFFT_COMPLEX, higher ? 1 : 0); }
};
#endif

#if defined(PFFFT_ENABLE_DOUBLE)
template<> struct Types<double> {
  typedef double Scalar;
  typedef ::std::complex<Scalar> Complex;

  /// Calls `pffftd_simd_size()`.
  /// @returns the number of lanes, 4 or 1
  static int simd_size() { return ::pffftd_simd_size(); }

  /// Calls `pffftd_simd_arch()`.
  /// @returns the name of the SIMD backend
  static const char * simd_arch() { return ::pffftd_simd_arch(); }

  /// Calls `pffftd_default_variant()`.
  /// @returns the name of the SIMD variant for this CPU
  static const char * default_variant() { return ::pffftd_default_variant(); }

  /// Calls `pffftd_variant_name()`.
  /// @param k  the number of a SIMD variant, from 1 on
  /// @returns its name, or NULL
  static const char * variant_name(int k) { return ::pffftd_variant_name(k); }

  /// Calls `pffftd_min_fft_size()`.
  /// @returns the shortest length of a real transform
  static int minFFtsize() { return pffftd_min_fft_size(::PFFFT_REAL); }

  /// Calls `pffftd_default_tuning()`.
  /// @param t  gets the default tuning for this CPU
  static void defaultTuning(Tuning* t) { ::pffftd_default_tuning(t, sizeof *t); }

  /// Calls `pffftd_is_valid_size()`.
  /// @param N  a length
  /// @returns whether a real transform can have this length
  static bool isValidSize(int N) { return pffftd_is_valid_size(N, ::PFFFT_REAL); }

  /// Calls `pffftd_nearest_transform_size()`.
  /// @param N       a length
  /// @param higher  the direction of the search
  /// @returns the nearest valid length of a real transform
  static int nearestTransformSize(int N, bool higher) { return pffftd_nearest_transform_size(N, ::PFFFT_REAL, higher ? 1 : 0); }
};

template<> struct Types< ::std::complex<double> > {
  typedef double Scalar;
  typedef ::std::complex<double> Complex;

  /// Calls `pffftd_simd_size()`.
  /// @returns the number of lanes, 4 or 1
  static int simd_size() { return ::pffftd_simd_size(); }

  /// Calls `pffftd_simd_arch()`.
  /// @returns the name of the SIMD backend
  static const char * simd_arch() { return ::pffftd_simd_arch(); }

  /// Calls `pffftd_default_variant()`.
  /// @returns the name of the SIMD variant for this CPU
  static const char * default_variant() { return ::pffftd_default_variant(); }

  /// Calls `pffftd_variant_name()`.
  /// @param k  the number of a SIMD variant, from 1 on
  /// @returns its name, or NULL
  static const char * variant_name(int k) { return ::pffftd_variant_name(k); }

  /// Calls `pffftd_min_fft_size()`.
  /// @returns the shortest length of a complex transform
  static int minFFtsize() { return pffftd_min_fft_size(::PFFFT_COMPLEX); }

  /// Calls `pffftd_default_tuning()`.
  /// @param t  gets the default tuning for this CPU
  static void defaultTuning(Tuning* t) { ::pffftd_default_tuning(t, sizeof *t); }

  /// Calls `pffftd_is_valid_size()`.
  /// @param N  a length
  /// @returns whether a complex transform can have this length
  static bool isValidSize(int N) { return pffftd_is_valid_size(N, ::PFFFT_COMPLEX); }

  /// Calls `pffftd_nearest_transform_size()`.
  /// @param N       a length
  /// @param higher  the direction of the search
  /// @returns the nearest valid length of a complex transform
  static int nearestTransformSize(int N, bool higher) { return pffftd_nearest_transform_size(N, ::PFFFT_COMPLEX, higher ? 1 : 0); }
};
#endif

/// The allocator of `AlignedVector`, defined at the end of this file.
template<typename T> class PFAlloc;

namespace detail {
  /// The owner of a C setup, defined below.
  template<typename T> class Setup;
}

#if PFFFT_HPP_CXX11

/// A `std::vector` whose elements have the alignment that the transforms need.
/// @tparam T  the type of the elements
template<typename T>
using AlignedVector = typename ::std::vector< T, PFAlloc<T> >;

#else

/// A `std::vector` whose elements have the alignment that the transforms need. This is a class,
/// because C++98 has no alias templates.
/// @tparam T  the type of the elements
template <typename T>
struct AlignedVector : public ::std::vector< T, PFAlloc<T> > {
  /// Makes an empty vector.
  AlignedVector() : ::std::vector< T, PFAlloc<T> >() { }

  /// Makes a vector.
  /// @param N  the number of elements, all zero
  AlignedVector(int N) : ::std::vector< T, PFAlloc<T> >(N) { }
};

#endif

/// Transforms of one length, with their setup and their work array.
///
/// Several threads must not use one object at the same time, because they would share its work
/// array. Give each thread an object of its own.
///
/// @tparam T  the type of the signal: `float` or `double` for real transforms,
///            `std::complex<float>` or `std::complex<double>` for complex ones
template<typename T>
class Fft
{
public:

  /// The type of the signal.
  typedef T value_type;

  /// `float` or `double`.
  typedef typename Types<T>::Scalar  Scalar;

  /// `std::complex<Scalar>`.
  typedef typename Types<T>::Complex Complex;

  /// @returns whether `T` is a complex type
  static bool isComplexTransform()  { return sizeof(T) == sizeof(Complex); }

  /// @returns whether the scalars are `float`
  static bool isFloatScalar()  { return sizeof(Scalar) == sizeof(float); }

  /// @returns whether the scalars are `double`
  static bool isDoubleScalar() { return sizeof(Scalar) == sizeof(double); }

  /// Calls `pffft_next_power_of_two()`.
  /// @param N  a number from 1 to 2^30
  /// @returns the smallest power of 2 that is not below `N`
  static int nextPowerOfTwo(int N) { return ::pffft_next_power_of_two(N); }

  /// Calls `pffft_is_power_of_two()`.
  /// @param N  a number
  /// @returns whether `N` is a power of 2
  static bool isPowerOfTwo(int N) { return ::pffft_is_power_of_two(N) ? true : false; }

  /// Says how many lanes the vectors have (`pffft_simd_size()`). The valid lengths depend on this
  /// number.
  /// @returns 4, or 1 for scalar code with one lane. Never 8, although some setups run with eight
  ///          lanes.
  static int simd_size() { return Types<T>::simd_size(); }

  /// Says which SIMD instructions a setup with the default tuning uses on this CPU
  /// (`pffft_simd_arch()`).
  /// @returns the name of the SIMD backend, such as "NEON"
  static const char * simd_arch() { return Types<T>::simd_arch(); }

  /// Says which SIMD variant a setup with the default tuning runs on this CPU
  /// (`pffft_default_variant()`).
  /// @returns the name of the variant, such as "SSE1/x86_64_v3"
  static const char * default_variant() { return Types<T>::default_variant(); }

  /// Lists the SIMD variants in the library (`pffft_variant_name()`).
  /// @param k  the number of a variant, from 1 on. As the field `variant` of a `Tuning`, the number
  ///           selects this variant.
  /// @returns the name of the variant, or NULL if `k` is larger than the number of variants
  static const char * variant_name(int k) { return Types<T>::variant_name(k); }

  /// Says how short a transform of the type `T` can be (`pffft_min_fft_size()`).
  /// @returns the shortest length
  static int minFFtsize() { return Types<T>::minFFtsize(); }

  /// Says which tuning a setup takes on this CPU if the program does not give one. A program can
  /// change fields of the result, and give it to the constructor or to `prepareLength()`.
  /// @returns the default tuning
  static Tuning defaultTuning() { Tuning t; Types<T>::defaultTuning(&t); return t; }

  /// Says whether a transform can have the length `N` (`pffft_is_valid_size()`). A valid length is
  /// the shortest length times factors of 2, 3 and 5, and at most 2^26.
  /// @param N  the length
  /// @returns true if the length is valid
  static bool isValidSize(int N) { return Types<T>::isValidSize(N); }

  /// Finds a valid length near `N` (`pffft_nearest_transform_size()`).
  /// @param N       the length
  /// @param higher  what to look for if `N` is not valid: the next higher length, or the next lower
  ///                one if false
  /// @returns `N` if it is valid, else the length that was found. 0 if there is no higher one,
  ///          which is the case for `N` above 2^26.
  static int nearestTransformSize(int N, bool higher=true) { return Types<T>::nearestTransformSize(N, higher); }

  /// Prepares transforms of one length. `isValid()` says whether that worked.
  ///
  /// Transforms longer than `stackThresholdLen` use a work array on the heap, which this
  /// constructor allocates. If there is no memory for the array, these transforms use the stack
  /// too. All others always use the stack, for N values of type `T`. Threads with a small stack
  /// need a lower limit.
  ///
  /// @param length             the length N of the transforms
  /// @param stackThresholdLen  the longest transforms whose work array is on the stack
  Fft( int length, int stackThresholdLen = 4096 );

  /// Prepares transforms of one length, with a tuning of the caller (`pffft_new_setup_tuned()`).
  /// `isValid()` says whether that worked.
  /// @param length             the length N of the transforms
  /// @param tuning             the tuning of the setup
  /// @param stackThresholdLen  the longest transforms whose work array is on the stack
  Fft( int length, const Tuning& tuning, int stackThresholdLen = 4096 );

  /// Says whether the object has a setup. Without a setup, a program can only call
  /// `prepareLength()` and the methods that return a size or a name.
  /// @returns true if there is a setup
  bool isValid() const;

  /// Frees the setup and the work array.
  ~Fft();

#if PFFFT_HPP_CXX11
  // An Fft cannot be copied, only moved. Before C++11 it cannot be moved either.
  Fft(const Fft&) = delete;
  Fft& operator=(const Fft&) = delete;

  /// Takes the setup and the work array of another object.
  /// @param other  the other object, which is not valid until its `prepareLength()` is called
  Fft(Fft&& other) noexcept;

  /// Takes the setup and the work array of another object, and frees those that this object had.
  /// @param other  the other object, which is not valid until its `prepareLength()` is called
  /// @returns this object
  Fft& operator=(Fft&& other) noexcept;
#endif

  /**
  Prepares transforms of another length, with a new setup.

  - If `newLength` is below `minFFtsize()`, the object keeps its length and its setup. The result is
    false.
  - If there can be no setup for `newLength` for another reason, the object is not valid. The result
    is false.
  - If the object has this length already, it keeps its setup, even one with a tuning of the caller.
    The result is true. But if there was no memory for the work array before, the method makes a new
    setup, with the default tuning.

  @param newLength  the length N of the transforms
  @returns whether the object can transform signals of this length
  */
  bool prepareLength(int newLength);

  /// Prepares transforms of another length, with a tuning of the caller
  /// (`pffft_new_setup_tuned()`). This method makes a new setup also if the length stays the same.
  /// @param newLength  the length N of the transforms
  /// @param tuning     the tuning of the setup
  /// @returns whether the object can transform signals of this length
  bool prepareLength(int newLength, const Tuning& tuning);

  /// @returns the length N of the transforms, or 0 if the object is not valid
  int getLength() const { return length; }

  /// @returns the name of the SIMD variant that this object runs, or NULL if the object is not
  ///          valid
  const char * variant_in_use() const { return setup.variant_in_use(); }

  /// @returns the number of complex values in the spectrum of `forward()`: N for a complex
  ///          transform, N/2 for a real one
  int getSpectrumSize() const { return isComplexTransform() ? length : ( length / 2 ); }

  /// @returns the number of scalars in the spectrum of `forwardToInternalLayout()`: 2*N for a
  ///          complex transform, N for a real one
  int getInternalLayoutSize() const { return isComplexTransform() ? ( 2 * length ) : length; }

  // ---- Methods that take vectors ----
  //
  // The caller gives the output vectors their sizes, for example with the next three methods. The
  // transforms do not resize them. If the result of a method is a reference, it is the output
  // vector.

  /// @returns a vector for one signal, with `getLength()` elements
  AlignedVector<T>       valueVector() const;

  /// @returns a vector for one spectrum in the canonical order, with `getSpectrumSize()` elements
  AlignedVector<Complex> spectrumVector() const;

  /// @returns a vector for one spectrum in the internal layout, with `getInternalLayoutSize()`
  ///          elements
  AlignedVector<Scalar>  internalLayoutVector() const;

  /**
  Computes the forward transform, with the spectrum in the canonical order.

  For a complex transform, the spectrum is F(0), F(1), ... F(N-1). For a real transform, the
  spectrum is N/2 complex numbers. Number k is F(k), for k = 1 ... N/2-1. Number 0 has F(0) as its
  real part and F(N/2) as its imaginary part.

  The transforms are not scaled: `inverse(forward(x))` is N*x.

  `input` and `spectrum` can be the same array, but must not overlap in part. The types of the
  vectors allow the same array only if `T` is complex. If `T` is real, use the method that takes
  pointers.

  @param input     the signal
  @param spectrum  the result
  @returns `spectrum`
  */
  AlignedVector<Complex> & forward(const AlignedVector<T> & input, AlignedVector<Complex> & spectrum);

  /// Computes the inverse transform of a spectrum in the canonical order. The rules for the arrays
  /// are those of `forward()`.
  /// @param spectrum  the spectrum
  /// @param output    the result, N times the signal
  /// @returns `output`
  AlignedVector<T> & inverse(const AlignedVector<Complex> & spectrum, AlignedVector<T> & output);

  /**
  Computes the forward transform, with the spectrum in the internal layout. This is faster than
  `forward()`, because the numbers are not sorted. A convolution needs no sorting, see `convolve()`.

  The internal layout depends on the build, the CPU and the tuning. So give such a spectrum only to
  this object, or to an object of the same type and length with the same tuning. To store, send or
  compare spectra, use the canonical order.

  @param input                     the signal
  @param spectrum_internal_layout  the result
  @returns `spectrum_internal_layout`
  */
  AlignedVector<Scalar> & forwardToInternalLayout(
          const AlignedVector<T> & input,
          AlignedVector<Scalar> & spectrum_internal_layout );

  /// Computes the inverse transform of a spectrum in the internal layout.
  /// @param spectrum_internal_layout  the spectrum
  /// @param output                    the result, N times the signal
  /// @returns `output`
  AlignedVector<T> & inverseFromInternalLayout(
          const AlignedVector<Scalar> & spectrum_internal_layout,
          AlignedVector<T> & output );

  /// Copies a spectrum from the internal layout into the canonical order. After that, `inverse()`
  /// can transform the copy. `input` and `output` must not overlap.
  /// @param input   the spectrum in the internal layout
  /// @param output  the same spectrum in the canonical order
  void reorderSpectrum(
          const AlignedVector<Scalar> & input,
          AlignedVector<Complex> & output );

  /// Multiplies two spectra in the internal layout, number by number: `ab = a * b * scaling`. The
  /// inverse transform of the product is N * `scaling` times the circular convolution of the two
  /// signals.
  ///
  /// Any of the three arrays can be the same.
  ///
  /// @param spectrum_internal_a, spectrum_internal_b  the spectra
  /// @param spectrum_internal_ab                      the product
  /// @param scaling                                   a factor for all numbers
  /// @returns `spectrum_internal_ab`
  AlignedVector<Scalar> & convolve(
          const AlignedVector<Scalar> & spectrum_internal_a,
          const AlignedVector<Scalar> & spectrum_internal_b,
          AlignedVector<Scalar> & spectrum_internal_ab,
          const Scalar scaling );

  /// Adds the product of two spectra to the output: `ab += a * b * scaling`. The arrays can be the
  /// same, as in `convolve()`.
  /// @param spectrum_internal_a, spectrum_internal_b  the spectra
  /// @param spectrum_internal_ab                      the sum to which the product is added
  /// @param scaling                                   a factor for all numbers
  /// @returns `spectrum_internal_ab`
  AlignedVector<Scalar> & convolveAccumulate(
          const AlignedVector<Scalar> & spectrum_internal_a,
          const AlignedVector<Scalar> & spectrum_internal_b,
          AlignedVector<Scalar> & spectrum_internal_ab,
          const Scalar scaling );

  /// Multiplies two spectra without another factor: `ab = a * b`. The arrays can be the same.
  /// @param spectrum_internal_a, spectrum_internal_b  the spectra
  /// @param spectrum_internal_ab                      the product
  /// @returns `spectrum_internal_ab`
  AlignedVector<Scalar> & convolve(
          const AlignedVector<Scalar> & spectrum_internal_a,
          const AlignedVector<Scalar> & spectrum_internal_b,
          AlignedVector<Scalar> & spectrum_internal_ab );

  /**
  Prepares the spectrum of a zero-phase filter for `convolveZP()` (`pffft_zconvert_zp()`). Only for
  real transforms.

  A zero-phase filter is symmetric around the time 0, so its spectrum is real. The method multiplies
  the spectrum by `scaling` / N, and sets the imaginary parts to zero. With `scaling` 1,
  `convolveZP()` and the inverse transform give the circular convolution of a signal with the
  filter, without another factor 1/N.

  The two arrays can be the same.

  @param spectrum_internal_in   the spectrum of the filter
  @param spectrum_internal_out  the result
  @param scaling                a factor for all numbers
  @returns 0, or another value for complex transforms
  */
  int zconvertZP(const AlignedVector<Scalar> & spectrum_internal_in,
                 AlignedVector<Scalar> & spectrum_internal_out,
                 const Scalar scaling );

  /// Multiplies the spectrum of a signal by a zero-phase filter (`pffft_zconvolve_zp()`). Only for
  /// real transforms. The arrays can be the same.
  /// @param spectrum_internal_x    the spectrum of a signal
  /// @param spectrum_internal_hzp  a filter from `zconvertZP()`
  /// @param spectrum_internal_ab   the product
  /// @returns 0, or another value for complex transforms
  int convolveZP(const AlignedVector<Scalar> & spectrum_internal_x,
                 const AlignedVector<Scalar> & spectrum_internal_hzp,
                 AlignedVector<Scalar> & spectrum_internal_ab );

  // ---- The same methods with pointers ----
  //
  // The arrays need the alignment that pffft.h and pffft_double.h describe. The arrays of the
  // functions alignedAlloc...() have it.

  /// Frees an array from one of the next three functions.
  /// @param ptr  the array. NULL is allowed.
  static void alignedFree(void* ptr);

  /// Allocates an array for values of the signal.
  /// @param length  the number of elements
  /// @returns the array, or NULL if there is no memory. Free it with `alignedFree()`.
  static T * alignedAllocType(int length);

  /// Allocates an array for scalars.
  /// @param length  the number of elements
  /// @returns the array, or NULL if there is no memory. Free it with `alignedFree()`.
  static Scalar* alignedAllocScalar(int length);

  /// Allocates an array for complex numbers.
  /// @param length  the number of elements
  /// @returns the array, or NULL if there is no memory. Free it with `alignedFree()`.
  static Complex* alignedAllocComplex(int length);

  /// Computes the forward transform, with the spectrum in the canonical order. The two arrays can
  /// be the same.
  /// @param input     the signal, N elements
  /// @param spectrum  the spectrum in the canonical order, `getSpectrumSize()` elements
  /// @returns `spectrum`
  Complex* forward(const T* input, Complex* spectrum);

  /// Computes the inverse transform of a spectrum in the canonical order. The two arrays can be the
  /// same.
  /// @param spectrum  the spectrum in the canonical order, `getSpectrumSize()` elements
  /// @param output    N times the signal, N elements
  /// @returns `output`
  T* inverse(const Complex* spectrum, T* output);

  /// Computes the forward transform, with the spectrum in the internal layout. The two arrays can
  /// be the same.
  /// @param input                     the signal, N elements
  /// @param spectrum_internal_layout  the spectrum in the internal layout,
  ///                                  `getInternalLayoutSize()` elements
  /// @returns `spectrum_internal_layout`
  Scalar* forwardToInternalLayout(const T* input,
                                Scalar* spectrum_internal_layout);

  /// Computes the inverse transform of a spectrum in the internal layout. The two arrays can be the
  /// same.
  /// @param spectrum_internal_layout  the spectrum in the internal layout,
  ///                                  `getInternalLayoutSize()` elements
  /// @param output                    N times the signal, N elements
  /// @returns `output`
  T* inverseFromInternalLayout(const Scalar* spectrum_internal_layout, T* output);

  /// Copies a spectrum from the internal layout into the canonical order. The arrays must not
  /// overlap.
  /// @param input   the spectrum in the internal layout
  /// @param output  the same spectrum in the canonical order
  void reorderSpectrum(const Scalar* input, Complex* output );

  /// Computes `ab = a * b * scaling` for spectra in the internal layout. The arrays can be the
  /// same.
  /// @param spectrum_internal_a, spectrum_internal_b  the spectra
  /// @param spectrum_internal_ab                      the product
  /// @param scaling                                   a factor for all numbers
  /// @returns `spectrum_internal_ab`
  Scalar* convolve(const Scalar* spectrum_internal_a,
                   const Scalar* spectrum_internal_b,
                   Scalar* spectrum_internal_ab,
                   const Scalar scaling);

  /// Computes `ab = a * b` for spectra in the internal layout. The arrays can be the same.
  /// @param spectrum_internal_a, spectrum_internal_b  the spectra
  /// @param spectrum_internal_ab                      the product
  /// @returns `spectrum_internal_ab`
  Scalar* convolve(const Scalar* spectrum_internal_a,
                   const Scalar* spectrum_internal_b,
                   Scalar* spectrum_internal_ab);

  /// Prepares the spectrum of a zero-phase filter, as the method that takes vectors. The arrays can
  /// be the same.
  /// @param spectrum_internal_in   the spectrum of the filter
  /// @param spectrum_internal_out  the result
  /// @param scaling                a factor for all numbers
  /// @returns 0, or another value for complex transforms
  int zconvertZP(const Scalar* spectrum_internal_in,
                 Scalar* spectrum_internal_out,
                 const Scalar scaling);

  /// Multiplies the spectrum of a signal by a zero-phase filter. The arrays can be the same.
  /// @param spectrum_internal_x    the spectrum of a signal
  /// @param spectrum_internal_hzp  a filter from `zconvertZP()`
  /// @param spectrum_internal_ab   the product
  /// @returns 0, or another value for complex transforms
  int convolveZP(const Scalar* spectrum_internal_x,
                 const Scalar* spectrum_internal_hzp,
                 Scalar* spectrum_internal_ab);

  /// Computes `ab += a * b * scaling` for spectra in the internal layout. The arrays can be the
  /// same.
  /// @param spectrum_internal_a, spectrum_internal_b  the spectra
  /// @param spectrum_internal_ab                      the sum to which the product is added
  /// @param scaling                                   a factor for all numbers
  /// @returns `spectrum_internal_ab`
  Scalar* convolveAccumulate(const Scalar* spectrum_internal_a,
                             const Scalar* spectrum_internal_b,
                             Scalar* spectrum_internal_ab,
                             const Scalar scaling);

private:
#if !PFFFT_HPP_CXX11
  // not defined, because an Fft cannot be copied
  Fft(const Fft&);
  Fft& operator=(const Fft&);
#endif

  /// Does the work of both `prepareLength()`.
  /// @param newLength  the length N of the transforms
  /// @param tuning     the tuning of the caller, or NULL for the default tuning
  /// @returns whether the object can transform signals of this length
  bool prepare(int newLength, const Tuning* tuning);

  /// The owner of the C setup.
  detail::Setup<T> setup;

  /// The work array on the heap. If NULL, the transforms use the stack.
  Scalar* work;

  /// The length N of the transforms, or 0 if there is no setup.
  int length;

  /// The longest transforms whose work array is on the stack.
  int stackThresholdLen;
};

/// Allocates an array with the alignment that the transforms need.
/// @tparam T      the type of the elements
/// @param length  the number of elements
/// @returns the array, or NULL if there is no memory or the length is negative or too large. Free
///          it with `alignedFree()`.
template<typename T>
inline T* alignedAlloc(int length) {
  if (length < 0 || ::std::size_t(length) > ::std::numeric_limits< ::std::size_t>::max() / sizeof(T))
    return 0;
  return static_cast<T*>(::pffft_aligned_malloc( length * sizeof(T) ));
}

/// Frees an array from `alignedAlloc()`.
/// @param ptr  the array. NULL is allowed.
inline void alignedFree(void *ptr) {
    ::pffft_aligned_free(ptr);
}

/// Calls `pffft_next_power_of_two()`.
/// @param N  a number from 1 to 2^30
/// @returns the smallest power of 2 that is not below `N`
inline int nextPowerOfTwo(int N) {
  return ::pffft_next_power_of_two(N);
}

/// Calls `pffft_is_power_of_two()`.
/// @param N  a number
/// @returns whether `N` is a power of 2
inline bool isPowerOfTwo(int N) {
  return ::pffft_is_power_of_two(N) ? true : false;
}

// ---- The implementation ----
//
// The methods of Fft have their comments at the declarations above.

namespace detail {

/// The C functions of one precision. The functions for `float` begin with `pffft_`, those for
/// `double` with `pffftd_`. Here both have the same names, so that one template `Setup<T>` can
/// serve all types. The two specializations have the same members.
/// @tparam Scalar  `float` or `double`
template<typename Scalar>
struct CApi;

#if defined(PFFFT_ENABLE_FLOAT) || ( !defined(PFFFT_ENABLE_FLOAT) && !defined(PFFFT_ENABLE_DOUBLE) )
template<>
struct CApi<float>
{
  /// The type of the C setups.
  typedef PFFFT_Setup Handle;

  /// Calls `pffft_new_setup()`.
  /// @param N     the length
  /// @param kind  real or complex
  /// @returns the setup, or NULL
  static Handle* new_setup(int N, pffft_transform_t kind)
  { return pffft_new_setup(N, kind); }

  /// Calls `pffft_new_setup_tuned()`.
  /// @param N       the length
  /// @param kind    real or complex
  /// @param tuning  the tuning
  /// @returns the setup, or NULL
  static Handle* new_setup_tuned(int N, pffft_transform_t kind, const pffft_tuning_t* tuning)
  { return pffft_new_setup_tuned(N, kind, tuning); }

  /// Calls `pffft_destroy_setup()`.
  /// @param s  the setup, or NULL
  static void destroy_setup(Handle* s)
  { pffft_destroy_setup(s); }

  /// Calls `pffft_variant_in_use()`.
  /// @param s  the setup, or NULL
  /// @returns the name of the SIMD variant of the setup, or NULL
  static const char* variant_in_use(const Handle* s)
  { return pffft_variant_in_use(s); }

  /// Calls `pffft_transform_ordered()`: a transform with the spectrum in the canonical order.
  /// @param s          the setup
  /// @param input      the signal or the spectrum
  /// @param output     the result
  /// @param work       the work array, or NULL
  /// @param direction  forward or backward
  static void transform_ordered(const Handle* s, const float* input, float* output, float* work, pffft_direction_t direction)
  { pffft_transform_ordered(s, input, output, work, direction); }

  /// Calls `pffft_transform()`: a transform with the spectrum in the internal layout.
  /// @param s          the setup
  /// @param input      the signal or the spectrum
  /// @param output     the result
  /// @param work       the work array, or NULL
  /// @param direction  forward or backward
  static void transform(const Handle* s, const float* input, float* output, float* work, pffft_direction_t direction)
  { pffft_transform(s, input, output, work, direction); }

  /// Calls `pffft_zreorder()`: copies a spectrum into the other order.
  /// @param s          the setup
  /// @param input      the spectrum
  /// @param output     the result
  /// @param direction  `PFFFT_FORWARD` to the canonical order, `PFFFT_BACKWARD` to the internal one
  static void zreorder(const Handle* s, const float* input, float* output, pffft_direction_t direction)
  { pffft_zreorder(s, input, output, direction); }

  /// Calls `pffft_zconvolve_accumulate()`.
  /// @param s             the setup
  /// @param dft_a, dft_b  the spectra
  /// @param dft_ab        the sum to which the product is added
  /// @param scaling       a factor for all numbers
  static void zconvolve_accumulate(const Handle* s, const float* dft_a, const float* dft_b, float* dft_ab, float scaling)
  { pffft_zconvolve_accumulate(s, dft_a, dft_b, dft_ab, scaling); }

  /// Calls `pffft_zconvolve_scale()`.
  /// @param s             the setup
  /// @param dft_a, dft_b  the spectra
  /// @param dft_ab        the product
  /// @param scaling       a factor for all numbers
  static void zconvolve_scale(const Handle* s, const float* dft_a, const float* dft_b, float* dft_ab, float scaling)
  { pffft_zconvolve_scale(s, dft_a, dft_b, dft_ab, scaling); }

  /// Calls `pffft_zconvolve()`.
  /// @param s             the setup
  /// @param dft_a, dft_b  the spectra
  /// @param dft_ab        the product
  static void zconvolve(const Handle* s, const float* dft_a, const float* dft_b, float* dft_ab)
  { pffft_zconvolve(s, dft_a, dft_b, dft_ab); }

  /// Calls `pffft_zconvert_zp()`.
  /// @param s        the setup
  /// @param input    the spectrum of a zero-phase filter
  /// @param output   the filter for `zconvolve_zp()`
  /// @param scaling  a factor for all numbers
  /// @returns 0, or another value for complex transforms
  static int zconvert_zp(const Handle* s, const float* input, float* output, float scaling)
  { return pffft_zconvert_zp(s, input, output, scaling); }

  /// Calls `pffft_zconvolve_zp()`.
  /// @param s        the setup
  /// @param dft_x    the spectrum of a signal
  /// @param dft_hzp  a filter from `zconvert_zp()`
  /// @param dft_ab   the product
  /// @returns 0, or another value for complex transforms
  static int zconvolve_zp(const Handle* s, const float* dft_x, const float* dft_hzp, float* dft_ab)
  { return pffft_zconvolve_zp(s, dft_x, dft_hzp, dft_ab); }
};
#endif

#if defined(PFFFT_ENABLE_DOUBLE)
template<>
struct CApi<double>
{
  /// The type of the C setups.
  typedef PFFFTD_Setup Handle;

  /// Calls `pffftd_new_setup()`.
  /// @param N     the length
  /// @param kind  real or complex
  /// @returns the setup, or NULL
  static Handle* new_setup(int N, pffft_transform_t kind)
  { return pffftd_new_setup(N, kind); }

  /// Calls `pffftd_new_setup_tuned()`.
  /// @param N       the length
  /// @param kind    real or complex
  /// @param tuning  the tuning
  /// @returns the setup, or NULL
  static Handle* new_setup_tuned(int N, pffft_transform_t kind, const pffft_tuning_t* tuning)
  { return pffftd_new_setup_tuned(N, kind, tuning); }

  /// Calls `pffftd_destroy_setup()`.
  /// @param s  the setup, or NULL
  static void destroy_setup(Handle* s)
  { pffftd_destroy_setup(s); }

  /// Calls `pffftd_variant_in_use()`.
  /// @param s  the setup, or NULL
  /// @returns the name of the SIMD variant of the setup, or NULL
  static const char* variant_in_use(const Handle* s)
  { return pffftd_variant_in_use(s); }

  /// Calls `pffftd_transform_ordered()`: a transform with the spectrum in the canonical order.
  /// @param s          the setup
  /// @param input      the signal or the spectrum
  /// @param output     the result
  /// @param work       the work array, or NULL
  /// @param direction  forward or backward
  static void transform_ordered(const Handle* s, const double* input, double* output, double* work, pffft_direction_t direction)
  { pffftd_transform_ordered(s, input, output, work, direction); }

  /// Calls `pffftd_transform()`: a transform with the spectrum in the internal layout.
  /// @param s          the setup
  /// @param input      the signal or the spectrum
  /// @param output     the result
  /// @param work       the work array, or NULL
  /// @param direction  forward or backward
  static void transform(const Handle* s, const double* input, double* output, double* work, pffft_direction_t direction)
  { pffftd_transform(s, input, output, work, direction); }

  /// Calls `pffftd_zreorder()`: copies a spectrum into the other order.
  /// @param s          the setup
  /// @param input      the spectrum
  /// @param output     the result
  /// @param direction  `PFFFT_FORWARD` to the canonical order, `PFFFT_BACKWARD` to the internal one
  static void zreorder(const Handle* s, const double* input, double* output, pffft_direction_t direction)
  { pffftd_zreorder(s, input, output, direction); }

  /// Calls `pffftd_zconvolve_accumulate()`.
  /// @param s             the setup
  /// @param dft_a, dft_b  the spectra
  /// @param dft_ab        the sum to which the product is added
  /// @param scaling       a factor for all numbers
  static void zconvolve_accumulate(const Handle* s, const double* dft_a, const double* dft_b, double* dft_ab, double scaling)
  { pffftd_zconvolve_accumulate(s, dft_a, dft_b, dft_ab, scaling); }

  /// Calls `pffftd_zconvolve_scale()`.
  /// @param s             the setup
  /// @param dft_a, dft_b  the spectra
  /// @param dft_ab        the product
  /// @param scaling       a factor for all numbers
  static void zconvolve_scale(const Handle* s, const double* dft_a, const double* dft_b, double* dft_ab, double scaling)
  { pffftd_zconvolve_scale(s, dft_a, dft_b, dft_ab, scaling); }

  /// Calls `pffftd_zconvolve()`.
  /// @param s             the setup
  /// @param dft_a, dft_b  the spectra
  /// @param dft_ab        the product
  static void zconvolve(const Handle* s, const double* dft_a, const double* dft_b, double* dft_ab)
  { pffftd_zconvolve(s, dft_a, dft_b, dft_ab); }

  /// Calls `pffftd_zconvert_zp()`.
  /// @param s        the setup
  /// @param input    the spectrum of a zero-phase filter
  /// @param output   the filter for `zconvolve_zp()`
  /// @param scaling  a factor for all numbers
  /// @returns 0, or another value for complex transforms
  static int zconvert_zp(const Handle* s, const double* input, double* output, double scaling)
  { return pffftd_zconvert_zp(s, input, output, scaling); }

  /// Calls `pffftd_zconvolve_zp()`.
  /// @param s        the setup
  /// @param dft_x    the spectrum of a signal
  /// @param dft_hzp  a filter from `zconvert_zp()`
  /// @param dft_ab   the product
  /// @returns 0, or another value for complex transforms
  static int zconvolve_zp(const Handle* s, const double* dft_x, const double* dft_hzp, double* dft_ab)
  { return pffftd_zconvolve_zp(s, dft_x, dft_hzp, dft_ab); }
};
#endif

/// The owner of a C setup. The methods call the C functions with this setup.
/// @tparam T  the type of the signal
template<typename T>
class Setup
{
public:
  typedef T value_type;
  typedef typename Types< value_type >::Scalar Scalar;

private:
  typedef CApi<Scalar> Api;

  /// The C setup, or NULL.
  typename Api::Handle* self;

  /// @returns the kind of the transforms: complex if `T` is a complex type
  static pffft_transform_t transformType()
  {
    return sizeof(T) == sizeof(typename Types<T>::Complex) ? PFFFT_COMPLEX : PFFFT_REAL;
  }

public:

  /// Makes an object without a C setup.
  Setup()
    : self(NULL)
  {}

  /// Frees the C setup.
  ~Setup() { Api::destroy_setup(self); }

#if PFFFT_HPP_CXX11
  // A Setup cannot be copied, because both objects would free the same C setup.
  Setup(const Setup&) = delete;
  Setup& operator=(const Setup&) = delete;

  /// Takes the C setup of another object.
  /// @param other  the other object, which has no C setup after that
  Setup(Setup&& other) noexcept
    : self(other.self)
  {
    other.self = NULL;
  }

  /// Takes the C setup of another object, and frees the one that this object had.
  /// @param other  the other object, which has no C setup after that
  /// @returns this object
  Setup& operator=(Setup&& other) noexcept
  {
    if (this != &other) {
      Api::destroy_setup(self);
      self = other.self;
      other.self = NULL;
    }
    return *this;
  }
#else
private:
  // not defined, because a Setup cannot be copied
  Setup(const Setup&);
  Setup& operator=(const Setup&);
public:
#endif

  /// Replaces the C setup by a new one. `isValid()` says whether that worked.
  /// @param length  the length N of the transforms
  /// @param tuning  the tuning of the caller, or NULL for the default tuning
  void prepareLength(int length, const pffft_tuning_t* tuning)
  {
    Api::destroy_setup(self);
    self = tuning ? Api::new_setup_tuned(length, transformType(), tuning)
                  : Api::new_setup(length, transformType());
  }

  /// @returns whether there is a C setup
  bool isValid() const { return self != NULL; }

  /// @returns the name of the SIMD variant of the C setup, or NULL if there is no C setup
  const char* variant_in_use() const { return Api::variant_in_use(self); }

  /// Computes a transform, with the spectrum in the canonical order.
  /// @param input      the signal or the spectrum
  /// @param output     the result
  /// @param work       the work array, or NULL
  /// @param direction  forward or backward
  void transform_ordered(const Scalar* input,
                         Scalar* output,
                         Scalar* work,
                         pffft_direction_t direction)
  {
    Api::transform_ordered(self, input, output, work, direction);
  }

  /// Computes a transform, with the spectrum in the internal layout.
  /// @param input      the signal or the spectrum
  /// @param output     the result
  /// @param work       the work array, or NULL
  /// @param direction  forward or backward
  void transform(const Scalar* input,
                 Scalar* output,
                 Scalar* work,
                 pffft_direction_t direction)
  {
    Api::transform(self, input, output, work, direction);
  }

  /// Copies a spectrum into the other order.
  /// @param input      the spectrum
  /// @param output     the result
  /// @param direction  `PFFFT_FORWARD` to the canonical order, `PFFFT_BACKWARD` to the internal one
  void reorder(const Scalar* input, Scalar* output, pffft_direction_t direction)
  {
    Api::zreorder(self, input, output, direction);
  }

  /// Computes `ab += a * b * scaling`.
  /// @param dft_a, dft_b  the spectra
  /// @param dft_ab        the sum to which the product is added
  /// @param scaling       a factor for all numbers
  void convolveAccumulate(const Scalar* dft_a,
                          const Scalar* dft_b,
                          Scalar* dft_ab,
                          const Scalar scaling)
  {
    Api::zconvolve_accumulate(self, dft_a, dft_b, dft_ab, scaling);
  }

  /// Computes `ab = a * b * scaling`.
  /// @param dft_a, dft_b  the spectra
  /// @param dft_ab        the product
  /// @param scaling       a factor for all numbers
  void convolve(const Scalar* dft_a,
                const Scalar* dft_b,
                Scalar* dft_ab,
                const Scalar scaling)
  {
    Api::zconvolve_scale(self, dft_a, dft_b, dft_ab, scaling);
  }

  /// Computes `ab = a * b`.
  /// @param dft_a, dft_b  the spectra
  /// @param dft_ab        the product
  void convolve(const Scalar* dft_a,
                const Scalar* dft_b,
                Scalar* dft_ab)
  {
    Api::zconvolve(self, dft_a, dft_b, dft_ab);
  }

  /// Prepares the spectrum of a zero-phase filter for `convolveZP()`.
  /// @param in       the spectrum of the filter
  /// @param out      the result
  /// @param scaling  a factor for all numbers
  /// @returns 0, or another value for complex transforms
  int zconvertZP(const Scalar* in, Scalar* out, const Scalar scaling)
  {
    return Api::zconvert_zp(self, in, out, scaling);
  }

  /// Multiplies the spectrum of a signal by a zero-phase filter.
  /// @param dft_x    the spectrum of the signal
  /// @param dft_hzp  a filter from `zconvertZP()`
  /// @param dft_ab   the product
  /// @returns 0, or another value for complex transforms
  int convolveZP(const Scalar* dft_x,
                 const Scalar* dft_hzp,
                 Scalar* dft_ab)
  {
    return Api::zconvolve_zp(self, dft_x, dft_hzp, dft_ab);
  }
};

} // namespace detail

template<typename T>
inline Fft<T>::Fft(int length, int stackThresholdLen)
  : work(NULL)
  , length(0)
  , stackThresholdLen(stackThresholdLen)
{
#if PFFFT_HPP_CXX11
  static_assert( sizeof(Complex) == 2 * sizeof(Scalar), "pffft requires sizeof(std::complex<>) == 2 * sizeof(Scalar)" );
#elif defined(__GNUC__)
  char static_assert_like[(sizeof(Complex) == 2 * sizeof(Scalar)) ? 1 : -1]; // pffft requires sizeof(std::complex<>) == 2 * sizeof(Scalar)
#endif
  prepareLength(length);
}

template<typename T>
inline Fft<T>::Fft(int length, const Tuning& tuning, int stackThresholdLen)
  : work(NULL)
  , length(0)
  , stackThresholdLen(stackThresholdLen)
{
#if PFFFT_HPP_CXX11
  static_assert( sizeof(Complex) == 2 * sizeof(Scalar), "pffft requires sizeof(std::complex<>) == 2 * sizeof(Scalar)" );
#elif defined(__GNUC__)
  char static_assert_like[(sizeof(Complex) == 2 * sizeof(Scalar)) ? 1 : -1]; // pffft requires sizeof(std::complex<>) == 2 * sizeof(Scalar)
#endif
  prepareLength(length, tuning);
}

// The member setup frees the C setup itself.
template<typename T>
inline Fft<T>::~Fft()
{
  alignedFree(work);
}

#if PFFFT_HPP_CXX11
template<typename T>
inline Fft<T>::Fft(Fft&& other) noexcept
  : setup(std::move(other.setup))
  , work(other.work)
  , length(other.length)
  , stackThresholdLen(other.stackThresholdLen)
{
  other.work = NULL;
  other.length = 0;
}

template<typename T>
inline Fft<T>&
Fft<T>::operator=(Fft&& other) noexcept
{
  if (this != &other) {
    setup = std::move(other.setup);
    alignedFree(work);
    work = other.work;
    length = other.length;
    stackThresholdLen = other.stackThresholdLen;
    other.work = NULL;
    other.length = 0;
  }
  return *this;
}
#endif

template<typename T>
inline bool
Fft<T>::isValid() const
{
  return setup.isValid();
}

template<typename T>
inline bool
Fft<T>::prepareLength(int newLength)
{
  return prepare(newLength, NULL);
}

template<typename T>
inline bool
Fft<T>::prepareLength(int newLength, const Tuning& tuning)
{
  return prepare(newLength, &tuning);
}

template<typename T>
inline bool
Fft<T>::prepare(int newLength, const Tuning* tuning)
{
  if(newLength < minFFtsize())
    return false;

  const bool wasOnHeap = ( work != NULL );

  const bool useHeap = newLength > stackThresholdLen;

  // a tuning of the caller always needs a new setup
  if (!tuning && useHeap == wasOnHeap && newLength == length) {
    return true;
  }

  length = 0;

  setup.prepareLength(newLength, tuning);
  if (!setup.isValid())
    return false;

  length = newLength;

  if (work) {
    alignedFree(work);
    work = NULL;
  }

  if (useHeap) {
    work = reinterpret_cast<Scalar*>( alignedAllocType(length) );
  }

  return true;
}

template<typename T>
inline AlignedVector<T>
Fft<T>::valueVector() const
{
  return AlignedVector<T>(length);
}

template<typename T>
inline AlignedVector< typename Fft<T>::Complex >
Fft<T>::spectrumVector() const
{
  return AlignedVector<Complex>( getSpectrumSize() );
}

template<typename T>
inline AlignedVector< typename Fft<T>::Scalar >
Fft<T>::internalLayoutVector() const
{
  return AlignedVector<Scalar>( getInternalLayoutSize() );
}

template<typename T>
inline AlignedVector< typename Fft<T>::Complex > &
Fft<T>::forward(const AlignedVector<T> & input, AlignedVector<Complex> & spectrum)
{
  forward( input.data(), spectrum.data() );
  return spectrum;
}

template<typename T>
inline AlignedVector<T> &
Fft<T>::inverse(const AlignedVector<Complex> & spectrum, AlignedVector<T> & output)
{
  inverse( spectrum.data(), output.data() );
  return output;
}

template<typename T>
inline AlignedVector< typename Fft<T>::Scalar > &
Fft<T>::forwardToInternalLayout(
    const AlignedVector<T> & input,
    AlignedVector<Scalar> & spectrum_internal_layout )
{
  forwardToInternalLayout( input.data(), spectrum_internal_layout.data() );
  return spectrum_internal_layout;
}

template<typename T>
inline AlignedVector<T> &
Fft<T>::inverseFromInternalLayout(
    const AlignedVector<Scalar> & spectrum_internal_layout,
    AlignedVector<T> & output )
{
  inverseFromInternalLayout( spectrum_internal_layout.data(), output.data() );
  return output;
}

template<typename T>
inline void
Fft<T>::reorderSpectrum(
    const AlignedVector<Scalar> & input,
    AlignedVector<Complex> & output )
{
  reorderSpectrum( input.data(), output.data() );
}

template<typename T>
inline AlignedVector< typename Fft<T>::Scalar > &
Fft<T>::convolveAccumulate(
    const AlignedVector<Scalar> & spectrum_internal_a,
    const AlignedVector<Scalar> & spectrum_internal_b,
    AlignedVector<Scalar> & spectrum_internal_ab,
    const Scalar scaling )
{
  convolveAccumulate( spectrum_internal_a.data(), spectrum_internal_b.data(),
                      spectrum_internal_ab.data(), scaling );
  return spectrum_internal_ab;
}

template<typename T>
inline AlignedVector< typename Fft<T>::Scalar > &
Fft<T>::convolve(
    const AlignedVector<Scalar> & spectrum_internal_a,
    const AlignedVector<Scalar> & spectrum_internal_b,
    AlignedVector<Scalar> & spectrum_internal_ab,
    const Scalar scaling )
{
  convolve( spectrum_internal_a.data(), spectrum_internal_b.data(),
            spectrum_internal_ab.data(), scaling );
  return spectrum_internal_ab;
}

template<typename T>
inline AlignedVector< typename Fft<T>::Scalar > &
Fft<T>::convolve(
    const AlignedVector<Scalar> & spectrum_internal_a,
    const AlignedVector<Scalar> & spectrum_internal_b,
    AlignedVector<Scalar> & spectrum_internal_ab )
{
  convolve( spectrum_internal_a.data(), spectrum_internal_b.data(),
            spectrum_internal_ab.data() );
  return spectrum_internal_ab;
}

template<typename T>
inline int
Fft<T>::zconvertZP(
    const AlignedVector<Scalar> & spectrum_internal_in,
    AlignedVector<Scalar> & spectrum_internal_out,
    const Scalar scaling )
{
  return zconvertZP( spectrum_internal_in.data(),
                     spectrum_internal_out.data(), scaling );
}

template<typename T>
inline int
Fft<T>::convolveZP(
    const AlignedVector<Scalar> & spectrum_internal_x,
    const AlignedVector<Scalar> & spectrum_internal_hzp,
    AlignedVector<Scalar> & spectrum_internal_ab )
{
  return convolveZP( spectrum_internal_x.data(),
                     spectrum_internal_hzp.data(),
                     spectrum_internal_ab.data() );
}

template<typename T>
inline typename Fft<T>::Complex *
Fft<T>::forward(const T* input, Complex * spectrum)
{
  assert(isValid());
  setup.transform_ordered(reinterpret_cast<const Scalar*>(input),
                          reinterpret_cast<Scalar*>(spectrum),
                          work,
                          ::PFFFT_FORWARD);
  return spectrum;
}

template<typename T>
inline T*
Fft<T>::inverse(Complex const* spectrum, T* output)
{
  assert(isValid());
  setup.transform_ordered(reinterpret_cast<const Scalar*>(spectrum),
                          reinterpret_cast<Scalar*>(output),
                          work,
                          ::PFFFT_BACKWARD);
  return output;
}

template<typename T>
inline typename pffft::Fft<T>::Scalar*
Fft<T>::forwardToInternalLayout(const T* input, Scalar* spectrum_internal_layout)
{
  assert(isValid());
  setup.transform(reinterpret_cast<const Scalar*>(input),
                  spectrum_internal_layout,
                  work,
                  ::PFFFT_FORWARD);
  return spectrum_internal_layout;
}

template<typename T>
inline T*
Fft<T>::inverseFromInternalLayout(const Scalar* spectrum_internal_layout, T* output)
{
  assert(isValid());
  setup.transform(spectrum_internal_layout,
                  reinterpret_cast<Scalar*>(output),
                  work,
                  ::PFFFT_BACKWARD);
  return output;
}

template<typename T>
inline void
Fft<T>::reorderSpectrum( const Scalar* input, Complex* output )
{
  assert(isValid());
  setup.reorder(input, reinterpret_cast<Scalar*>(output), ::PFFFT_FORWARD);
}

template<typename T>
inline typename pffft::Fft<T>::Scalar*
Fft<T>::convolveAccumulate(const Scalar* dft_a,
                           const Scalar* dft_b,
                           Scalar* dft_ab,
                           const Scalar scaling)
{
  assert(isValid());
  setup.convolveAccumulate(dft_a, dft_b, dft_ab, scaling);
  return dft_ab;
}

template<typename T>
inline typename pffft::Fft<T>::Scalar*
Fft<T>::convolve(const Scalar* dft_a,
                 const Scalar* dft_b,
                 Scalar* dft_ab,
                 const Scalar scaling)
{
  assert(isValid());
  setup.convolve(dft_a, dft_b, dft_ab, scaling);
  return dft_ab;
}

template<typename T>
inline typename pffft::Fft<T>::Scalar*
Fft<T>::convolve(const Scalar* dft_a,
                 const Scalar* dft_b,
                 Scalar* dft_ab)
{
  assert(isValid());
  setup.convolve(dft_a, dft_b, dft_ab);
  return dft_ab;
}

template<typename T>
inline int
Fft<T>::zconvertZP(const Scalar* spectrum_internal_in,
                   Scalar* spectrum_internal_out,
                   const Scalar scaling)
{
  assert(isValid());
  return setup.zconvertZP(spectrum_internal_in, spectrum_internal_out, scaling);
}

template<typename T>
inline int
Fft<T>::convolveZP(const Scalar* dft_x,
                   const Scalar* dft_hzp,
                   Scalar* dft_ab)
{
  assert(isValid());
  return setup.convolveZP(dft_x, dft_hzp, dft_ab);
}

template<typename T>
inline void
Fft<T>::alignedFree(void* ptr)
{
  pffft::alignedFree(ptr);
}

template<typename T>
inline T*
pffft::Fft<T>::alignedAllocType(int length)
{
  return alignedAlloc<T>(length);
}

template<typename T>
inline typename pffft::Fft<T>::Scalar*
pffft::Fft<T>::alignedAllocScalar(int length)
{
  return alignedAlloc<Scalar>(length);
}

template<typename T>
inline typename Fft<T>::Complex *
Fft<T>::alignedAllocComplex(int length)
{
  return alignedAlloc<Complex>(length);
}

// ---- The allocator ----
//
// The class PFAlloc and its two operators come from an example of Nicolai Josuttis, see
// http://www.josuttis.com/cppcode/allocator.html and http://www.josuttis.com/cppcode/myalloc.hpp.

// The notice of the example:
//
//     The following code example is taken from the book
//     "The C++ Standard Library - A Tutorial and Reference"
//     by Nicolai M. Josuttis, Addison-Wesley, 1999
//
//     (C) Copyright Nicolai M. Josuttis 1999.
//     Permission to copy, use, modify, sell and distribute this software
//     is granted provided this copyright notice appears in all copies.
//     This software is provided "as is" without express or implied
//     warranty, and with no claim as to its suitability for any purpose.

/// The allocator of `AlignedVector`. The memory comes from `pffft_aligned_malloc()`.
///
/// If there is no memory, `allocate()` returns NULL and does not throw `std::bad_alloc`.
///
/// @tparam T  the type of the elements
template <class T>
class PFAlloc {
  public:
    typedef T        value_type;
    typedef T*       pointer;
    typedef const T* const_pointer;
    typedef T&       reference;
    typedef const T& const_reference;
    typedef ::std::size_t    size_type;
    typedef ::std::ptrdiff_t difference_type;

    /// The allocator for elements of another type.
    /// @tparam U  the other type
    template <class U>
    struct rebind {
        typedef PFAlloc<U> other;
    };

    /// @param value  an element
    /// @returns its address
    pointer address (reference value) const {
        return &value;
    }

    /// @param value  an element
    /// @returns its address
    const_pointer address (const_reference value) const {
        return &value;
    }

    /// Makes an allocator. There are no data to set.
    PFAlloc() {
    }

    /// Makes an allocator from one for another type. There are no data to copy.
    /// @tparam U  the other type
    template <class U>
      PFAlloc (const PFAlloc<U>&) {
    }

    /// @returns the largest number of elements whose size in bytes a `std::size_t` can hold
    size_type max_size () const {
        return ::std::numeric_limits< ::std::size_t>::max() / sizeof(T);
    }

    /// Allocates memory for elements, but does not construct them. The second parameter is a hint
    /// for the place of the memory, and is not used.
    /// @param num  the number of elements
    /// @returns the memory, or NULL if there is none
    pointer allocate (size_type num, const void* = 0) {
        if (num > max_size())
            return 0;
        return static_cast<pointer>(::pffft_aligned_malloc( num * sizeof(T) ));
    }

    /// Constructs an element.
    /// @param p      the place
    /// @param value  the value of the element
    void construct (pointer p, const T& value) {
        new(static_cast<void*>(p))T(value);
    }

    /// Destroys an element, but does not free its memory.
    /// @param p  the element
    void destroy (pointer p) {
        p->~T();
    }

    /// Frees memory from `allocate()`.
    /// @param p    the memory
    /// @param num  the number of elements, not used
    void deallocate (pointer p, size_type num) {
        alignedFree( static_cast<void*>(p) );
    }
};

/// Compares two allocators. All are equal, because each can free the memory of another one.
/// @tparam T1, T2  the types of the elements
/// @returns true
template <class T1, class T2>
bool operator== (const PFAlloc<T1>&,
                 const PFAlloc<T2>&) {
    return true;
}

/// Compares two allocators.
/// @tparam T1, T2  the types of the elements
/// @returns false
template <class T1, class T2>
bool operator!= (const PFAlloc<T1>&,
                 const PFAlloc<T2>&) {
    return false;
}

} // namespace pffft

