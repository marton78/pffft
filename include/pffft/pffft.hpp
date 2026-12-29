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

/*
   C++ classes over pffft.h and pffft_double.h. This header works with C++98
   and later; the library itself is compiled as C++17.

   It serves float and std::complex<float>. With PFFFT_ENABLE_DOUBLE defined
   before it is included, it serves double and std::complex<double> instead.
   Define PFFFT_ENABLE_FLOAT too for both precisions.

   pffft.h describes the order of the data, the scaling, and the rules for
   arrays that overlap. They are the same here.
*/

#pragma once

#include <complex>
#include <vector>
#include <limits>
#include <new> // IWYU pragma: keep (placement new)
#include <cassert>
#include <cstddef>
#include <utility>

// move semantics and '= delete' need C++11 (MSVC 2015 does not raise __cplusplus)
#if (__cplusplus >= 201103L || (defined(_MSC_VER) && _MSC_VER >= 1900))
#define PFFFT_HPP_CXX11 1
#else
#define PFFFT_HPP_CXX11 0
#endif

// The C interface must be included at global scope. The library is compiled as
// C++, too: setup types declared in a namespace would be other types than those
// of the library, which GCC reports with link-time optimization (-Wodr).
#if defined(PFFFT_ENABLE_FLOAT) || ( !defined(PFFFT_ENABLE_FLOAT) && !defined(PFFFT_ENABLE_DOUBLE) )
#include "pffft.h"
#endif

#if defined(PFFFT_ENABLE_DOUBLE)
#include "pffft_double.h"
#endif

namespace pffft {

// ::PFFFT_REAL or ::PFFFT_COMPLEX
typedef ::pffft_transform_t TransformType;

// the choices of a setup that depend on the CPU (pffft_types.h)
typedef ::pffft_tuning_t Tuning;

// what Fft<T> needs to know about its value type T: the types Scalar and
// Complex, and the C functions that do not take a setup
template<typename T> struct Types {};
#if defined(PFFFT_ENABLE_FLOAT) || ( !defined(PFFFT_ENABLE_FLOAT) && !defined(PFFFT_ENABLE_DOUBLE) )
template<> struct Types<float>  {
  typedef float  Scalar;
  typedef ::std::complex<Scalar> Complex;
  static int simd_size() { return ::pffft_simd_size(); }
  static const char * simd_arch() { return ::pffft_simd_arch(); }
  static const char * default_variant() { return ::pffft_default_variant(); }
  static const char * variant_name(int k) { return ::pffft_variant_name(k); }
  static int minFFtsize() { return pffft_min_fft_size(::PFFFT_REAL); }
  static void defaultTuning(Tuning* t) { ::pffft_default_tuning(t, sizeof *t); }
  static bool isValidSize(int N) { return pffft_is_valid_size(N, ::PFFFT_REAL); }
  static int nearestTransformSize(int N, bool higher) { return pffft_nearest_transform_size(N, ::PFFFT_REAL, higher ? 1 : 0); }
};

template<> struct Types< ::std::complex<float> >  {
  typedef float  Scalar;
  typedef ::std::complex<float>  Complex;
  static int simd_size() { return ::pffft_simd_size(); }
  static const char * simd_arch() { return ::pffft_simd_arch(); }
  static const char * default_variant() { return ::pffft_default_variant(); }
  static const char * variant_name(int k) { return ::pffft_variant_name(k); }
  static int minFFtsize() { return pffft_min_fft_size(::PFFFT_COMPLEX); }
  static void defaultTuning(Tuning* t) { ::pffft_default_tuning(t, sizeof *t); }
  static bool isValidSize(int N) { return pffft_is_valid_size(N, ::PFFFT_COMPLEX); }
  static int nearestTransformSize(int N, bool higher) { return pffft_nearest_transform_size(N, ::PFFFT_COMPLEX, higher ? 1 : 0); }
};
#endif

#if defined(PFFFT_ENABLE_DOUBLE)
template<> struct Types<double> {
  typedef double Scalar;
  typedef ::std::complex<Scalar> Complex;
  static int simd_size() { return ::pffftd_simd_size(); }
  static const char * simd_arch() { return ::pffftd_simd_arch(); }
  static const char * default_variant() { return ::pffftd_default_variant(); }
  static const char * variant_name(int k) { return ::pffftd_variant_name(k); }
  static int minFFtsize() { return pffftd_min_fft_size(::PFFFT_REAL); }
  static void defaultTuning(Tuning* t) { ::pffftd_default_tuning(t, sizeof *t); }
  static bool isValidSize(int N) { return pffftd_is_valid_size(N, ::PFFFT_REAL); }
  static int nearestTransformSize(int N, bool higher) { return pffftd_nearest_transform_size(N, ::PFFFT_REAL, higher ? 1 : 0); }
};

template<> struct Types< ::std::complex<double> > {
  typedef double Scalar;
  typedef ::std::complex<double> Complex;
  static int simd_size() { return ::pffftd_simd_size(); }
  static const char * simd_arch() { return ::pffftd_simd_arch(); }
  static const char * default_variant() { return ::pffftd_default_variant(); }
  static const char * variant_name(int k) { return ::pffftd_variant_name(k); }
  static int minFFtsize() { return pffftd_min_fft_size(::PFFFT_COMPLEX); }
  static void defaultTuning(Tuning* t) { ::pffftd_default_tuning(t, sizeof *t); }
  static bool isValidSize(int N) { return pffftd_is_valid_size(N, ::PFFFT_COMPLEX); }
  static int nearestTransformSize(int N, bool higher) { return pffftd_nearest_transform_size(N, ::PFFFT_COMPLEX, higher ? 1 : 0); }
};
#endif

// an allocator with the alignment that the transforms need, defined below
template<typename T> class PFAlloc;

namespace detail {
  template<typename T> class Setup;
}

#if PFFFT_HPP_CXX11

// a std::vector whose elements have the alignment that the transforms need
template<typename T>
using AlignedVector = typename ::std::vector< T, PFAlloc<T> >;

#else

// the same for C++98, which has no alias templates
template <typename T>
struct AlignedVector : public ::std::vector< T, PFAlloc<T> > {
  AlignedVector() : ::std::vector< T, PFAlloc<T> >() { }
  AlignedVector(int N) : ::std::vector< T, PFAlloc<T> >(N) { }
};

#endif


// A transform of one length, with its setup and its work array.
//
// T is the type of the signal: float or double for a real transform,
// std::complex<float> or std::complex<double> for a complex one.
//
// Several threads must not use one Fft object at the same time, because they
// would share its work array. Give each thread its own.
template<typename T>
class Fft
{
public:

  typedef T value_type;
  typedef typename Types<T>::Scalar  Scalar;
  typedef typename Types<T>::Complex Complex;

  static bool isComplexTransform()  { return sizeof(T) == sizeof(Complex); }
  static bool isFloatScalar()  { return sizeof(Scalar) == sizeof(float); }
  static bool isDoubleScalar() { return sizeof(Scalar) == sizeof(double); }

  // see pffft_types.h
  static int nextPowerOfTwo(int N) { return ::pffft_next_power_of_two(N); }
  static bool isPowerOfTwo(int N) { return ::pffft_is_power_of_two(N) ? true : false; }

  // number of lanes of the SIMD vectors, 1 for scalar code (pffft_simd_size())
  static int simd_size() { return Types<T>::simd_size(); }
  // the instruction set that a default setup uses on this CPU (pffft_simd_arch())
  static const char * simd_arch() { return Types<T>::simd_arch(); }
  // the SIMD variant that a default setup runs on this CPU (pffft_default_variant())
  static const char * default_variant() { return Types<T>::default_variant(); }
  // the name of the k-th SIMD variant built in, k >= 1, and NULL past the last;
  // Tuning::variant = k selects it
  static const char * variant_name(int k) { return Types<T>::variant_name(k); }

  // the shortest length of a transform of type T (pffft_min_fft_size())
  static int minFFtsize() { return Types<T>::minFFtsize(); }

  // The tuning that a setup without a Tuning argument takes on this CPU. Change
  // a field of it for the constructor or for prepareLength().
  static Tuning defaultTuning() { Tuning t; Types<T>::defaultTuning(&t); return t; }

  // Whether a transform can have the length N (pffft_is_valid_size()): the
  // shortest length times factors of 2, 3 and 5, and at most 2^26.
  static bool isValidSize(int N) { return Types<T>::isValidSize(N); }
  // The nearest such length (pffft_nearest_transform_size()): the next higher
  // one, or the next lower one if higher is false. 0 if there is no higher one,
  // which is the case for N above 2^26.
  static int nearestTransformSize(int N, bool higher=true) { return Types<T>::nearestTransformSize(N, higher); }


  /*
   * Prepares transforms of the given length. isValid() tells whether that
   * worked.
   *
   * Transforms longer than stackThresholdLen use a work array on the heap,
   * which the object allocates here. The others use the stack: N values of
   * type T. Lower the limit for threads with a small stack. If there is no
   * memory for the work array, the transforms use the stack as well.
   */
  Fft( int length, int stackThresholdLen = 4096 );

  /*
   * the same with a tuning of the caller (pffft_new_setup_tuned())
   */
  Fft( int length, const Tuning& tuning, int stackThresholdLen = 4096 );


  /*
   * Whether the object has a setup. The other methods must not be called
   * without one, except prepareLength() and those that return a size or a
   * name.
   */
  bool isValid() const;


  ~Fft();

  /*
   * An Fft cannot be copied. It can be moved with C++11 and later. The object
   * moved from is invalid until prepareLength() is called on it.
   */
#if PFFFT_HPP_CXX11
  Fft(const Fft&) = delete;
  Fft& operator=(const Fft&) = delete;

  Fft(Fft&& other) noexcept;
  Fft& operator=(Fft&& other) noexcept;
#endif

  /*
   * Prepares transforms of another length, with a new setup.
   *
   * Returns whether the object can now transform this length:
   *  - if newLength is below minFFtsize(), it returns false, and the object
   *    keeps its previous length and setup;
   *  - if there can be no setup for newLength for another reason, it returns
   *    false, and the object is invalid;
   *  - if the object has this length already, it keeps its setup, even one
   *    with a tuning of the caller.
   */
  bool prepareLength(int newLength);

  /*
   * The same with a tuning of the caller (pffft_new_setup_tuned()). It makes a
   * new setup also if the length stays the same.
   */
  bool prepareLength(int newLength, const Tuning& tuning);

  /*
   * the length N of the transforms, 0 if the object is not valid
   */
  int getLength() const { return length; }

  /*
   * the SIMD variant that this object runs, NULL if it is not valid
   */
  const char * variant_in_use() const { return setup.variant_in_use(); }

  /*
   * the number of complex values in the spectrum of forward()
   */
  int getSpectrumSize() const { return isComplexTransform() ? length : ( length / 2 ); }

  /*
   * the number of scalars in the spectrum of forwardToInternalLayout()
   */
  int getInternalLayoutSize() const { return isComplexTransform() ? ( 2 * length ) : length; }


  ////////////////////////////////////////////
  // Methods that take vectors.
  //
  // The caller sizes the output vectors, for example with the three functions
  // below; the transforms do not resize them. The methods return their output
  // argument, except where the type says otherwise.
  ////////////////////////////////////////////

  // vectors of the right size for one transform
  AlignedVector<T>       valueVector() const;
  AlignedVector<Complex> spectrumVector() const;
  AlignedVector<Scalar>  internalLayoutVector() const;

  /*
   * The forward transform, with the spectrum in canonical order. Its layout
   * is the ordered spectrum of pffft.h: for a real transform, number 0 holds
   * F(0) in its real part and F(N/2) in its imaginary part.
   *
   * Transforms are not scaled: inverse(forward(x)) = N*x.
   *
   * Input and output can be the same array, but must not overlap in part. The
   * types of the vectors allow that for complex T only; for real T, use the
   * method that takes pointers.
   */
  AlignedVector<Complex> & forward(const AlignedVector<T> & input, AlignedVector<Complex> & spectrum);

  /*
   * The inverse transform, for a spectrum in the order of forward().
   */
  AlignedVector<T> & inverse(const AlignedVector<Complex> & spectrum, AlignedVector<T> & output);

  /*
   * The forward transform, with the spectrum in the internal layout (the
   * unordered spectrum of pffft.h). It is faster than forward(), because it
   * leaves out the reordering. Use it for convolutions.
   *
   * The internal layout depends on the build, the CPU and the tuning. Give
   * such a spectrum only to this object, or to one of the same length and type
   * made with the same tuning. Store, send or compare the canonical order.
   */
  AlignedVector<Scalar> & forwardToInternalLayout(
          const AlignedVector<T> & input,
          AlignedVector<Scalar> & spectrum_internal_layout );

  /*
   * The inverse transform, for a spectrum in the internal layout.
   */
  AlignedVector<T> & inverseFromInternalLayout(
          const AlignedVector<Scalar> & spectrum_internal_layout,
          AlignedVector<T> & output );

  /*
   * Copies a spectrum from the internal layout into canonical order. inverse()
   * takes the result; inverseFromInternalLayout() takes the input.
   *
   * Input and output must not overlap.
   */
  void reorderSpectrum(
          const AlignedVector<Scalar> & input,
          AlignedVector<Complex> & output );

  /*
   * Multiplies two spectra in the internal layout, frequency by frequency:
   *  spectrum_internal_ab = (spectrum_internal_a * spectrum_internal_b)*scaling
   *
   * Any of the three can be the same array.
   */
  AlignedVector<Scalar> & convolve(
          const AlignedVector<Scalar> & spectrum_internal_a,
          const AlignedVector<Scalar> & spectrum_internal_b,
          AlignedVector<Scalar> & spectrum_internal_ab,
          const Scalar scaling );

  /*
   * The same, added to what the output holds:
   *  spectrum_internal_ab += (spectrum_internal_a * spectrum_internal_b)*scaling
   */
  AlignedVector<Scalar> & convolveAccumulate(
          const AlignedVector<Scalar> & spectrum_internal_a,
          const AlignedVector<Scalar> & spectrum_internal_b,
          AlignedVector<Scalar> & spectrum_internal_ab,
          const Scalar scaling );

  // convolve() with scaling 1
  AlignedVector<Scalar> & convolve(
          const AlignedVector<Scalar> & spectrum_internal_a,
          const AlignedVector<Scalar> & spectrum_internal_b,
          AlignedVector<Scalar> & spectrum_internal_ab );

  /*
   * Convolution with a zero-phase filter, for real transforms only
   * (pffft_zconvert_zp(), pffft_zconvolve_zp()). zconvertZP() prepares the
   * spectrum of the filter, scaled by scaling/N. convolveZP() multiplies a
   * spectrum by it. So scaling 1 gives the circular convolution at unit gain,
   * without another factor 1/N.
   *
   * Both return 0, and another value for complex transforms.
   */
  int zconvertZP(const AlignedVector<Scalar> & spectrum_internal_in,
                 AlignedVector<Scalar> & spectrum_internal_out,
                 const Scalar scaling );

  int convolveZP(const AlignedVector<Scalar> & spectrum_internal_x,
                 const AlignedVector<Scalar> & spectrum_internal_hzp,
                 AlignedVector<Scalar> & spectrum_internal_ab );


  ////////////////////////////////////////////
  // The same methods with pointers.
  //
  // The arrays need the alignment that pffft.h and pffft_double.h describe.
  // The functions alignedAlloc...() allocate such arrays: length elements, or
  // NULL if there is no memory. Free them with alignedFree().
  ////////////////////////////////////////////

  static void alignedFree(void* ptr);

  static T * alignedAllocType(int length);
  static Scalar* alignedAllocScalar(int length);
  static Complex* alignedAllocComplex(int length);

  Complex* forward(const T* input, Complex* spectrum);

  T* inverse(const Complex* spectrum, T* output);


  Scalar* forwardToInternalLayout(const T* input,
                                Scalar* spectrum_internal_layout);

  T* inverseFromInternalLayout(const Scalar* spectrum_internal_layout, T* output);

  void reorderSpectrum(const Scalar* input, Complex* output );

  Scalar* convolve(const Scalar* spectrum_internal_a,
                   const Scalar* spectrum_internal_b,
                   Scalar* spectrum_internal_ab,
                   const Scalar scaling);

  Scalar* convolve(const Scalar* spectrum_internal_a,
                   const Scalar* spectrum_internal_b,
                   Scalar* spectrum_internal_ab);

  int zconvertZP(const Scalar* spectrum_internal_in,
                 Scalar* spectrum_internal_out,
                 const Scalar scaling);

  int convolveZP(const Scalar* spectrum_internal_x,
                 const Scalar* spectrum_internal_hzp,
                 Scalar* spectrum_internal_ab);

  Scalar* convolveAccumulate(const Scalar* spectrum_internal_a,
                             const Scalar* spectrum_internal_b,
                             Scalar* spectrum_internal_ab,
                             const Scalar scaling);

private:
#if !PFFFT_HPP_CXX11
  // not defined: an Fft cannot be copied
  Fft(const Fft&);
  Fft& operator=(const Fft&);
#endif

  bool prepare(int newLength, const Tuning* tuning);

  detail::Setup<T> setup;
  Scalar* work;
  int length;
  int stackThresholdLen;
};


// memory for length elements with the alignment that the transforms need, or
// NULL; it must be freed with alignedFree()
template<typename T>
inline T* alignedAlloc(int length) {
  if (length < 0 || ::std::size_t(length) > ::std::numeric_limits< ::std::size_t>::max() / sizeof(T))
    return 0;
  return static_cast<T*>(::pffft_aligned_malloc( length * sizeof(T) ));
}

inline void alignedFree(void *ptr) {
    ::pffft_aligned_free(ptr);
}


// see pffft_types.h
inline int nextPowerOfTwo(int N) {
  return ::pffft_next_power_of_two(N);
}

inline bool isPowerOfTwo(int N) {
  return ::pffft_is_power_of_two(N) ? true : false;
}



////////////////////////////////////////////////////////////////////

// implementation

namespace detail {

// CApi<Scalar> gives the C functions of both precisions, pffft_ and pffftd_,
// the same names, so that one Setup<T> serves all value types.
template<typename Scalar>
struct CApi;

#if defined(PFFFT_ENABLE_FLOAT) || ( !defined(PFFFT_ENABLE_FLOAT) && !defined(PFFFT_ENABLE_DOUBLE) )
template<>
struct CApi<float>
{
  typedef PFFFT_Setup Handle;

  static Handle* new_setup(int N, pffft_transform_t kind)
  { return pffft_new_setup(N, kind); }
  static Handle* new_setup_tuned(int N, pffft_transform_t kind, const pffft_tuning_t* tuning)
  { return pffft_new_setup_tuned(N, kind, tuning); }
  static void destroy_setup(Handle* s)
  { pffft_destroy_setup(s); }
  static const char* variant_in_use(const Handle* s)
  { return pffft_variant_in_use(s); }
  static void transform_ordered(const Handle* s, const float* input, float* output, float* work, pffft_direction_t direction)
  { pffft_transform_ordered(s, input, output, work, direction); }
  static void transform(const Handle* s, const float* input, float* output, float* work, pffft_direction_t direction)
  { pffft_transform(s, input, output, work, direction); }
  static void zreorder(const Handle* s, const float* input, float* output, pffft_direction_t direction)
  { pffft_zreorder(s, input, output, direction); }
  static void zconvolve_accumulate(const Handle* s, const float* dft_a, const float* dft_b, float* dft_ab, float scaling)
  { pffft_zconvolve_accumulate(s, dft_a, dft_b, dft_ab, scaling); }
  static void zconvolve_scale(const Handle* s, const float* dft_a, const float* dft_b, float* dft_ab, float scaling)
  { pffft_zconvolve_scale(s, dft_a, dft_b, dft_ab, scaling); }
  static void zconvolve(const Handle* s, const float* dft_a, const float* dft_b, float* dft_ab)
  { pffft_zconvolve(s, dft_a, dft_b, dft_ab); }
  static int zconvert_zp(const Handle* s, const float* input, float* output, float scaling)
  { return pffft_zconvert_zp(s, input, output, scaling); }
  static int zconvolve_zp(const Handle* s, const float* dft_x, const float* dft_hzp, float* dft_ab)
  { return pffft_zconvolve_zp(s, dft_x, dft_hzp, dft_ab); }
};
#endif

#if defined(PFFFT_ENABLE_DOUBLE)
template<>
struct CApi<double>
{
  typedef PFFFTD_Setup Handle;

  static Handle* new_setup(int N, pffft_transform_t kind)
  { return pffftd_new_setup(N, kind); }
  static Handle* new_setup_tuned(int N, pffft_transform_t kind, const pffft_tuning_t* tuning)
  { return pffftd_new_setup_tuned(N, kind, tuning); }
  static void destroy_setup(Handle* s)
  { pffftd_destroy_setup(s); }
  static const char* variant_in_use(const Handle* s)
  { return pffftd_variant_in_use(s); }
  static void transform_ordered(const Handle* s, const double* input, double* output, double* work, pffft_direction_t direction)
  { pffftd_transform_ordered(s, input, output, work, direction); }
  static void transform(const Handle* s, const double* input, double* output, double* work, pffft_direction_t direction)
  { pffftd_transform(s, input, output, work, direction); }
  static void zreorder(const Handle* s, const double* input, double* output, pffft_direction_t direction)
  { pffftd_zreorder(s, input, output, direction); }
  static void zconvolve_accumulate(const Handle* s, const double* dft_a, const double* dft_b, double* dft_ab, double scaling)
  { pffftd_zconvolve_accumulate(s, dft_a, dft_b, dft_ab, scaling); }
  static void zconvolve_scale(const Handle* s, const double* dft_a, const double* dft_b, double* dft_ab, double scaling)
  { pffftd_zconvolve_scale(s, dft_a, dft_b, dft_ab, scaling); }
  static void zconvolve(const Handle* s, const double* dft_a, const double* dft_b, double* dft_ab)
  { pffftd_zconvolve(s, dft_a, dft_b, dft_ab); }
  static int zconvert_zp(const Handle* s, const double* input, double* output, double scaling)
  { return pffftd_zconvert_zp(s, input, output, scaling); }
  static int zconvolve_zp(const Handle* s, const double* dft_x, const double* dft_hzp, double* dft_ab)
  { return pffftd_zconvolve_zp(s, dft_x, dft_hzp, dft_ab); }
};
#endif


// owns the C setup for the value type T, and calls the C functions with it
template<typename T>
class Setup
{
public:
  typedef T value_type;
  typedef typename Types< value_type >::Scalar Scalar;

private:
  typedef CApi<Scalar> Api;

  typename Api::Handle* self;

  static pffft_transform_t transformType()
  {
    return sizeof(T) == sizeof(typename Types<T>::Complex) ? PFFFT_COMPLEX : PFFFT_REAL;
  }

public:
  Setup()
    : self(NULL)
  {}

  ~Setup() { Api::destroy_setup(self); }

  // a copy would destroy the C setup a second time, so a Setup can only be moved
#if PFFFT_HPP_CXX11
  Setup(const Setup&) = delete;
  Setup& operator=(const Setup&) = delete;

  Setup(Setup&& other) noexcept
    : self(other.self)
  {
    other.self = NULL;
  }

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
  // not defined
  Setup(const Setup&);
  Setup& operator=(const Setup&);
public:
#endif

  // tuning NULL: the default tuning
  void prepareLength(int length, const pffft_tuning_t* tuning)
  {
    Api::destroy_setup(self);
    self = tuning ? Api::new_setup_tuned(length, transformType(), tuning)
                  : Api::new_setup(length, transformType());
  }

  bool isValid() const { return self != NULL; }

  const char* variant_in_use() const { return Api::variant_in_use(self); }

  void transform_ordered(const Scalar* input,
                         Scalar* output,
                         Scalar* work,
                         pffft_direction_t direction)
  {
    Api::transform_ordered(self, input, output, work, direction);
  }

  void transform(const Scalar* input,
                 Scalar* output,
                 Scalar* work,
                 pffft_direction_t direction)
  {
    Api::transform(self, input, output, work, direction);
  }

  void reorder(const Scalar* input, Scalar* output, pffft_direction_t direction)
  {
    Api::zreorder(self, input, output, direction);
  }

  void convolveAccumulate(const Scalar* dft_a,
                          const Scalar* dft_b,
                          Scalar* dft_ab,
                          const Scalar scaling)
  {
    Api::zconvolve_accumulate(self, dft_a, dft_b, dft_ab, scaling);
  }

  void convolve(const Scalar* dft_a,
                const Scalar* dft_b,
                Scalar* dft_ab,
                const Scalar scaling)
  {
    Api::zconvolve_scale(self, dft_a, dft_b, dft_ab, scaling);
  }

  void convolve(const Scalar* dft_a,
                const Scalar* dft_b,
                Scalar* dft_ab)
  {
    Api::zconvolve(self, dft_a, dft_b, dft_ab);
  }

  int zconvertZP(const Scalar* in, Scalar* out, const Scalar scaling)
  {
    return Api::zconvert_zp(self, in, out, scaling);
  }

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

// tuning NULL: the default tuning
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



////////////////////////////////////////////////////////////////////

// The allocator of AlignedVector, after
// http://www.josuttis.com/cppcode/allocator.html and
// http://www.josuttis.com/cppcode/myalloc.hpp by Nicolai Josuttis.
// It allocates with alignedAlloc(). So allocate() returns NULL if there is no
// memory, and does not throw std::bad_alloc.

/* The following code example is taken from the book
 * "The C++ Standard Library - A Tutorial and Reference"
 * by Nicolai M. Josuttis, Addison-Wesley, 1999
 *
 * (C) Copyright Nicolai M. Josuttis 1999.
 * Permission to copy, use, modify, sell and distribute this software
 * is granted provided this copyright notice appears in all copies.
 * This software is provided "as is" without express or implied
 * warranty, and with no claim as to its suitability for any purpose.
 */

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

    template <class U>
    struct rebind {
        typedef PFAlloc<U> other;
    };

    pointer address (reference value) const {
        return &value;
    }
    const_pointer address (const_reference value) const {
        return &value;
    }

    PFAlloc() {
    }
    template <class U>
      PFAlloc (const PFAlloc<U>&) {
    }

    size_type max_size () const {
        return ::std::numeric_limits< ::std::size_t>::max() / sizeof(T);
    }

    pointer allocate (size_type num, const void* = 0) {
        if (num > max_size())
            return 0;
        return static_cast<pointer>(::pffft_aligned_malloc( num * sizeof(T) ));
    }

    void construct (pointer p, const T& value) {
        new(static_cast<void*>(p))T(value);
    }

    void destroy (pointer p) {
        p->~T();
    }

    void deallocate (pointer p, size_type num) {
        alignedFree( static_cast<void*>(p) );
    }
};

// Each PFAlloc can free what another allocated.
template <class T1, class T2>
bool operator== (const PFAlloc<T1>&,
                 const PFAlloc<T2>&) {
    return true;
}
template <class T1, class T2>
bool operator!= (const PFAlloc<T1>&,
                 const PFAlloc<T2>&) {
    return false;
}


} // namespace pffft

