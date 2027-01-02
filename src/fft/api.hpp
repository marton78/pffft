// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief The C functions of pffft, such as `pffft_transform()`, on top of the C++ code of the
transforms.

Programs use pffft through a C interface. The transforms themselves are C++ templates in the other
files of `src/fft/`. This file connects the two: the functions of the interface have C linkage,
convert their arguments, and call the template that does the work. docs/glossary.md explains the
terms that are used here, such as lane, layout and copy.

**Copies and names.** `pffft_f32.cpp` (float) and `pffft_f64.cpp` (double) include this file,
through `pffft_priv_impl.hpp`. With runtime dispatch, the files in `src/variants/` compile these two
again, for other sets of SIMD instructions. So a library contains several compiled copies of the
functions here. The macro `PF_VNAME` gives the functions of each copy their own names
(`pffft_names.h`). For example, `PF_VNAME(transform)` is

    pffft_transform              float, if there is only one copy for float
    pffftd_transform             double, if there is only one copy for double
    pffft_x86_64_v3_transform    float, the copy for CPUs with AVX2, with runtime dispatch

A program calls the first two directly. With runtime dispatch, the public functions are in
`src/dispatch/`, and they call the functions of one of the copies.

**Setups.** A program gets a setup as a pointer to `PFFFT_Setup` (float) or `PFFFTD_Setup` (double).
`SETUP_STRUCT` is the one of the two that belongs to this copy. The public headers declare these
types without their fields, so a program cannot look into a setup. The fields are in
`pffft_setup_head.h`, which only the library includes. In truth the pointer points to a `Setup<L>`
(`setup.hpp`), where `L` is the layout of the setup. `Setup<L>` is a struct derived from the public
type, and has more fields.

**Four or eight lanes.** Some copies have two layouts: `MainLayout` with four lanes, and
`EightLayout` with eight. When the program makes a setup, the static function `make_setup()` below
chooses the layout. All other functions that get a setup then do the same three things:

1. `eight_lanes()` reads from the setup which layout it has.
2. The function calls its namesake in `MainApi` or in `EightApi`, the structs with the functions for
   these two layouts.
3. The function in the struct converts the pointer to `Setup<L>`, and calls the templates in
   `transform.hpp`, `steps/reorder.hpp` or `convolution.hpp`.

The public headers `pffft.h` and `pffft_double.h` describe the C functions for their users: the
arrays, their alignment, which arrays may be the same. The comments here do not repeat that.
*/

#ifndef PFFFT_FFT_API_HPP
#define PFFFT_FFT_API_HPP

#include "../pffft_config.h"
#include "../pffft_names.h"
#include "../pffft_setup_head.h"  // IWYU pragma: keep (the fields of SETUP_STRUCT)
#include "../simd/pf_backend.h"
#include "convolution.hpp"
#include "direction.hpp"
#include "layout.hpp"
#include "named_lengths.hpp"
#include "named_radices.hpp"
#include "setup.hpp"
#include "short_transform.hpp"
#include "sizes.hpp"
#include "steps/reorder.hpp"
#include "transform.hpp"

#include <cassert>
#include <cstddef>
#include <cstring>

// ---- The valid lengths, and the name of the SIMD backend ----

/// Says how many lanes the main layout has. The valid lengths depend on this number.
/// @returns 4, or 1 if the library is built for scalar code with one lane. Never 8, although some
///          setups have eight lanes.
PF_EXTERN_C int PF_VNAME(simd_size)(void) { return main_lanes; }

/// Says how short a transform can be.
/// @param transform  real or complex
/// @returns the smallest valid length
PF_EXTERN_C int PF_VNAME(min_fft_size)(pffft_transform_t transform)
{
  return min_fft_size(transform);
}

/// Says whether a transform can have the length `N`.
/// @param N          the length
/// @param transform  real or complex
/// @returns 1 if the length is valid and the library has it, else 0
PF_EXTERN_C int PF_VNAME(is_valid_size)(int N, pffft_transform_t transform)
{
  return is_valid_size(N, transform);
}

/// Finds a valid length near `N`.
/// @param N          any number
/// @param transform  real or complex
/// @param higher     not 0: look for a length above `N`; 0: look for one below `N`
/// @returns `N` if it is valid, else the next valid length in this direction. If there is none
///          above `N`, 0. If there is none below `N`, the smallest valid length.
PF_EXTERN_C int PF_VNAME(nearest_transform_size)(int N, pffft_transform_t transform, int higher)
{
  return nearest_transform_size(N, transform, higher != 0);
}

/// Says which SIMD backend the main layout has.
/// @returns the name, such as "SSE1" or "NEON"
PF_EXTERN_C const char* PF_VNAME(simd_arch)(void) { return VARCH; }

// ---- The functions for a certain number of lanes ----

namespace {

/// The functions that make or use a setup, for setups with `Lanes` lanes.
///
/// The setups come and go as pointers to the public type, `SETUP_STRUCT`. Each function converts
/// the pointer to the setup of its layout. The C functions below use this struct by the names
/// `MainApi` and `EightApi`.
///
/// @tparam Lanes  the number of lanes. Each setup that a function gets must have so many. No
///                function here checks this.
template <int Lanes> struct Api
{
  using L     = SimdLayout<Lanes>;
  using Setup = ::Setup<L>;

  /// Converts a pointer of the C interface to the type that the setup really has.
  /// @param s  the setup
  /// @returns the same setup
  static ALWAYS_INLINE(Setup*) as_setup(SETUP_STRUCT* s) { return static_cast<Setup*>(s); }

  /// `as_setup()` for a setup that is not changed.
  /// @param s  the setup
  /// @returns the same setup
  static ALWAYS_INLINE(const Setup*) as_setup(const SETUP_STRUCT* s)
  {
    return static_cast<const Setup*>(s);
  }

  /// Makes a setup with `Lanes` lanes.
  /// @param N          the length. It must be valid, and this layout must be able to transform it.
  /// @param transform  real or complex
  /// @param tuning     the thresholds
  /// @returns the setup, or a null pointer if there is no memory
  static ALWAYS_INLINE(SETUP_STRUCT*) make_setup(int N, pffft_transform_t transform,
                                                 const pffft_tuning_t& tuning)
  {
    return Setup::make_setup(N, transform, tuning);
  }

  /// Frees a setup and its twiddles.
  /// @param s  the setup
  static ALWAYS_INLINE(void) destroy_setup(SETUP_STRUCT* s) { delete as_setup(s); }

  /// Says whether the C functions accept `work` as a work array. They check it with an assertion.
  ///
  /// This is only for arrays of the caller. A work array that pffft itself puts on the stack is
  /// aligned to `Ops::stack_align` bytes. This is enough for the transforms, but in some backends
  /// it is less than `buffer_align`, for example in scalar code, and for double with SSE2.
  /// `simd/pf_ops.h` describes the two constants.
  ///
  /// @param work  the array of the caller
  /// @returns true if `work` is a null pointer or aligned to `Ops::buffer_align` bytes
  static bool is_work_array(const Scalar* work) { return !work || is_aligned<Ops_t<L>>(work); }

  /**
  Runs one transform. The shortest transforms have functions of their own, which do not use `work`.

  @param s          the setup
  @param input      the signal (forward) or the spectrum (backward)
  @param output     the result. Can be the same array as `input`.
  @param work       the work array. With a null pointer, the transform takes the work array from the
                    stack.
  @param direction  forward or backward
  @param ordered    true if the spectrum is in the canonical order, false if it is in the internal
                    order
  */
  static ALWAYS_INLINE(void) transform(const SETUP_STRUCT* s, const Scalar* input, Scalar* output,
                                       Scalar* work, Direction direction, bool ordered)
  {
    const Setup* setup = as_setup(s);
    if (run_short_transform(setup, input, output, direction, ordered)) return;
    if constexpr (!NamedRadices<L>.any()) {
      assert(!"each length of the library has functions of its own");
      return;
    }
    if (!work) Transform<L>::transform_on_stack(setup, input, output, direction, ordered);
    else
      Transform<L>::transform_with_work(setup, input, output, as_vectors<L>(work), direction,
                                        ordered);
  }

  /// Copies a spectrum and changes its order.
  /// @param s          the setup
  /// @param in         the spectrum
  /// @param out        the spectrum in the other order
  /// @param direction  forward: from the internal to the canonical order; backward: the other way
  static ALWAYS_INLINE(void) zreorder(const SETUP_STRUCT* s, const Scalar* in, Scalar* out,
                                      Direction direction)
  {
    Reorder<L>::zreorder(as_setup(s), in, out, direction);
  }

  /// Computes `ab += a * b * scaling` for each coefficient of two spectra.
  /// @param s        the setup
  /// @param a, b     the spectra, in the internal order
  /// @param ab       the sum to which the product is added, in the internal order
  /// @param scaling  a factor for all coefficients
  static ALWAYS_INLINE(void) zconvolve_accumulate(const SETUP_STRUCT* s, const Scalar* a,
                                                  const Scalar* b, Scalar* ab,
                                                  const Scalar& scaling)
  {
    Convolution<L>::zconvolve_accumulate(as_setup(s), a, b, ab, scaling);
  }

  /// Computes `ab = a * b * scaling` for each coefficient of two spectra.
  /// @param s        the setup
  /// @param a, b     the spectra, in the internal order
  /// @param ab       the product, in the internal order
  /// @param scaling  a factor for all coefficients
  static ALWAYS_INLINE(void) zconvolve_scale(const SETUP_STRUCT* s, const Scalar* a,
                                             const Scalar* b, Scalar* ab, const Scalar& scaling)
  {
    Convolution<L>::zconvolve_scale(as_setup(s), a, b, ab, scaling);
  }

  /// Computes `ab = a * b` for each coefficient of two spectra.
  /// @param s     the setup
  /// @param a, b  the spectra, in the internal order
  /// @param ab    the product, in the internal order
  static ALWAYS_INLINE(void) zconvolve(const SETUP_STRUCT* s, const Scalar* a, const Scalar* b,
                                       Scalar* ab)
  {
    Convolution<L>::zconvolve(as_setup(s), a, b, ab);
  }

  /**
  Prepares the spectrum of a zero-phase filter for `zconvolve_zp()`.

  A zero-phase filter is symmetric around the time 0, so its spectrum is real. The function
  multiplies the real parts by `scaling` / N and sets the imaginary parts to zero. F(0) and F(N/2)
  are both real, and the function keeps and scales both.

  @param s        the setup
  @param in       the spectrum of the filter, in the internal order
  @param out      the result, in the internal order
  @param scaling  the factor. With 1, a transform, `zconvolve_zp()` and a backward transform give
                  the circular convolution of a signal with the filter.
  @returns 0, or -1 if the setup is for complex transforms
  */
  static ALWAYS_INLINE(int) zconvert_zp(const SETUP_STRUCT* s, const Scalar* in, Scalar* out,
                                        Scalar scaling)
  {
    return Convolution<L>::zconvert_zp(as_setup(s), in, out, scaling);
  }

  /// Computes `ab = x * hzp` for each coefficient.
  /// @param s    the setup
  /// @param x    the spectrum of a signal, in the internal order
  /// @param hzp  a filter from `zconvert_zp()`
  /// @param ab   the product, in the internal order
  /// @returns 0, or -1 if the setup is for complex transforms
  static ALWAYS_INLINE(int) zconvolve_zp(const SETUP_STRUCT* s, const Scalar* x, const Scalar* hzp,
                                         Scalar* ab)
  {
    return Convolution<L>::zconvolve_zp(as_setup(s), x, hzp, ab);
  }
};

/// The functions for the setups of `MainLayout`, which has `main_lanes` lanes.
using MainApi = Api<main_lanes>;

/// The functions for the setups of `EightLayout`, which has `most_lanes` lanes. In a copy without a
/// layout with eight lanes, this is the same type as `MainApi`, and no function here calls it.
using EightApi = Api<most_lanes>;

/**
Calls a function and keeps the compiler from inlining this function into the caller.

The C functions for transforms and convolutions call the functions of `EightApi` in this way. Many
of them have the code for the main layout inlined. If the code for eight lanes were inlined next to
it, the compiler would assign the registers and the stack frame for both together, and so change the
code for the main layout. The functions that make and free a setup do not need this, because their
speed matters less.

@tparam Function  the function
@tparam Args      the types of its arguments
@param args       its arguments
@returns what `Function` returns
*/
template <auto Function, class... Args> NEVER_INLINE(auto) out_of_line(Args... args)
{
  return Function(args...);
}

/// Says whether a setup has eight lanes.
///
/// The public type of a setup has the number of lanes as a field (`pffft_setup_head.h`), so every
/// setup has it, whatever its layout. In a copy without eight lanes, the answer is the constant
/// false. The compiler then removes the calls of `EightApi`. In a library for named lengths, a
/// layout can have no transforms. Then the answer is a constant too.
///
/// @param s  the setup
/// @returns true for eight lanes, false for the main layout
ALWAYS_INLINE(bool) eight_lanes(const SETUP_STRUCT* s)
{
  constexpr bool any_eight = EightLayout::has_real || EightLayout::has_complex;
  constexpr bool any_main  = MainLayout::has_real || MainLayout::has_complex;
  return SimdBackend::has_eight && any_eight && (!any_main || s->lanes != main_lanes);
}

}  // namespace

// ---- Making and freeing setups ----

/// Finds the default thresholds for the CPU on which the program runs (`pffft_common.c`).
/// @param t  gets the thresholds
PF_EXTERN_C void pffft_priv_cpu_tuning(pffft_tuning_t* t);

/// Gives the thresholds of a library where they are constants (`fixed_thresholds`): eight lanes
/// where they are possible, and kernels with 256-bit registers as in most rows of `pffft_tuning.h`.
/// @returns the thresholds
static pffft_tuning_t fixed_tuning()
{
  pffft_tuning_t t;
  memset(&t, 0xff, sizeof t);  // size_t(-1) in each field: never, or no limit
  t.size    = sizeof t;
  t.variant = t.reserved = 0;
  t.radix6_max           = named_radix6_max;
  t.wide_rows_min_real = t.wide_rows_min_complex = 0;
  t.wide_rows_max_real = t.wide_rows_max_complex = 32 * 1024;
  t.wide_ri_min_complex                          = 640;
  return t;
}

/// Finds the default thresholds for the CPU on which the program runs.
/// @returns the thresholds
static pffft_tuning_t cpu_tuning()
{
  pffft_tuning_t t;
  if constexpr (fixed_thresholds) t = fixed_tuning();
  else pffft_priv_cpu_tuning(&t);
  return t;
}

/// Makes a complete struct of the thresholds of a caller.
///
/// Later versions of pffft can add fields at the end of `pffft_tuning_t`. So the struct of a
/// program that was compiled with another version can be shorter or longer than the struct of this
/// library. Fields that the caller's struct lacks get the default for this CPU. Fields that this
/// library does not know are ignored. So are all fields of the caller if the thresholds are
/// constants (`fixed_thresholds`), and `radix6_max` if the builder has named lengths.
///
/// @param tuning  the struct of the caller. `tuning->size` is its size in bytes.
/// @returns the complete struct
static pffft_tuning_t complete_tuning(const pffft_tuning_t* tuning)
{
  pffft_tuning_t t    = cpu_tuning();
  size_t         size = tuning->size < sizeof t ? tuning->size : sizeof t;

  // Copy only whole fields. Each field is a size_t, except for two neighbours of type int. Together
  // these two are as large as one size_t (64-bit code) or two (32-bit code). So if the number of
  // copied bytes is a multiple of sizeof(size_t), the last copied field is complete.
  static_assert(offsetof(pffft_tuning_t, variant) % sizeof(size_t) == 0 &&
                    offsetof(pffft_tuning_t, whole_lines_min_real) ==
                        offsetof(pffft_tuning_t, variant) + 2 * sizeof(int) &&
                    2 * sizeof(int) % sizeof(size_t) == 0 && sizeof t % sizeof(size_t) == 0,
                "pffft_tuning_t: a field does not start at a multiple of sizeof(size_t)");
  if constexpr (!fixed_thresholds) memcpy(&t, tuning, size - size % sizeof(size_t));
  if constexpr (!all_lengths) t.radix6_max = named_radix6_max;
  // If only complex lengths need the split, the library has no code to split real transforms.
  if constexpr (MainLayout::has_split && !MainLayout::has_split_real) t.split_max_real = size_t(-1);
  return t;
}

/**
Writes the default thresholds for this CPU to a struct of the caller.

The function writes at most `size` bytes: a struct of an older version of pffft gets only the fields
that it has. In a struct that is larger than the one of this library, the rest stays as it is. If
there is not even room for the field `size`, the function writes nothing.

@param tuning  the struct of the caller. `tuning->size` gets the number of bytes that were written.
@param size    the size of this struct in bytes
*/
PF_EXTERN_C void PF_VNAME(default_tuning)(pffft_tuning_t* tuning, size_t size)
{
  pffft_tuning_t t = cpu_tuning();
  if (size < sizeof t.size) return;
  if (size > sizeof t) size = sizeof t;
  memcpy(tuning, &t, size);
  tuning->size = size;
}

/**
Makes a setup, and chooses between eight lanes and the main layout.

Eight lanes are faster on most CPUs that have them. But they cannot run every transform. Long
transforms have to be split, and only some backends split transforms with eight lanes. In a debug
build, an assertion stops the program if `N` is larger than `max_fft_size`.

@param N          the length
@param transform  real or complex
@param t          the thresholds
@returns the setup, or a null pointer if the length is not valid or if there is no memory
*/
static SETUP_STRUCT* make_setup(int N, pffft_transform_t transform, const pffft_tuning_t& t)
{
  // Indices of type int would overflow in a longer transform.
  assert(N <= max_fft_size);
  if (!is_valid_size(N, transform)) return nullptr;
  if constexpr (SimdBackend::has_eight) {
    /*
    A complex transform gets eight lanes if
    - its length is a multiple of 8 * 8 = 64, because the steps before and after the passes work on
      blocks of lanes * lanes complex numbers;
    - its array has at most eight_lanes_max_complex bytes. In most tunings this threshold is
      SIZE_MAX. If eight lanes can be split (float with AVX2), there is no limit then. If they
      cannot, SIZE_MAX stands for split_max_complex: longer transforms are split, with four lanes.
      Any other value is the limit itself, even if it is larger than split_max_complex.

    A real transform gets eight lanes if
    - the layout with eight lanes has real transforms;
    - its length is a multiple of 128, because N real numbers are handled as N/2 complex ones;
    - its array has at most eight_lanes_max_complex and at most split_max_real bytes. The first
      threshold is for real transforms too, although its name says complex. Longer transforms are
      faster with four lanes and a split.

    In a build that splits no transforms, split_max_real and split_max_complex are no limits: four
    lanes have no split either.
    */
    constexpr int lanes = most_lanes;
    const bool    real  = EightLayout::has_real && transform == PFFFT_REAL;
    if ((real || transform == PFFFT_COMPLEX) && N % ((real ? 2 : 1) * lanes * lanes) == 0) {
      size_t bytes = (real ? 1 : 2) * size_t(N) * sizeof(Scalar);
      size_t limit = t.eight_lanes_max_complex;
      if constexpr (MainLayout::has_split) {
        if (real) limit = limit < t.split_max_real ? limit : t.split_max_real;
        else if (limit == size_t(-1) && !EightLayout::has_split) limit = t.split_max_complex;
      }
      if (fixed_thresholds || bytes <= limit) return EightApi::make_setup(N, transform, t);
    }
  }
  if constexpr (!MainLayout::has_real && !MainLayout::has_complex) return nullptr;
  return MainApi::make_setup(N, transform, t);
}

/// Makes a setup with the default thresholds for this CPU.
/// @param N          the length
/// @param transform  real or complex
/// @returns the setup, or a null pointer if the length is not valid or if there is no memory
PF_EXTERN_C SETUP_STRUCT* PF_VNAME(new_setup)(int N, pffft_transform_t transform)
{
  return make_setup(N, transform, cpu_tuning());
}

/**
Makes a setup with the thresholds of the caller.

This function is not public, as `priv` in its name says. The public function
`pffft_new_setup_tuned()` first handles `tuning->variant`, the SIMD variant that the caller asks
for, and then calls this function (`src/dispatch/pffft_dispatch_impl.h`).

@param N          the length
@param transform  real or complex
@param tuning     the thresholds, or a null pointer for the default ones
@returns the setup. A null pointer if the length is not valid, if there is no memory, or if
         `tuning->size` is 0, which means that the caller has not filled the struct.
*/
PF_EXTERN_C SETUP_STRUCT* PF_VNAME(priv_new_setup_tuned)(int N, pffft_transform_t transform,
                                                         const pffft_tuning_t* tuning)
{
  if (!tuning) return make_setup(N, transform, cpu_tuning());
  if (!tuning->size) return nullptr;
  return make_setup(N, transform, complete_tuning(tuning));
}

/// Frees a setup.
/// @param s  the setup, or a null pointer
PF_EXTERN_C void PF_VNAME(destroy_setup)(SETUP_STRUCT* s)
{
  if (!s) return;
  if (eight_lanes(s)) EightApi::destroy_setup(s);
  else MainApi::destroy_setup(s);
}

// ---- The transforms and the convolutions ----

/**
Runs a transform with the main layout, ordered or not.

Only this file calls the function. There are two reasons why it is not static:
- Tools and tests find the copies in a library by the name of this function, for example
  benchmarks/layout.py.
- If the function is static, GCC compiles the split transforms to different machine code.

The function is not inlined. Otherwise GCC copies the beginning of the function, which runs the
short transforms, into each caller.

@param s          a setup with the main layout
@param input      the signal (forward) or the spectrum (backward)
@param output     the result
@param work       the work array, or a null pointer for one on the stack
@param direction  forward or backward
@param ordered    true if the spectrum is in the canonical order
*/
PF_EXTERN_C NEVER_INLINE(void)
PF_VNAME(transform_main_lanes)(const SETUP_STRUCT* s, const Scalar* input, Scalar* output,
                               Scalar* work, pffft_direction_t direction, bool ordered)
{
  MainApi::transform(s, input, output, work, direction, ordered);
}

namespace {

/**
Runs a transform with the main layout, by a call of the C function `transform_main_lanes()`.

`transform.hpp` declares this function. The code there calls it, and not the template of the
transform, so that the compiler does not inline all the code of a transform once more. The
definition is here, because `transform.hpp` does not know the C functions.

@param setup      the setup
@param input      the signal (forward) or the spectrum (backward)
@param output     the result
@param scratch    the work array
@param direction  forward or backward
@param ordered    true if the spectrum is in the canonical order
*/
void call_transform(const Setup<MainLayout>* setup, const Scalar* input, Scalar* output,
                    MainLayout::Vec* scratch, Direction direction, bool ordered)
{
  PF_VNAME(transform_main_lanes)(setup, input, output, as_scalars(scratch), direction, ordered);
}

}  // namespace

/// Runs a transform whose spectrum is in the internal order.
/// @param s          the setup
/// @param input      the signal (forward) or the spectrum (backward)
/// @param output     the result
/// @param work       the work array, or a null pointer for one on the stack
/// @param direction  forward or backward
PF_EXTERN_C void PF_VNAME(transform)(const SETUP_STRUCT* s, const Scalar* input, Scalar* output,
                                     Scalar* work, pffft_direction_t direction)
{
  if (eight_lanes(s)) {
    assert(EightApi::is_work_array(work));
    return out_of_line<EightApi::transform>(s, input, output, work, direction, false);
  }
  assert(MainApi::is_work_array(work));
  PF_VNAME(transform_main_lanes)(s, input, output, work, direction, false);
}

/// Runs a transform whose spectrum is in the canonical order.
/// @param s          the setup
/// @param input      the signal (forward) or the spectrum (backward)
/// @param output     the result
/// @param work       the work array, or a null pointer for one on the stack
/// @param direction  forward or backward
PF_EXTERN_C void PF_VNAME(transform_ordered)(const SETUP_STRUCT* s, const Scalar* input,
                                             Scalar* output, Scalar* work,
                                             pffft_direction_t direction)
{
  if (eight_lanes(s)) {
    assert(EightApi::is_work_array(work));
    return out_of_line<EightApi::transform>(s, input, output, work, direction, true);
  }
  assert(MainApi::is_work_array(work));
  PF_VNAME(transform_main_lanes)(s, input, output, work, direction, true);
}

/// Copies a spectrum and changes its order.
/// @param s          the setup
/// @param in         the spectrum
/// @param out        the spectrum in the other order
/// @param direction  forward: from the internal to the canonical order; backward: the other way
PF_EXTERN_C void PF_VNAME(zreorder)(const SETUP_STRUCT* s, const Scalar* in, Scalar* out,
                                    pffft_direction_t direction)
{
  if (eight_lanes(s)) return out_of_line<EightApi::zreorder>(s, in, out, direction);
  MainApi::zreorder(s, in, out, direction);
}

/// Computes `ab += a * b * scaling` for each coefficient of two spectra.
/// @param s        the setup
/// @param a, b     the spectra, in the internal order
/// @param ab       the sum to which the product is added, in the internal order
/// @param scaling  a factor for all coefficients
PF_EXTERN_C void PF_VNAME(zconvolve_accumulate)(const SETUP_STRUCT* s, const Scalar* a,
                                                const Scalar* b, Scalar* ab, Scalar scaling)
{
  if (eight_lanes(s)) return out_of_line<EightApi::zconvolve_accumulate>(s, a, b, ab, scaling);
  MainApi::zconvolve_accumulate(s, a, b, ab, scaling);
}

/// Computes `ab = a * b * scaling` for each coefficient of two spectra.
/// @param s        the setup
/// @param a, b     the spectra, in the internal order
/// @param ab       the product, in the internal order
/// @param scaling  a factor for all coefficients
PF_EXTERN_C void PF_VNAME(zconvolve_scale)(const SETUP_STRUCT* s, const Scalar* a, const Scalar* b,
                                           Scalar* ab, Scalar scaling)
{
  if (eight_lanes(s)) return out_of_line<EightApi::zconvolve_scale>(s, a, b, ab, scaling);
  MainApi::zconvolve_scale(s, a, b, ab, scaling);
}

/// Computes `ab = a * b` for each coefficient of two spectra.
/// @param s     the setup
/// @param a, b  the spectra, in the internal order
/// @param ab    the product, in the internal order
PF_EXTERN_C void PF_VNAME(zconvolve)(const SETUP_STRUCT* s, const Scalar* a, const Scalar* b,
                                     Scalar* ab)
{
  if (eight_lanes(s)) return out_of_line<EightApi::zconvolve>(s, a, b, ab);
  MainApi::zconvolve(s, a, b, ab);
}

/// Prepares the spectrum of a zero-phase filter for `zconvolve_zp()`: multiplies the real parts by
/// `scaling` / N and sets the imaginary parts to zero (`Api::zconvert_zp()`).
/// @param s        the setup, for real transforms
/// @param in       the spectrum of the filter, in the internal order
/// @param out      the result, in the internal order
/// @param scaling  the factor
/// @returns 0, or -1 if the setup is for complex transforms
PF_EXTERN_C int PF_VNAME(zconvert_zp)(const SETUP_STRUCT* s, const Scalar* in, Scalar* out,
                                      Scalar scaling)
{
  if (eight_lanes(s)) {
    if constexpr (EightLayout::has_real)
      return out_of_line<EightApi::zconvert_zp>(s, in, out, scaling);
    return -1;
  }
  return MainApi::zconvert_zp(s, in, out, scaling);
}

/// Computes `ab = x * hzp` for each coefficient.
/// @param s    the setup, for real transforms
/// @param x    the spectrum of a signal, in the internal order
/// @param hzp  a filter from `zconvert_zp()`
/// @param ab   the product, in the internal order
/// @returns 0, or -1 if the setup is for complex transforms
PF_EXTERN_C int PF_VNAME(zconvolve_zp)(const SETUP_STRUCT* s, const Scalar* x, const Scalar* hzp,
                                       Scalar* ab)
{
  if (eight_lanes(s)) {
    if constexpr (EightLayout::has_real) return out_of_line<EightApi::zconvolve_zp>(s, x, hzp, ab);
    return -1;
  }
  return MainApi::zconvolve_zp(s, x, hzp, ab);
}

#endif  // PFFFT_FFT_API_HPP
