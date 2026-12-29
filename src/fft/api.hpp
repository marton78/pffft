/* The C side of this copy of pffft: all of its functions with C linkage, and what only C needs.

   Contract: The C types and idioms of the interface stay in this file. The public type of a setup
   (SETUP_STRUCT) is never defined: the functions take and return pointers to it, and this file
   converts them to Setup<L>, where L is one of the layouts of the copy. A caller's pffft_tuning_t
   can be shorter or longer than the library's: this file completes it. The functions have the names
   of the copy (pffft_names.h).

   License: see pffft_priv_impl.hpp. */

#ifndef PFFFT_FFT_API_HPP
#define PFFFT_FFT_API_HPP

#include "../pffft_config.h"
#include "../pffft_names.h"
#include "../pffft_setup_head.h"
#include "../simd/pf_backend.h"
#include "convolution.hpp"
#include "layout.hpp"
#include "pffft_types.h"
#include "setup.hpp"
#include "short_transform.hpp"
#include "sizes.hpp"
#include "steps/reorder.hpp"
#include "transform.hpp"

#include <cassert>
#include <cstddef>
#include <cstring>

/* ---- the lengths, and the name of the SIMD backend ---- */

/* the lanes of the layout that takes every transform, not the eight */
PF_EXTERN_C int PF_VNAME(simd_size)(void) { return main_lanes; }

PF_EXTERN_C int PF_VNAME(min_fft_size)(pffft_transform_t transform)
{
  return min_fft_size(transform);
}

PF_EXTERN_C int PF_VNAME(is_valid_size)(int N, pffft_transform_t transform)
{
  return is_valid_size(N, transform);
}

PF_EXTERN_C int PF_VNAME(nearest_transform_size)(int N, pffft_transform_t transform, int higher)
{
  return nearest_transform_size(N, transform, higher != 0);
}

PF_EXTERN_C const char* PF_VNAME(simd_arch)(void) { return VARCH; }

/* ---- the functions for a number of lanes ---- */

namespace {

// The functions of the API that need a setup, for the setups with this number of lanes. The
// functions with C linkage below choose between Api<main_lanes> and, in a copy with eight lanes,
// Api<most_lanes>.
//
// The setups have the public type, and each function converts the pointer to the setup of its
// layout.
template <int Lanes> struct Api
{
  using L     = SimdLayout<Lanes>;
  using Vec   = typename L::Vec;
  using Setup = ::Setup<L>;

  /* the setup of this layout behind the public type, and the public type of a setup */
  static ALWAYS_INLINE(Setup*) as_setup(SETUP_STRUCT* s) { return reinterpret_cast<Setup*>(s); }
  static ALWAYS_INLINE(const Setup*) as_setup(const SETUP_STRUCT* s)
  {
    return reinterpret_cast<const Setup*>(s);
  }
  static ALWAYS_INLINE(SETUP_STRUCT*) as_public(Setup* s)
  {
    return reinterpret_cast<SETUP_STRUCT*>(s);
  }
  static ALWAYS_INLINE(const SETUP_STRUCT*) as_public(const Setup* s)
  {
    return reinterpret_cast<const SETUP_STRUCT*>(s);
  }

  static ALWAYS_INLINE(SETUP_STRUCT*) new_setup(int N, pffft_transform_t transform,
                                                const pffft_tuning_t& tuning)
  {
    return as_public(Setup::new_setup(N, transform, tuning));
  }

  static ALWAYS_INLINE(void) destroy_setup(SETUP_STRUCT* s) { delete as_setup(s); }

  // Whether transform() takes this work array: a null pointer, or an array of the caller, which
  // must be aligned to Ops::buffer_align bytes. The work array on the stack (transform_on_stack) is
  // aligned to Ops::stack_align. This is less in some backends (SSE2 and four scalars for double,
  // RISC-V, ...).
  static bool is_work_array(const Scalar* work)
  {
    return !work || is_aligned<typename L::Ops>(work);
  }

  // work: the work array, or a null pointer for one on the stack
  static ALWAYS_INLINE(void) transform(const SETUP_STRUCT* s, const Scalar* input, Scalar* output,
                                       Scalar* work, pffft_direction_t direction, bool ordered)
  {
    const Setup* setup = as_setup(s);
    if (run_short_transform(setup, input, output, direction, ordered)) return;
    if (!work) Transform<L>::transform_on_stack(setup, input, output, direction, ordered);
    else
      Transform<L>::transform_body(setup, input, output, as_vectors<L>(work), direction, ordered);
  }

  static ALWAYS_INLINE(void) zreorder(const SETUP_STRUCT* s, const Scalar* in, Scalar* out,
                                      pffft_direction_t direction)
  {
    Reorder<L>::zreorder(as_setup(s), in, out, direction);
  }

  static ALWAYS_INLINE(void) zconvolve_accumulate(const SETUP_STRUCT* s, const Scalar* a,
                                                  const Scalar* b, Scalar* ab,
                                                  const Scalar& scaling)
  {
    Convolution<L>::zconvolve_accumulate(as_setup(s), a, b, ab, scaling);
  }

  static ALWAYS_INLINE(void) zconvolve_scale(const SETUP_STRUCT* s, const Scalar* a,
                                             const Scalar* b, Scalar* ab, const Scalar& scaling)
  {
    Convolution<L>::zconvolve_scale(as_setup(s), a, b, ab, scaling);
  }

  static ALWAYS_INLINE(void) zconvolve(const SETUP_STRUCT* s, const Scalar* a, const Scalar* b,
                                       Scalar* ab)
  {
    Convolution<L>::zconvolve(as_setup(s), a, b, ab);
  }

  static ALWAYS_INLINE(int) zconvert_zp(const SETUP_STRUCT* s, const Scalar* in, Scalar* out,
                                        Scalar scaling)
  {
    return Convolution<L>::zconvert_zp(as_setup(s), in, out, scaling);
  }

  static ALWAYS_INLINE(int) zconvolve_zp(const SETUP_STRUCT* s, const Scalar* x, const Scalar* hzp,
                                         Scalar* ab)
  {
    return Convolution<L>::zconvolve_zp(as_setup(s), x, hzp, ab);
  }
};

// Calls a function of Api<most_lanes>. The compiler must not inline that one in the functions
// below: the code for the main layout, which is inlined there, keeps its registers and its stack
// frame.
template <auto Function, class... Args> NEVER_INLINE(auto) out_of_line(Args... args)
{
  return Function(args...);
}

// Whether s is a setup with eight lanes: its head says so (pffft_setup_head.h). Only a copy with
// eight lanes makes such setups. Elsewhere the answer is a constant, and the compiler leaves out
// the calls of Api<most_lanes>.
ALWAYS_INLINE(bool) eight_lanes(const SETUP_STRUCT* s)
{
  return SimdBackend::has_eight &&
         reinterpret_cast<const pffft_setup_head*>(s)->lanes != main_lanes;
}

}  // namespace

/* ---- the setups ---- */

/* the thresholds of this CPU (pffft_common.c) */
PF_EXTERN_C void pffft_priv_cpu_tuning(pffft_tuning_t* t);

static pffft_tuning_t cpu_tuning()
{
  pffft_tuning_t t;
  pffft_priv_cpu_tuning(&t);
  return t;
}

/* The thresholds of the caller. A caller of another version of the library has a shorter or a
   longer struct. The thresholds that it does not have are those of this CPU. */
static pffft_tuning_t complete_tuning(const pffft_tuning_t* tuning)
{
  pffft_tuning_t t    = cpu_tuning();
  size_t         size = tuning->size < sizeof t ? tuning->size : sizeof t;
  /* Copy only whole fields. Each field is a size_t, except two ints: together they
     fill one size_t or two. */
  static_assert(offsetof(pffft_tuning_t, variant) % sizeof(size_t) == 0 &&
                    offsetof(pffft_tuning_t, whole_lines_min_real) ==
                        offsetof(pffft_tuning_t, variant) + 2 * sizeof(int) &&
                    2 * sizeof(int) % sizeof(size_t) == 0 && sizeof t % sizeof(size_t) == 0,
                "pffft_tuning_t: a field does not start at a multiple of sizeof(size_t)");
  memcpy(&t, tuning, size - size % sizeof(size_t));
  return t;
}

PF_EXTERN_C void PF_VNAME(default_tuning)(pffft_tuning_t* tuning, size_t size)
{
  pffft_tuning_t t = cpu_tuning();
  if (size < sizeof t.size) return;
  /* the fields that the caller's struct has room for */
  if (size > sizeof t) size = sizeof t;
  memcpy(tuning, &t, size);
  tuning->size = size;
}

/* A setup with eight lanes or with main_lanes, for the thresholds t. A null pointer if the
   length is not valid or if there is no memory. */
static SETUP_STRUCT* new_setup(int N, pffft_transform_t transform, const pffft_tuning_t& t)
{
  /* int indices would overflow for a longer transform */
  assert(N <= max_fft_size);
  if (!is_valid_size(N, transform)) return nullptr;
  if constexpr (SimdBackend::has_eight) {
    /* The steps around the passes work on blocks of lanes * lanes elements. So eight lanes take the
       complex transforms
       - whose length is a multiple of 64;
       - whose arrays have at most eight_lanes_max_complex bytes. If this has no limit (SIZE_MAX),
         split_max_complex is the limit: longer transforms are split, with four lanes.
       If the layout has real transforms, it takes those
       - whose length is a multiple of 128;
       - whose arrays have at most eight_lanes_max_complex and at most split_max_real bytes. Longer
         ones are faster with four lanes and a split. */
    constexpr int lanes = most_lanes;
    const bool    real  = SimdLayout<most_lanes>::has_real && transform == PFFFT_REAL;
    if ((real || transform == PFFFT_COMPLEX) && N % ((real ? 2 : 1) * lanes * lanes) == 0) {
      size_t bytes = (real ? 1 : 2) * size_t(N) * sizeof(Scalar);
      size_t limit = t.eight_lanes_max_complex;
      if (real) limit = limit < t.split_max_real ? limit : t.split_max_real;
      else if (limit == size_t(-1)) limit = t.split_max_complex;
      if (bytes <= limit) return Api<most_lanes>::new_setup(N, transform, t);
    }
  }
  return Api<main_lanes>::new_setup(N, transform, t);
}

PF_EXTERN_C SETUP_STRUCT* PF_VNAME(new_setup)(int N, pffft_transform_t transform)
{
  return new_setup(N, transform, cpu_tuning());
}

/* Private: the public function new_setup_tuned looks at the SIMD variant that the tuning asks for,
   and calls this one (pffft_dispatch_impl.h). */
PF_EXTERN_C SETUP_STRUCT* PF_VNAME(priv_new_setup_tuned)(int N, pffft_transform_t transform,
                                                         const pffft_tuning_t* tuning)
{
  if (!tuning) return new_setup(N, transform, cpu_tuning());
  if (!tuning->size) return nullptr;
  return new_setup(N, transform, complete_tuning(tuning));
}

PF_EXTERN_C void PF_VNAME(destroy_setup)(SETUP_STRUCT* s)
{
  if (!s) return;
  if (eight_lanes(s)) Api<most_lanes>::destroy_setup(s);
  else Api<main_lanes>::destroy_setup(s);
}

/* ---- the transforms and the convolutions ---- */

/* The transforms with main_lanes. Only this copy calls the function. It has C linkage all the same:
   benchmarks/layout.py finds the copies by its name, and as a static function it changes the code
   that GCC makes of the split transforms. NEVER_INLINE: GCC would inline the code up to the short
   transforms in each caller. */
PF_EXTERN_C NEVER_INLINE(void)
PF_VNAME(transform_internal)(const SETUP_STRUCT* s, const Scalar* input, Scalar* output,
                             Scalar* work, pffft_direction_t direction, bool ordered)
{
  Api<main_lanes>::transform(s, input, output, work, direction, ordered);
}

namespace {

/* transform.hpp says what it is for */
void call_transform(const Setup<SimdLayout<main_lanes>>* setup, const Scalar* input, Scalar* output,
                    SimdLayout<main_lanes>::Vec* scratch, pffft_direction_t direction, bool ordered)
{
  PF_VNAME(transform_internal)(Api<main_lanes>::as_public(setup), input, output,
                               as_scalars(scratch), direction, ordered);
}

}  // namespace

PF_EXTERN_C void PF_VNAME(transform)(const SETUP_STRUCT* s, const Scalar* input, Scalar* output,
                                     Scalar* work, pffft_direction_t direction)
{
  if (eight_lanes(s)) {
    assert(Api<most_lanes>::is_work_array(work));
    return out_of_line<Api<most_lanes>::transform>(s, input, output, work, direction, false);
  }
  assert(Api<main_lanes>::is_work_array(work));
  PF_VNAME(transform_internal)(s, input, output, work, direction, false);
}

PF_EXTERN_C void PF_VNAME(transform_ordered)(const SETUP_STRUCT* s, const Scalar* input,
                                             Scalar* output, Scalar* work,
                                             pffft_direction_t direction)
{
  if (eight_lanes(s)) {
    assert(Api<most_lanes>::is_work_array(work));
    return out_of_line<Api<most_lanes>::transform>(s, input, output, work, direction, true);
  }
  assert(Api<main_lanes>::is_work_array(work));
  PF_VNAME(transform_internal)(s, input, output, work, direction, true);
}

PF_EXTERN_C void PF_VNAME(zreorder)(const SETUP_STRUCT* s, const Scalar* in, Scalar* out,
                                    pffft_direction_t direction)
{
  if (eight_lanes(s)) return out_of_line<Api<most_lanes>::zreorder>(s, in, out, direction);
  Api<main_lanes>::zreorder(s, in, out, direction);
}

PF_EXTERN_C void PF_VNAME(zconvolve_accumulate)(const SETUP_STRUCT* s, const Scalar* a,
                                                const Scalar* b, Scalar* ab, Scalar scaling)
{
  if (eight_lanes(s))
    return out_of_line<Api<most_lanes>::zconvolve_accumulate>(s, a, b, ab, scaling);
  Api<main_lanes>::zconvolve_accumulate(s, a, b, ab, scaling);
}

PF_EXTERN_C void PF_VNAME(zconvolve_scale)(const SETUP_STRUCT* s, const Scalar* a, const Scalar* b,
                                           Scalar* ab, Scalar scaling)
{
  if (eight_lanes(s)) return out_of_line<Api<most_lanes>::zconvolve_scale>(s, a, b, ab, scaling);
  Api<main_lanes>::zconvolve_scale(s, a, b, ab, scaling);
}

PF_EXTERN_C void PF_VNAME(zconvolve)(const SETUP_STRUCT* s, const Scalar* a, const Scalar* b,
                                     Scalar* ab)
{
  if (eight_lanes(s)) return out_of_line<Api<most_lanes>::zconvolve>(s, a, b, ab);
  Api<main_lanes>::zconvolve(s, a, b, ab);
}

/* Real transforms only: -1 for the complex setups */
PF_EXTERN_C int PF_VNAME(zconvert_zp)(const SETUP_STRUCT* s, const Scalar* in, Scalar* out,
                                      Scalar scaling)
{
  if (eight_lanes(s)) {
    if constexpr (SimdLayout<most_lanes>::has_real)
      return out_of_line<Api<most_lanes>::zconvert_zp>(s, in, out, scaling);
    return -1;
  }
  return Api<main_lanes>::zconvert_zp(s, in, out, scaling);
}

PF_EXTERN_C int PF_VNAME(zconvolve_zp)(const SETUP_STRUCT* s, const Scalar* x, const Scalar* hzp,
                                       Scalar* ab)
{
  if (eight_lanes(s)) {
    if constexpr (SimdLayout<most_lanes>::has_real)
      return out_of_line<Api<most_lanes>::zconvolve_zp>(s, x, hzp, ab);
    return -1;
  }
  return Api<main_lanes>::zconvolve_zp(s, x, hzp, ab);
}

#endif /* PFFFT_FFT_API_HPP */
