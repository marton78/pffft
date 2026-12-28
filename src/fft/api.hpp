/* The C side of this copy of pffft: all of its functions with C linkage, and what only C needs.

   Contract: The C types and idioms of the interface stay in this file. The public type of a setup
   (SETUP_STRUCT) is never defined: the functions take and return pointers to it, and this file
   converts them to SimdSetup and EightSetup. A caller's pffft_tuning_t can be shorter or longer
   than the library's: this file completes it. The functions have the names of the copy
   (pffft_names.h).

   Needs: sizes.hpp, pffft_setup_head.h, SimdLayout and EightLayout (layout.hpp), and the
   structs of the files from setup.hpp to convolution.hpp.

   License: see pffft_priv_impl.hpp. */

/* the library's aligned memory (setup.hpp) */
namespace {
void* aligned_malloc(size_t bytes) { return PF_PUBLIC_NAME(aligned_malloc)(bytes); }
void  aligned_free(void* memory) { PF_PUBLIC_NAME(aligned_free)(memory); }
} /* namespace */

/* ---- the lengths, and the name of the SIMD backend ---- */

/* the lanes of the layout that takes every transform, not the eight */
extern "C" int PF_VNAME(simd_size)(void) { return SimdLayout::lanes; }

extern "C" int PF_VNAME(min_fft_size)(pffft_transform_t transform)
{
  return min_fft_size(transform);
}

extern "C" int PF_VNAME(is_valid_size)(int N, pffft_transform_t transform)
{
  return is_valid_size(N, transform);
}

extern "C" int PF_VNAME(nearest_transform_size)(int N, pffft_transform_t transform, int higher)
{
  return nearest_transform_size(N, transform, higher != 0);
}

extern "C" const char* PF_VNAME(simd_arch)(void) { return VARCH; }

/* ---- the setups ---- */

/* The two types behind a pointer of the public type. The functions below convert it with a cast.
   GCC 14 is sensitive to the form: it vectorizes only half of the convolution loops for double in
   some builds without SIMD and on 64-bit Arm if a function does the cast, if the cast is in the
   call of zconvolve, or if the convolutions test eight_lanes() alone. */
using SimdSetup  = Setup<SimdLayout>;
using EightSetup = Setup<EightLayout>;

/* Whether s is a setup with eight lanes: its head says so (pffft_setup_head.h). Only
   a copy with eight lanes makes such setups. Elsewhere the answer is a
   constant, and the compiler leaves out the calls of EightApi. */
static ALWAYS_INLINE(bool) eight_lanes(const SETUP_STRUCT* s)
{
  return SimdBackend::has_eight && ((const pffft_setup_head*) s)->lanes != SimdLayout::lanes;
}

/* the thresholds of this CPU (pffft_common.c) */
extern "C" void pffft_priv_cpu_tuning(pffft_tuning_t* t);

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

extern "C" void PF_VNAME(default_tuning)(pffft_tuning_t* tuning, size_t size)
{
  pffft_tuning_t t = cpu_tuning();
  if (size < sizeof t.size) return;
  /* the fields that the caller's struct has room for */
  if (size > sizeof t) size = sizeof t;
  memcpy(tuning, &t, size);
  tuning->size = size;
}

/* A setup with eight lanes or with those of SimdLayout, for the thresholds t. A null pointer if the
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
    constexpr int lanes = EightLayout::lanes;
    const bool    real  = EightLayout::has_real && transform == PFFFT_REAL;
    if ((real || transform == PFFFT_COMPLEX) && N % ((real ? 2 : 1) * lanes * lanes) == 0) {
      size_t bytes = (real ? 1 : 2) * (size_t) N * sizeof(Scalar);
      size_t limit = t.eight_lanes_max_complex;
      if (real) limit = limit < t.split_max_real ? limit : t.split_max_real;
      else if (limit == (size_t) -1) limit = t.split_max_complex;
      if (bytes <= limit) {
        return (SETUP_STRUCT*) EightSetup::new_setup(N, transform, t);
      }
    }
  }
  return (SETUP_STRUCT*) SimdSetup::new_setup(N, transform, t);
}

extern "C" SETUP_STRUCT* PF_VNAME(new_setup)(int N, pffft_transform_t transform)
{
  return new_setup(N, transform, cpu_tuning());
}

/* Private: the public function new_setup_tuned looks at the SIMD variant that the tuning asks for,
   and calls this one (pffft_dispatch_impl.h). */
extern "C" SETUP_STRUCT* PF_VNAME(priv_new_setup_tuned)(int N, pffft_transform_t transform,
                                                        const pffft_tuning_t* tuning)
{
  if (!tuning) return new_setup(N, transform, cpu_tuning());
  if (!tuning->size) return nullptr;
  return new_setup(N, transform, complete_tuning(tuning));
}

extern "C" void PF_VNAME(destroy_setup)(SETUP_STRUCT* s)
{
  if (!s) return;
  if (eight_lanes(s)) delete (EightSetup*) s;
  else delete (SimdSetup*) s;
}

/* ---- the transforms and the convolutions ---- */

/* scratch: the work array, or NULL for one on the stack. Only this copy calls the function. It has
   C linkage all the same: benchmarks/layout.py finds the copies by its name, and as a static
   function it changes the code that GCC makes of the split transforms. NEVER_INLINE: GCC would
   inline the code up to the short transforms in each caller. */
extern "C" NEVER_INLINE(void)
PF_VNAME(transform_internal)(const SimdSetup* setup, const Scalar* input, Scalar* output,
                             SimdLayout::Vec* scratch, pffft_direction_t direction, bool ordered)
{
  if (run_short_transform(setup, input, output, direction, ordered)) return;
  if (!scratch) Transform<SimdLayout>::transform_on_stack(setup, input, output, direction, ordered);
  else Transform<SimdLayout>::transform_body(setup, input, output, scratch, direction, ordered);
}

namespace {

/* transform.hpp says what it is for */
void call_transform(const SimdSetup* setup, const Scalar* input, Scalar* output,
                    SimdLayout::Vec* scratch, pffft_direction_t direction, bool ordered)
{
  PF_VNAME(transform_internal)(setup, input, output, scratch, direction, ordered);
}

/* The functions of the API that compute with a setup of eight lanes. The
   functions below call them if eight_lanes() says so. The compiler must not
   inline them there: the code for the other setups keeps its registers and its
   stack frame. */
struct EightApi
{
  static NEVER_INLINE(void) transform(const SETUP_STRUCT* setup, const Scalar* input,
                                      Scalar* output, Scalar* work, pffft_direction_t direction,
                                      bool ordered)
  {
    const EightSetup* s = (const EightSetup*) setup;
    assert(!work || is_aligned<EightLayout::Ops>(work));
    if (run_short_transform(s, input, output, direction, ordered)) return;
    if (!work) Transform<EightLayout>::transform_on_stack(s, input, output, direction, ordered);
    else
      Transform<EightLayout>::transform_body(s, input, output, (EightLayout::Vec*) work, direction,
                                             ordered);
  }
  static NEVER_INLINE(void) zreorder(const SETUP_STRUCT* s, const Scalar* in, Scalar* out,
                                     pffft_direction_t direction)
  {
    Reorder<EightLayout>::zreorder((const EightSetup*) s, in, out, direction);
  }
  static NEVER_INLINE(void) zconvolve_accumulate(const SETUP_STRUCT* s, const Scalar* a,
                                                 const Scalar* b, Scalar* ab, Scalar scaling)
  {
    Convolution<EightLayout>::zconvolve_accumulate((const EightSetup*) s, a, b, ab, scaling);
  }
  static NEVER_INLINE(void) zconvolve_scale(const SETUP_STRUCT* s, const Scalar* a, const Scalar* b,
                                            Scalar* ab, Scalar scaling)
  {
    Convolution<EightLayout>::zconvolve_scale((const EightSetup*) s, a, b, ab, scaling);
  }
  static NEVER_INLINE(void) zconvolve(const SETUP_STRUCT* s, const Scalar* a, const Scalar* b,
                                      Scalar* ab)
  {
    Convolution<EightLayout>::zconvolve((const EightSetup*) s, a, b, ab);
  }
  static NEVER_INLINE(int) zconvert_zp(const SETUP_STRUCT* s, const Scalar* in, Scalar* out,
                                       Scalar scaling)
  {
    return Convolution<EightLayout>::zconvert_zp((const EightSetup*) s, in, out, scaling);
  }
  static NEVER_INLINE(int) zconvolve_zp(const SETUP_STRUCT* s, const Scalar* x, const Scalar* hzp,
                                        Scalar* ab)
  {
    return Convolution<EightLayout>::zconvolve_zp((const EightSetup*) s, x, hzp, ab);
  }
};
} /* namespace */

/* The caller's work array must be aligned to Ops::buffer_align bytes. The work
   array on the stack (transform_on_stack) is aligned to Ops::stack_align. This is
   less in some backends (SSE2 and four scalars for double, RISC-V, ...). */
extern "C" void PF_VNAME(transform)(const SETUP_STRUCT* setup, const Scalar* input, Scalar* output,
                                    Scalar* work, pffft_direction_t direction)
{
  if (eight_lanes(setup)) return EightApi::transform(setup, input, output, work, direction, false);
  assert(!work || is_aligned<SimdLayout::Ops>(work));
  PF_VNAME(transform_internal)((const SimdSetup*) setup, input, output, (SimdLayout::Vec*) work,
                               direction, false);
}

extern "C" void PF_VNAME(transform_ordered)(const SETUP_STRUCT* setup, const Scalar* input,
                                            Scalar* output, Scalar* work,
                                            pffft_direction_t direction)
{
  if (eight_lanes(setup)) return EightApi::transform(setup, input, output, work, direction, true);
  assert(!work || is_aligned<SimdLayout::Ops>(work));
  PF_VNAME(transform_internal)((const SimdSetup*) setup, input, output, (SimdLayout::Vec*) work,
                               direction, true);
}

/* the other functions: the code for SimdSetup is inlined here */
extern "C" void PF_VNAME(zreorder)(const SETUP_STRUCT* s, const Scalar* in, Scalar* out,
                                   pffft_direction_t direction)
{
  if (eight_lanes(s)) return EightApi::zreorder(s, in, out, direction);
  Reorder<SimdLayout>::zreorder((const SimdSetup*) s, in, out, direction);
}

/* The three convolutions below also test has_eight. eight_lanes() alone gives the same result, but
   see the comment at SimdSetup. */
extern "C" void PF_VNAME(zconvolve_accumulate)(const SETUP_STRUCT* s, const Scalar* a,
                                               const Scalar* b, Scalar* ab, Scalar scaling)
{
  if (SimdBackend::has_eight && eight_lanes(s))
    return EightApi::zconvolve_accumulate(s, a, b, ab, scaling);
  Convolution<SimdLayout>::zconvolve_accumulate((const SimdSetup*) s, a, b, ab, scaling);
}

extern "C" void PF_VNAME(zconvolve_scale)(const SETUP_STRUCT* s, const Scalar* a, const Scalar* b,
                                          Scalar* ab, Scalar scaling)
{
  if (SimdBackend::has_eight && eight_lanes(s))
    return EightApi::zconvolve_scale(s, a, b, ab, scaling);
  Convolution<SimdLayout>::zconvolve_scale((const SimdSetup*) s, a, b, ab, scaling);
}

extern "C" void PF_VNAME(zconvolve)(const SETUP_STRUCT* s, const Scalar* a, const Scalar* b,
                                    Scalar* ab)
{
  if (SimdBackend::has_eight && eight_lanes(s)) return EightApi::zconvolve(s, a, b, ab);
  /* a variable of its own, see the comment at SimdSetup */
  const SimdSetup* setup = (const SimdSetup*) s;
  Convolution<SimdLayout>::zconvolve(setup, a, b, ab);
}

/* Real transforms only: -1 for the complex setups. EightApi has the functions if eight lanes run
   real transforms. */
extern "C" int PF_VNAME(zconvert_zp)(const SETUP_STRUCT* s, const Scalar* in, Scalar* out,
                                     Scalar scaling)
{
  if (eight_lanes(s)) {
    if constexpr (EightLayout::has_real) return EightApi::zconvert_zp(s, in, out, scaling);
    return -1;
  }
  return Convolution<SimdLayout>::zconvert_zp((const SimdSetup*) s, in, out, scaling);
}

extern "C" int PF_VNAME(zconvolve_zp)(const SETUP_STRUCT* s, const Scalar* x, const Scalar* hzp,
                                      Scalar* ab)
{
  if (eight_lanes(s)) {
    if constexpr (EightLayout::has_real) return EightApi::zconvolve_zp(s, x, hzp, ab);
    return -1;
  }
  return Convolution<SimdLayout>::zconvolve_zp((const SimdSetup*) s, x, hzp, ab);
}
