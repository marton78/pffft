/* The C side of this copy of pffft: all of its functions with C linkage, and what only C needs.

   Contract: The C types and idioms of the interface stay in this file. The public type of a setup
   (SETUP_STRUCT) is never defined: the functions take and return pointers to it, and this file
   converts them to the setups of SimdFft and of EightFft. A caller's pffft_tuning_t can be
   shorter or longer than the library's: this file completes it. The functions have the names of
   the copy (pffft_names.h).

   Needs: sizes.hpp, SimdFft and EightFft (fft.hpp), and the members of Fft in the files before
   this one.

   License: see pffft_priv_impl.hpp. */

/* the library's aligned memory (fft.hpp) */
namespace {
void* aligned_malloc(size_t bytes) { return PF_PUBLIC_NAME(aligned_malloc)(bytes); }
void  aligned_free(void* memory) { PF_PUBLIC_NAME(aligned_free)(memory); }
} /* namespace */

/* ---- the lengths, and the name of the SIMD backend ---- */

/* the lanes of the layout that takes every transform, not the eight */
extern "C" int PF_VNAME(simd_size)(void) { return SimdFft::lanes; }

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
   With a function for the cast, GCC 14 vectorizes only half of the loops of the convolutions of
   double on 64-bit Arm. */
using SimdSetup  = SimdFft::Setup;
using EightSetup = EightFft::Setup;

/* Whether s is a setup of EightFft: its head says so (pffft_setup_head.h). Only
   a copy with eight lanes makes such setups. Elsewhere the answer is a
   constant, and the compiler leaves out the calls of EightApi. */
static ALWAYS_INLINE(bool) eight_lanes(const SETUP_STRUCT* s)
{
  return SimdBackend::has_eight && ((const pffft_setup_head*) s)->lanes != SimdFft::lanes;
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
  /* Copy only whole fields. Each field is a size_t, but for two ints that fill one or two. */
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

/* a setup with eight lanes or with those of SimdFft, for the thresholds t */
static ALWAYS_INLINE(SETUP_STRUCT*) new_setup(int N, pffft_transform_t transform,
                                              const pffft_tuning_t& t)
{
  if constexpr (SimdBackend::has_eight) {
    /* Eight lanes take the complex transforms
       - whose length is a multiple of 64 (8*8);
       - whose arrays have at most eight_lanes_max_complex bytes;
       - that are not split. */
    if (transform == PFFFT_COMPLEX && N % 64 == 0) {
      size_t bytes = 2 * (size_t) N * sizeof(Scalar);
      if (bytes <= t.eight_lanes_max_complex && bytes <= t.split_max_complex) {
        return (SETUP_STRUCT*) EightFft::new_setup(N, transform, t);
      }
    }
  }
  return (SETUP_STRUCT*) SimdFft::new_setup(N, transform, t);
}

extern "C" SETUP_STRUCT* PF_VNAME(new_setup)(int N, pffft_transform_t transform)
{
  return new_setup(N, transform, cpu_tuning());
}

/* Private: the public function new_setup_tuned looks at the SIMD variant that the tuning asks for,
   and calls this one (pffft_common.c, pffft_dispatch.c). */
extern "C" SETUP_STRUCT* PF_VNAME(priv_new_setup_tuned)(int N, pffft_transform_t transform,
                                                        const pffft_tuning_t* tuning)
{
  if (!tuning) return new_setup(N, transform, cpu_tuning());
  if (!tuning->size) return 0;
  return new_setup(N, transform, complete_tuning(tuning));
}

extern "C" void PF_VNAME(destroy_setup)(SETUP_STRUCT* s)
{
  if (!s) return;
  if (eight_lanes(s)) return EightFft::destroy_setup((EightSetup*) s);
  SimdFft::destroy_setup((SimdSetup*) s);
}

/* ---- the transforms and the convolutions ---- */

/* scratch: the work array, or NULL for one on the stack. Only this copy calls the function. It has
   C linkage all the same: benchmarks/layout.py finds the copies by its name, and as a static
   function it changes the code that GCC makes of the split transforms. */
extern "C" void PF_VNAME(transform_internal)(const SimdSetup* setup, const Scalar* input,
                                             Scalar* output, SimdFft::Vec* scratch,
                                             pffft_direction_t direction, int ordered)
{
  if (!scratch) SimdFft::transform_on_stack(setup, input, output, direction, ordered);
  else SimdFft::transform_body(setup, input, output, scratch, direction, ordered);
}

namespace {

/* fft.hpp says what it is for */
void call_transform(const SimdSetup* setup, const Scalar* input, Scalar* output,
                    SimdFft::Vec* scratch, pffft_direction_t direction, int ordered)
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
                                      int ordered)
  {
    assert(!work || EightFft::Ops::aligned(work));
    if (!work)
      EightFft::transform_on_stack((const EightSetup*) setup, input, output, direction, ordered);
    else
      EightFft::transform_body((const EightSetup*) setup, input, output, (EightFft::Vec*) work,
                               direction, ordered);
  }
  static NEVER_INLINE(void) zreorder(const SETUP_STRUCT* s, const Scalar* in, Scalar* out,
                                     pffft_direction_t direction)
  {
    EightFft::zreorder((const EightSetup*) s, in, out, direction);
  }
  static NEVER_INLINE(void) zconvolve_accumulate(const SETUP_STRUCT* s, const Scalar* a,
                                                 const Scalar* b, Scalar* ab, Scalar scaling)
  {
    EightFft::zconvolve_accumulate((const EightSetup*) s, a, b, ab, scaling);
  }
  static NEVER_INLINE(void) zconvolve_scale(const SETUP_STRUCT* s, const Scalar* a, const Scalar* b,
                                            Scalar* ab, Scalar scaling)
  {
    EightFft::zconvolve_scale((const EightSetup*) s, a, b, ab, scaling);
  }
  static NEVER_INLINE(void) zconvolve(const SETUP_STRUCT* s, const Scalar* a, const Scalar* b,
                                      Scalar* ab)
  {
    EightFft::zconvolve((const EightSetup*) s, a, b, ab);
  }
};
} /* namespace */

/* the caller's work array must be aligned as Ops::aligned() asks; the one on the
   stack (transform_on_stack) is aligned to Ops::stack_align, which is less in
   some backends (SSE2 and four scalars for double, RISC-V, ...) */
extern "C" void PF_VNAME(transform)(const SETUP_STRUCT* setup, const Scalar* input, Scalar* output,
                                    Scalar* work, pffft_direction_t direction)
{
  if (eight_lanes(setup)) return EightApi::transform(setup, input, output, work, direction, 0);
  assert(!work || SimdFft::Ops::aligned(work));
  PF_VNAME(transform_internal)((const SimdSetup*) setup, input, output, (SimdFft::Vec*) work,
                               direction, 0);
}

extern "C" void PF_VNAME(transform_ordered)(const SETUP_STRUCT* setup, const Scalar* input,
                                            Scalar* output, Scalar* work,
                                            pffft_direction_t direction)
{
  if (eight_lanes(setup)) return EightApi::transform(setup, input, output, work, direction, 1);
  assert(!work || SimdFft::Ops::aligned(work));
  PF_VNAME(transform_internal)((const SimdSetup*) setup, input, output, (SimdFft::Vec*) work,
                               direction, 1);
}

/* the other functions: the code for the setups of SimdFft is inlined here */
extern "C" void PF_VNAME(zreorder)(const SETUP_STRUCT* s, const Scalar* in, Scalar* out,
                                   pffft_direction_t direction)
{
  if (eight_lanes(s)) return EightApi::zreorder(s, in, out, direction);
  SimdFft::zreorder((const SimdSetup*) s, in, out, direction);
}

/* The three convolutions below also test has_eight. eight_lanes() alone gives the
   same result, but then GCC 14 vectorizes only half of their loops in the
   four-lane scalar code for double. On 64-bit Arm without SIMD, the code of
   zconvolve_accumulate would have 472 bytes instead of 280. */
extern "C" void PF_VNAME(zconvolve_accumulate)(const SETUP_STRUCT* s, const Scalar* a,
                                               const Scalar* b, Scalar* ab, Scalar scaling)
{
  if (SimdBackend::has_eight && eight_lanes(s))
    return EightApi::zconvolve_accumulate(s, a, b, ab, scaling);
  SimdFft::zconvolve_accumulate((const SimdSetup*) s, a, b, ab, scaling);
}

extern "C" void PF_VNAME(zconvolve_scale)(const SETUP_STRUCT* s, const Scalar* a, const Scalar* b,
                                          Scalar* ab, Scalar scaling)
{
  if (SimdBackend::has_eight && eight_lanes(s))
    return EightApi::zconvolve_scale(s, a, b, ab, scaling);
  SimdFft::zconvolve_scale((const SimdSetup*) s, a, b, ab, scaling);
}

extern "C" void PF_VNAME(zconvolve)(const SETUP_STRUCT* s, const Scalar* a, const Scalar* b,
                                    Scalar* ab)
{
  if (SimdBackend::has_eight && eight_lanes(s)) return EightApi::zconvolve(s, a, b, ab);
  /* Keep the converted pointer in a variable of its own. If the call below
     converts the pointer, GCC 14 vectorizes only half of the loop in the
     four-lane scalar code for double. The loop then has 90 instructions
     instead of 49 on PowerPC, and 47 instead of 33 on 64-bit Arm. */
  const SimdSetup* setup = (const SimdSetup*) s;
  SimdFft::zconvolve(setup, a, b, ab);
}

/* real transforms only: -1 for the setups with eight lanes, which are complex */
extern "C" int PF_VNAME(zconvert_zp)(const SETUP_STRUCT* s, const Scalar* in, Scalar* out,
                                     Scalar scaling)
{
  if (eight_lanes(s)) return -1;
  return SimdFft::zconvert_zp((const SimdSetup*) s, in, out, scaling);
}

extern "C" int PF_VNAME(zconvolve_zp)(const SETUP_STRUCT* s, const Scalar* x, const Scalar* hzp,
                                      Scalar* ab)
{
  if (eight_lanes(s)) return -1;
  return SimdFft::zconvolve_zp((const SimdSetup*) s, x, hzp, ab);
}
