/* The functions of the API that take or return a setup.

   Contract: Each reads the head of the setup and calls the member of SimdFft or of EightFft.
   They have C linkage, and the names of the copy (pffft_names.h).

   Needs: SimdFft, EightFft and eight_lanes() (fft.hpp), and the members of Fft in the files
   before this one.

   License: see pffft_priv_impl.hpp. */

/* scratch: the work array, or NULL for one on the stack */
extern "C" void FUNC_TRANSFORM_INTERNAL(const SimdFft::Setup* setup, const Scalar* input,
                                        Scalar* output, SimdFft::Vec* scratch,
                                        pffft_direction_t direction, int ordered)
{
  if (!scratch) SimdFft::transform_on_stack(setup, input, output, direction, ordered);
  else SimdFft::transform_body(setup, input, output, scratch, direction, ordered);
}

/* The functions of the API that compute with a setup of eight lanes. The
   functions below call them if eight_lanes() says so. The compiler must not
   inline them there: the code for the other setups keeps its registers and its
   stack frame. */
namespace {
struct EightApi
{
  using Setup = EightFft::Setup;
  static NEVER_INLINE(void) transform(const SETUP_STRUCT* setup, const Scalar* input,
                                      Scalar* output, Scalar* work, pffft_direction_t direction,
                                      int ordered)
  {
    assert(!work || EightFft::Ops::aligned(work));
    if (!work)
      EightFft::transform_on_stack((const Setup*) setup, input, output, direction, ordered);
    else
      EightFft::transform_body((const Setup*) setup, input, output, (EightFft::Vec*) work,
                               direction, ordered);
  }
  static NEVER_INLINE(void) zreorder(const SETUP_STRUCT* s, const Scalar* in, Scalar* out,
                                     pffft_direction_t direction)
  {
    EightFft::zreorder((const Setup*) s, in, out, direction);
  }
  static NEVER_INLINE(void) zconvolve_accumulate(const SETUP_STRUCT* s, const Scalar* a,
                                                 const Scalar* b, Scalar* ab, Scalar scaling)
  {
    EightFft::zconvolve_accumulate((const Setup*) s, a, b, ab, scaling);
  }
  static NEVER_INLINE(void) zconvolve_scale(const SETUP_STRUCT* s, const Scalar* a, const Scalar* b,
                                            Scalar* ab, Scalar scaling)
  {
    EightFft::zconvolve_scale((const Setup*) s, a, b, ab, scaling);
  }
  static NEVER_INLINE(void) zconvolve(const SETUP_STRUCT* s, const Scalar* a, const Scalar* b,
                                      Scalar* ab)
  {
    EightFft::zconvolve((const Setup*) s, a, b, ab);
  }
};
} /* namespace */

/* the caller's work array must be aligned as Ops::aligned() asks; the one on the
   stack (transform_on_stack) is aligned to Ops::stack_align, which is less in
   some backends (SSE2 and four scalars for double, RISC-V, ...) */
extern "C" void FUNC_TRANSFORM_UNORDRD(const SETUP_STRUCT* setup, const Scalar* input,
                                       Scalar* output, Scalar* work, pffft_direction_t direction)
{
  if (eight_lanes(setup)) return EightApi::transform(setup, input, output, work, direction, 0);
  assert(!work || SimdFft::Ops::aligned(work));
  FUNC_TRANSFORM_INTERNAL(PF_CSETUP_OF(setup), input, output, (SimdFft::Vec*) work, direction, 0);
}

extern "C" void FUNC_TRANSFORM_ORDERED(const SETUP_STRUCT* setup, const Scalar* input,
                                       Scalar* output, Scalar* work, pffft_direction_t direction)
{
  if (eight_lanes(setup)) return EightApi::transform(setup, input, output, work, direction, 1);
  assert(!work || SimdFft::Ops::aligned(work));
  FUNC_TRANSFORM_INTERNAL(PF_CSETUP_OF(setup), input, output, (SimdFft::Vec*) work, direction, 1);
}

/* the other functions of the API: the code for the setups of SimdFft is inlined
   here */
extern "C" void FUNC_DESTROY(SETUP_STRUCT* s)
{
  if (!s) return;
  if (eight_lanes(s)) return EightFft::destroy_setup((EightFft::Setup*) s);
  SimdFft::destroy_setup(PF_SETUP_OF(s));
}

extern "C" void FUNC_ZREORDER(const SETUP_STRUCT* s, const Scalar* in, Scalar* out,
                              pffft_direction_t direction)
{
  if (eight_lanes(s)) return EightApi::zreorder(s, in, out, direction);
  SimdFft::zreorder(PF_CSETUP_OF(s), in, out, direction);
}

/* The three convolutions below also test has_eight. eight_lanes() alone gives the
   same result, but then GCC 14 vectorizes only half of their loops in the
   four-lane scalar code for double. On 64-bit Arm without SIMD, the code of
   zconvolve_accumulate would have 472 bytes instead of 280. */
extern "C" void FUNC_ZCONVOLVE_ACCUMULATE(const SETUP_STRUCT* s, const Scalar* a, const Scalar* b,
                                          Scalar* ab, Scalar scaling)
{
  if (SimdBackend::has_eight && eight_lanes(s))
    return EightApi::zconvolve_accumulate(s, a, b, ab, scaling);
  SimdFft::zconvolve_accumulate(PF_CSETUP_OF(s), a, b, ab, scaling);
}

extern "C" void FUNC_ZCONVOLVE_SCALE(const SETUP_STRUCT* s, const Scalar* a, const Scalar* b,
                                     Scalar* ab, Scalar scaling)
{
  if (SimdBackend::has_eight && eight_lanes(s))
    return EightApi::zconvolve_scale(s, a, b, ab, scaling);
  SimdFft::zconvolve_scale(PF_CSETUP_OF(s), a, b, ab, scaling);
}

extern "C" void FUNC_ZCONVOLVE(const SETUP_STRUCT* s, const Scalar* a, const Scalar* b, Scalar* ab)
{
  if (SimdBackend::has_eight && eight_lanes(s)) return EightApi::zconvolve(s, a, b, ab);
  /* Keep the converted pointer in a variable of its own. If the call below
     converts the pointer, GCC 14 vectorizes only half of the loop in the
     four-lane scalar code for double. The loop then has 90 instructions
     instead of 49 on PowerPC, and 47 instead of 33 on 64-bit Arm. */
  const SimdFft::Setup* setup = PF_CSETUP_OF(s);
  SimdFft::zconvolve(setup, a, b, ab);
}

/* real transforms only: -1 for the setups with eight lanes, which are complex */
extern "C" int FUNC_ZCONVERT_ZP(const SETUP_STRUCT* s, const Scalar* in, Scalar* out,
                                Scalar scaling)
{
  if (eight_lanes(s)) return -1;
  return SimdFft::zconvert_zp(PF_CSETUP_OF(s), in, out, scaling);
}

extern "C" int FUNC_ZCONVOLVE_ZP(const SETUP_STRUCT* s, const Scalar* x, const Scalar* hzp,
                                 Scalar* ab)
{
  if (eight_lanes(s)) return -1;
  return SimdFft::zconvolve_zp(PF_CSETUP_OF(s), x, hzp, ab);
}
