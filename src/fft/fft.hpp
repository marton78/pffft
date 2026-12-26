/* The class template Fft: the declarations of the transforms and of the steps around the passes.
   Its instances SimdFft and EightFft.

   Contract: The files from finalize.hpp to convolution.hpp define the functions, and api.hpp
   calls them. A function that a layout does not have is declared, but not compiled.

   Needs: the layout (pffft_layout.hpp), Setup (setup.hpp), Plan (passes.hpp), SplitPos (split.hpp).

   License: see pffft_priv_impl.hpp. */

namespace {

/*
  The transforms of one layout L (pffft_layout.hpp), and the steps around the
  passes. Each copy of the library code has one instance per layout: SimdFft
  and, with eight
  lanes, EightFft. The functions of the API (api.hpp) call them.

  The files after this one define and describe the functions. The definitions
  are outside the class, because a function defined inside is implicitly
  inline, and GCC then inlines far more of them.

  ALWAYS_INLINE and NEVER_INLINE stand in the class. At the definition only,
  they have no effect if something has used the class before, and no compiler
  warns.

  The transforms of an instance depend on its lanes. Four lanes have all of
  them. Eight lanes have the complex ones, and do not split them. One lane (the
  build without SIMD) does not split either, and has simpler steps around the
  passes. The class declares all functions for every layout: the compiler does
  not compile a member of a template that nothing uses.
*/
template <class L>
struct Fft
{
  using Ops                  = typename L::Ops;
  using Vec                  = typename L::Vec;
  using Reg                  = typename L::Reg;
  using Union                = typename L::Union;
  using Scalar               = typename L::Scalar;
  static constexpr int lanes = L::lanes;

  /* the steps before and after the passes, for ordered and unordered transforms */
  static ALWAYS_INLINE(void) cplx_finish(const Setup<L>* setup, const Vec* in, Vec* out,
                                         bool ordered);
  static ALWAYS_INLINE(void) real_finish(const Setup<L>* setup, const Vec* in, Vec* out,
                                         bool ordered);
  static ALWAYS_INLINE(void) cplx_prepare(const Setup<L>* setup, const Vec* in, Vec* out,
                                          bool ordered);
  static ALWAYS_INLINE(void) real_prepare(const Setup<L>* setup, const Vec* in, Vec* out,
                                          bool ordered);
  static ALWAYS_INLINE(void) uninterleave(int Ncvec, const Vec* in, Vec* out);
  static ALWAYS_INLINE(void) copy_vectors(int Ncvec, const Vec* in, Vec* out);

  /* the transforms */
  static ALWAYS_INLINE(void) transform_body_1(const Setup<L>* setup, const Scalar* finput,
                                              Scalar* foutput, Vec* scratch,
                                              pffft_direction_t direction, bool ordered);
  static ALWAYS_INLINE(void) transform_body_n(const Setup<L>* setup, const Scalar* finput,
                                              Scalar* foutput, Vec* scratch,
                                              pffft_direction_t direction, bool ordered);
  static ALWAYS_INLINE(void) transform_body(const Setup<L>* setup, const Scalar* finput,
                                            Scalar* foutput, Vec* scratch,
                                            pffft_direction_t direction, bool ordered);
  static NEVER_INLINE(void)  transform_on_stack(const Setup<L>* setup, const Scalar* finput,
                                                Scalar* foutput, pffft_direction_t direction,
                                                bool ordered);
  static NEVER_INLINE(int) transform_top_il(const Setup<L>* setup, const Vec* vinput, Vec* buff0,
                                            Vec* buff1, pffft_direction_t direction, bool ordered);
  static NEVER_INLINE(int) transform_long(const Setup<L>* setup, const Vec* vinput, Vec* buff0,
                                          Vec* buff1, pffft_direction_t direction, bool ordered);
  static Vec* split_cplx(const Setup<L>* setup, const Vec* in, Vec* a, Vec* b, bool forward,
                         bool ordered, bool composed);

  /* what a convolution writes */
  enum class Product {
    plain,      /* ab = a * b */
    scaled,     /* ab = a * b * scaling */
    accumulated /* ab = ab + a * b * scaling */
  };
  /* The products of two transforms. zconvolve_accumulate and zconvolve_scale take the factor by
     reference: the NEON backend reads the factor through a pointer, and GCC's stack protector
     guards a function that takes the address of a local variable. A parameter by value would become
     such a variable when the function is inlined. */
  template <Product P>
  static ALWAYS_INLINE(Scalar) multiply_real(Scalar a, Scalar b, const Scalar& ab, Scalar scaling);
  template <Product P>
  static ALWAYS_INLINE(void) multiply_pair(const Vec* a, const Vec* b, Vec* ab, Reg scaling);
  template <Product P>
  static ALWAYS_INLINE(void) multiply_spectra(const Setup<L>* s, const Scalar* a, const Scalar* b,
                                              Scalar* ab, const Scalar& scaling);
  static ALWAYS_INLINE(void) zconvolve_accumulate(const Setup<L>* s, const Scalar* a,
                                                  const Scalar* b, Scalar* ab,
                                                  const Scalar& scaling);
  static ALWAYS_INLINE(void) zconvolve_scale(const Setup<L>* s, const Scalar* a, const Scalar* b,
                                             Scalar* ab, const Scalar& scaling);
  static ALWAYS_INLINE(void) zconvolve(const Setup<L>* s, const Scalar* a, const Scalar* b,
                                       Scalar* ab);
  static ALWAYS_INLINE(int)  nyquist_index(const Setup<L>* s);
  static ALWAYS_INLINE(int)  zconvert_zp(const Setup<L>* s, const Scalar* in, Scalar* out,
                                         Scalar scaling);
  static ALWAYS_INLINE(int)  zconvolve_zp(const Setup<L>* s, const Scalar* x, const Scalar* hzp,
                                          Scalar* ab);
};
using SimdFft  = Fft<SimdLayout>;
using EightFft = Fft<EightLayout>;

/* A transform with the work array scratch, by a call of the one function that has the code of these
   transforms (transform_internal in api.hpp). For callers that must not have a copy of the code. */
ALWAYS_INLINE(void)
call_transform(const Setup<SimdLayout>* setup, const Scalar* input, Scalar* output,
               SimdFft::Vec* scratch, pffft_direction_t direction, int ordered);
} /* namespace */
