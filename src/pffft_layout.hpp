/* The layout of a copy of pffft_priv_impl.h as a C++ type, for the kernels
   that are templates of it (Cplx3 and the others in pffft_priv_impl.hpp).

   A backend is the SIMD of the copy (simd/pf_float.h, simd/pf_double.h:
   the preprocessor picked one) with its physical capabilities; a layout is
   the backend with a number of logical lanes, from which it takes its
   vector type and operations (BackendT::Ops<Lanes>). Lanes describe the data
   layout of the transform, not the width of a register: the four-lane
   copies keep four lanes whether a vector is one register (SSE, NEON f32),
   two (SSE2 and NEON f64) or four scalars, and the eight-lane copies
   (pffft_eight.cpp) use another layout altogether. Every backend serves
   one layout so far, so its operations are its own (Ops is the backend);
   a backend that serves two would give each its own Ops<Lanes>. Kernels
   take the layout, and reach the backend through it.

   The vector type comes only from the member types (L::Vec), never from
   a deduced template argument: deduction drops attributes of the type,
   such as the 16-byte alignment of the AVX vectors of the dispatched
   double and the eight-lane copies (simd/pf_avx_float.h,
   simd/pf_avx_double.h), and the compilers would then load and store with
   instructions that need 32 bytes.

   Everything here depends on the copy (precision, SIMD, lanes), so it is
   in an unnamed namespace, as the copy's other types are
   (simd/pf_local_types.h), and has C++ linkage inside the extern "C" of
   pffft_precision_impl.h. */

extern "C++"
{
namespace {

/* this copy's backend: its scalar and vector, and whether it prefetches
   (PF_PREFETCH, PF_ON) */
struct SimdBackend
{
  using Scalar                   = vsfscalar;
  using Vec                      = v4sf;
  static constexpr bool prefetch = PF_ON;
  template <int Lanes> using Ops = SimdBackend;
};

template <class BackendT, int Lanes>
struct Layout
{
  using Backend = BackendT;
  using Ops     = typename BackendT::template Ops<Lanes>;
  using Scalar  = typename BackendT::Scalar;
  using Vec     = typename Ops::Vec;
  /* whole 64-byte lines per store (PF_LINES, LN_ON): 4 vectors of 16
     bytes or 2 of 32 */
  static constexpr bool whole_lines = (Lanes == 4);
  static constexpr int  lanes       = Lanes;
  static_assert(sizeof(Vec) == Lanes * sizeof(Scalar),
                "the vector type does not have the layout's lanes");
};

/* the layout of this copy */
using SimdLayout = Layout<SimdBackend, SIMD_SZ>;
static_assert(SimdLayout::whole_lines == (LN_ON != 0),
              "whole-line stores built (LN_ON) but for the layout's");

/* the scalar type of this copy, for the functions that are not templates:
   float written there compiles in the f64 copies too, and loses precision */
using Scalar = SimdLayout::Scalar;

} /* namespace */
} /* extern "C++" */
