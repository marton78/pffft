/* The layout of a copy of pffft_priv_impl.h as a C++ type, for what is a
   template of it: the kernels (Cplx3 and the others in pffft_priv_impl.hpp)
   and the drivers (Fft in pffft_priv_impl.h).

   A backend is the SIMD of the copy (simd/pf_float.h, simd/pf_double.h:
   the preprocessor picked one) with its physical capabilities; a layout is
   the backend with a number of logical lanes, from which it takes its
   vector type and operations (BackendT::Ops<Lanes>; simd/pf_ops.h). Lanes
   describe the data layout of the transform, not the width of a register:
   the four-lane copies keep four lanes whether a vector is one register
   (SSE, NEON f32), two (SSE2 and NEON f64) or four scalars, and the
   eight-lane copies (pffft_eight.cpp) use another layout altogether. A
   copy has the operations of one layout so far: Ops ignores Lanes, and is
   the struct that the backend's header defines (PF_OPS).
   Kernels take the layout, and reach the backend through it; the macros of
   the operations (VADD) use the Ops in scope, so each template of the
   layout has a member Ops; there is no other.

   The vector type comes only from the member types (L::Vec), never from
   a deduced template argument: deduction drops attributes of the type,
   such as the 16-byte alignment of the AVX vectors of the dispatched
   double and the eight-lane copies (simd/pf_avx_float.h,
   simd/pf_avx_double.h), and the compilers would then load and store with
   instructions that need 32 bytes. The float vectors of NEON on 64-bit Arm
   and of WebAssembly would be aligned to 16 bytes instead of 4, and their
   accesses to the buffers would be undefined behaviour.

   Everything here depends on the copy (precision, SIMD, lanes), so it is
   in an unnamed namespace, as the copy's other types are. */

#include <type_traits>

namespace {

/* this copy's backend: its scalar, its operations, and whether its passes can
   prefetch (PF_PREFETCH, PF_ON) */
struct SimdBackend
{
  using Scalar                   = vsfscalar;
  static constexpr bool prefetch = PF_ON;
  template <int Lanes> using Ops = PF_OPS;
};

/* the struct Wide of a backend's struct (simd/pf_ops.h), or for a backend
   that has none a type for the declarations, with which nothing is built */
template <class OpsT, class = void> struct WideOf
{
  static constexpr bool built = false;
  struct Vec;
};
template <class OpsT> struct WideOf<OpsT, std::void_t<typename OpsT::Wide>> : OpsT::Wide
{
  static constexpr bool built = true;
};

/* Whether the reorder kernels load and store pairs of scalars. PairsOf looks for
   the member store_by_pairs in the backend's struct (simd/pf_avx_double.h). A
   struct with this member also has the functions for pairs. The kernels then
   always load pairs, and the member's value says whether they store pairs too. */
template <class OpsT, class = void> struct PairsOf
{
  static constexpr bool load  = false;
  static constexpr bool store = false;
};
template <class OpsT> struct PairsOf<OpsT, std::void_t<decltype(OpsT::store_by_pairs)>>
{
  static constexpr bool load  = true;
  static constexpr bool store = OpsT::store_by_pairs;
};

template <class BackendT, int Lanes>
struct Layout
{
  using Backend              = BackendT;
  using Ops                  = typename BackendT::template Ops<Lanes>;
  using Scalar               = typename BackendT::Scalar;
  using Vec                  = typename Ops::Vec;
  using Reg                  = typename Ops::Reg;
  using Union                = typename Ops::Union;
  using WideVec              = typename WideOf<Ops>::Vec;
  static constexpr int lanes = Lanes;
  /* the passes have kernels that store whole 64-byte lines (PF_LINES), of 4
     vectors of 16 bytes or 2 of 32 */
  static constexpr bool whole_lines = (Lanes == 4);
  /* they have kernels that prefetch their output (PF_ALL); not with a vector
     per cache line (PF_PREFETCH says why) */
  static constexpr bool prefetch = BackendT::prefetch && sizeof(Vec) < 64;
  /* they have kernels with two vectors per register (PF_ROWS and PF_RI*) */
  static constexpr bool wide = WideOf<Ops>::built;
  /* the reorder kernels load, and store, pairs of scalars */
  static constexpr bool load_by_pairs  = PairsOf<Ops>::load;
  static constexpr bool store_by_pairs = PairsOf<Ops>::store;
  static_assert(Ops::lanes == Lanes && sizeof(Vec) == Lanes * sizeof(Scalar),
                "the vector type does not have the layout's lanes");
};

/* the layout of this copy */
using SimdLayout = Layout<SimdBackend, PF_OPS::lanes>;

/* the scalar type of this copy, for the functions that are not templates:
   float written there compiles in the f64 copies too, and loses precision */
using Scalar = SimdLayout::Scalar;

} /* namespace */
