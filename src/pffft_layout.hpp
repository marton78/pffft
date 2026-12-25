/* The layout of a copy of pffft_priv_impl.hpp as a C++ type, for what is a
   template of it: the kernels (Cplx3 and the others in fft/) and the drivers
   (Fft in fft/fft.hpp).

   A backend is the SIMD of the copy (simd/pf_float.h, simd/pf_double.h:
   the preprocessor picked one) with its physical capabilities; a layout is
   the backend with a number of logical lanes, from which it takes its
   vector type and operations (BackendT::Ops<Lanes>; simd/pf_ops.h). Lanes
   describe the data layout of the transform, not the width of a register:
   the layout of four lanes keeps them whether a vector is one register
   (SSE, NEON f32), two (SSE2 and NEON f64) or four scalars.
   A copy has one or two layouts:
     - SimdLayout, of the struct PF_OPS, with four lanes, or with one in a
       build without SIMD: it takes every transform;
     - EightLayout, of the struct PF_OPS_EIGHT, where the compiler's flags
       target a backend with eight lanes: it takes complex transforms.
   Kernels take the layout, and reach the backend through it; the macros of
   the operations (VADD) use the Ops in scope, so each template of the
   layout has a member Ops; there is no other.

   The vector type comes only from the member types (L::Vec), never from
   a deduced template argument: deduction drops attributes of the type,
   such as the 16-byte alignment of the AVX vectors of the dispatched
   double and of the eight-lane structs (simd/pf_avx_float.h,
   simd/pf_avx_double.h), and the compilers would then load and store with
   instructions that need 32 bytes. The float vectors of NEON on 64-bit Arm
   and of WebAssembly would be aligned to 16 bytes instead of 4, and their
   accesses to the buffers would be undefined behaviour.

   Everything here depends on the copy (precision, SIMD), so it is in an unnamed namespace, as the
   copy's other types are. */

#include <type_traits>

namespace {

/* this copy's backend: its scalar, its operations per number of lanes, and
   whether it has eight lanes too */
struct SimdBackend
{
  using Scalar = vsfscalar;
#ifdef PF_OPS_EIGHT
  static constexpr bool has_eight = true;
  template <int Lanes> using Ops  = std::conditional_t<Lanes == 8, PF_OPS_EIGHT, PF_OPS>;
#else
  static constexpr bool has_eight = false;
  template <int Lanes> using Ops  = PF_OPS;
#endif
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

/* whether a backend's struct has the function prefetch */
template <class OpsT, class = void> struct HasPrefetch : std::false_type
{};
template <class OpsT>
struct HasPrefetch<OpsT, std::void_t<decltype(&OpsT::prefetch)>> : std::true_type
{};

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
  using Wide                 = WideOf<Ops>;
  using WideVec              = typename Wide::Vec;
  static constexpr int lanes = Lanes;
  /* the passes have kernels that store whole 64-byte lines (PF_LINES), of 4
     vectors of 16 bytes or 2 of 32 */
  static constexpr bool whole_lines = (Lanes == 4);
  /* they have kernels that prefetch their output (PF_ALL; pass_policy.hpp says
     where they do not) */
  static constexpr bool prefetch = prefetch_code && !zen_target && HasPrefetch<Ops>::value;
  /* they have kernels with two vectors per register (PF_ROWS and PF_RI*) */
  static constexpr bool wide = Wide::built;
  /* the reorder kernels load, and store, pairs of scalars */
  static constexpr bool load_by_pairs  = PairsOf<Ops>::load;
  static constexpr bool store_by_pairs = PairsOf<Ops>::store;
  static_assert(Ops::lanes == Lanes && sizeof(Vec) == Lanes * sizeof(Scalar),
                "the vector type does not have the layout's lanes");
  static_assert(Ops::buffer_align % alignof(Vec) == 0 && Ops::buffer_align % alignof(Union) == 0,
                "a valid buffer can be aligned less than the vectors in it");
};

/* the layout of this copy with four lanes, or with one */
using SimdLayout = Layout<SimdBackend, PF_OPS::lanes>;

/* The layout with eight lanes. A copy without eight lanes has the name too, for
   SimdLayout: functions that are not templates name the layout in the branches
   of `if constexpr (SimdBackend::has_eight)`, which the compiler checks in every
   copy. */
using EightLayout = Layout<SimdBackend, SimdBackend::has_eight ? 8 : PF_OPS::lanes>;

/* the scalar type of this copy, for the functions that are not templates:
   float written there compiles in the f64 copies too, and loses precision */
using Scalar = SimdLayout::Scalar;

} /* namespace */
