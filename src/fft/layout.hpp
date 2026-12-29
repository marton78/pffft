// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

// The layout of a copy of pffft_priv_impl.hpp as a C++ type, for what is a
// template of it: the kernels (CplxPass and RealPass in fft/) and the structs
// of the other files in fft/ (Setup, Passes, Transform and more).
//
// A backend is the SIMD of the copy (simd/pf_f32.h, simd/pf_f64.h:
// the preprocessor picked one) with its physical capabilities; a layout is
// the backend with a number of logical lanes, from which it takes its
// vector type and operations (BackendT::Ops<Lanes>; simd/pf_ops.h). Lanes
// describe the data layout of the transform, not the width of a register:
// the layout of four lanes keeps them whether a vector is one register
// (SSE, NEON f32), two (SSE2 and NEON f64) or four scalars.
// A copy has one or two layouts:
//   - MainLayout, of the struct PF_OPS, with four lanes, or with one in a
//     build without SIMD: it takes every transform;
//   - EightLayout, of the struct PF_OPS_EIGHT, where the compiler's flags
//     target a backend with eight lanes: it takes complex transforms, and
//     real ones if the backend has real_transforms.
// Kernels take the layout, and reach the backend through it. The macros of
// the operations (VADD) use the Ops in scope, so each template of the
// layout that uses them has a member Ops (simd/pf_ops.h).
//
// The vector type comes only from the member types (L::Vec), never from
// a deduced template argument: deduction drops attributes of the type,
// such as the 16-byte alignment of the AVX vectors of the dispatched
// double and of the eight-lane structs (simd/pf_avx_f32.h,
// simd/pf_avx_f64.h), and the compilers would then load and store with
// instructions that need 32 bytes. The float vectors of NEON on 64-bit Arm
// and of WebAssembly would be aligned to 16 bytes instead of 4, and their
// accesses to the buffers would be undefined behaviour.
//
// Everything here depends on the copy (precision, SIMD), so it is in an unnamed namespace, as the
// copy's other types are.

#ifndef PFFFT_FFT_LAYOUT_HPP
#define PFFFT_FFT_LAYOUT_HPP

#include "../pffft_config.h"
#include "../simd/pf_backend.h"

#include <type_traits>

namespace {

static_assert(PF_OPS::lanes == SIMD_SZ, "SIMD_SZ is not the number of lanes");
#ifdef PF_OPS_EIGHT
static_assert(PF_OPS_ARITHMETIC == PF_ARITHMETIC_CALLS ||
                  PF_OPS_ARITHMETIC == PF_ARITHMETIC_OPERATORS,
              "the macros of simd/pf_ops.h do not suit the struct with eight lanes");
#endif

// this copy's backend: its scalar, its operations per number of lanes, and
// whether it has eight lanes too
struct SimdBackend
{
  using Scalar = PF_OPS::Scalar;
#ifdef PF_OPS_EIGHT
  static constexpr bool has_eight = true;
  template <int Lanes> using Ops  = std::conditional_t<Lanes == 8, PF_OPS_EIGHT, PF_OPS>;
#else
  static constexpr bool has_eight = false;
  template <int Lanes> using Ops  = PF_OPS;
#endif
};

// the struct Wide of a backend's struct (simd/pf_ops.h), or for a backend
// that has none a type for the declarations, with which nothing is built
template <class OpsT, class = void> struct WideOf
{
  static constexpr bool built = false;
  struct Vec;
};

template <class OpsT> struct WideOf<OpsT, std::void_t<typename OpsT::Wide>> : OpsT::Wide
{
  static constexpr bool built = true;
};

// whether a backend's struct has the function prefetch
template <class OpsT, class = void> struct HasPrefetch : std::false_type
{};

template <class OpsT>
struct HasPrefetch<OpsT, std::void_t<decltype(&OpsT::prefetch)>> : std::true_type
{};

// whether a backend's struct has the member interleaved_access, and so the functions
// store_interleaved and load_interleaved
template <class OpsT, class = void> struct HasInterleavedAccess : std::false_type
{};

template <class OpsT>
struct HasInterleavedAccess<OpsT, std::void_t<decltype(OpsT::interleaved_access)>> : std::true_type
{};

// whether a backend's struct has the member real_transforms: then its eight lanes also run the real
// transforms (steps_real8.hpp)
template <class OpsT, class = void> struct HasRealTransforms : std::false_type
{};

template <class OpsT>
struct HasRealTransforms<OpsT, std::void_t<decltype(OpsT::real_transforms)>> : std::true_type
{};

// the member pair_access of a backend's struct (simd/pf_ops_settings.h)
template <class OpsT, class = void> constexpr PairAccess pair_access_of = PairAccess::none;
template <class OpsT>
constexpr PairAccess pair_access_of<OpsT, std::void_t<decltype(OpsT::pair_access)>> =
    OpsT::pair_access;

// the member whole_lines of a backend's struct (simd/pf_ops_settings.h)
template <class OpsT, class = void> constexpr bool whole_lines_of = true;
template <class OpsT>
constexpr bool whole_lines_of<OpsT, std::void_t<decltype(OpsT::whole_lines)>> = OpsT::whole_lines;

// the member zreorder_by_scalars of a backend's struct (simd/pf_ops_settings.h)
template <class OpsT, class = void> constexpr bool zreorder_by_scalars_of = false;
template <class OpsT>
constexpr bool zreorder_by_scalars_of<OpsT, std::void_t<decltype(OpsT::zreorder_by_scalars)>> =
    OpsT::zreorder_by_scalars;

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
  // The steps before and after the passes work on blocks of lanes x lanes complex numbers. A block
  // has block_vecs vectors, and block_twiddles vectors of twiddles.
  static constexpr int block_vecs     = 2 * Lanes;
  static constexpr int block_twiddles = 2 * (Lanes - 1);
  // the passes have kernels that store whole 64-byte lines (PASS_WHOLE_LINES), of 4
  // vectors of 16 bytes or 2 of 32
  static constexpr bool whole_lines =
      (Lanes == 4 || HasRealTransforms<Ops>::value) && whole_lines_of<Ops>;
  // they have kernels that prefetch their output (PASS_PREFETCH; pffft_config.h says
  // where they do not)
  static constexpr bool prefetch = prefetch_output_code && HasPrefetch<Ops>::value;
  // they have kernels with two vectors per register (PASS_TWO_ROWS and PASS_RE_IM_*)
  static constexpr bool has_wide = Wide::built;
  // INTERLEAVE2_AT and UNINTERLEAVE2_AT use functions of the backend
  static constexpr bool interleaved_access = HasInterleavedAccess<Ops>::value;
  // zreorder moves single scalars, not vectors
  static constexpr bool zreorder_by_scalars = zreorder_by_scalars_of<Ops>;
  // the reorder kernels load, and store, pairs of scalars
  static constexpr bool load_by_pairs  = pair_access_of<Ops> != PairAccess::none;
  static constexpr bool store_by_pairs = pair_access_of<Ops> == PairAccess::loads_and_stores;
  // Every layout has the complex transforms that are not split. These two say what else it has.
  // A function with a branch for real transforms tests has_real twice:
  //   if (L::has_real && transform == PFFFT_REAL) { if constexpr (L::has_real) ... } else ...
  // Without real transforms, the first has_real removes the test, the second one the code.
  static constexpr bool has_real  = Lanes != 8 || HasRealTransforms<Ops>::value;
  static constexpr bool has_split = Lanes == 4;
  static_assert(Ops::lanes == Lanes && sizeof(Vec) == Lanes * sizeof(Scalar),
                "the vector type does not have the layout's lanes");
  static_assert(Ops::buffer_align % alignof(Vec) == 0 && Ops::buffer_align % alignof(Union) == 0,
                "a valid buffer can be aligned less than the vectors in it");
};

// The types of a layout L by a short name: Vec_t<L> is typename L::Vec.
template <class L> using Ops_t     = typename L::Ops;
template <class L> using Vec_t     = typename L::Vec;
template <class L> using Union_t   = typename L::Union;
template <class L> using Reg_t     = typename L::Reg;
template <class L> using Scalar_t  = typename L::Scalar;
template <class L> using Wide_t    = typename L::Wide;
template <class L> using WideVec_t = typename L::WideVec;

// The lanes of the layout that takes every transform: four, or one in a build without SIMD
constexpr int main_lanes = PF_OPS::lanes;
// The most lanes of a layout of this copy: eight if the backend has them, else main_lanes.
constexpr int most_lanes = SimdBackend::has_eight ? 8 : main_lanes;

// The layouts of this copy: MainLayout takes every transform, EightLayout has eight lanes. In a
// copy without eight lanes, EightLayout is MainLayout. So the compiler checks the code for eight
// lanes in every copy, also in the functions that are not templates.
template <int Lanes> using SimdLayout = Layout<SimdBackend, Lanes>;
using MainLayout                      = SimdLayout<main_lanes>;
using EightLayout                     = SimdLayout<most_lanes>;

// the scalar type of this copy, for the functions that are not templates:
// float written there compiles in the f64 copies too, and loses precision
using Scalar = SimdBackend::Scalar;

// The buffers and the work arrays of a transform are memory of scalars, which the kernels also
// read and write as vectors. These two casts are all that this takes. They are allowed: the vector
// types of the compilers alias their element type, and the backends whose vectors are structs
// declare them may_alias (simd/pf_may_alias.h). The alignment is the promise of the caller: the
// buffers have the alignment that the vectors need (Ops::buffer_align).

// memory of vectors seen as scalars
ALWAYS_INLINE(Scalar*) as_scalars(void* p) { return static_cast<Scalar*>(p); }

ALWAYS_INLINE(const Scalar*) as_scalars(const void* p) { return static_cast<const Scalar*>(p); }

// memory of scalars seen as the vectors of the layout L. (The layout is named, and the vector type
// is not deduced: deduction would drop its alignment.)
template <class L> ALWAYS_INLINE(Vec_t<L>*) as_vectors(Scalar_t<L>* p)
{
  return reinterpret_cast<Vec_t<L>*>(p);
}

template <class L> ALWAYS_INLINE(const Vec_t<L>*) as_vectors(const Scalar_t<L>* p)
{
  return reinterpret_cast<const Vec_t<L>*>(p);
}

}  // namespace

#endif  // PFFFT_FFT_LAYOUT_HPP
