// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief The layout: a C++ type that tells the templates of the transforms which vectors they compute
with, and how many lanes these vectors have.

**What a layout is.** A backend is the code for one set of SIMD instructions, such as SSE or NEON
(`src/simd/`). The preprocessor chooses the backend of a copy of pffft from the flags of the
compiler (`simd/pf_f32.h`, `simd/pf_f64.h`). A layout is this backend together with a number of
lanes. All kernels, and the structs of the other files in `src/fft/`, such as `Setup` and
`Transform`, are templates of the layout `L`. They take from `L` the type of the vectors, the
operations, and constants that say what the layout can do. docs/glossary.md explains the terms.

The number of lanes says how a transform arranges its data. It does not say how large a register is.
In the layout with four lanes, a vector can be

    one register          float with SSE or NEON
    two registers         double with SSE2 or NEON
    four single scalars   the build without SIMD instructions

**The layouts of a copy.** A copy has one or two of them:

    MainLayout    four lanes, or one lane in some builds without SIMD instructions. It can run
                  every transform. The struct PF_OPS of the backend has its operations.
    EightLayout   eight lanes. It runs complex transforms, and real ones only if the backend has the
                  member real_transforms. It splits long complex transforms only if the backend has
                  the member split_transforms. The struct PF_OPS_EIGHT of the backend has its
                  operations. Only some flags of the compiler give a backend this struct, for
                  example those for AVX2.

**The operations.** The code of the transforms computes with macros such as `VADD`
(`simd/pf_ops.h`). These macros use the name `Ops` of the place where they stand. So each template
that uses them has a line `using Ops = Ops_t<L>;`.

**The type of a vector is always named, never deduced.** A function that takes a pointer to vectors
must have the layout as its template argument:

    template <class L> void f(Vec_t<L>* p);     right
    template <class V> void f(V* p);            wrong: V is deduced from the argument

When the compiler deduces a type, it drops the attributes of the type. One of them is the alignment.
Two examples:
- A vector of AVX has 32 bytes, but some backends declare it with an alignment of 16 bytes, because
  the arrays of the caller need not have more (`simd/pf_avx_f32.h`, `simd/pf_avx_f64.h`). Without
  the attribute, the compilers use instructions that fail at an address that is not a multiple of
  32.
- The vectors of float with NEON on 64-bit Arm and with WebAssembly are declared with an alignment
  of 4 bytes. Without the attribute it is 16, and the access to an array of the caller is undefined
  behaviour.

Everything in this file depends on the precision and the SIMD instructions of the copy. So it is in
an unnamed namespace, like the other types of the copy. Otherwise the linker would mix up the copies
of a library.
*/

#ifndef PFFFT_FFT_LAYOUT_HPP
#define PFFFT_FFT_LAYOUT_HPP

#include "../pffft_config.h"
#include "../simd/pf_backend.h"
#include "chosen_kernels.hpp"
#include "named_lengths.hpp"
#include "pffft_types.h"

#include <type_traits>

namespace {

static_assert(PF_OPS::lanes == SIMD_SZ, "SIMD_SZ is not the number of lanes");
#ifdef PF_OPS_EIGHT
static_assert(PF_OPS_ARITHMETIC == PF_ARITHMETIC_CALLS ||
                  PF_OPS_ARITHMETIC == PF_ARITHMETIC_OPERATORS,
              "the macros of simd/pf_ops.h do not suit the struct with eight lanes");
#endif

/// The backend of this copy.
struct SimdBackend
{
  /// The type of a number: float or double.
  using Scalar = PF_OPS::Scalar;
#ifdef PF_OPS_EIGHT
  /// Whether the backend has operations for eight lanes too.
  static constexpr bool has_eight = true;

  /// The struct with the operations for vectors of `Lanes` lanes.
  template <int Lanes> using Ops = std::conditional_t<Lanes == 8, PF_OPS_EIGHT, PF_OPS>;
#else
  static constexpr bool has_eight = false;
  template <int Lanes> using Ops  = PF_OPS;
#endif
};

// Some backends have members that others lack. The templates from here to `Layout` ask a struct of
// a backend for such a member. Each of them has two versions. The compiler takes the second one if
// the expression in its `std::void_t<...>` is valid, that is, if the struct has the member.
// Otherwise it takes the first one, which has the answer for a backend without the member.

/// The operations on wide registers: the struct `Wide` of a backend (`simd/pf_ops.h`).
///
/// This version is for a backend that has no such struct. It has only the name of a type `Vec`, so
/// that functions can be declared that take pointers to wide vectors. No code calls these
/// functions.
///
/// @tparam OpsT  the struct of the backend with the operations
template <class OpsT, class = void> struct WideOf
{
  /// Whether the backend has wide registers.
  static constexpr bool built = false;
  struct Vec;
};

/// The version for a backend that has the struct `Wide`.
template <class OpsT> struct WideOf<OpsT, std::void_t<typename OpsT::Wide>> : OpsT::Wide
{
  static constexpr bool built = true;
};

/// Whether a backend has the function `prefetch()`.
/// @tparam OpsT  the struct of the backend with the operations
template <class OpsT, class = void> struct HasPrefetch : std::false_type
{};

template <class OpsT>
struct HasPrefetch<OpsT, std::void_t<decltype(&OpsT::prefetch)>> : std::true_type
{};

/// Whether a backend has the member `interleaved_access`, and so the functions
/// `store_interleaved()` and `load_interleaved()`.
/// @tparam OpsT  the struct of the backend with the operations
template <class OpsT, class = void> struct HasInterleavedAccess : std::false_type
{};

template <class OpsT>
struct HasInterleavedAccess<OpsT, std::void_t<decltype(OpsT::interleaved_access)>> : std::true_type
{};

/// Whether a backend has the member `real_transforms`. Then its struct with eight lanes can also
/// run the real transforms (`steps/steps_real8.hpp`).
/// @tparam OpsT  the struct of the backend with the operations
template <class OpsT, class = void> struct HasRealTransforms : std::false_type
{};

template <class OpsT>
struct HasRealTransforms<OpsT, std::void_t<decltype(OpsT::real_transforms)>> : std::true_type
{};

/// Whether a backend has the member `split_transforms`. Then its struct with eight lanes can also
/// split long transforms (`split.hpp`).
/// @tparam OpsT  the struct of the backend with the operations
template <class OpsT, class = void> struct HasSplitTransforms : std::false_type
{};

template <class OpsT>
struct HasSplitTransforms<OpsT, std::void_t<decltype(OpsT::split_transforms)>> : std::true_type
{};

/// How small functions take and return a vector. In most backends, both types are `Reg`. A backend
/// with the members `Arg` and `Result` has other types (`simd/pf_scalar_impl.h`).
/// @tparam OpsT  the struct of the backend with the operations
template <class OpsT, class = void> struct PassedVectors
{
  using Arg    = typename OpsT::Reg;  ///< A parameter.
  using Result = Arg;                 ///< What a function returns.
};

/// The version for a backend with these members: it inherits them.
template <class OpsT>
struct PassedVectors<OpsT, std::void_t<typename OpsT::Arg, typename OpsT::Result>> : OpsT
{};

/// The member `pair_access` of a backend: whether some steps load and store pairs of scalars
/// instead of whole vectors (`simd/pf_ops_settings.h`). Without the member, they use whole vectors.
template <class OpsT, class = void> constexpr PairAccess pair_access_of = PairAccess::none;
/// The version for a backend that has the member.
template <class OpsT>
constexpr PairAccess pair_access_of<OpsT, std::void_t<decltype(OpsT::pair_access)>> =
    OpsT::pair_access;

/// The member `whole_lines` of a backend: false if its passes must not store whole lines
/// (`simd/pf_ops.h`). Without the member, they can.
template <class OpsT, class = void> constexpr bool whole_lines_of = true;
/// The version for a backend that has the member.
template <class OpsT>
constexpr bool whole_lines_of<OpsT, std::void_t<decltype(OpsT::whole_lines)>> = OpsT::whole_lines;

/// The member `zreorder_by_scalars` of a backend: true if `zreorder()` moves single scalars
/// (`simd/pf_ops.h`). Without the member, it moves vectors.
template <class OpsT, class = void> constexpr bool zreorder_by_scalars_of = false;
/// The version for a backend that has the member.
template <class OpsT>
constexpr bool zreorder_by_scalars_of<OpsT, std::void_t<decltype(OpsT::zreorder_by_scalars)>> =
    OpsT::zreorder_by_scalars;

/// The member `split_radix8` of a backend: true if split complex transforms can begin with passes
/// of radix 8 (`simd/pf_ops.h`). Without the member, they cannot.
template <class OpsT, class = void> constexpr bool split_radix8_of = false;
/// The version for a backend that has the member.
template <class OpsT>
constexpr bool split_radix8_of<OpsT, std::void_t<decltype(OpsT::split_radix8)>> =
    OpsT::split_radix8;

/// A layout: the types, the operations and the abilities of a backend with a certain number of
/// lanes. The code of the transforms gets this struct as its template parameter `L`.
/// @tparam BackendT  the backend: `SimdBackend`
/// @tparam Lanes     the number of lanes: 1, 4 or 8
template <class BackendT, int Lanes>
struct Layout
{
  /// The backend.
  using Backend = BackendT;
  /// The struct with the operations, such as `add()`.
  using Ops = typename BackendT::template Ops<Lanes>;
  /// float or double.
  using Scalar = typename BackendT::Scalar;
  /// A vector in memory. All pointers into arrays are pointers to `Vec`.
  using Vec = typename Ops::Vec;
  /// A vector in a local variable. In some backends, its alignment is larger than that of `Vec`.
  using Reg = typename Ops::Reg;
  /// A vector as the parameter of a small function.
  using Arg = typename PassedVectors<Ops>::Arg;
  /// A vector as the result of a small function.
  using Result = typename PassedVectors<Ops>::Result;
  /// A vector whose lanes can be read and written one by one.
  using Union = typename Ops::Union;
  /// The operations on wide registers. It has operations only if `has_wide` is true.
  using Wide = WideOf<Ops>;
  /// A wide register, which holds two vectors. An incomplete type if `has_wide` is false.
  using WideVec = typename Wide::Vec;

  /// The number of scalars in a vector.
  static constexpr int lanes = Lanes;

  /// Whether the layout with eight lanes of this copy can run real transforms.
  static constexpr bool eight_real = HasRealTransforms<typename BackendT::template Ops<8>>::value;

  /// What the lengths of this library need from the layout (`named_lengths.hpp`).
  static constexpr NamedNeeds needs = named_needs<Scalar>(Lanes, BackendT::has_eight, eight_real);

  /// Says whether the layout can get a transform, as `layout_can_get()` describes it.
  /// @param N     the length
  /// @param real  true for a real transform
  /// @returns true if it can
  static constexpr bool can_get(int N, bool real)
  {
    return layout_can_get(Lanes, BackendT::has_eight, eight_real, N, real);
  }

  /// The number of vectors in a block of the steps before and after the passes. A block has lanes *
  /// lanes complex numbers: `lanes` vectors of real parts and as many of imaginary parts.
  static constexpr int block_vecs = 2 * Lanes;

  /// The number of vectors with twiddles that belong to such a block: a vector of cosines and a
  /// vector of sines for each lane but the first.
  static constexpr int block_twiddles = 2 * (Lanes - 1);

  /// Whether the passes have kernels that store whole lines of 64 bytes (`PASS_WHOLE_LINES`). A
  /// line is 4 vectors of 16 bytes or 2 vectors of 32 bytes. With eight lanes, only a backend that
  /// also has the real transforms has such kernels. `long_transform_code` is false in some builds
  /// (`pffft_config.h`), and `whole_lines_chosen` in some copies (`chosen_kernels.hpp`).
  static constexpr bool whole_lines = long_transform_code && whole_lines_chosen &&
                                      (Lanes == 4 || HasRealTransforms<Ops>::value) &&
                                      whole_lines_of<Ops>;

  /// Whether the passes have kernels that prefetch their output (`PASS_PREFETCH`).
  /// `prefetch_output_code` is false in some builds (`pffft_config.h`).
  static constexpr bool prefetch = prefetch_output_code && HasPrefetch<Ops>::value;

  /// Whether the passes have kernels with wide registers (`PASS_RE_IM_*`).
  static constexpr bool has_wide = Wide::built;

  /// Whether the layout has four lanes in a copy that also has eight. Then it can lack kernels that
  /// only the transforms with eight lanes could use (`chosen_kernels.hpp`). Always false with
  /// `all_kernels`.
  static constexpr bool beside_eight = !all_kernels && Lanes == 4 && BackendT::has_eight;

  /// Whether the backend has instructions that load or store interleaved complex numbers. The
  /// macros `INTERLEAVE2_AT` and `UNINTERLEAVE2_AT` then use them.
  static constexpr bool interleaved_access = HasInterleavedAccess<Ops>::value;

  /// Whether `zreorder()` moves single scalars, and not vectors.
  static constexpr bool zreorder_by_scalars = zreorder_by_scalars_of<Ops>;

  /// Whether the steps that read a spectrum in the canonical order load pairs of scalars
  /// (`steps/pair_access.hpp`).
  static constexpr bool load_by_pairs = pair_access_of<Ops> != PairAccess::none;

  /// Whether the steps that write a spectrum in the canonical order store pairs of scalars.
  static constexpr bool store_by_pairs = pair_access_of<Ops> == PairAccess::loads_and_stores;

  /**
  Whether the layout has the real transforms.

  A function with a branch for real transforms tests `has_real` twice:

      if (L::has_real && transform == PFFFT_REAL) {
        if constexpr (L::has_real) { ... }
      } else { ... }

  In a layout without real transforms, the first test makes the condition a constant, so the program
  does not test `transform`. The second one removes the code in the branch, which would not compile.
  */
  static constexpr bool has_real = (Lanes != 8 || HasRealTransforms<Ops>::value) && needs.real;

  /// Whether the layout has the complex transforms. Only a library for named lengths can lack them.
  static constexpr bool has_complex = needs.complex;

  /// The type of a variable that says whether a transform is real or complex. If the named lengths
  /// need only one kind, the variable is a constant for the compiler.
  using TransformKind = std::conditional_t<needs.real && needs.complex, pffft_transform_t,
                                           OnlyKind<needs.real ? PFFFT_REAL : PFFFT_COMPLEX>>;

  /// Whether the layout can split long transforms (`split.hpp`). With eight lanes, only complex
  /// ones are split. `long_transform_code` is false in some builds (`pffft_config.h`).
  static constexpr bool has_split =
      long_transform_code && ((Lanes == 4 && (needs.split_real || needs.split_complex)) ||
                              (HasSplitTransforms<Ops>::value && needs.split_complex));

  /// Whether split complex transforms can begin with passes of radix 8 (`Split::split_factors()`).
  static constexpr bool has_split_radix8 = has_split && split_radix8_of<Ops>;

  /// Whether the layout can split long real transforms.
  static constexpr bool has_split_real = has_split && Lanes == 4 && needs.split_real;

  static_assert(Ops::lanes == Lanes && sizeof(Vec) == Lanes * sizeof(Scalar),
                "the vector type does not have the layout's lanes");
  static_assert(Ops::buffer_align % alignof(Vec) == 0 && Ops::buffer_align % alignof(Union) == 0,
                "a valid buffer can be aligned less than the vectors in it");
};

// ---- The types of a layout by a short name: Vec_t<L> means typename L::Vec ----

/// The struct with the operations.
template <class L> using Ops_t = typename L::Ops;
/// A vector in memory.
template <class L> using Vec_t = typename L::Vec;
/// A vector and its single lanes.
template <class L> using Union_t = typename L::Union;
/// A vector in a local variable.
template <class L> using Reg_t = typename L::Reg;
/// A vector as the parameter of a small function.
template <class L> using Arg_t = typename L::Arg;
/// A vector as the result of a small function.
template <class L> using Result_t = typename L::Result;
/// float or double.
template <class L> using Scalar_t = typename L::Scalar;
/// The operations on wide registers.
template <class L> using Wide_t = typename L::Wide;
/// A wide register.
template <class L> using WideVec_t = typename L::WideVec;

// ---- The layouts of this copy ----

/// The number of lanes of the layout that can run every transform: 4, or 1 in some builds without
/// SIMD instructions.
constexpr int main_lanes = PF_OPS::lanes;

/// The largest number of lanes in this copy: 8 if the backend has eight lanes, else `main_lanes`.
constexpr int most_lanes = SimdBackend::has_eight ? 8 : main_lanes;

/// The layout of this copy with `Lanes` lanes, which must be `main_lanes` or `most_lanes`.
template <int Lanes> using SimdLayout = Layout<SimdBackend, Lanes>;

/// The layout that can run every transform.
using MainLayout = SimdLayout<main_lanes>;

/// The layout with eight lanes. In a copy without eight lanes, this is another name for
/// `MainLayout`. So the compiler checks the code for eight lanes in every copy, also in functions
/// that are not templates.
using EightLayout = SimdLayout<most_lanes>;

/// The type of the numbers in this copy, for functions that are not templates. If such a function
/// says `float` instead, it compiles for double too, but loses precision there.
using Scalar = SimdBackend::Scalar;

/*
---- Arrays of scalars as arrays of vectors, and back ----

A program gives pffft arrays of float or double. The kernels read and write the same memory as
vectors. The casts below are all that this needs. They are correct for two reasons:
- In C++, a compiler may assume that pointers to different types do not point to the same memory.
  The vector types of the compilers are an exception: they may point to an array of their element
  type. The backends whose vectors are structs declare these structs as such an exception too
  (`simd/pf_may_alias.h`).
- The caller promises that the arrays are aligned to `Ops::buffer_align` bytes, which is enough for
  the vectors.
*/

/// Gives access to vectors as single scalars.
/// @param p  an array of vectors
/// @returns the same array as scalars
ALWAYS_INLINE(Scalar*) as_scalars(void* p) { return static_cast<Scalar*>(p); }

/// `as_scalars()` for an array that is only read.
/// @param p  an array of vectors
/// @returns the same array as scalars
ALWAYS_INLINE(const Scalar*) as_scalars(const void* p) { return static_cast<const Scalar*>(p); }

/// Gives access to scalars as vectors.
/// @tparam L  the layout. The caller must name it, because `Vec_t<L>` must not be deduced (see the
///            top of this file).
/// @param p   an array of scalars, aligned to `Ops::buffer_align` bytes
/// @returns the same array as vectors
template <class L> ALWAYS_INLINE(Vec_t<L>*) as_vectors(Scalar_t<L>* p)
{
  return reinterpret_cast<Vec_t<L>*>(p);
}

/// `as_vectors()` for an array that is only read.
/// @tparam L  the layout. The caller must name it.
/// @param p   an array of scalars, aligned to `Ops::buffer_align` bytes
/// @returns the same array as vectors
template <class L> ALWAYS_INLINE(const Vec_t<L>*) as_vectors(const Scalar_t<L>* p)
{
  return reinterpret_cast<const Vec_t<L>*>(p);
}

}  // namespace

#endif  // PFFFT_FFT_LAYOUT_HPP
