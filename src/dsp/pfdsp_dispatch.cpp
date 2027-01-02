// Copyright (c) 2026 Marton Danoczy
// SPDX-License-Identifier: NCL

/**
@file
@brief The choice among the SIMD variants of pfdsp, and the functions of `pfdsp.h`.

A build with PFDSP_DISPATCH has the variants "x86-64" and "x86-64-v3" (32-bit Arm: "scalar" and
"NEON"). This file detects the CPU and chooses the best variant that the CPU runs
(`pfdsp_dispatch.h`). Any other build has one variant: the functions as it compiled them, named for
the instruction set that the build targets.
*/

#include "pfdsp.h"
#include "pfdsp_dispatch.h"

#include <cstddef>

#ifdef PFDSP_DISPATCH

#define PF_CPU_FEATURES_ARM_DETECT  // 32-bit Arm: getauxval()
#include "../cpu_features/pf_cpu_features.h"

namespace {
/// A variant that is built in.
struct candidate {
  pfdsp_variant variant;  ///< its name and tables
  unsigned required;  ///< the CPU features that it needs (pf_cpu_features.h), from its line in
                      ///< src/variants/
  const pfdsp_flags *flags;  ///< the features that its compiler flags enable
};
}

/// The features that the compiler flags of this file enable, which are those of the baseline.
static const pfdsp_flags baseline_flags = {PF_CPU_COMPILED, PF_CPU_COMPILED_OTHER};

/// The variants that are built in, the baseline first. Each needs the features of those before it.
/// The array is constant, so no code runs at load time to initialise it.
static const candidate candidates[] = {
    {{PFDSP_BASELINE_NAME, PFDSP_BASELINE_MIXER, PFDSP_BASELINE_CARRIER}, 0, &baseline_flags},
#  ifdef PFDSP_VARIANT_X86V3
    {{"x86-64-v3", &pfdsp_x86_64_v3_mixer_table, &pfdsp_x86_64_v3_carrier_table},
     PFDSP_REQUIRES_X86V3, &pfdsp_x86_64_v3_flags},
#  endif

#  ifdef PFDSP_VARIANT_ARMV7NEON
    {{"NEON", &pfdsp_neon_mixer_table, &pfdsp_neon_carrier_table}, PFDSP_REQUIRES_ARMV7NEON, &pfdsp_neon_flags},
#  endif
};
#define PFDSP_VARIANT_COUNT int(sizeof(candidates) / sizeof(candidates[0]))

/// Says whether a CPU with the given features runs a variant. The CPU needs the features that the
/// variant needs. The flags of the variant also must not enable a feature beyond those and beyond
/// the flags of the baseline. So a variant whose flags enable more than its requirements runs only
/// where the flags of the baseline enable the extra features too, as in pffft.
///
/// @param c         the variant
/// @param features  the features of the CPU (PF_X86_* or PF_ARM_* bits)
/// @returns 1 if the CPU runs the variant, else 0
static int pfdsp_runs(const candidate *c, unsigned features) {
  return !(c->required & ~features) &&
         !(c->flags->compiled & ~(c->required | baseline_flags.compiled)) &&
         !(c->flags->compiled_other & ~baseline_flags.compiled_other);
}

/// Detects the features of the CPU and finds the best variant that it runs.
///
/// @returns the number of the variant: 1, 2, ...
static int pfdsp_detect(void) {
  unsigned features = 0;
  int k = PFDSP_VARIANT_COUNT;
#  if defined(PF_CPU_DETECTS)
  features = pf_cpu_features();
#  endif
  while (k > 1 && !pfdsp_runs(&candidates[k - 1], features)) k--;
  return k;
}

#  if defined(__GNUC__) || defined(__clang__)
static int pfdsp_best_k;  // the number of the best variant; 0: not found yet

/// Finds the number of the best variant, once per process where the atomic builtins allow it. The
/// number is all that the threads share. A thread that finds it first stores it, and a thread that
/// finds it at the same time stores the same number. The library links no C++ runtime, so there is
/// no function-local static and no std::atomic here.
///
/// @returns the number of the variant: 1, 2, ...
static int pfdsp_best(void) {
  int k = __atomic_load_n(&pfdsp_best_k, __ATOMIC_ACQUIRE);
  if (!k) {
    k = pfdsp_detect();
    __atomic_store_n(&pfdsp_best_k, k, __ATOMIC_RELEASE);
  }
  return k;
}
#  else
static int pfdsp_best(void) { return pfdsp_detect(); }
#  endif

/// Finds the variant that the public functions call (`pfdsp_dispatch.h`).
///
/// @returns the variant
const struct pfdsp_variant *pfdsp_dispatch_variant(void) { return &candidates[pfdsp_best() - 1].variant; }

/// Finds the variant with the number `k` (`pfdsp_dispatch.h`). A CPU that runs a variant also runs
/// those before it, so the variants up to the best one are all that the CPU runs.
///
/// @param k  1, 2, ...
/// @returns the variant, or NULL if `k` is out of range or if this CPU cannot run the variant
const struct pfdsp_variant *pfdsp_variant_table(int k) {
  return k >= 1 && k <= pfdsp_best() ? &candidates[k - 1].variant : NULL;
}

/// Gives the name of the variant with the number `k` (`pfdsp.h`).
///
/// @param k  1, 2, ...
/// @returns the name, or NULL past the last variant
const char *pfdsp_variant_name(int k) {
  return k >= 1 && k <= PFDSP_VARIANT_COUNT ? candidates[k - 1].variant.name : NULL;
}

/// Says which variant this CPU runs (`pfdsp.h`).
///
/// @returns the name of the variant
const char *pfdsp_default_variant(void) { return candidates[pfdsp_best() - 1].variant.name; }

#else  // one variant

// PFDSP_BUILD_NAME: the name of the one variant, for the instruction set that the build targets.
// The level x86-64-v3 has more than AVX2 and FMA (BMI1, BMI2, LZCNT, MOVBE, F16C), but AVX2 and FMA
// are what the compiler can use in this code. ARM64EC defines _M_X64, but its code is Arm code.
#if defined(PFFFT_SIMD_DISABLE)
#  define PFDSP_BUILD_NAME "scalar"
#elif !defined(_M_ARM64EC) && (defined(__x86_64__) || defined(_M_X64))
#  if defined(__AVX2__) && defined(__FMA__)
#    define PFDSP_BUILD_NAME "x86-64-v3"
#  else
#    define PFDSP_BUILD_NAME "x86-64"
#  endif
#elif defined(__i386__) || defined(_M_IX86)
#  define PFDSP_BUILD_NAME "x86"
// The names below are those of the SIMD backends of the mixers (simd/pf_f32.h). The conditions are
// those of the headers of the backends.
#elif defined(__ARM_NEON) || defined(_M_ARM64)
#  define PFDSP_BUILD_NAME "NEON"
#elif (defined(__ppc__) || defined(__ppc64__) || defined(__powerpc__) || defined(__powerpc64__)) && \
    (defined(__VEC__) || defined(__ALTIVEC__))
#  define PFDSP_BUILD_NAME "AltiVec"
#elif defined(__riscv_vector)
#  define PFDSP_BUILD_NAME "RVV"
#elif defined(__wasm_simd128__)
#  define PFDSP_BUILD_NAME "WASM-SIMD"
#elif defined(PFFFT_ENABLE_HELIUM) && defined(__ARM_FEATURE_MVE) && (__ARM_FEATURE_MVE & 2)
#  define PFDSP_BUILD_NAME "Helium"
#else
#  define PFDSP_BUILD_NAME "scalar"
#endif

/// The one variant of a build without runtime dispatch. The array is constant, so no code runs at
/// load time to initialise it.
static const struct pfdsp_variant pfdsp_variants[] = {
    {PFDSP_BUILD_NAME, &pfdsp_mixer_table_build, &pfdsp_carrier_table_build},
};
#define PFDSP_VARIANT_COUNT int(sizeof(pfdsp_variants) / sizeof(pfdsp_variants[0]))

const struct pfdsp_variant *pfdsp_variant_table(int k) {
  return k >= 1 && k <= PFDSP_VARIANT_COUNT ? &pfdsp_variants[k - 1] : NULL;
}

const char *pfdsp_variant_name(int k) {
  return k >= 1 && k <= PFDSP_VARIANT_COUNT ? pfdsp_variants[k - 1].name : NULL;
}

const char *pfdsp_default_variant(void) { return pfdsp_variants[0].name; }

#endif
