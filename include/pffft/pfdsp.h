/* pfdsp.h -- which SIMD variants of pfdsp a build holds.

   The mixers (pf_mixer.h) and the carrier generators (pf_carrier.h) are
   compiled for the instruction set that the build targets: "x86-64",
   "x86-64-v3" (AVX2 and FMA), "x86", "NEON", "AltiVec", "RVV",
   "WASM-SIMD", "Helium" or "scalar". These functions say which.

   Copyright (c) 2026 Marton Danoczy
   SPDX-License-Identifier: NCL */

#pragma once

#ifndef PFDSP_EXPORT
  #ifdef PFDSP_STATIC_DEFINE
    #define PFDSP_EXPORT
  #elif defined(_WIN32) || defined(__CYGWIN__)
    #ifdef PFDSP_EXPORTS
      #define PFDSP_EXPORT __declspec(dllexport)
    #else
      #define PFDSP_EXPORT __declspec(dllimport)
    #endif
  #elif defined(PFDSP_EXPORTS) && (defined(__GNUC__) || defined(__clang__))
    #define PFDSP_EXPORT __attribute__((visibility("default")))
  #else
    #define PFDSP_EXPORT
  #endif
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* the SIMD variant of the mixers and carrier generators that this CPU
   runs */
PFDSP_EXPORT const char *pfdsp_default_variant(void);

/* the name of the k-th SIMD variant built in (k = 1, 2, ...), NULL past the
   last */
PFDSP_EXPORT const char *pfdsp_variant_name(int k);

#ifdef __cplusplus
}
#endif
