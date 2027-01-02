// Copyright (c) 2026 Marton Danoczy
// SPDX-License-Identifier: NCL

/**
@file
@brief The SIMD variant ppc_altivec of pffft, single precision.

The build compiles this file with the flags of the variant from src/variants/ppc.cmake, with
PFFFT_VARIANT_ID=ppc_altivec, and with the definitions of a build that dispatches at run time.
*/

#include "../pffft_f32.cpp"
