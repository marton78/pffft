// Copyright (c) 2026 Marton Danoczy
// SPDX-License-Identifier: NCL

/**
@file
@brief The SIMD variant armv7_neon_vfpv4 of pffft, single precision.

The build compiles this file with the flags of the variant from src/variants/armv7.cmake, with
PFFFT_VARIANT_ID=armv7_neon_vfpv4, and with the definitions of a build that dispatches at run time.
*/

#include "../pffft_f32.cpp"
