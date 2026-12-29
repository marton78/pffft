// Copyright (c) 2026 Marton Danoczy
// SPDX-License-Identifier: NCL

/**
@file
@brief The SIMD variant x86_64_v4 of pffft, single precision.

The build compiles this file with the flags of the variant from src/variants/x86_64.cmake, with
PFFFT_VARIANT_ID=x86_64_v4, and with the definitions of a build that dispatches at run time.
*/

#include "../pffft_f32.cpp"
