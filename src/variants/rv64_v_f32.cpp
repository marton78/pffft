// Copyright (c) 2026 Marton Danoczy
// SPDX-License-Identifier: NCL

/**
@file
@brief The SIMD variant rv64_v of pffft, single precision.

The build compiles this file with the flags of the variant from src/variants/rv64.cmake, with
PFFFT_VARIANT_ID=rv64_v, and with the definitions of a build that dispatches at run time.
*/

#include "../pffft_f32.cpp"
