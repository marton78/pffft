/* Copyright (c) 2026 Marton Danoczy
   SPDX-License-Identifier: NCL */

/**
@file
@brief The public functions of the self-tests for double in a build with runtime dispatch.

The functions are `validate_pffftd_simd()`, `validate_pffftd_simd_ex()` and
`validate_pffftd_simd_variant_ex()`. `selftest_dispatch_f32.c` has those for float, and its comment
explains the two files.
*/

#define PFFFT_VALIDATE_ONLY
#include "../dispatch/pffft_dispatch_f64.c"
