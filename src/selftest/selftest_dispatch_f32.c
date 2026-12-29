/* Copyright (c) 2026 Marton Danoczy
   SPDX-License-Identifier: NCL */

/**
@file
@brief The public functions of the self-tests for float in a build with runtime dispatch.

The functions are `validate_pffft_simd()`, `validate_pffft_simd_ex()` and
`validate_pffft_simd_variant_ex()` (pffft_dispatch.h). They are not in `pffft_dispatch_f32.c`,
whose object every program that uses float links. So only a program that calls one of them gets the
self-tests. This file is compiled like `pffft_dispatch_f32.c`.
*/

#define PFFFT_VALIDATE_ONLY
#include "../dispatch/pffft_dispatch_f32.c"
