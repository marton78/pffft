/* Copyright (c) 2026 Marton Danoczy
   SPDX-License-Identifier: NCL */

/* The public functions of the self-tests for float in a build that dispatches at
   run time (pffft_dispatch.h): validate_pffft_simd(), validate_pffft_simd_ex() and
   validate_pffft_simd_variant_ex(). They are not in pffft_dispatch_f32.c, whose object
   every program that uses float links: only a program that calls one of them
   gets the self-tests. Compile it like pffft_dispatch_f32.c. */
#define PFFFT_VALIDATE_ONLY
#include "../dispatch/pffft_dispatch_f32.c"
