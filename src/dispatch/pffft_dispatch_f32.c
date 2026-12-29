/* Copyright (c) 2026 Marton Danoczy
   SPDX-License-Identifier: NCL */

/* The public functions for float that deal with the SIMD variants
   (pffft_dispatch_impl.h): almost all in a build that dispatches at run time,
   a few in any other. Both builds compile this file, with the compiler's own
   flags.
   pffft_dispatch_f64.c has those for double. They are two sources, so that a
   program that links the static library and uses one precision gets no code of
   the other: an object that refers to both would bring all kernels of both into
   the program.
   selftest_dispatch_f32.c includes this file with PFFFT_VALIDATE_ONLY defined:
   it then has the public functions of the self-tests, and no others. */

#include "pffft.h"

#define PD_PREFIX pffft_
#define PD_SETUP PFFFT_Setup
#define PD_SCALAR float
#define PD_VARIANTS PFFFT_F32_VARIANTS

#include "pffft_dispatch_impl.h"
