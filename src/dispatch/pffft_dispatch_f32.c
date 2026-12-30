/* Copyright (c) 2026 Marton Danoczy
   SPDX-License-Identifier: NCL */

/**
@file
@brief The public functions for float that deal with the SIMD variants.

The functions are in `pffft_dispatch_impl.h`, which this file includes for float. A build with
runtime dispatch gets almost all public functions of float from there, any other build only a few.
Both kinds of build compile this file, with the compiler's own flags.

`pffft_dispatch_f64.c` has the functions for double. The two are separate sources, so that a
program that links the static library and uses one precision gets no code of the other: an object
that refers to both precisions would bring all kernels of both into the program.

`selftest/selftest_dispatch_f32.c` includes this file with PFFFT_VALIDATE_ONLY defined. It then has
the public functions of the self-tests, and no others.
*/

#include "pffft.h"

#define PD_PREFIX pffft_
#define PD_SETUP PFFFT_Setup
#define PD_SCALAR float
#define PD_VARIANTS PFFFT_F32_VARIANTS

#include "pffft_dispatch_impl.h"
