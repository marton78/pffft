/* Copyright (c) 2026 Marton Danoczy
   SPDX-License-Identifier: NCL */

/**
@file
@brief The public functions for double that deal with the SIMD variants.

The functions are in `pffft_dispatch_impl.h`, which this file includes for double.
`pffft_dispatch_f32.c` has those for float, and its comment explains the two files.
*/

#include "pffft_double.h"

#define PD_PREFIX pffftd_
#define PD_SETUP PFFFTD_Setup
#define PD_SCALAR double
#define PD_VARIANTS PFFFT_F64_VARIANTS

#include "pffft_dispatch_impl.h"
