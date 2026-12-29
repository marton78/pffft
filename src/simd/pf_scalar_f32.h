// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// SPDX-License-Identifier: NCL

/**
@file
@brief The scalar backends for float, for targets without a SIMD backend and for builds with
`PFFFT_SIMD_DISABLE`. `pf_scalar_impl.h` has the code.
*/

#ifndef PF_SCALAR_F32_H
#define PF_SCALAR_F32_H

#define PF_SCALAR_TYPE  float
#define PF_SCALAR_ZERO  0.f
#define PF_SCALAR_SQRT  sqrtf
#define PF_SCALAR_OPS   ScalarF32x4
#define PF_SCALAR_OPS_1 ScalarF32x1
#include "pf_scalar_impl.h"  // IWYU pragma: export

#endif  // PF_SCALAR_F32_H
