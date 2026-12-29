// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// SPDX-License-Identifier: NCL

/**
@file
@brief The scalar backends for double, for targets without a SIMD backend and for builds with
`PFFFT_SIMD_DISABLE`. `pf_scalar_impl.h` has the code.
*/

#ifndef PF_SCALAR_F64_H
#define PF_SCALAR_F64_H

#define PF_SCALAR_TYPE  double
#define PF_SCALAR_ZERO  0.0
#define PF_SCALAR_SQRT  sqrt
#define PF_SCALAR_OPS   ScalarF64x4
#define PF_SCALAR_OPS_1 ScalarF64x1
#include "pf_scalar_impl.h"  // IWYU pragma: export

#endif  // PF_SCALAR_F64_H
