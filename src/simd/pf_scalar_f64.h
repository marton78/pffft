// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// SPDX-License-Identifier: NCL

#ifndef PF_SCALAR_F64_H
#define PF_SCALAR_F64_H

// the scalar backends (4xScalar and Scalar) in double precision
#define PF_SCALAR_TYPE  double
#define PF_SCALAR_ZERO  0.0
#define PF_SCALAR_SQRT  sqrt
#define PF_SCALAR_OPS   ScalarF64x4
#define PF_SCALAR_OPS_1 ScalarF64x1
#include "pf_scalar_impl.h"  // IWYU pragma: export

#endif  // PF_SCALAR_F64_H
