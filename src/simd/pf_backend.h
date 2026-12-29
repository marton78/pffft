// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// SPDX-License-Identifier: NCL

/**
@file
@brief Includes the SIMD backend for the precision of the copy: `pf_f64.h` (double) if
`PFFFT_PRECISION_DOUBLE` is defined, otherwise `pf_f32.h` (float).

The code of the transforms is the same for both precisions, so it includes this file.
*/

#ifndef PF_BACKEND_H
#define PF_BACKEND_H

// IWYU pragma: begin_exports
#ifdef PFFFT_PRECISION_DOUBLE
#  include "pf_f64.h"
#else
#  include "pf_f32.h"
#endif
// IWYU pragma: end_exports

#endif  // PF_BACKEND_H
