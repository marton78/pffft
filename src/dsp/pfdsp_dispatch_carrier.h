/* Copyright (c) 2026 Marton Danoczy
   SPDX-License-Identifier: NCL */

/**
@file
@brief The table of the carrier generators of one SIMD variant of pfdsp (`pfdsp_dispatch.h`).

The table has one pointer for each exported function of `pf_carrier.cpp`. The public header
`pf_carrier.h` describes the functions. A new function of `pf_carrier.cpp` goes into the list below
and into `pfdsp_dispatch_names.h`.
*/

#ifndef PFDSP_DISPATCH_CARRIER_H
#define PFDSP_DISPATCH_CARRIER_H

#include "pf_carrier.h"
#include "pfdsp_dispatch.h"

/*
PFDSP_CARRIER_FUNCTIONS(X) lists every exported function of pf_carrier.cpp, in the order of
pf_carrier.h, as X(return type, name, (parameters), (arguments)). The table, and whatever else needs
all the functions, is made from this one list.
*/
#define PFDSP_CARRIER_FUNCTIONS(X) \
  X(void, generate_dc_f, (float *output, int size), (output, size)) \
  X(void, generate_dc_s16, (short *output, int size), (output, size)) \
  X(void, generate_pos_fs4_f, (float *output, int size), (output, size)) \
  X(void, generate_pos_fs4_s16, (short *output, int size), (output, size)) \
  X(void, generate_neg_fs4_f, (float *output, int size), (output, size)) \
  X(void, generate_neg_fs4_s16, (short *output, int size), (output, size)) \
  X(void, generate_dc_pos_fs4_s16, (short *output, int size), (output, size)) \
  X(void, generate_dc_neg_fs4_s16, (short *output, int size), (output, size)) \
  X(void, generate_pos_neg_fs4_s16, (short *output, int size), (output, size)) \
  X(void, generate_dc_pos_neg_fs4_s16, (short *output, int size), (output, size)) \
  X(void, generate_pos_neg_fs2_s16, (short *output, int size), (output, size)) \
  X(void, generate_dc_pos_neg_fs2_s16, (short *output, int size), (output, size))

#ifdef __cplusplus
extern "C" {
#endif

/** The carrier generators of one variant: a pointer to each function of the list. */
struct pfdsp_carrier_table {
#define PFDSP_CARRIER_MEMBER(ret, name, params, args) ret(*name) params;
  PFDSP_CARRIER_FUNCTIONS(PFDSP_CARRIER_MEMBER)
#undef PFDSP_CARRIER_MEMBER
};

#ifdef __cplusplus
}
#endif

#endif /* PFDSP_DISPATCH_CARRIER_H */
