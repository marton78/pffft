// Copyright (c) 2026 Marton Danoczy
// SPDX-License-Identifier: NCL

/**
@file
@brief The public functions of the carrier generators (`pf_carrier.h`), in a build with runtime
dispatch.

In a build with PFDSP_DISPATCH, each public function calls the function of the same name in the
variant that is chosen for this process (`pfdsp_dispatch.h`). In any other build, this file has only
the table of the functions as the build compiled them, by their exported names.
*/

#include "pfdsp_dispatch.h"  // PFDSP_DISPATCH_FILE
#include "pfdsp_dispatch_carrier.h"

#ifdef PFDSP_DISPATCH
#  define PFDSP_CARRIER_FIRST(ret, name, params, args) \
    PFDSP_DISPATCH_FIRST_(struct pfdsp_carrier_table, carrier, ret, name, params, args)

#  define PFDSP_CARRIER_CALL(ret, name, params, args) \
    ret name params { return PFDSP_DISPATCH_LOAD(pfdsp_dispatch_carrier)->name args; }

PFDSP_DISPATCH_FILE(struct pfdsp_carrier_table, carrier, PFDSP_CARRIER_FUNCTIONS, PFDSP_CARRIER_FIRST, PFDSP_CARRIER_CALL)
#else
#  define PFDSP_CARRIER_ENTRY(ret, name, params, args) name,
const struct pfdsp_carrier_table pfdsp_carrier_table_build = {PFDSP_CARRIER_FUNCTIONS(PFDSP_CARRIER_ENTRY)};
#endif
