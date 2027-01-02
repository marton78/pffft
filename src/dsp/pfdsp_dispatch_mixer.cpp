// Copyright (c) 2026 Marton Danoczy
// SPDX-License-Identifier: NCL

/**
@file
@brief The public functions of the mixers (`pf_mixer.h`), in a build with runtime dispatch.

In a build with PFDSP_DISPATCH, each public function calls the function of the same name in the
variant that is chosen for this process (`pfdsp_dispatch.h`). In any other build, this file has only
the table of the functions as the build compiled them, by their exported names.
*/

#include "pfdsp_dispatch.h"  // PFDSP_DISPATCH_FILE
#include "pfdsp_dispatch_mixer.h"

#ifdef PFDSP_DISPATCH
#  define PFDSP_MIXER_FIRST(ret, name, params, args) \
    PFDSP_DISPATCH_FIRST_(struct pfdsp_mixer_table, mixer, ret, name, params, args)

#  define PFDSP_MIXER_CALL(ret, name, params, args) \
    ret name params { return PFDSP_DISPATCH_LOAD(pfdsp_dispatch_mixer)->name args; }

PFDSP_DISPATCH_FILE(struct pfdsp_mixer_table, mixer, PFDSP_MIXER_FUNCTIONS, PFDSP_MIXER_FIRST, PFDSP_MIXER_CALL)
#else
#  define PFDSP_MIXER_ENTRY(ret, name, params, args) name,
const struct pfdsp_mixer_table pfdsp_mixer_table_build = {PFDSP_MIXER_FUNCTIONS(PFDSP_MIXER_ENTRY)};
#endif
