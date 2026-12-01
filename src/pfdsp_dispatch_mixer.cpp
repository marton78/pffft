/* The table of the mixers as this build compiled them (pfdsp_dispatch.h):
   the functions of pf_mixer.cpp by their exported names. */
#include "pfdsp_dispatch_mixer.h"

#define PFDSP_MIXER_ENTRY(ret, name, params, args) name,
const struct pfdsp_mixer_table pfdsp_mixer_table_build = {PFDSP_MIXER_FUNCTIONS(PFDSP_MIXER_ENTRY)};
