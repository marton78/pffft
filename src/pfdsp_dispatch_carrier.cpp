/* The table of the carrier generators as this build compiled them
   (pfdsp_dispatch.h): the functions of pf_carrier.cpp by their exported
   names. */
#include "pfdsp_dispatch_carrier.h"

#define PFDSP_CARRIER_ENTRY(ret, name, params, args) name,
const struct pfdsp_carrier_table pfdsp_carrier_table_build = {PFDSP_CARRIER_FUNCTIONS(PFDSP_CARRIER_ENTRY)};
