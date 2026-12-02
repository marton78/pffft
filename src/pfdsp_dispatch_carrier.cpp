/* The carrier generators' public functions (pfdsp_dispatch.h). In a build
   that dispatches at run time each calls its namesake in the variant
   chosen for this process; in any other this is the table of the
   functions as the build compiled them, by their exported names. */
#include "pfdsp_dispatch_carrier.h"

#ifdef PFDSP_DISPATCH
#  define PFDSP_CARRIER_DISPATCH(ret, name, params, args) \
    ret name params { return pfdsp_dispatch_variant()->carrier->name args; }
PFDSP_CARRIER_FUNCTIONS(PFDSP_CARRIER_DISPATCH)
#else
#  define PFDSP_CARRIER_ENTRY(ret, name, params, args) name,
const struct pfdsp_carrier_table pfdsp_carrier_table_build = {PFDSP_CARRIER_FUNCTIONS(PFDSP_CARRIER_ENTRY)};
#endif
