/* The mixers' public functions (pfdsp_dispatch.h). In a build that
   dispatches at run time each calls its namesake in the variant chosen for
   this process; in any other this is the table of the functions as the
   build compiled them, by their exported names. */
#include "pfdsp_dispatch_mixer.h"

#ifdef PFDSP_DISPATCH
#  define PFDSP_MIXER_DISPATCH(ret, name, params, args) \
    ret name params { return pfdsp_dispatch_variant()->mixer->name args; }
PFDSP_MIXER_FUNCTIONS(PFDSP_MIXER_DISPATCH)
#else
#  define PFDSP_MIXER_ENTRY(ret, name, params, args) name,
const struct pfdsp_mixer_table pfdsp_mixer_table_build = {PFDSP_MIXER_FUNCTIONS(PFDSP_MIXER_ENTRY)};
#endif
