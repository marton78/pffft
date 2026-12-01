/* Internal: the SIMD variants of pfdsp (include/pffft/pfdsp.h). A variant
   is a table of every exported function of pf_mixer.cpp and one of every
   exported function of pf_carrier.cpp, compiled for one instruction set;
   pf_cic.cpp has one copy only.

   The tables are defined in pfdsp_dispatch_mixer.h and
   pfdsp_dispatch_carrier.h, which no file includes both of: pf_mixer.h and
   pf_carrier.h each define struct complexf_s (GitHub issue #152). Here
   they are incomplete types, enough to point at them.

   C as well as C++: test_pfdsp runs every variant through these tables. */

#ifndef PFDSP_DISPATCH_H
#define PFDSP_DISPATCH_H

#include "pfdsp.h"

#ifdef __cplusplus
extern "C" {
#endif

struct pfdsp_mixer_table;
struct pfdsp_carrier_table;

struct pfdsp_variant {
  const char *name; /* as pfdsp_variant_name() */
  const struct pfdsp_mixer_table *mixer;
  const struct pfdsp_carrier_table *carrier;
};

/* The k-th variant built in (k = 1, 2, ...); NULL past the last, and for a
   variant that this CPU cannot run. Exported for the tests, not
   documented. */
PFDSP_EXPORT const struct pfdsp_variant *pfdsp_variant_table(int k);

/* The tables of the functions as this build compiled them, in
   pfdsp_dispatch_mixer.cpp and pfdsp_dispatch_carrier.cpp: their exported
   names. Internal (the library is built with hidden visibility). */
extern const struct pfdsp_mixer_table pfdsp_mixer_table_build;
extern const struct pfdsp_carrier_table pfdsp_carrier_table_build;

#ifdef __cplusplus
}
#endif

#endif /* PFDSP_DISPATCH_H */
