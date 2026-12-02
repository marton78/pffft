/* Internal: the SIMD variants of pfdsp (include/pffft/pfdsp.h). A variant
   is a table of every exported function of pf_mixer.cpp and one of every
   exported function of pf_carrier.cpp, compiled for one instruction set;
   pf_cic.cpp has one copy only.

   A build that dispatches at run time (PFDSP_DISPATCH, x86-64) compiles
   pf_mixer.cpp and pf_carrier.cpp twice: as themselves for the compiler's
   baseline, "x86-64", and as pfdsp_variant_x86v3_*.cpp for "x86-64-v3",
   each copy with names of its own (pfdsp_dispatch_names.h) and a table of
   them. The public functions are the dispatcher's
   (pfdsp_dispatch_mixer.cpp, pfdsp_dispatch_carrier.cpp): each calls its
   namesake in the table of one variant, the best that the CPU runs,
   chosen once per process for every function (pfdsp_dispatch.cpp), so
   that the functions of a variant only ever meet each other's data. Any
   other build has one variant: the functions as it compiled them, under
   their public names.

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

/* Hidden, as the build's preset makes the definitions, and said in the
   declarations too, for the files that use them: on ELF the dispatcher
   calls only hidden functions (a call to an exported one goes through the
   PLT). */
#if (defined(__GNUC__) || defined(__clang__)) && !defined(_WIN32) && !defined(__CYGWIN__)
#  define PFDSP_HIDDEN __attribute__((visibility("hidden")))
#else
#  define PFDSP_HIDDEN
#endif

#ifdef PFDSP_DISPATCH
/* PFDSP_REQUIRES_X86V3: the CPU features that the x86-64-v3 variant needs
   (pf_cpu_features.h), from the line x86_64_v3 of
   src/variants/variants.cmake, defined with PFDSP_VARIANT_X86V3 */
#  if defined(PFDSP_VARIANT_X86V3) && !defined(PFDSP_REQUIRES_X86V3)
#    error "PFDSP_VARIANT_X86V3 without PFDSP_REQUIRES_X86V3, its requirements (src/variants/variants.cmake)"
#  endif

/* The tables of the copies (pfdsp_dispatch_names.h), at the end of
   pf_mixer.cpp and pf_carrier.cpp. */
extern const struct pfdsp_mixer_table pfdsp_x86_64_mixer_table PFDSP_HIDDEN;
extern const struct pfdsp_carrier_table pfdsp_x86_64_carrier_table PFDSP_HIDDEN;
#  ifdef PFDSP_VARIANT_X86V3
extern const struct pfdsp_mixer_table pfdsp_x86_64_v3_mixer_table PFDSP_HIDDEN;
extern const struct pfdsp_carrier_table pfdsp_x86_64_v3_carrier_table PFDSP_HIDDEN;
/* the CPU features that the flags of the x86-64-v3 copies enable
   (PF_X86_COMPILED, PF_X86_COMPILED_OTHER), from
   pfdsp_variant_x86v3_mixer.cpp */
extern const unsigned pfdsp_x86_64_v3_compiled[2] PFDSP_HIDDEN;
#  endif

/* The variant that the public functions call: the best one that this CPU
   runs, found at the first call (pfdsp_dispatch.cpp). */
const struct pfdsp_variant *pfdsp_dispatch_variant(void) PFDSP_HIDDEN;
#else
/* The tables of the functions as this build compiled them, in
   pfdsp_dispatch_mixer.cpp and pfdsp_dispatch_carrier.cpp: their exported
   names. */
extern const struct pfdsp_mixer_table pfdsp_mixer_table_build PFDSP_HIDDEN;
extern const struct pfdsp_carrier_table pfdsp_carrier_table_build PFDSP_HIDDEN;
#endif

#ifdef __cplusplus
}
#endif

#endif /* PFDSP_DISPATCH_H */
