/* Internal: the SIMD variants of pfdsp (include/pffft/pfdsp.h). A variant
   is a table of every exported function of pf_mixer.cpp and one of every
   exported function of pf_carrier.cpp, compiled for one instruction set;
   pf_cic.cpp has one copy only.

   A build that dispatches at run time (PFDSP_DISPATCH, x86-64 or 32-bit
   Arm) compiles pf_mixer.cpp and pf_carrier.cpp twice: as themselves for
   the compiler's baseline, "x86-64" ("scalar" on 32-bit Arm), and as
   pfdsp_variant_x86v3_*.cpp for "x86-64-v3" (pfdsp_variant_armv7neon_*.cpp
   for "NEON"),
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
   src/variants/x86_64.cmake, defined with PFDSP_VARIANT_X86V3 */
#  if defined(PFDSP_VARIANT_X86V3) && !defined(PFDSP_REQUIRES_X86V3)
#    error "PFDSP_VARIANT_X86V3 without PFDSP_REQUIRES_X86V3, its requirements (src/variants/x86_64.cmake)"
#  endif
/* PFDSP_REQUIRES_ARMV7NEON likewise, of the line armv7_neon of
   src/variants/armv7.cmake */
#  if defined(PFDSP_VARIANT_ARMV7NEON) && !defined(PFDSP_REQUIRES_ARMV7NEON)
#    error "PFDSP_VARIANT_ARMV7NEON without PFDSP_REQUIRES_ARMV7NEON, its requirements (src/variants/armv7.cmake)"
#  endif

/* The tables of the copies (pfdsp_dispatch_names.h), at the end of
   pf_mixer.cpp and pf_carrier.cpp: the baseline's, named after it */
#  if defined(__arm__) && !defined(__aarch64__)
extern const struct pfdsp_mixer_table pfdsp_scalar_mixer_table PFDSP_HIDDEN;
extern const struct pfdsp_carrier_table pfdsp_scalar_carrier_table PFDSP_HIDDEN;
#    define PFDSP_BASELINE_NAME "scalar"
#    define PFDSP_BASELINE_MIXER (&pfdsp_scalar_mixer_table)
#    define PFDSP_BASELINE_CARRIER (&pfdsp_scalar_carrier_table)
#  else
extern const struct pfdsp_mixer_table pfdsp_x86_64_mixer_table PFDSP_HIDDEN;
extern const struct pfdsp_carrier_table pfdsp_x86_64_carrier_table PFDSP_HIDDEN;
#    define PFDSP_BASELINE_NAME "x86-64"
#    define PFDSP_BASELINE_MIXER (&pfdsp_x86_64_mixer_table)
#    define PFDSP_BASELINE_CARRIER (&pfdsp_x86_64_carrier_table)
#  endif
#  ifdef PFDSP_VARIANT_ARMV7NEON
extern const struct pfdsp_mixer_table pfdsp_neon_mixer_table PFDSP_HIDDEN;
extern const struct pfdsp_carrier_table pfdsp_neon_carrier_table PFDSP_HIDDEN;
/* the CPU features that the flags of the NEON copies enable
   (PF_ARM_COMPILED, PF_ARM_COMPILED_OTHER), from
   pfdsp_variant_armv7neon_mixer.cpp */
extern const unsigned pfdsp_neon_compiled[2] PFDSP_HIDDEN;
#  endif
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

/* Each dispatching file keeps a pointer to its table of the chosen
   variant (PFDSP_DISPATCH_FILE), so that a public function is two loads
   and an indirect jump: the generators take a few nanoseconds on short
   blocks, which a call to pfdsp_dispatch_variant() on every call would
   cost a third of. The pointer starts at a table of the file's own
   functions that look the variant up, store its table and call on, as a
   resolver does for an ifunc. The tables are constant data, ready before
   any code runs, so the pointer needs no ordering: a thread that still
   sees the first table finds the same variant. */
#  if defined(__GNUC__) || defined(__clang__)
#    define PFDSP_DISPATCH_LOAD(p) __atomic_load_n(&(p), __ATOMIC_RELAXED)
#    define PFDSP_DISPATCH_STORE(p, v) __atomic_store_n(&(p), (v), __ATOMIC_RELAXED)
#    define PFDSP_DISPATCH_PTR(T) const T *
#  else /* MSVC: an aligned pointer is read and written whole */
#    define PFDSP_DISPATCH_LOAD(p) (p)
#    define PFDSP_DISPATCH_STORE(p, v) ((p) = (v))
#    define PFDSP_DISPATCH_PTR(T) const T *volatile
#  endif
/* the public functions of FUNCTIONS (an X-macro of (ret, name, params,
   args), the order of the table T), calling member's table of the variant */
#  define PFDSP_DISPATCH_FIRST_(T, member, ret, name, params, args) \
    static ret pfdsp_first_##name params {                           \
      const T *t = pfdsp_dispatch_variant()->member;                \
      PFDSP_DISPATCH_STORE(pfdsp_dispatch_##member, t);             \
      return t->name args;                                          \
    }
#  define PFDSP_DISPATCH_FIRST_DECL(ret, name, params, args) static ret pfdsp_first_##name params;
#  define PFDSP_DISPATCH_FIRST_ENTRY(ret, name, params, args) pfdsp_first_##name,
#  define PFDSP_DISPATCH_FILE(T, member, FUNCTIONS, FIRST, CALL)                    \
    FUNCTIONS(PFDSP_DISPATCH_FIRST_DECL)                                            \
    static const T pfdsp_first_##member = {FUNCTIONS(PFDSP_DISPATCH_FIRST_ENTRY)}; \
    static PFDSP_DISPATCH_PTR(T) pfdsp_dispatch_##member = &pfdsp_first_##member;   \
    FUNCTIONS(FIRST)                                                                \
    FUNCTIONS(CALL)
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
