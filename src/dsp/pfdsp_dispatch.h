/* Copyright (c) 2026 Marton Danoczy
   SPDX-License-Identifier: NCL */

/**
@file
@brief The SIMD variants of pfdsp: the types of the tables, and the choice of a variant.

pfdsp is the library of signal processing functions in `src/dsp/`, with the public headers
`include/pffft/pf*.h`. A variant is the code of `pf_mixer.cpp` and `pf_carrier.cpp`, compiled for
one instruction set, with two tables: one with every exported function of `pf_mixer.cpp`, one with
every exported function of `pf_carrier.cpp`. `pf_cic.cpp` has one copy only.

A build with PFDSP_DISPATCH (x86-64 or 32-bit Arm) compiles `pf_mixer.cpp` and `pf_carrier.cpp`
twice. The files themselves are compiled for the baseline of the compiler, "x86-64" ("scalar" on
32-bit Arm). The files `pfdsp_variant_x86v3_*.cpp` compile them again for "x86-64-v3", and
`pfdsp_variant_armv7neon_*.cpp` for "NEON". Each copy has names of its own
(`pfdsp_dispatch_names.h`) and tables of them.

In such a build, the public functions are defined in `pfdsp_dispatch_mixer.cpp` and
`pfdsp_dispatch_carrier.cpp`. Each calls the function of the same name in the table of one variant:
the last one in the list of variants, baseline first, that the CPU runs (`pfdsp_dispatch.cpp`). The
choice is made once per process for all functions. So the functions of a variant only ever meet the
data of their own variant.

Any other build has one variant: the functions as it compiled them, under their public names.

The tables are defined in `pfdsp_dispatch_mixer.h` and `pfdsp_dispatch_carrier.h`, each with the
public header of its functions. Here the two table types are incomplete, which is enough to point at
them. C files can include this file too: `tests/test_pfdsp.c` runs every variant through these
tables.
*/

#ifndef PFDSP_DISPATCH_H
#define PFDSP_DISPATCH_H

#include "pfdsp.h"

#ifdef __cplusplus
extern "C" {
#endif

struct pfdsp_mixer_table;
struct pfdsp_carrier_table;

/** A SIMD variant: its name and its two tables. */
struct pfdsp_variant {
  const char *name; /**< the name that pfdsp_variant_name() returns */
  const struct pfdsp_mixer_table *mixer;
  const struct pfdsp_carrier_table *carrier;
};

/**
Finds the variant with the number `k`. The function is exported for the tests and is not in the
public headers. To go through all variants, a caller counts with `pfdsp_variant_name()` until it
returns NULL.

@param k  1 for the baseline, 2 for the other variant of a build with dispatch
@returns the variant, or NULL if there is no variant `k` or if this CPU cannot run it
*/
PFDSP_EXPORT const struct pfdsp_variant *pfdsp_variant_table(int k);

/* PFDSP_HIDDEN marks the declarations of what a shared library does not export. The build's preset
   makes the definitions hidden. The declarations need the mark too, for the files that use them. In
   ELF, the format of the libraries of Linux, a call to an exported function goes through the PLT, a
   table of jumps. So the dispatcher calls only hidden functions. */
#if (defined(__GNUC__) || defined(__clang__)) && !defined(_WIN32) && !defined(__CYGWIN__)
#  define PFDSP_HIDDEN __attribute__((visibility("hidden")))
#else
#  define PFDSP_HIDDEN
#endif

#ifdef PFDSP_DISPATCH
/* PFDSP_REQUIRES_X86V3: the CPU features that the x86-64-v3 variant needs (pf_cpu_features.h). They
   come from the line x86_64_v3 of src/variants/x86_64.cmake. The build defines the macro together
   with PFDSP_VARIANT_X86V3. */
#  if defined(PFDSP_VARIANT_X86V3) && !defined(PFDSP_REQUIRES_X86V3)
#    error "PFDSP_VARIANT_X86V3 without PFDSP_REQUIRES_X86V3, its requirements (src/variants/x86_64.cmake)"
#  endif

/* PFDSP_REQUIRES_ARMV7NEON is the same for the NEON variant, from the line armv7_neon of
   src/variants/armv7.cmake. */
#  if defined(PFDSP_VARIANT_ARMV7NEON) && !defined(PFDSP_REQUIRES_ARMV7NEON)
#    error "PFDSP_VARIANT_ARMV7NEON without PFDSP_REQUIRES_ARMV7NEON, its requirements (src/variants/armv7.cmake)"
#  endif

/** The CPU features that the compiler flags of a copy enable: `compiled` those that pffft detects
    (PF_CPU_COMPILED), `compiled_other` those that it does not (PF_CPU_COMPILED_OTHER,
    pf_cpu_features.h). pfdsp_dispatch.cpp reads them: the CPU cannot be checked for a feature that
    the requirements of a variant do not name, so a variant whose flags enable such a feature runs
    only where the flags of the baseline enable it too. */
struct pfdsp_flags {
  unsigned compiled, compiled_other;
};

/* The tables of the copies (pfdsp_dispatch_names.h) are defined at the end of pf_mixer.cpp and
   pf_carrier.cpp. The tables of the baseline are named after it: pfdsp_x86_64_* or
   pfdsp_scalar_*. */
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
extern const struct pfdsp_flags pfdsp_neon_flags PFDSP_HIDDEN; /* pfdsp_variant_armv7neon_mixer.cpp */
#  endif

#  ifdef PFDSP_VARIANT_X86V3
extern const struct pfdsp_mixer_table pfdsp_x86_64_v3_mixer_table PFDSP_HIDDEN;
extern const struct pfdsp_carrier_table pfdsp_x86_64_v3_carrier_table PFDSP_HIDDEN;
extern const struct pfdsp_flags pfdsp_x86_64_v3_flags PFDSP_HIDDEN; /* pfdsp_variant_x86v3_mixer.cpp */
#  endif

/**
Finds the variant that the public functions call: the best one, which is the last one in the list of
variants that this CPU runs. The first call detects the CPU (pfdsp_dispatch.cpp).

@returns the variant
*/
const struct pfdsp_variant *pfdsp_dispatch_variant(void) PFDSP_HIDDEN;

/*
Each dispatching file keeps a pointer to its table of the chosen variant (PFDSP_DISPATCH_FILE). So a
public function is two loads and an indirect jump. The carrier generators take only a few
nanoseconds on short blocks, and a call to pfdsp_dispatch_variant() on every call would be a large
part of that time.

The pointer starts at a table of functions of the file itself. Each of these finds the variant,
stores the table of the variant in the pointer, and calls the function in that table. The resolver
of an ifunc does the same when the program is loaded. An ifunc is a symbol of ELF whose code is
chosen by a function, the resolver. The tables are constant data, ready before any code runs.
Several threads can make their first calls at the same time: each finds the same variant and stores
the same pointer. A thread that still sees the first table finds that variant too. So the pointer
needs no memory ordering: the load and the store are relaxed, which means atomic, but in no order
with other reads and writes.

PFDSP_DISPATCH_LOAD(p) and PFDSP_DISPATCH_STORE(p, v) read and write the pointer, and
PFDSP_DISPATCH_PTR(T) is its type. Compilers other than GCC and Clang have no such builtins. There
the pointer is volatile, so that the compiler reads or writes memory at each access, and the code
relies on the CPU to move an aligned pointer as a whole.
*/
#  if defined(__GNUC__) || defined(__clang__)
#    define PFDSP_DISPATCH_LOAD(p) __atomic_load_n(&(p), __ATOMIC_RELAXED)
#    define PFDSP_DISPATCH_STORE(p, v) __atomic_store_n(&(p), (v), __ATOMIC_RELAXED)
#    define PFDSP_DISPATCH_PTR(T) const T *
#  else /* other compilers, see above */
#    define PFDSP_DISPATCH_LOAD(p) (p)
#    define PFDSP_DISPATCH_STORE(p, v) ((p) = (v))
#    define PFDSP_DISPATCH_PTR(T) const T *volatile
#  endif

/*
PFDSP_DISPATCH_FILE(T, member, FUNCTIONS, FIRST, CALL) defines the public functions of one group,
mixers or carrier generators. T is the type of the table, member the field of pfdsp_variant with
that table, and FUNCTIONS the list of the functions: FUNCTIONS(X) calls X(ret, name, params, args)
for each, in the order of T.

FIRST and CALL are macros of the including file with the arguments (ret, name, params, args). FIRST
defines pfdsp_first_<name>(), the function of the first call, with the helper
PFDSP_DISPATCH_FIRST_(T, member, ret, name, params, args). CALL defines the public function, which
calls PFDSP_DISPATCH_LOAD(pfdsp_dispatch_<member>)-><name> args. For example, for shift_math_cc in
pfdsp_dispatch_mixer.cpp:

    pfdsp_first_shift_math_cc()   finds the variant, stores its table in pfdsp_dispatch_mixer,
                                  calls its shift_math_cc
    shift_math_cc()               calls pfdsp_dispatch_mixer->shift_math_cc
*/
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
/* Without dispatch, the tables have the functions as this build compiled them, by their exported
   names. They are in pfdsp_dispatch_mixer.cpp and pfdsp_dispatch_carrier.cpp. */
extern const struct pfdsp_mixer_table pfdsp_mixer_table_build PFDSP_HIDDEN;
extern const struct pfdsp_carrier_table pfdsp_carrier_table_build PFDSP_HIDDEN;
#endif

#ifdef __cplusplus
}
#endif

#endif /* PFDSP_DISPATCH_H */
