/* Copyright (c) 2013 Julien Pommier
   Copyright (c) 2020 Hayati Ayguen
   Copyright (c) 2020 Dario Mambro
   Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
   Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
   SPDX-License-Identifier: NCL */

/**
@file
@brief The table of the thresholds: which kind of CPU gets which.

A transform can do some of its work in several ways. Which way is the fastest depends on the size of
the arrays and on the CPU. A threshold is the size where the transform changes from one way to
another. `pffft_tuning_t` in `pffft_types.h` says what each threshold does. The table at the end of
this file has a row of thresholds for each kind of CPU. A build has only the rows for its
architecture, and the last row for all other CPUs.

`pffft_common.c` is the only file that includes this one. It identifies the CPU at run time and
takes the first row that matches. So a row for certain models stands above the row for all CPUs of
the vendor. `pffft_default_tuning()` returns the thresholds of the row, and `pffft_new_setup()` uses
them. `pffft_cpu_describe()` tells what was found, and which row matched.

**How a CPU is identified.** By its architecture, a vendor and an id:

- x86: the vendor is the one that the instruction cpuid reports in leaf 0. The id is family << 8 |
  model from leaf 1. For example, 0x1901 is an AMD EPYC with Zen 3 (family 0x19, model 0x01). The
  cache sizes come from cpuid too (leaf 4, or 0x8000001D on AMD and Hygon).
- Arm: the vendor is the implementer and the id the part number in the register MIDR, which
  identifies a core. For example, implementer 0x41 (Arm) and part 0xd49 are a Neoverse N2. If the
  cores differ, the fastest one counts. Linux and Android have the numbers in /proc/cpuinfo, Windows
  has them in the registry. The cache sizes come from /sys/devices/system/cpu on Linux. Android
  often hides this directory from apps. On Windows, the sizes are unknown.
- Apple: the vendor is the implementer 0x61. The id is 0, because sysctl gives the cache sizes, but
  no part number.
- 64-bit RISC-V: the vendor is `mvendorid`, and the id the low 32 bits of `marchid`, both of the
  first core in /proc/cpuinfo (Linux). For example, vendor 0x710 (SpacemiT) and id 0x58000001 are an
  X60. The cache sizes come from /sys/devices/system/cpu.

**How a threshold is written.** Most thresholds are sizes of one array of the transform, in bytes:

    BYTES(8 * MIB)              8 MiB. KIB and MIB are 1024 and 1048576 bytes.
    CACHE(1, 1, 2, 24 * KIB)    1/2 of the L1 data cache, or 24 KiB if its size is unknown
    NEVER                       the largest size_t, so no array is larger
    BLOCKS(25)                  25 leaf blocks, not bytes

The first argument of `CACHE` is the level: 1 is the L1 data cache, 2 the L2 and 3 the L3. Where
several cores share a cache, its whole size counts. `BLOCKS` is only for
`split_level_sweeps_min_real` and `split_level_sweeps_min_complex`, which count the leaf blocks of a
split transform. With `NEVER`, a transform is never split, never prefetches, and so on. As an upper
limit, such as `wide_ri4_max_complex`, `NEVER` means that there is no limit.

**Rows and kernels.** The library leaves out most of the kernels that no row chooses
(`fft/chosen_kernels.hpp`). So a new or changed row can ask for a kernel that the library does not
have. `tests/test_tuning_table.c` checks the rows for x86. For example, it fails if a row has row
kernels, but no eight lanes.

docs/tuning.md has the measurements behind the values. Its section "How to measure and choose" says
how to add a CPU. A new row must stand above the rows that match the CPU without it.

Libraries for named lengths leave out code by some limits of this table: named_radix6_max and
named_split_max in fft/named_lengths.hpp, and small_array_length in pffft_config.h.
tests/named_lengths/test_named_limits.cpp checks that these limits fit all rows.
*/

#ifndef PFFFT_TUNING_H
#define PFFFT_TUNING_H

#include <stddef.h> /* for size_t */
#include <stdint.h> /* for uint32_t */

/** The architectures, for the field `arch` of `cpu_info` and `tuning_row`. */
#define PFFFT_CPU_OTHER 0
#define PFFFT_CPU_X86   1
#define PFFFT_CPU_ARM   2
#define PFFFT_CPU_RISCV 3

/** The architecture of the build. The table has only the rows for it, and the row for all other
    CPUs. ARM64EC also defines _M_X64, so the test for Arm comes first. */
#if defined(__aarch64__) || defined(__arm__) || defined(_M_ARM64) || defined(_M_ARM64EC) || defined(_M_ARM)
#  define PFFFT_CPU_BUILD PFFFT_CPU_ARM
#elif defined(__riscv) && __riscv_xlen == 64
#  define PFFFT_CPU_BUILD PFFFT_CPU_RISCV
#elif defined(__x86_64__) || defined(__i386__) || defined(_M_X64) || defined(_M_IX86)
#  define PFFFT_CPU_BUILD PFFFT_CPU_X86
#else
#  define PFFFT_CPU_BUILD PFFFT_CPU_OTHER
#endif

/** The vendors of x86 CPUs. The numbers are our own. The vendor of an Arm CPU is the implementer in
    its MIDR, and the vendor of a RISC-V CPU is its mvendorid. */
#define X86_INTEL 1
#define X86_AMD   2
#define X86_HYGON 3

/**
A threshold: a number of bytes, or a fraction of a cache. The macros below write one.

`level` is the level of the cache, from 1 to 3, or 0 for a number of bytes. The threshold is
`num`/`den` of the size of this cache. It is `bytes` if `level` is 0 or if the size is unknown.
`bytes` has 32 bits, so that the table is small. So a threshold must be less than 4 GiB: the
compiler warns about a larger one. `NEVER_BYTES` stands for the largest size_t.
*/
typedef struct tuning_rule {
  unsigned char level, num, den;
  uint32_t bytes;
} tuning_rule;
#define NEVER_BYTES 0xFFFFFFFFu

/** The ways to write a threshold. The top of the file explains them. */
#define BYTES(b)          {0, 0, 1, (b)}
#define CACHE(l, n, d, b) {(l), (n), (d), (b)}
#define NEVER             BYTES(NEVER_BYTES)
#define BLOCKS(n)         BYTES(n) /* leaf blocks, not bytes */

/** Units for sizes in bytes: `BYTES(8 * MIB)`. */
#define KIB ((size_t)1 << 10)
#define MIB ((size_t)1 << 20)

/**
A row of the table: the CPUs that it matches, and their thresholds.

A row matches a CPU of the architecture `arch` if the vendor is `vendor`, or if `vendor` is 0, and
if the id is from `id_min` to `id_max`. `pffft_cpu_describe()` prints the `name`.

The other fields are the thresholds of the same names in `pffft_tuning_t`, in the order in which the
rows of the table list them.
*/
typedef struct tuning_row {
  const char *name;
  int arch;
  unsigned vendor, id_min, id_max;
  tuning_rule split_max_real, split_max_complex, prefetch_min_real, prefetch_min_complex, radix6_max,
      whole_lines_min_real, whole_lines_min_complex, split_level_sweeps_min_real, split_level_sweeps_min_complex,
      wide_rows_min_real, wide_rows_min_complex, wide_rows_max_real, wide_rows_max_complex, wide_ri_min_complex,
      wide_ri4_max_complex, wide_ri6_max_complex, wide_ri8_max_complex, eight_lanes_max_complex,
      split_radix8_min_complex;
} tuning_row;

/**
The thresholds for whole-line stores, `whole_lines_min_real` and `whole_lines_min_complex`, for a
row whose CPUs can also run 32-bit code.

`real` and `complex` are the thresholds of the 64-bit build. A 32-bit build has others, because
there the loops for whole lines have too few registers. Such a loop computes two elements per step,
so it holds twice as many vectors as the plain loop. But 32-bit Arm has only 16 vector registers and
32-bit x86 only 8, so the loop spills vectors to the stack.

- 32-bit Arm: real transforms never store whole lines. Complex transforms do so from 1 MiB on if GCC
  compiled them. With Clang they never do: a step of the loop that Clang makes has more instructions
  than two steps of the plain loop.
- 32-bit x86: never. This was not measured.
*/
#if (defined(__arm__) || defined(_M_ARM)) && !defined(__aarch64__)
#  if defined(__GNUC__) && !defined(__clang__)
#    define ARM_WHOLE_LINES(real, complex) NEVER, BYTES(1 * MIB)
#  else
#    define ARM_WHOLE_LINES(real, complex) NEVER, NEVER
#  endif
#else
#  define ARM_WHOLE_LINES(real, complex) real, complex
#endif

#if defined(__i386__) || defined(_M_IX86)
#  define X86_WHOLE_LINES(real, complex) NEVER, NEVER
#else
#  define X86_WHOLE_LINES(real, complex) real, complex
#endif

/**
The limits of the row kernels: `wide_rows_min_real`, `wide_rows_min_complex`, `wide_rows_max_real`
and `wide_rows_max_complex`. `WIDE_ROWS_MAX` has only the last two.

The row kernels are for float on x86-64 with AVX2 and FMA, and only in a library with
`PFFFT_ALL_KERNELS` (`L::has_wide_rows` in `fft/layout.hpp`). Elsewhere these four thresholds have
no effect. A row kernel holds two rows of four lanes in one 256-bit register. So it works on 16
streams at the same time, 8 inputs and 8 outputs. The loop with four lanes has half as many. If the
arrays are larger than the L1 cache, the stores to so many streams have to wait for each other. So
the upper limit is 32 KiB. On CPUs that store whole lines from 32 KiB on, an array of exactly 32 KiB
gets whole-line stores and not the row kernels.
*/
#define WIDE_ROWS_MAX BYTES(32 * KIB), BYTES(32 * KIB)
#define WIDE_ROWS BYTES(0), BYTES(0), WIDE_ROWS_MAX

/**
The limits of the [re | im] kernels: `wide_ri_min_complex`, `wide_ri4_max_complex`,
`wide_ri6_max_complex` and `wide_ri8_max_complex`.

These kernels are for the last pass of complex transforms, with radix 4, 6 or 8, in the same builds
as the row kernels. They hold one complex element in a 256-bit register. They start at 640 bytes,
which is a transform of length 80, the shortest one above 512 bytes. In smaller arrays, a kernel
loads data that the pass before it has just stored. The loads have 256 bits and the stores had 128,
so store forwarding fails and the loads wait. There is no upper limit.
*/
#define WIDE_RI BYTES(640), NEVER, NEVER, NEVER

/** The limits of the row kernels on AMD Zen 3 and Intel's Ice Lake server cores. Real transforms
    start at 4 KiB (length 1024), because shorter ones are slower with these kernels. Complex
    transforms have no lower limit. */
#define ZEN3_WIDE_ROWS BYTES(4 * KIB), BYTES(0), WIDE_ROWS_MAX

/**
The limits of the row kernels for CPUs that never use them, because their cores execute a 256-bit
operation as two halves of 128 bits. There, a loop with two rows per register is no faster than two
loops with four lanes, and it has twice as many streams as one of them.

These CPUs are AMD Zen 1 and Zen+ (family 0x17, models 0x00 to 0x2F), Hygon (Zen 1), and Intel's
CPUs that have only E-cores: the Xeons Sierra Forest (0xaf), Grand Ridge (0xb6) and Clearwater
Forest (0xdd), and Alder Lake-N (0xbe), such as the N100. None of them was measured. The [re | im]
kernels run on them too.
*/
#define NO_WIDE_ROWS NEVER, NEVER, WIDE_ROWS_MAX

/**
The threshold for eight lanes, `eight_lanes_max_complex`. `make_setup()` in `fft/api.hpp` chooses
the number of lanes.

Complex transforms can have eight lanes if their length is a multiple of 64: with float on CPUs with
AVX2 or with RISC-V vector registers of 256 bits, with double on CPUs with AVX-512. `EIGHT_LANES`
sets no limit of its own. With float on x86-64, all of them have eight lanes then, and those longer
than `split_max_complex` are split. In the other two cases, eight lanes cannot be split, so the
transforms up to `split_max_complex` have eight lanes, and longer ones are split with four. In
double precision, some Xeons are slower with eight lanes at a few lengths. A lower limit would cost
more than it gains: other lengths would become slower, and float too, which has the same threshold.

`NO_EIGHT_LANES` is for the CPUs of `NO_WIDE_ROWS`. There, the transpose of 8x8 numbers takes twice
as many shuffles as two transposes of 4x4 numbers.

Real transforms with float can have eight lanes too, on the same CPUs, if their length is a multiple
of 128 and their arrays are not larger than this threshold and `split_max_real`.
*/
#define EIGHT_LANES NEVER
#define NO_EIGHT_LANES BYTES(0)

/**
The threshold for passes of radix 8 at the beginning of split complex transforms,
`split_radix8_min_complex`. Only x86-64 with AVX2 and FMA has these passes
(`L::has_split_radix8` in `fft/layout.hpp`). Elsewhere the threshold has no effect.

With `SPLIT_RADIX8`, `Split::split_factors()` can choose radix 8 for split complex transforms of all
sizes. Intel's CPUs have this value, except those with only E-cores, and so has the row for all
other x86 CPUs. Of these rows, only Ice Lake server, Xeon and a Core i7-8700B (row "x86") were
measured. They split above 512 KiB or 1 MiB. `NO_SPLIT_RADIX8` is for all other rows. The AMD EPYCs
split only above 8 MiB, and gained little with radix 8 there (docs/tuning.md).
*/
#define SPLIT_RADIX8 BYTES(0)
#define NO_SPLIT_RADIX8 NEVER

/** The thresholds that several rows share. Where a line has two values, the first is for real and
    the second for complex transforms. */
#define XEON_THRESHOLDS(split_max_complex) \
  BYTES(1 * MIB), split_max_complex,                   /* split_max */ \
  CACHE(1, 1, 2, 24 * KIB), CACHE(1, 1, 2, 24 * KIB),  /* prefetch_min */ \
  BYTES(32 * KIB),                                     /* radix6_max */ \
  X86_WHOLE_LINES(BYTES(32 * KIB), NEVER),             /* whole_lines_min */ \
  NEVER, NEVER,                                        /* split_level_sweeps_min */ \
  WIDE_ROWS, WIDE_RI, EIGHT_LANES, SPLIT_RADIX8

#define E_CORE_THRESHOLDS \
  BYTES(1 * MIB), BYTES(1 * MIB),                      /* split_max */ \
  CACHE(1, 1, 2, 24 * KIB), CACHE(1, 1, 2, 24 * KIB),  /* prefetch_min */ \
  BYTES(32 * KIB),                                     /* radix6_max */ \
  NEVER, NEVER,                                        /* whole_lines_min */ \
  NEVER, NEVER,                                        /* split_level_sweeps_min */ \
  NO_WIDE_ROWS, WIDE_RI, NO_EIGHT_LANES, NO_SPLIT_RADIX8

#define NEOVERSE_THRESHOLDS \
  NEVER, BYTES(8 * MIB),  /* split_max */ \
  NEVER, NEVER,           /* prefetch_min */ \
  BYTES(32 * KIB),        /* radix6_max */ \
  NEVER, NEVER,           /* whole_lines_min */ \
  NEVER, NEVER,           /* split_level_sweeps_min */ \
  WIDE_ROWS, WIDE_RI, EIGHT_LANES, NO_SPLIT_RADIX8

#define CORTEX_THRESHOLDS \
  BYTES(256 * KIB), BYTES(256 * KIB),                   /* split_max */ \
  NEVER, NEVER,                                         /* prefetch_min */ \
  BYTES(32 * KIB),                                      /* radix6_max */ \
  ARM_WHOLE_LINES(BYTES(128 * KIB), BYTES(128 * KIB)),  /* whole_lines_min */ \
  BLOCKS(25), BLOCKS(0),                                /* split_level_sweeps_min */ \
  WIDE_ROWS, WIDE_RI, EIGHT_LANES, NO_SPLIT_RADIX8

/* Without the thresholds for the row kernels, the [re | im] kernels and eight lanes. The rows for
   AMD and Hygon add these thresholds, because they are not the same in all of these rows. */
#define ZEN_THRESHOLDS \
  BYTES(10 * MIB), BYTES(8 * MIB),  /* split_max */ \
  NEVER, NEVER,                     /* prefetch_min */ \
  BYTES(32 * KIB),                  /* radix6_max */ \
  NEVER, NEVER,                     /* whole_lines_min */ \
  NEVER, BLOCKS(25)                 /* split_level_sweeps_min */

/** The table. The first row that matches a CPU counts. A CPU that no row matches gets the last
    one. */
static const tuning_row tuning_rows[] = {
#if PFFFT_CPU_BUILD == PFFFT_CPU_X86
  /* ---- x86 ---- */

  /* AMD Zen 1 to 5 (families 0x17 to 0x1A) and Hygon (Zen 1). Their L3 cache is fast, so only large
     arrays are split. Prefetches and whole-line stores make them slower. Complex transforms with 25
     or more leaf blocks sweep over the array once per level: a single sweep for all levels is
     slower with so many blocks. Zen 3 has two rows of its own because of the row kernels
     (ZEN3_WIDE_ROWS). Zen 1 and Hygon have neither row kernels nor eight lanes (NO_WIDE_ROWS,
     NO_EIGHT_LANES). */
  {"AMD Zen 3", PFFFT_CPU_X86, X86_AMD, 0x1900, 0x190F, ZEN_THRESHOLDS, ZEN3_WIDE_ROWS, WIDE_RI, EIGHT_LANES, NO_SPLIT_RADIX8},
  {"AMD Zen 3", PFFFT_CPU_X86, X86_AMD, 0x1920, 0x195F, ZEN_THRESHOLDS, ZEN3_WIDE_ROWS, WIDE_RI, EIGHT_LANES, NO_SPLIT_RADIX8},
  {"AMD Zen 1", PFFFT_CPU_X86, X86_AMD, 0x1700, 0x172F, ZEN_THRESHOLDS, NO_WIDE_ROWS, WIDE_RI, NO_EIGHT_LANES, NO_SPLIT_RADIX8},
  {"AMD Zen", PFFFT_CPU_X86, X86_AMD, 0x1700, 0x1FFF, ZEN_THRESHOLDS, WIDE_ROWS, WIDE_RI, EIGHT_LANES, NO_SPLIT_RADIX8},
  {"Hygon Dhyana", PFFFT_CPU_X86, X86_HYGON, 0x1800, 0x18FF, ZEN_THRESHOLDS, NO_WIDE_ROWS, WIDE_RI, NO_EIGHT_LANES, NO_SPLIT_RADIX8},
  /* Intel's Ice Lake server cores: the Xeon 8370C has model 0x6a, others have 0x6c. They differ
     from the later Xeons below in complex transforms, which prefetch only from 1 MiB on, store
     whole lines, and are split above 512 KiB: their L2 cache is smaller. The limits of the row
     kernels are those of Zen 3. */
  {"Intel Ice Lake server", PFFFT_CPU_X86, X86_INTEL, 0x066a, 0x066c,
   BYTES(1 * MIB), BYTES(512 * KIB), CACHE(1, 1, 2, 24 * KIB), BYTES(1 * MIB), BYTES(32 * KIB), X86_WHOLE_LINES(BYTES(32 * KIB), BYTES(32 * KIB)), NEVER, NEVER, ZEN3_WIDE_ROWS, WIDE_RI, EIGHT_LANES, SPLIT_RADIX8},
  /* Intel's server cores from Sapphire Rapids on (models 0x8f, 0xad, 0xae and 0xcf). Prefetches
     make them faster from half of the L1 data cache on. Whole-line stores help only real
     transforms. Arrays larger than split_max_complex are split. So with 1 MiB - 1, a complex
     transform with arrays of exactly 1 MiB is split too. That is faster on the models 0xad (Xeon
     6975P-C) and 0xcf (Xeon Platinum 8573C). The models 0x8f and 0xae were not measured. */
  {"Intel Xeon", PFFFT_CPU_X86, X86_INTEL, 0x068f, 0x068f, XEON_THRESHOLDS(BYTES(1 * MIB))},
  {"Intel Xeon", PFFFT_CPU_X86, X86_INTEL, 0x06ad, 0x06ae, XEON_THRESHOLDS(BYTES(1 * MIB - 1))},
  {"Intel Xeon", PFFFT_CPU_X86, X86_INTEL, 0x06cf, 0x06cf, XEON_THRESHOLDS(BYTES(1 * MIB - 1))},
  /* Intel's CPUs that have only E-cores. They have the thresholds of the row "x86" below, but no
     row kernels, no eight lanes and no radix 8 in split transforms. */
  {"Intel Xeon E-cores", PFFFT_CPU_X86, X86_INTEL, 0x06af, 0x06af, E_CORE_THRESHOLDS},
  {"Intel Xeon E-cores", PFFFT_CPU_X86, X86_INTEL, 0x06b6, 0x06b6, E_CORE_THRESHOLDS},
  {"Intel E-cores", PFFFT_CPU_X86, X86_INTEL, 0x06be, 0x06be, E_CORE_THRESHOLDS},
  {"Intel Xeon E-cores", PFFFT_CPU_X86, X86_INTEL, 0x06dd, 0x06dd, E_CORE_THRESHOLDS},
  /* All other x86 CPUs. A Core i7 was faster if only arrays from 3 MiB on were split. But this row
     is also for server Xeons that have no row of their own, and the Xeons that were measured were
     slower with a limit of 2 MiB or more. So the limit is 1 MiB. */
  {"x86", PFFFT_CPU_X86, 0, 0, 0xFFFFFFFF,
   BYTES(1 * MIB), BYTES(1 * MIB), CACHE(1, 1, 2, 24 * KIB), CACHE(1, 1, 2, 24 * KIB), BYTES(32 * KIB), NEVER, NEVER, NEVER, NEVER, WIDE_ROWS, WIDE_RI, EIGHT_LANES, SPLIT_RADIX8},

#elif PFFFT_CPU_BUILD == PFFFT_CPU_ARM
  /* ---- Arm ---- */

  /* Apple. Real transforms store whole lines from the size of the L1 data cache on (128 KiB).
     Complex transforms are not faster with whole lines. With 25 or more leaf blocks, they sweep
     once per level, as on AMD Zen. */
  {"Apple", PFFFT_CPU_ARM, 0x61, 0, 0xFFFFFFFF,
   BYTES(8 * MIB), BYTES(8 * MIB), NEVER, NEVER, BYTES(32 * KIB), BYTES(128 * KIB), NEVER, NEVER, BLOCKS(25), WIDE_ROWS, WIDE_RI, EIGHT_LANES, NO_SPLIT_RADIX8},
  /* Arm's Neoverse cores for servers: N1 (0xd0c), V1 (0xd40), N2 (0xd49), V2 (0xd4f), V3AE and V3
     (0xd83 and 0xd84) and N3 (0xd8e). Microsoft's Cobalt 100 is an N2. These servers have a large
     and fast system cache. So real transforms are never split, and complex ones only above 8 MiB.

     Only the N2 stores whole lines. A V3 was slower with them, and the other cores were not
     measured. The N2 is also the only one where the sweeps of a split transform were measured. Its
     best thresholds depend on the compiler, so a build with clang-cl for Windows has others. */
#if defined(_MSC_VER) /* clang-cl */
#  define NEOVERSE_N2_WHOLE_LINES ARM_WHOLE_LINES(BYTES(64 * KIB), BYTES(1 * MIB))
#  define NEOVERSE_N2_LEVEL_SWEEPS_COMPLEX NEVER
#else
#  define NEOVERSE_N2_WHOLE_LINES ARM_WHOLE_LINES(BYTES(16 * KIB), BYTES(32 * KIB))
#  define NEOVERSE_N2_LEVEL_SWEEPS_COMPLEX BLOCKS(0)
#endif

#define NEOVERSE_N2_THRESHOLDS \
  NEVER, BYTES(8 * MIB),                    /* split_max */ \
  NEVER, NEVER,                             /* prefetch_min */ \
  BYTES(32 * KIB),                          /* radix6_max */ \
  NEOVERSE_N2_WHOLE_LINES,                  /* whole_lines_min */ \
  NEVER, NEOVERSE_N2_LEVEL_SWEEPS_COMPLEX,  /* split_level_sweeps_min */ \
  WIDE_ROWS, WIDE_RI, EIGHT_LANES, NO_SPLIT_RADIX8

  {"Arm Neoverse N1", PFFFT_CPU_ARM, 0x41, 0xd0c, 0xd0c, NEOVERSE_THRESHOLDS},
  {"Arm Neoverse", PFFFT_CPU_ARM, 0x41, 0xd40, 0xd40, NEOVERSE_THRESHOLDS},
  {"Arm Neoverse", PFFFT_CPU_ARM, 0x41, 0xd49, 0xd49, NEOVERSE_N2_THRESHOLDS},
  {"Arm Neoverse", PFFFT_CPU_ARM, 0x41, 0xd4f, 0xd4f, NEOVERSE_THRESHOLDS},
  {"Arm Neoverse", PFFFT_CPU_ARM, 0x41, 0xd83, 0xd84, NEOVERSE_THRESHOLDS},
  {"Arm Neoverse", PFFFT_CPU_ARM, 0x41, 0xd8e, 0xd8e, NEOVERSE_THRESHOLDS},
  {"Microsoft Cobalt 100", PFFFT_CPU_ARM, 0x6d, 0xd49, 0xd49, NEOVERSE_N2_THRESHOLDS},
  /* Arm's Cortex-A, Cortex-X and C1 cores, as in phones. The part numbers are from cputype.h in
     Linux. Only the Cortex-A78 was measured in full. With whole-line stores, it does not have to
     read a line from memory before it writes a part of it. Real transforms with 25 or more leaf
     blocks sweep once per level, and complex transforms always do so, because a single sweep for
     all levels is slower there. Cores that can only run 32-bit code, such as the Cortex-A7, get
     these rows too. In 32-bit builds, ARM_WHOLE_LINES above has other values. */
  {"Arm Cortex", PFFFT_CPU_ARM, 0x41, 0xc00, 0xd0b, CORTEX_THRESHOLDS},
  {"Arm Cortex", PFFFT_CPU_ARM, 0x41, 0xd0d, 0xd3f, CORTEX_THRESHOLDS},
  {"Arm Cortex", PFFFT_CPU_ARM, 0x41, 0xd41, 0xd48, CORTEX_THRESHOLDS},
  {"Arm Cortex", PFFFT_CPU_ARM, 0x41, 0xd4a, 0xd4e, CORTEX_THRESHOLDS},
  {"Arm Cortex", PFFFT_CPU_ARM, 0x41, 0xd80, 0xd82, CORTEX_THRESHOLDS},
  {"Arm Cortex", PFFFT_CPU_ARM, 0x41, 0xd85, 0xd8d, CORTEX_THRESHOLDS},
  {"Arm C1", PFFFT_CPU_ARM, 0x41, 0xd90, 0xd90, CORTEX_THRESHOLDS},
  /* All other Arm CPUs. On Android they get the thresholds of the phones, elsewhere those of the
     servers. */
#if defined(__ANDROID__)
  {"Arm, other (Android)", PFFFT_CPU_ARM, 0, 0, 0xFFFFFFFF, CORTEX_THRESHOLDS},
#else
  {"Arm, other", PFFFT_CPU_ARM, 0, 0, 0xFFFFFFFF, NEOVERSE_THRESHOLDS},
#endif

#elif PFFFT_CPU_BUILD == PFFFT_CPU_RISCV
  /* ---- RISC-V ---- */

  /* The SpacemiT X60, the core of the K1 (Banana Pi F3) and of the M1. It has 32 KiB of L1 data
     cache, and four cores share an L2 of 512 KiB. The memory is slow. So a split makes transforms
     faster already from about a third of the L2 on. Whole-line stores do so from half of the L1 on,
     and more than on any other CPU that was measured. Split complex transforms always sweep once
     per level.

     Complex transforms below 512 KiB are faster with eight lanes and no split than with four lanes
     and a split. Real transforms are not. So they have eight lanes only up to the split limit.

     Other RISC-V CPUs get the last row of the table. None of them was measured. */
  {"SpacemiT X60", PFFFT_CPU_RISCV, 0x710, 0x58000001, 0x58000001,
   BYTES(192 * KIB), BYTES(192 * KIB), NEVER, NEVER, BYTES(32 * KIB), BYTES(16 * KIB), BYTES(16 * KIB), NEVER, BLOCKS(0), WIDE_ROWS, WIDE_RI, BYTES(512 * KIB - 1), NO_SPLIT_RADIX8},
#endif

  /* ---- All other CPUs ---- */
  {"other", PFFFT_CPU_OTHER, 0, 0, 0xFFFFFFFF,
   BYTES(8 * MIB), BYTES(8 * MIB), NEVER, NEVER, BYTES(32 * KIB), NEVER, NEVER, NEVER, NEVER, WIDE_ROWS, WIDE_RI, EIGHT_LANES, NO_SPLIT_RADIX8},
};

#endif /* PFFFT_TUNING_H */
