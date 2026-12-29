/* Copyright (c) 2013 Julien Pommier
   Copyright (c) 2020 Hayati Ayguen
   Copyright (c) 2020 Dario Mambro
   Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
   Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
   SPDX-License-Identifier: NCL */

/*
  The thresholds that pffft_new_setup() takes on each kind of CPU
  (pffft_tuning_t in pffft_types.h), as pffft_default_tuning() picks them.

  pffft_common.c includes this file, identifies the CPU at run time and
  takes the first row of the table below that matches it:
  - x86: the vendor of cpuid leaf 0 and family << 8 | model of leaf 1,
    e.g. 0x1901 for an AMD Zen 3 EPYC (family 0x19, model 0x01). The cache
    sizes come from cpuid (leaf 4, or 0x8000001D on AMD and Hygon).
  - Arm: the implementer and the part number of the MIDR register of the
    fastest core (Linux and Android: /proc/cpuinfo, Windows: the registry),
    e.g. implementer 0x41 (Arm) and part 0xd49 (Neoverse N2). The cache
    sizes come from /sys/devices/system/cpu on Linux, which Android often
    hides from apps. Apple's chips match implementer 0x61 (sysctl gives
    their caches, no part number).
  - 64-bit RISC-V: mvendorid and the low 32 bits of marchid of the first
    core (Linux: /proc/cpuinfo), e.g. vendor 0x710 (SpacemiT) and 0x58000001
    (X60). The cache sizes come from /sys/devices/system/cpu.
  pffft_cpu_describe() prints what it found, and which row matched.

  Each threshold is a size of one array of the transform. It is either a
  number of bytes, BYTES(b), or a fraction of a cache,
  CACHE(level, num, den, b): num/den of the L1 data cache (level 1), the L2
  (2) or the L3 (3) of a core (of its cluster or CCD where they share one),
  and b where that size is unknown.
  split_level_sweeps_min_real and split_level_sweeps_min_complex are the
  exceptions: they count leaf blocks of a split transform, BLOCKS(n).
  NEVER is (size_t)-1: never split, never prefetch, never sweep level by
  level. KIB (1024 bytes) and MIB (1048576 bytes) make sizes readable:
  BYTES(8 * MIB), CACHE(1, 1, 2, 24 * KIB).

  To add a CPU, see "How to measure and choose" in docs/tuning.md, which
  also has the measurements behind the values. A new row goes above the
  rows that match the CPU now.
*/

#ifndef PFFFT_TUNING_H
#define PFFFT_TUNING_H

#include <stddef.h> /* for size_t */

/* the kind of CPU (cpu_info.arch, tuning_row.arch) */
#define PFFFT_CPU_OTHER 0
#define PFFFT_CPU_X86   1
#define PFFFT_CPU_ARM   2
#define PFFFT_CPU_RISCV 3

/* x86 vendors; Arm's are the implementer codes of the MIDR, RISC-V's the values of mvendorid */
#define X86_INTEL 1
#define X86_AMD   2
#define X86_HYGON 3

/* A threshold: bytes, or num/den of the cache of a level (1 to 3), bytes
   where that size is unknown */
typedef struct tuning_rule {
  unsigned char level, num, den;
  size_t bytes;
} tuning_rule;

#define BYTES(b)          {0, 0, 1, (size_t)(b)}
#define CACHE(l, n, d, b) {(l), (n), (d), (size_t)(b)}
#define NEVER             BYTES((size_t)-1)
#define BLOCKS(n)         BYTES(n) /* a number of blocks (split_level_sweeps_min_*), not bytes */

/* sizes for BYTES and CACHE: BYTES(8 * MIB) */
#define KIB ((size_t)1 << 10)
#define MIB ((size_t)1 << 20)

/* vendor 0 matches any; id_min and id_max are the first and last id that match */
typedef struct tuning_row {
  const char *name;
  int arch;
  unsigned vendor, id_min, id_max;
  tuning_rule split_max_real, split_max_complex, prefetch_min_real, prefetch_min_complex, radix6_max,
      whole_lines_min_real, whole_lines_min_complex, split_level_sweeps_min_real, split_level_sweeps_min_complex,
      wide_rows_min_real, wide_rows_min_complex, wide_rows_max_real, wide_rows_max_complex, wide_ri_min_complex,
      wide_ri4_max_complex, wide_ri6_max_complex, wide_ri8_max_complex, eight_lanes_max_complex;
} tuning_row;

/* Whole-line stores in 32-bit builds. The loops that store two elements per
   step hold twice the vectors of the plain ones. 32-bit Arm has 16 vector
   registers and 32-bit x86 has 8, so the loops spill to the stack.
   - 32-bit Arm: real transforms never take them. Complex ones take them from
     1 MiB on with GCC. With Clang they never do: its loop takes more
     instructions than two steps of the plain loop.
   - 32-bit x86: never (not measured).
   The rows that take whole-line stores give their thresholds through these
   macros. */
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

/* The row kernels of single precision at 256 bits on x86-64 (L::has_wide in
   fft/layout.hpp; wide_rows_min_* and wide_rows_max_*). They hold two
   rows of four lanes in a register, and so keep 16 streams going (8 in, 8
   out), twice as many as the four-lane loop. Beyond the L1 cache, that many
   streams fill the store buffer. So the limit is 32 KiB. Where whole-line
   stores start at 32 KiB, those run at that size instead. */
#define WIDE_ROWS_MAX BYTES(32 * KIB), BYTES(32 * KIB)
#define WIDE_ROWS BYTES(0), BYTES(0), WIDE_ROWS_MAX

/* The [re | im] kernels of single precision at 256 bits on x86-64 (the last
   pass of complex transforms, radix 4, 6 or 8; L::has_wide in
   fft/layout.hpp): from 640 bytes on (complex N = 80, the smallest
   array above 512 bytes), without an upper limit. In smaller arrays their
   256-bit loads read what the pass before has just written with 128-bit
   stores, and the CPU cannot forward that from the store buffer. */
#define WIDE_RI BYTES(640), NEVER, NEVER, NEVER

/* AMD Zen 3 and Intel's Ice Lake server cores: real transforms take the row
   kernels from 4 KiB (1024 points) on, as shorter ones lose with them.
   Complex transforms have no lower limit. */
#define ZEN3_WIDE_ROWS BYTES(4 * KIB), BYTES(0), WIDE_ROWS_MAX

/* No row kernels, on CPUs whose cores execute a 256-bit vector operation as
   two 128-bit halves: AMD Zen 1 and Zen+ (family 0x17, models 0x00-0x2F),
   Hygon (Zen 1) and Intel's chips with E-cores only (the Xeons Sierra
   Forest 0xaf, Grand Ridge 0xb6 and Clearwater Forest 0xdd, and Alder
   Lake-N 0xbe, e.g. N100). There, two rows per register are no faster than
   two four-lane loops, and keep twice the streams going. None of these CPUs
   was measured. The [re | im] kernels run there too. */
#define NO_WIDE_ROWS NEVER, NEVER, WIDE_ROWS_MAX

/* Eight lanes (make_setup() in fft/api.hpp): complex transforms of multiples of
   64 points with eight floats (AVX2, or RISC-V with 256-bit registers) or
   doubles (AVX-512) per vector, at every length up to the split limit. Some
   Xeons lose with them at a few lengths in double precision. A lower limit
   would lose more: at other lengths, and in single precision, which has the
   same limit. The CPUs of NO_WIDE_ROWS never take them: the 8x8 transposes
   need twice the shuffles of two 4x4 ones there.
   On RISC-V, real transforms of multiples of 128 points take them too, up to
   the smaller of this limit and split_max_real. */
#define EIGHT_LANES NEVER
#define NO_EIGHT_LANES BYTES(0)

/* The thresholds that several rows share. Two values in a line are for real
   and for complex transforms. */
#define XEON_THRESHOLDS(split_max_complex) \
  BYTES(1 * MIB), split_max_complex,                   /* split_max */ \
  CACHE(1, 1, 2, 24 * KIB), CACHE(1, 1, 2, 24 * KIB),  /* prefetch_min */ \
  BYTES(32 * KIB),                                     /* radix6_max */ \
  X86_WHOLE_LINES(BYTES(32 * KIB), NEVER),             /* whole_lines_min */ \
  NEVER, NEVER,                                        /* split_level_sweeps_min */ \
  WIDE_ROWS, WIDE_RI, EIGHT_LANES
#define E_CORE_THRESHOLDS \
  BYTES(1 * MIB), BYTES(1 * MIB),                      /* split_max */ \
  CACHE(1, 1, 2, 24 * KIB), CACHE(1, 1, 2, 24 * KIB),  /* prefetch_min */ \
  BYTES(32 * KIB),                                     /* radix6_max */ \
  NEVER, NEVER,                                        /* whole_lines_min */ \
  NEVER, NEVER,                                        /* split_level_sweeps_min */ \
  NO_WIDE_ROWS, WIDE_RI, NO_EIGHT_LANES
#define NEOVERSE_THRESHOLDS \
  NEVER, BYTES(8 * MIB),  /* split_max */ \
  NEVER, NEVER,           /* prefetch_min */ \
  BYTES(32 * KIB),        /* radix6_max */ \
  NEVER, NEVER,           /* whole_lines_min */ \
  NEVER, NEVER,           /* split_level_sweeps_min */ \
  WIDE_ROWS, WIDE_RI, EIGHT_LANES
#define CORTEX_THRESHOLDS \
  BYTES(256 * KIB), BYTES(256 * KIB),                   /* split_max */ \
  NEVER, NEVER,                                         /* prefetch_min */ \
  BYTES(32 * KIB),                                      /* radix6_max */ \
  ARM_WHOLE_LINES(BYTES(128 * KIB), BYTES(128 * KIB)),  /* whole_lines_min */ \
  BLOCKS(25), BLOCKS(0),                                /* split_level_sweeps_min */ \
  WIDE_ROWS, WIDE_RI, EIGHT_LANES
/* Without the row kernels and the eight lanes, in which the rows of AMD Zen
   differ */
#define ZEN_THRESHOLDS \
  BYTES(10 * MIB), BYTES(8 * MIB),  /* split_max */ \
  NEVER, NEVER,                     /* prefetch_min */ \
  BYTES(32 * KIB),                  /* radix6_max */ \
  NEVER, NEVER,                     /* whole_lines_min */ \
  NEVER, BLOCKS(25)                 /* split_level_sweeps_min */

static const tuning_row tuning_rows[] = {
  /* ---- x86 ----
     AMD Zen 1 to 5 (families 0x17 to 0x1A) and Hygon (Zen 1) split late, as
     their L3 is fast. Prefetches and whole-line stores cost them time. Complex
     transforms sweep level by level from 25 leaf blocks on: with so many, one
     sweep over all the levels of a split is slower. Zen 3 has rows of its own
     for the row kernels (ZEN3_WIDE_ROWS), and Zen 1 and Hygon have neither row
     kernels nor eight lanes (NO_WIDE_ROWS, NO_EIGHT_LANES). */
  {"AMD Zen 3", PFFFT_CPU_X86, X86_AMD, 0x1900, 0x190F, ZEN_THRESHOLDS, ZEN3_WIDE_ROWS, WIDE_RI, EIGHT_LANES},
  {"AMD Zen 3", PFFFT_CPU_X86, X86_AMD, 0x1920, 0x195F, ZEN_THRESHOLDS, ZEN3_WIDE_ROWS, WIDE_RI, EIGHT_LANES},
  {"AMD Zen 1", PFFFT_CPU_X86, X86_AMD, 0x1700, 0x172F, ZEN_THRESHOLDS, NO_WIDE_ROWS, WIDE_RI, NO_EIGHT_LANES},
  {"AMD Zen", PFFFT_CPU_X86, X86_AMD, 0x1700, 0x1FFF, ZEN_THRESHOLDS, WIDE_ROWS, WIDE_RI, EIGHT_LANES},
  {"Hygon Dhyana", PFFFT_CPU_X86, X86_HYGON, 0x1800, 0x18FF, ZEN_THRESHOLDS, NO_WIDE_ROWS, WIDE_RI, NO_EIGHT_LANES},
  /* Intel Ice Lake server cores (Xeon 8370C, model 0x6a; and 0x6c). Unlike
     the later Xeons below, complex transforms prefetch only from 1 MiB on, and
     take whole-line stores. The row kernels as on Zen 3. */
  {"Intel Ice Lake server", PFFFT_CPU_X86, X86_INTEL, 0x066a, 0x066c,
   BYTES(1 * MIB), BYTES(1 * MIB), CACHE(1, 1, 2, 24 * KIB), BYTES(1 * MIB), BYTES(32 * KIB), X86_WHOLE_LINES(BYTES(32 * KIB), BYTES(32 * KIB)), NEVER, NEVER, ZEN3_WIDE_ROWS, WIDE_RI, EIGHT_LANES},
  /* Intel's server cores from Sapphire Rapids on (models 0x8f, 0xad, 0xae and
     0xcf). Prefetches pay from half the L1 data cache on. Only real transforms
     gain from whole-line stores. The threshold of 1 MiB - 1 splits complex
     arrays of exactly 1 MiB too, which gains on model 0xad (Xeon 6975P-C) and
     loses on 0xcf. Model 0xae was not measured. */
  {"Intel Xeon", PFFFT_CPU_X86, X86_INTEL, 0x068f, 0x068f, XEON_THRESHOLDS(BYTES(1 * MIB))},
  {"Intel Xeon", PFFFT_CPU_X86, X86_INTEL, 0x06ad, 0x06ae, XEON_THRESHOLDS(BYTES(1 * MIB - 1))},
  {"Intel Xeon", PFFFT_CPU_X86, X86_INTEL, 0x06cf, 0x06cf, XEON_THRESHOLDS(BYTES(1 * MIB))},
  /* Intel's chips with E-cores only: the last row's thresholds, without the
     row kernels and eight lanes */
  {"Intel Xeon E-cores", PFFFT_CPU_X86, X86_INTEL, 0x06af, 0x06af, E_CORE_THRESHOLDS},
  {"Intel Xeon E-cores", PFFFT_CPU_X86, X86_INTEL, 0x06b6, 0x06b6, E_CORE_THRESHOLDS},
  {"Intel E-cores", PFFFT_CPU_X86, X86_INTEL, 0x06be, 0x06be, E_CORE_THRESHOLDS},
  {"Intel Xeon E-cores", PFFFT_CPU_X86, X86_INTEL, 0x06dd, 0x06dd, E_CORE_THRESHOLDS},
  /* Every other x86. A Core i7 did better when it split from 3 MiB on. But
     server Xeons without a row of their own take this row too, and the Xeons
     that were measured lost with 2 MiB and more. So it splits from 1 MiB on. */
  {"x86", PFFFT_CPU_X86, 0, 0, 0xFFFFFFFF,
   BYTES(1 * MIB), BYTES(1 * MIB), CACHE(1, 1, 2, 24 * KIB), CACHE(1, 1, 2, 24 * KIB), BYTES(32 * KIB), NEVER, NEVER, NEVER, NEVER, WIDE_ROWS, WIDE_RI, EIGHT_LANES},

  /* ---- Arm ----
     Apple: real transforms take whole-line stores from the size of the L1 data
     cache on (128 KiB). Complex ones do not gain from them, and sweep level by
     level from 25 leaf blocks on, as on AMD Zen. */
  {"Apple", PFFFT_CPU_ARM, 0x61, 0, 0xFFFFFFFF,
   BYTES(8 * MIB), BYTES(8 * MIB), NEVER, NEVER, BYTES(32 * KIB), BYTES(128 * KIB), NEVER, NEVER, BLOCKS(25), WIDE_ROWS, WIDE_RI, EIGHT_LANES},
  /* Arm Neoverse servers (N1 0xd0c, V1 0xd40, N2 0xd49, V2 0xd4f, V3AE and V3
     0xd83-0xd84, N3 0xd8e; the Cobalt 100 is an N2 by Microsoft) have a large,
     fast system cache: real transforms never split, complex ones from 8 MiB.
     Only the N2 takes whole-line stores: a V3 lost with them, and the other
     cores were not measured. The level sweeps were measured on the N2 alone.
     The best thresholds of the N2 depend on the compiler, so Windows
     (clang-cl) has its own. */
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
  WIDE_ROWS, WIDE_RI, EIGHT_LANES
  {"Arm Neoverse N1", PFFFT_CPU_ARM, 0x41, 0xd0c, 0xd0c, NEOVERSE_THRESHOLDS},
  {"Arm Neoverse", PFFFT_CPU_ARM, 0x41, 0xd40, 0xd40, NEOVERSE_THRESHOLDS},
  {"Arm Neoverse", PFFFT_CPU_ARM, 0x41, 0xd49, 0xd49, NEOVERSE_N2_THRESHOLDS},
  {"Arm Neoverse", PFFFT_CPU_ARM, 0x41, 0xd4f, 0xd4f, NEOVERSE_THRESHOLDS},
  {"Arm Neoverse", PFFFT_CPU_ARM, 0x41, 0xd83, 0xd84, NEOVERSE_THRESHOLDS},
  {"Arm Neoverse", PFFFT_CPU_ARM, 0x41, 0xd8e, 0xd8e, NEOVERSE_THRESHOLDS},
  {"Microsoft Cobalt 100", PFFFT_CPU_ARM, 0x6d, 0xd49, 0xd49, NEOVERSE_N2_THRESHOLDS},
  /* Arm's Cortex-A, Cortex-X and C1 cores (part numbers from Linux's cputype.h),
     as in phones. Only the Cortex-A78 was measured in full. The whole-line
     stores avoid its reads of partly written lines. In 32-bit builds, the only
     ones that 32-bit cores such as the Cortex-A7 run, ARM_WHOLE_LINES (above)
     applies. Real transforms sweep level by level from 25 leaf blocks on, and
     complex ones always: there, one sweep over all the levels of a split is
     slower. */
  {"Arm Cortex", PFFFT_CPU_ARM, 0x41, 0xc00, 0xd0b, CORTEX_THRESHOLDS},
  {"Arm Cortex", PFFFT_CPU_ARM, 0x41, 0xd0d, 0xd3f, CORTEX_THRESHOLDS},
  {"Arm Cortex", PFFFT_CPU_ARM, 0x41, 0xd41, 0xd48, CORTEX_THRESHOLDS},
  {"Arm Cortex", PFFFT_CPU_ARM, 0x41, 0xd4a, 0xd4e, CORTEX_THRESHOLDS},
  {"Arm Cortex", PFFFT_CPU_ARM, 0x41, 0xd80, 0xd82, CORTEX_THRESHOLDS},
  {"Arm Cortex", PFFFT_CPU_ARM, 0x41, 0xd85, 0xd8d, CORTEX_THRESHOLDS},
  {"Arm C1", PFFFT_CPU_ARM, 0x41, 0xd90, 0xd90, CORTEX_THRESHOLDS},
  /* other Arm CPUs: on Android as the phones, elsewhere as the servers */
#if defined(__ANDROID__)
  {"Arm, other (Android)", PFFFT_CPU_ARM, 0, 0, 0xFFFFFFFF, CORTEX_THRESHOLDS},
#else
  {"Arm, other", PFFFT_CPU_ARM, 0, 0, 0xFFFFFFFF, NEOVERSE_THRESHOLDS},
#endif

  /* ---- RISC-V ----
     SpacemiT X60 (the K1 of the Banana Pi F3, and the M1): 32 KiB of L1 data
     cache, and an L2 of 512 KiB for four cores. The memory is slow, so splits
     pay from about a third of the L2 on. The whole-line stores pay from half
     the L1 on, more than on any other CPU measured. Complex transforms always
     sweep level by level. Below 512 KiB, complex transforms with eight lanes
     and no split are faster than those with four lanes and a split. Real ones
     are not, so they take eight lanes up to the split limit only. Other
     RISC-V CPUs take the last row: none was measured. */
  {"SpacemiT X60", PFFFT_CPU_RISCV, 0x710, 0x58000001, 0x58000001,
   BYTES(192 * KIB), BYTES(192 * KIB), NEVER, NEVER, BYTES(32 * KIB), BYTES(16 * KIB), BYTES(16 * KIB), NEVER, BLOCKS(0), WIDE_ROWS, WIDE_RI, BYTES(512 * KIB - 1)},

  /* ---- anything else ---- */
  {"other", PFFFT_CPU_OTHER, 0, 0, 0xFFFFFFFF,
   BYTES(8 * MIB), BYTES(8 * MIB), NEVER, NEVER, BYTES(32 * KIB), NEVER, NEVER, NEVER, NEVER, WIDE_ROWS, WIDE_RI, EIGHT_LANES},
};

#endif /* PFFFT_TUNING_H */
