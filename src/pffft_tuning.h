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
  pffft_cpu_describe() prints what it found, and which row matched.

  Each threshold is either a number of bytes, BYTES(b), or a fraction of
  a cache, CACHE(level, num, den, b): num/den of the L1 data cache
  (level 1), the L2 (2) or the L3 (3) of a core (of its cluster or CCD
  where they share one), and b where that size is unknown. The last two
  count leaf blocks of a split transform instead, BLOCKS(n). NEVER is
  (size_t)-1: never split, never prefetch, never sweep level by level. KIB (1024 bytes) and MIB
  (1048576 bytes) make sizes readable: BYTES(8 * MIB), CACHE(1, 1, 2, 24 * KIB).

  To add a CPU: measure it with benchmarks/tune.py, which sweeps every
  threshold in one build and prints the row to add, and put that row
  above the rows that would match it now. Before a pull request, please
  run tune.py twice and give both outputs: a row should rest on more
  than one run, and the rows below say which machines they rest on.
*/

#ifndef PFFFT_TUNING_H
#define PFFFT_TUNING_H

#include <stddef.h> /* for size_t */

/* the kind of CPU (cpu_info.arch, tuning_row.arch) */
#define PFFFT_CPU_OTHER 0
#define PFFFT_CPU_X86   1
#define PFFFT_CPU_ARM   2

/* x86 vendors; Arm's are the implementer codes of the MIDR */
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

typedef struct tuning_row {
  const char *name;
  int arch;
  unsigned vendor, id_min, id_max;
  tuning_rule split_max_real, split_max_complex, prefetch_min_real, prefetch_min_complex, radix6_max,
      whole_lines_min_real, whole_lines_min_complex, split_level_sweeps_min_real, split_level_sweeps_min_complex,
      wide_rows_min_real, wide_rows_min_complex, wide_rows_max_real, wide_rows_max_complex, wide_ri_min_complex,
      wide_ri4_max_complex, wide_ri6_max_complex, wide_ri8_max_complex, eight_lanes_max_complex;
} tuning_row;

/* The columns (tuning_row):
   name, arch, vendor (0: any), first and last id, then the thresholds
   (bytes per array of the transform):
   split_max_real, split_max_complex, prefetch_min_real, prefetch_min_complex,
   radix6_max, whole_lines_min_real, whole_lines_min_complex; then
   split_level_sweeps_min_real and split_level_sweeps_min_complex, numbers
   of leaf blocks (BLOCKS(n)); then wide_rows_min_real, wide_rows_min_complex,
   wide_rows_max_real and wide_rows_max_complex (WIDE_ROWS below); then
   wide_ri_min_complex, wide_ri4_max_complex, wide_ri6_max_complex and
   wide_ri8_max_complex (WIDE_RI below); then eight_lanes_max_complex
   (EIGHT_LANES below).
   radix6_max is 32 KiB everywhere: 0, 8, 16 or 64 KiB were not faster on any
   machine measured (Xeon 6975P-C, Core i7-8700B, EPYC 7763, 9V45, Neoverse
   N2, Apple M2: within -1.4 and +0.4% at the real lengths with a factor 3
   from 1536 to 98304).
   split_level_sweeps_min_*: NEVER (one sweep over all the split levels, at
   any number of leaf blocks; real transforms where the leaves' first pass
   has radix 8 or 4) where a row does not say otherwise: against a sweep per
   level, at the default split thresholds, real transforms from 1 MiB on +10
   to +18% (Xeon 6975P-C, Platinum 8573C, Core i7-8700B), +3 to +10% (Apple
   M2), complex ones +0.2 to +21% on Intel (split from 1 MiB). On the EPYCs
   (Zen), whose thresholds leave at most 16 leaf blocks for real transforms
   up to 8388608 points, the split forced to 256 KiB and 1 MiB gave 64 and
   256 blocks: f64 +6 to +19% (7763, 9V45), f32 8388608 alone slower (-0.7
   to -8.7%). Complex transforms from 25 leaf blocks on sweep per level on
   Zen, Hygon and Apple (BLOCKS(25)): at their 8 MiB threshold f64 2764800
   and 3000000 split into 25 (two levels of 5), where one sweep lost 4.5
   and 8.8% (EPYC 7763), 8.4% at 3000000 (9V45) and 4.5 and 1.6% (M2; the
   iPhone 11 Pro gained 2.6 and 0.9%); with 16 (f64 4194304) it gained
   12.2% (9V45), 3.9% (7763) and 7.7% (iPhone; M2 -1.8%), with 9 (f64
   2359296) 2.5 to 7.5%. */
/* Whole-line stores in 32-bit builds. The loops that store two elements
   per step hold twice the vectors of the plain ones, which spill where there
   are few registers: in 32-bit Arm code (16 NEON registers, against 32 on
   arm64), gcc's real radix-4 pass takes 193 instructions per two elements,
   40 of them to the stack, against 76 per element and none without the
   stores; on 32-bit x86 (8 XMM registers) the backward pass goes to the
   stack 84 times per two elements, against 50 on x86-64. The rows that
   take whole-line stores give their thresholds through these macros:
   - 32-bit Arm: real transforms never. In 32-bit code the stores cost real
     transforms on every core measured: Cortex-A55 and Cortex-A78 (MediaTek
     MT6878) up to 10.4 and 10.5% with gcc, 32% and 13.6% with clang;
     Cortex-A7 (Raspberry Pi 2, gcc) up to 12.9 points (f32, n = 32768).
     Complex transforms from 1 MiB on with gcc (against never, from 1 MiB to
     32 MiB: A55 0.0 to +9.8%, A78 +0.9 to +7.3% in f32; from 512 KiB on
     the same as from 1 MiB; from 128 KiB on the A78 lost up to 6.6% and the
     A7 gained, +2.3% on average), never with other compilers: clang's
     loop takes 241 to 249 instructions per two elements against 168 to 188
     for two plain steps, and from 128 KiB on lost up to 26.6% (A55) and
     10.1% (A78).
   - 32-bit x86: never; not measured, as the spills above are larger still. */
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

/* The row kernels of single precision at 256 bits on x86-64 (PF_WIDE in
   pffft_priv_impl.h; wide_rows_min_* and wide_rows_max_*), which keep 16
   streams going (8 in, 8 out) where the four-lane loop keeps 8: from the
   smallest arrays up to 32 KiB (complex N up to 4096, real up to 8192;
   where whole-line stores start at 32 KiB, they take that size).
   Beyond L1 they fill the store buffer: without a limit, complex transforms
   from 6144 to 65536 points lost 4 to 18% against 32 KiB with gcc and clang
   on a Xeon 6975P-C, 5 to 11% with clang-cl on a Xeon Platinum 8573C and up
   to 16% on a Core i7-8700B, and changed by -18 to +7% on the EPYCs 7763,
   9V74 and 9V45. 16 KiB lost 1 to 15% at complex 3072 and 4 to 12% at real
   6144 everywhere (at complex 4096 it gained 1.5 to 4.2% on the two Xeons
   with gcc, clang and clang-cl, and lost 1.2 to 19% elsewhere).
   Built with MSVC (not clang-cl), whose four-lane loops are slower, they
   take arrays up to 256 KiB (WIDE_ROWS_MAX). Against 32 KiB, on the Xeon
   Platinum 8573C and the EPYCs 7763, 9V74 and 9V45: complex 6144 to 32768
   points (48 to 256 KiB) +5 to +19%, real 12288 to 65536 points +2 to +9%
   on the EPYCs (on the Xeon whole-line stores run there instead). Up to
   1 MiB complex 49152 (384 KiB) gained 6 to 14% too, but from 512 KiB on
   the 7763 and 9V74 lost up to 16% (complex 65536 to 131072, real 131072);
   without a limit they lost 5 to 21% in complex and real transforms up to
   the split threshold. A row's macro of its own where its CPU does
   otherwise. */
#if defined(_MSC_VER) && !defined(__clang__)
#  define WIDE_ROWS_MAX BYTES(256 * KIB), BYTES(256 * KIB)
#else
#  define WIDE_ROWS_MAX BYTES(32 * KIB), BYTES(32 * KIB)
#endif
#define WIDE_ROWS BYTES(0), BYTES(0), WIDE_ROWS_MAX

/* The [re | im] kernels of single precision at 256 bits on x86-64 (the last
   pass of complex transforms, radix 4, 6 or 8; PF_WIDE in
   pffft_priv_impl.h; wide_ri_min_complex, wide_ri4_max_complex,
   wide_ri6_max_complex and wide_ri8_max_complex): from 640 bytes (complex
   N = 80, the smallest array above 512 bytes) with no upper limit. In
   arrays of 512 bytes and less their 256-bit loads read what the sweep or
   pass before wrote with 128-bit stores, still in the store buffer, and
   cannot be forwarded: 8 to 11 blocked loads per transform at complex
   N = 32 to 64 on a Xeon 6975P-C, which made N = 32 16% slower. At N = 96
   (768 bytes) they won despite a few. A row's macro of its own where its
   CPU does otherwise. */
#define WIDE_RI BYTES(640), NEVER, NEVER, NEVER

/* AMD Zen: real transforms take the row kernels from 4 KiB (1024 points) on
   Zen 3 (family 0x19, models 0x00-0x0F and 0x20-0x5F) with any compiler,
   and on the other Zen built with MSVC (not clang-cl). With them against
   without them at real 256, 384, 512 and 768:
   - EPYC 7763 (Zen 3, 0x1901): -15.4, -5.7, -1.9 and -3.0% (MSVC), -6.8,
     -2.7, -0.5 and -1.8% (clang-cl), -1.7, -5.6, -4.3 and -2.0% (clang on
     Linux; gcc has no real row kernels); from 1024 to 4096 up to +10.4%
     (MSVC), +8.7% (clang-cl) and +9.8% (clang), but for 1152 (+0.6, 0.0
     and -1.1%);
   - EPYC 9V74 (Zen 4, 0x1911): MSVC -6.6 (256) and +1.8 to +2.9%; clang-cl
     +2.8 to +5.0%;
   - EPYC 9V45 (Zen 5, 0x1A02): MSVC -17.3, +2.9, +1.9 and -9.6%; clang-cl
     +3.5 to +7.1%, clang (Linux) +2.0 to +4.9%.
   Complex transforms keep 0: below 4 KiB the 7763 changed by -1.1 to +0.4%
   with clang and clang-cl and gained with MSVC and gcc. */
#define ZEN3_WIDE_ROWS BYTES(4 * KIB), BYTES(0), WIDE_ROWS_MAX
#if defined(_MSC_VER) && !defined(__clang__)
#  define ZEN_WIDE_ROWS ZEN3_WIDE_ROWS
#else
#  define ZEN_WIDE_ROWS WIDE_ROWS
#endif

/* No row kernels, on CPUs whose cores execute 256-bit vector operations as
   two 128-bit halves: AMD Zen 1 and Zen+ (family 0x17, models 0x00-0x2F),
   Hygon (Zen 1) and Intel's E-core-only chips (the Xeons Sierra Forest
   0xaf, Grand Ridge 0xb6 and Clearwater Forest 0xdd, and Alder Lake-N
   0xbe, e.g. N100). None of them was measured. There,
   two rows per register execute no faster than two four-lane loops and
   keep twice the streams going: llvm-mca's Zen 1 model puts the radix-4
   row loops at 16.1 to 17.6 cycles per butterfly against 13.6 to 15.9 for
   the four-lane loops (gcc and clang; its Zen 2 model 11.9 to 12.6
   against 13.3 to 14.6). llvm-mca has no model of Intel's E-cores; their
   row rests on the same reasoning. The [re | im] passes are built in and
   run there too: the Zen 1 model puts them at 7% fewer to 14% more cycles
   than the four-lane loops. */
#define NO_WIDE_ROWS NEVER, NEVER, WIDE_ROWS_MAX
/* The eight-lane copy of x86-64 (eight_lanes_max_complex; PF_TWIN in
   pffft_priv_impl.h): complex transforms of multiples of 64 points with
   eight floats (AVX2) or doubles (AVX-512) per vector, wherever they are not
   split. Against eight_lanes_max_complex = 0, at those lengths: single
   precision +24 to +48% on average per machine (Core i7-8700B to EPYC 9V74),
   double precision +10 to +37% (EPYC 9V74 to 9V45). In double precision the
   Xeons 6975P-C and Platinum 8573C lost 2 to 10% at 7 lengths from 32 KiB
   to 1 MiB, mostly where eight lanes need as many passes as four; one
   limit serves both precisions, as a lower one for double would also drop
   its gains there (up to +15% where eight lanes save a pass). Not on the
   cores that execute 256-bit operations as two 128-bit halves (the rows
   of NO_WIDE_ROWS), where its 8x8 transposes take twice the shuffles of
   two 4x4 ones; none of them was measured. */
#define EIGHT_LANES NEVER
#define NO_EIGHT_LANES BYTES(0)

/* the thresholds of the AMD Zen rows (see there) up to the row kernels */
#define ZEN_THRESHOLDS \
  BYTES(10 * MIB), BYTES(8 * MIB), NEVER, NEVER, BYTES(32 * KIB), NEVER, NEVER, NEVER, BLOCKS(25)

static const tuning_row tuning_rows[] = {
  /* ---- x86 ----
     AMD Zen 1 to 5 (families 0x17 to 0x1A) and Hygon (Zen 1), Zen 1/Zen+
     and Zen 3 in rows of their own (the row kernels, NO_WIDE_ROWS,
     ZEN3_WIDE_ROWS and ZEN_WIDE_ROWS, are the only difference): splitting from
     8 MiB, as their L3 is fast. At n = 65536 to 4194304 against never splitting,
     the best of 256 KiB to 16 MiB (EPYC 7763 Zen 3 with MSVC, 9V74 Zen 4, 9V45
     Zen 5: +7.0, +10.3, +7.9%; 1 MiB +2.8, +8.4, +3.0%). Real transforms from
     10 MiB: real arrays of more than 8 and up to 10 MiB (f32 2359296 to
     2621440 points, f64 1179648 and 1310720) ran up to 15% faster unsplit.
     Against 8 MiB, with each threshold taking the measured time of the swept
     thresholds of the same split depth: 7763 +0.40, 9V74 +0.08, 9V45 +0.45%
     from 65536 points on, no length whose depth changes slower, and the same in
     an earlier sweep. On the 9V45 and 9V74, thresholds of 10.67 MiB (a third
     of the L3 of a CCD) and more lost 6 and 12 to 14% at f32 real 2764800
     (10.55 MiB), which gains from splitting there; the 7763 was 1% faster
     unsplit at that length and did slightly better with 12 MiB (+0.52%), so
     the cap of 10 MiB comes from the other two. Splitting in place moves
     the complex edge up (to 12-15 MiB) but not the real one, so it is a size
     rather than a fraction of the L3. Complex transforms stay at 8 MiB: 10 MiB
     cost the 9V74 0.36% (f64 655360 14%). No prefetches: they cost
     the 7763 4 to 9% from 4K to 64K points (#129, 2026 sweep).
     No whole-line stores: against never, the EPYC 7763 (Zen 3) lost 4.6 to 8.2%
     (f32 real) and 2 to 3.9% (f32 complex) at every length from 4096 to
     4194304; the 9V45 (Zen 5) lost up to 3.5% below 1 MiB, and with them from
     1 MiB on was 1.2% slower than never on average over n = 8192 to 4194304
     (f32 real); the 9V74 (Zen 4) gained 0.3% that way. */
  {"AMD Zen 3", PFFFT_CPU_X86, X86_AMD, 0x1900, 0x190F, ZEN_THRESHOLDS, ZEN3_WIDE_ROWS, WIDE_RI, EIGHT_LANES},
  {"AMD Zen 3", PFFFT_CPU_X86, X86_AMD, 0x1920, 0x195F, ZEN_THRESHOLDS, ZEN3_WIDE_ROWS, WIDE_RI, EIGHT_LANES},
  {"AMD Zen 1", PFFFT_CPU_X86, X86_AMD, 0x1700, 0x172F, ZEN_THRESHOLDS, NO_WIDE_ROWS, WIDE_RI, NO_EIGHT_LANES},
  {"AMD Zen", PFFFT_CPU_X86, X86_AMD, 0x1700, 0x1FFF, ZEN_THRESHOLDS, ZEN_WIDE_ROWS, WIDE_RI, EIGHT_LANES},
  {"Hygon Dhyana", PFFFT_CPU_X86, X86_HYGON, 0x1800, 0x18FF, ZEN_THRESHOLDS, NO_WIDE_ROWS, WIDE_RI, NO_EIGHT_LANES},
  /* Intel Ice Lake server cores (Xeon 8370C, model 0x6a; and 0x6c): complex
     transforms prefetch only from 1 MiB on. Prefetching them from 24 KiB on cost
     f32 complex 2.4% (MSVC; up to 6% at 4K-64K), and never prefetching them cost
     f64 complex up to 3% above 1 MiB; 1 MiB keeps f32 and f64 at their best
     (+0.1 and +0.7% against never). The Xeon 6975P-C, 8573C and Core i7-8700B
     gain from complex prefetches at half their L1 data cache, as for real ones.
     Whole-line stores: real transforms from 32 KiB on, as on the Intel server
     cores below; complex ones too (with gcc on the 8370C, f32 complex from 4096
     to 4194304 points +4.2 to +20.6% against never, except -0.2% at 131072;
     1024 and 2048 points -0.7 and +0.7%). With MSVC the plain
     passes are faster and the stores do not pay: f32 complex lost 1.2 to 1.6%
     at 4096 to 8192 points and was within -1.0 and +3.5% above.
     The row kernels as on Zen 3 (ZEN3_WIDE_ROWS): real transforms only from
     4 KiB. On the 8370C with them against without them at real 256, 384,
     512 and 768: -6.1, -4.5, -0.3 and -0.8% (MSVC), -6.1, -3.2, -2.0 and
     -1.6% (clang-cl); from 1024 to 4096 +1.6 to +14.2% and +0.8 to +14.1%.
     Complex transforms gained from 256 points on wherever the row kernels
     run (+5.5 to +25% and +2.2 to +13%; they do not at 320, 480 and 640
     points, and at 4096 whole-line stores run instead) and changed by -0.9
     to +0.4% below. Measured on Windows only. */
  {"Intel Ice Lake server", PFFFT_CPU_X86, X86_INTEL, 0x066a, 0x066c,
   BYTES(1 * MIB), BYTES(1 * MIB), CACHE(1, 1, 2, 24 * KIB), BYTES(1 * MIB), BYTES(32 * KIB), X86_WHOLE_LINES(BYTES(32 * KIB), BYTES(32 * KIB)), NEVER, NEVER, ZEN3_WIDE_ROWS, WIDE_RI, EIGHT_LANES},
  /* Intel, and every other x86: splitting from 1 MiB (against never splitting,
     n = 65536 to 4194304: Xeon 6975P-C +31.1%, Platinum 8573C +19.5%, 8370C
     +17.3%, Core i7-8700B +14.0%). 512 KiB did as well on average at those
     lengths, but lost 5 to 15% at real arrays of 512 KiB to 1 MiB, mixed radix
     included (f64 real 73728 to 98304, 96000; f32 real 147456 to 192000). The
     prefetches pay from half the L1 data cache on (#129): 24 KiB on the Xeons
     (48 KiB L1d), 16 KiB on the Core i7 (32 KiB, +0.6% from 1024 to 8192 points
     against 24 KiB, f64 real +1.6%).
     The Xeon 6975P-C (model 0xad; 0xae, which shares the row, was not
     measured) splits complex arrays of exactly 1 MiB as well (a threshold of
     1 MiB - 1): f64 complex 65536 and f32 complex 131072 points gained 14%,
     +0.38% on average from 65536 points on with the same reading of the sweep
     as for Zen (and in two earlier sweeps). The Platinum 8573C lost 0.24% that
     way (f32 complex 524288, split once more, 4.4 to 4.8%), so its row keeps
     1 MiB.
     The Core i7-8700B, the only machine measured that takes the last row, was
     2.5% (real) and 1.5% (complex) faster splitting from 3 MiB on. That row
     stays at 1 MiB: server Xeons without a row of their own take it too, and
     the measured ones lost 5 to 11% on average splitting from 2 MiB on (up to
     42% at single lengths).
     Whole-line stores only on Intel's server cores from Sapphire Rapids on
     (models 0x8f, 0xcf, 0xad and 0xae): real transforms from 32 KiB on
     (against never, 32 KiB to 32 MiB: Xeon 6975P-C f32 +0.5 to +6.8%, f64 +2.2
     to +9.9%; Platinum 8573C f32 +1.2 to +5.2%, f64 +3.5 to +15.2%). At 16 KiB
     the 6975P-C lost 5.2% (f32 n = 4096). Complex transforms never: within
     1.2% on the 6975P-C; on the 8573C (f32) +0.1 to -1.8% with gcc and +0.4
     to -1.8% with MSVC from 4096 points on. Other x86 CPUs never: the Core
     i7-8700B (a macOS VM, which reports another model) lost 4.0% in f32 real
     transforms with them on average from 32 KiB to 32 MiB (up to 10 points at
     n = 8192), although its f64 real ones gained 1.7%. */
  {"Intel Xeon", PFFFT_CPU_X86, X86_INTEL, 0x068f, 0x068f,
   BYTES(1 * MIB), BYTES(1 * MIB), CACHE(1, 1, 2, 24 * KIB), CACHE(1, 1, 2, 24 * KIB), BYTES(32 * KIB), X86_WHOLE_LINES(BYTES(32 * KIB), NEVER), NEVER, NEVER, WIDE_ROWS, WIDE_RI, EIGHT_LANES},
  {"Intel Xeon", PFFFT_CPU_X86, X86_INTEL, 0x06ad, 0x06ae,
   BYTES(1 * MIB), BYTES(1 * MIB - 1), CACHE(1, 1, 2, 24 * KIB), CACHE(1, 1, 2, 24 * KIB), BYTES(32 * KIB), X86_WHOLE_LINES(BYTES(32 * KIB), NEVER), NEVER, NEVER, WIDE_ROWS, WIDE_RI, EIGHT_LANES},
  {"Intel Xeon", PFFFT_CPU_X86, X86_INTEL, 0x06cf, 0x06cf,
   BYTES(1 * MIB), BYTES(1 * MIB), CACHE(1, 1, 2, 24 * KIB), CACHE(1, 1, 2, 24 * KIB), BYTES(32 * KIB), X86_WHOLE_LINES(BYTES(32 * KIB), NEVER), NEVER, NEVER, WIDE_ROWS, WIDE_RI, EIGHT_LANES},
  /* Intel's E-core-only chips: the last row's thresholds, no row kernels
     (NO_WIDE_ROWS) */
  {"Intel Xeon E-cores", PFFFT_CPU_X86, X86_INTEL, 0x06af, 0x06af,
   BYTES(1 * MIB), BYTES(1 * MIB), CACHE(1, 1, 2, 24 * KIB), CACHE(1, 1, 2, 24 * KIB), BYTES(32 * KIB), NEVER, NEVER, NEVER, NEVER, NO_WIDE_ROWS, WIDE_RI, NO_EIGHT_LANES},
  {"Intel Xeon E-cores", PFFFT_CPU_X86, X86_INTEL, 0x06b6, 0x06b6,
   BYTES(1 * MIB), BYTES(1 * MIB), CACHE(1, 1, 2, 24 * KIB), CACHE(1, 1, 2, 24 * KIB), BYTES(32 * KIB), NEVER, NEVER, NEVER, NEVER, NO_WIDE_ROWS, WIDE_RI, NO_EIGHT_LANES},
  {"Intel E-cores", PFFFT_CPU_X86, X86_INTEL, 0x06be, 0x06be,
   BYTES(1 * MIB), BYTES(1 * MIB), CACHE(1, 1, 2, 24 * KIB), CACHE(1, 1, 2, 24 * KIB), BYTES(32 * KIB), NEVER, NEVER, NEVER, NEVER, NO_WIDE_ROWS, WIDE_RI, NO_EIGHT_LANES},
  {"Intel Xeon E-cores", PFFFT_CPU_X86, X86_INTEL, 0x06dd, 0x06dd,
   BYTES(1 * MIB), BYTES(1 * MIB), CACHE(1, 1, 2, 24 * KIB), CACHE(1, 1, 2, 24 * KIB), BYTES(32 * KIB), NEVER, NEVER, NEVER, NEVER, NO_WIDE_ROWS, WIDE_RI, NO_EIGHT_LANES},
  {"x86", PFFFT_CPU_X86, 0, 0, 0xFFFFFFFF,
   BYTES(1 * MIB), BYTES(1 * MIB), CACHE(1, 1, 2, 24 * KIB), CACHE(1, 1, 2, 24 * KIB), BYTES(32 * KIB), NEVER, NEVER, NEVER, NEVER, WIDE_ROWS, WIDE_RI, EIGHT_LANES},

  /* ---- Arm ----
     Apple: from 8 MiB (M2: real +10.7%, complex +17.0% against never splitting;
     A13 alike). Complex transforms split from 4 MiB gained 1% at 65536 to 10^6
     points and lost 1 to 5% above, where they split once more (M2 and A13).
     Whole-line stores: real transforms from 128 KiB on, the L1 data cache
     (against never, n = 8192 to 4194304: A13 in the iPhone 11 Pro f32 +1.6%,
     f64 +3.1% on average, up to +2.6 and +5.0%; M2 +0.8 and +1.3%, up to +2.2
     and +3.1%). From 64 KiB on did as well on average, but f64 lost 1.3% (A13)
     and 2.7% (M2) at n = 8192. Complex ones never (A13 +0.3% at best, M2 -0.4
     to 0%). */
  {"Apple", PFFFT_CPU_ARM, 0x61, 0, 0xFFFFFFFF,
   BYTES(8 * MIB), BYTES(8 * MIB), NEVER, NEVER, BYTES(32 * KIB), BYTES(128 * KIB), NEVER, NEVER, BLOCKS(25), WIDE_ROWS, WIDE_RI, EIGHT_LANES},
  /* Arm Neoverse servers (N1 0xd0c, V1 0xd40, N2 0xd49, V2 0xd4f, V3AE and V3
     0xd83-0xd84, N3 0xd8e; the Cobalt 100 is an N2 by Microsoft): a large, fast
     system cache. Real transforms never split (Neoverse N2, Cobalt 100: no
     threshold of 256 KiB to 16 MiB gained), complex ones from 8 MiB (+2.2 and
     +4.3% against never splitting; in a later sweep +1.9 and +1.3%).
     Whole-line stores on the N2: real transforms from 16 KiB on (against
     never, up to 32 MiB: f32 +3.2 to +13.1% from 16 KiB, f64 +1.2 to +17.9%
     from 32 KiB), complex ones from 32 KiB on (f32 +4.0 to +11.5%; f64 within
     0.5%). The thresholds depend on the compiler: with clang-cl the Cobalt 100
     (the same core under Windows, which reports it with Arm's implementer
     code) gained from 64 KiB on for real transforms (f32 +4.5%, f64 +4.2% on
     average up to 32 MiB; at 16 to 60 KiB f32 lost up to 2.3%) and from 1 MiB
     on for complex ones (f32 +3.1%, f64 0; at 32 KiB to 512 KiB f32 lost up to
     2.8%); with MSVC, whole-line stores from 16 KiB on cost f64 real
     transforms 6.5 and 7.0% at 16 and 32 KiB. Complex transforms sweep per
     level on the N2 with gcc and clang: one sweep over all the levels gained
     at most 0.5% (9 leaf blocks) and lost 3.2% with 16 and 5.6 and 3.3% with
     25; with MSVC and clang-cl the Cobalt 100 gained 0.1 to 2.8% with it. The
     other Neoverse cores were not measured. */
#if defined(_MSC_VER) /* MSVC and clang-cl */
#  define NEOVERSE_N2_WHOLE_LINES ARM_WHOLE_LINES(BYTES(64 * KIB), BYTES(1 * MIB))
#  define NEOVERSE_N2_LEVEL_SWEEPS_COMPLEX NEVER
#else
#  define NEOVERSE_N2_WHOLE_LINES ARM_WHOLE_LINES(BYTES(16 * KIB), BYTES(32 * KIB))
#  define NEOVERSE_N2_LEVEL_SWEEPS_COMPLEX BLOCKS(0)
#endif
  {"Arm Neoverse N1", PFFFT_CPU_ARM, 0x41, 0xd0c, 0xd0c,
   NEVER, BYTES(8 * MIB), NEVER, NEVER, BYTES(32 * KIB), NEVER, NEVER, NEVER, NEVER, WIDE_ROWS, WIDE_RI, EIGHT_LANES},
  {"Arm Neoverse", PFFFT_CPU_ARM, 0x41, 0xd40, 0xd40,
   NEVER, BYTES(8 * MIB), NEVER, NEVER, BYTES(32 * KIB), NEVER, NEVER, NEVER, NEVER, WIDE_ROWS, WIDE_RI, EIGHT_LANES},
  {"Arm Neoverse", PFFFT_CPU_ARM, 0x41, 0xd49, 0xd49,
   NEVER, BYTES(8 * MIB), NEVER, NEVER, BYTES(32 * KIB), NEOVERSE_N2_WHOLE_LINES, NEVER, NEOVERSE_N2_LEVEL_SWEEPS_COMPLEX, WIDE_ROWS, WIDE_RI, EIGHT_LANES},
  {"Arm Neoverse", PFFFT_CPU_ARM, 0x41, 0xd4f, 0xd4f,
   NEVER, BYTES(8 * MIB), NEVER, NEVER, BYTES(32 * KIB), NEVER, NEVER, NEVER, NEVER, WIDE_ROWS, WIDE_RI, EIGHT_LANES},
  {"Arm Neoverse", PFFFT_CPU_ARM, 0x41, 0xd83, 0xd84,
   NEVER, BYTES(8 * MIB), NEVER, NEVER, BYTES(32 * KIB), NEVER, NEVER, NEVER, NEVER, WIDE_ROWS, WIDE_RI, EIGHT_LANES},
  {"Arm Neoverse", PFFFT_CPU_ARM, 0x41, 0xd8e, 0xd8e,
   NEVER, BYTES(8 * MIB), NEVER, NEVER, BYTES(32 * KIB), NEVER, NEVER, NEVER, NEVER, WIDE_ROWS, WIDE_RI, EIGHT_LANES},
  {"Microsoft Cobalt 100", PFFFT_CPU_ARM, 0x6d, 0xd49, 0xd49,
   NEVER, BYTES(8 * MIB), NEVER, NEVER, BYTES(32 * KIB), NEOVERSE_N2_WHOLE_LINES, NEVER, NEOVERSE_N2_LEVEL_SWEEPS_COMPLEX, WIDE_ROWS, WIDE_RI, EIGHT_LANES},
  /* Arm's Cortex-A, Cortex-X and C1 cores (part numbers from Linux's cputype.h),
     as in phones: from 256 KiB (MediaTek MT6878, Cortex-A78: real +22.6%,
     complex +21.1% against never splitting, the best of 128 KiB to 16 MiB; at the
     docs' lengths +0.7% against 1 MiB, mixed-radix ones between 256 KiB and 1 MiB
     -0.2%). A Raspberry Pi 2 (Cortex-A7, 32 bits) gained 17.7% (real) and 7.7%
     (complex) at 256 KiB, and 1.3% more at 128 KiB: small in-order cores may
     deserve a row of their own once more of them are measured.
     Whole-line stores: real and complex transforms from 128 KiB on (MT6878,
     Cortex-A78: real f32 +6.8%, f64 +7.8%, complex f32 +13.1%, f64 0 against
     never, the geometric mean over n = 8192 to 4194304). Real ones from 64 KiB
     on did as well on average, but f64 lost 3.5% at n = 8192 and 12288, as on
     Apple's cores. Only the A78 was measured; its reads of partly written lines
     are what these stores avoid. In 32-bit builds, the only ones that 32-bit
     cores such as the Cortex-A7 run, ARM_WHOLE_LINES (above) applies.
     Level sweeps: real transforms with 25 leaf blocks or more, complex ones
     always (MT6878, Cortex-A78, at the 256 KiB split threshold, against a
     sweep per level). One sweep over all the levels gained +2 to +10% on
     real transforms with 4 and 16 blocks, but with 25 (two levels of 5,
     500000) lost f64 4.4% and f32 1.2%, and with 64 and 256 lost
     f32 2621440 3.0%, f64 2097152 6.6 to 7.0% and f64 2621440 5.2% (and
     gained f32 and f64 4194304 +1 to +11%); on complex transforms it lost at
     every split length from 262144 points on, f32 4.8 to 8.4%, f64 1 to
     4.4% and f64 2097152 24.7%. */
  {"Arm Cortex", PFFFT_CPU_ARM, 0x41, 0xc00, 0xd0b,
   BYTES(256 * KIB), BYTES(256 * KIB), NEVER, NEVER, BYTES(32 * KIB), ARM_WHOLE_LINES(BYTES(128 * KIB), BYTES(128 * KIB)), BLOCKS(25), BLOCKS(0), WIDE_ROWS, WIDE_RI, EIGHT_LANES},
  {"Arm Cortex", PFFFT_CPU_ARM, 0x41, 0xd0d, 0xd3f,
   BYTES(256 * KIB), BYTES(256 * KIB), NEVER, NEVER, BYTES(32 * KIB), ARM_WHOLE_LINES(BYTES(128 * KIB), BYTES(128 * KIB)), BLOCKS(25), BLOCKS(0), WIDE_ROWS, WIDE_RI, EIGHT_LANES},
  {"Arm Cortex", PFFFT_CPU_ARM, 0x41, 0xd41, 0xd48,
   BYTES(256 * KIB), BYTES(256 * KIB), NEVER, NEVER, BYTES(32 * KIB), ARM_WHOLE_LINES(BYTES(128 * KIB), BYTES(128 * KIB)), BLOCKS(25), BLOCKS(0), WIDE_ROWS, WIDE_RI, EIGHT_LANES},
  {"Arm Cortex", PFFFT_CPU_ARM, 0x41, 0xd4a, 0xd4e,
   BYTES(256 * KIB), BYTES(256 * KIB), NEVER, NEVER, BYTES(32 * KIB), ARM_WHOLE_LINES(BYTES(128 * KIB), BYTES(128 * KIB)), BLOCKS(25), BLOCKS(0), WIDE_ROWS, WIDE_RI, EIGHT_LANES},
  {"Arm Cortex", PFFFT_CPU_ARM, 0x41, 0xd80, 0xd82,
   BYTES(256 * KIB), BYTES(256 * KIB), NEVER, NEVER, BYTES(32 * KIB), ARM_WHOLE_LINES(BYTES(128 * KIB), BYTES(128 * KIB)), BLOCKS(25), BLOCKS(0), WIDE_ROWS, WIDE_RI, EIGHT_LANES},
  {"Arm Cortex", PFFFT_CPU_ARM, 0x41, 0xd85, 0xd8d,
   BYTES(256 * KIB), BYTES(256 * KIB), NEVER, NEVER, BYTES(32 * KIB), ARM_WHOLE_LINES(BYTES(128 * KIB), BYTES(128 * KIB)), BLOCKS(25), BLOCKS(0), WIDE_ROWS, WIDE_RI, EIGHT_LANES},
  {"Arm C1", PFFFT_CPU_ARM, 0x41, 0xd90, 0xd90,
   BYTES(256 * KIB), BYTES(256 * KIB), NEVER, NEVER, BYTES(32 * KIB), ARM_WHOLE_LINES(BYTES(128 * KIB), BYTES(128 * KIB)), BLOCKS(25), BLOCKS(0), WIDE_ROWS, WIDE_RI, EIGHT_LANES},
  /* other Arm CPUs: on Android as the phones, elsewhere as the servers */
#if defined(__ANDROID__)
  {"Arm, other (Android)", PFFFT_CPU_ARM, 0, 0, 0xFFFFFFFF,
   BYTES(256 * KIB), BYTES(256 * KIB), NEVER, NEVER, BYTES(32 * KIB), ARM_WHOLE_LINES(BYTES(128 * KIB), BYTES(128 * KIB)), BLOCKS(25), BLOCKS(0), WIDE_ROWS, WIDE_RI, EIGHT_LANES},
#else
  {"Arm, other", PFFFT_CPU_ARM, 0, 0, 0xFFFFFFFF,
   NEVER, BYTES(8 * MIB), NEVER, NEVER, BYTES(32 * KIB), NEVER, NEVER, NEVER, NEVER, WIDE_ROWS, WIDE_RI, EIGHT_LANES},
#endif

  /* ---- anything else ---- */
  {"other", PFFFT_CPU_OTHER, 0, 0, 0xFFFFFFFF,
   BYTES(8 * MIB), BYTES(8 * MIB), NEVER, NEVER, BYTES(32 * KIB), NEVER, NEVER, NEVER, NEVER, WIDE_ROWS, WIDE_RI, EIGHT_LANES},
};

#endif /* PFFFT_TUNING_H */
