# Tuning: the choices that depend on the CPU

For someone who changes a threshold, adds a CPU, or wonders why pffft takes one way on one CPU and
another way on the next. The source of the values is the table in
[src/pffft_tuning.h](../src/pffft_tuning.h). This page has the reasons for them and the
measurements. [include/pffft/pffft_types.h](../include/pffft/pffft_types.h) describes the fields for
a program that sets its own.

- [How a setup gets its thresholds](#how-a-setup-gets-its-thresholds)
- [The machines](#the-machines)
- [The thresholds](#the-thresholds)
- [Choices that are the same on all CPUs](#choices-that-are-the-same-on-all-cpus)
- [A library without the code for long transforms](#a-library-without-the-code-for-long-transforms)
- [A library for named lengths](#a-library-for-named-lengths)
- [The shortest transforms](#the-shortest-transforms)
- [How to measure and choose](#how-to-measure-and-choose)

## How a setup gets its thresholds

`pffft_new_setup()` takes the values of `pffft_default_tuning()`. That function identifies the CPU
once per process and takes the first row of the table that matches:

| CPU | Identified by | Cache sizes from |
|---|---|---|
| x86 | vendor, family and model (`cpuid`) | `cpuid` leaf 4, on AMD and Hygon 0x8000001D. None on Intel's hybrid CPUs, whose cores differ |
| Arm, Linux and Android | implementer and part number of the fastest core (`/proc/cpuinfo`) | `/sys/devices/system/cpu`, which Android often hides from apps |
| Arm, Windows | the same (registry) | unknown |
| Apple | the vendor | `sysctl` |
| 64-bit RISC-V, Linux | `mvendorid` and the low 32 bits of `marchid` of the first core (`/proc/cpuinfo`, which containers show even if they refuse `riscv_hwprobe`) | `/sys/devices/system/cpu` |

`pffft_cpu_describe()` tells what was found and which row matched. A CPU without a row gets the last
one of its architecture. On Arm that is the values of the phones on Android, and of the servers
elsewhere. RISC-V CPUs other than the SpacemiT X60 take the last row of the table, with thresholds
that were not measured on RISC-V.

A value is a number of bytes, a fraction of a cache, or never. Bytes are the size of one array of
the transform: N scalars if it is real, 2·N if it is complex. Sizes as fractions of a cache were
tried for the split thresholds, and fitted no better than fixed ones.

Three build options leave code out: `PFFFT_DISABLE_PREFETCH` the prefetches, `PFFFT_DISABLE_WIDE` the
256-bit kernels of single precision on x86-64 and the eight lanes, and
`PFFFT_DISABLE_LONG_TRANSFORMS` [the code that helps only outside the L1
cache](#a-library-without-the-code-for-long-transforms). A default build leaves out most of [the
kernels that no CPU chooses](#kernels-that-no-cpu-chooses).

## The machines

Unless this page says otherwise, the numbers are from November and December 2026, with GCC and
Clang. "+5%" means 5% faster.

| Name here | CPU | Notes |
|---|---|---|
| Xeon 6975P-C | Intel Granite Rapids, 48 KiB L1d | cloud VM |
| Xeon 8573C | Intel Emerald Rapids (Platinum), 48 KiB L1d | cloud VM |
| Xeon 8370C | Intel Ice Lake server (Platinum), 48 KiB L1d | cloud VM |
| i7-8700B | Intel Core, Coffee Lake, 32 KiB L1d | macOS VM, which reports another model |
| EPYC 7763, 9V74, 9V45 | AMD Zen 3, Zen 4, Zen 5 | cloud VMs |
| Neoverse N2 | Arm server core | cloud VM. The Cobalt 100 is the same core under Windows, measured with clang-cl |
| M2, A13 | Apple (MacBook, iPhone 11 Pro) | |
| MT6878 | MediaTek phone: Cortex-A78 and Cortex-A55 | Android |
| Pi 2 | Raspberry Pi 2, Cortex-A7 | 32 bits |
| X60 | SpacemiT K1 (Banana Pi F3): RISC-V, 256-bit vectors, 32 KiB L1d, 512 KiB L2 for four cores | shared board, `-march=rv64gcv_zvl256b`, GCC 14 and Clang 19 |

Some values rest on measurements with Microsoft's compiler (cl.exe), which pffft no longer supports.
They are marked. Measure those again with clang-cl before you rely on them.

## The thresholds

### Splitting: `split_max_real`, `split_max_complex`

A transform whose arrays are larger is split into blocks, which are transformed one after the other
while they are in the cache ([architecture.md](architecture.md#split-transforms)). Only a transform
with three or more passes is split, because each block keeps at least two. Without the split, an f64
complex transform of 2^20 points ran at less than half the speed that short ones have in the L1
cache (M2). The best size differs a lot between CPUs, and not with the cache sizes alone.

| Row | Real | Complex | Measured (against never splitting, unless noted) |
|---|---|---|---|
| Intel, other x86 | 1 MiB | 1 MiB | 65536 to 4194304 points: Xeon 6975P-C +31%, 8573C +20% (cl.exe), 8370C +17% (cl.exe), i7-8700B +14% |
| Ice Lake server (Xeon Platinum 8370C) | 1 MiB | 512 KiB | against 1 MiB, at the lengths that change: f32 +17 to +19% on average (−2 to +42%), f64 +19 to +21% (−1 to +35%) |
| Xeon 6975P-C (models 0xad, 0xae) | 1 MiB | 1 MiB − 1 | splits arrays of exactly 1 MiB too: +14% there |
| Xeon Platinum 8573C (model 0xcf) | 1 MiB | 1 MiB − 1 | against 1 MiB, at the lengths that change: f32 +9 to +12% on average (+4 to +28%), f64 +10 to +13% (−2 to +31%) |
| AMD Zen, Hygon | 10 MiB | 8 MiB | 8 MiB: EPYC 7763 +7.0% (cl.exe), 9V74 +10.3%, 9V45 +7.9% |
| Apple | 8 MiB | 8 MiB | M2: real +10.7%, complex +17.0% |
| Arm Neoverse | never | 8 MiB | complex +1.3 to +4.3%. No size from 256 KiB to 16 MiB gained for real transforms |
| Arm Cortex, C1 | 256 KiB | 256 KiB | MT6878: real +22.6%, complex +21.1% |
| SpacemiT X60 | 192 KiB | 192 KiB | GCC 14, 20480 to 524288 points: real f32 +12%, f64 +20%; complex f32 +15%, f64 +14%. f32 had four lanes at all lengths |

What a change has to beat:

- Intel, 512 KiB: as good on average, except on Ice Lake server. But real arrays of 512 KiB to 1 MiB
  lost 5 to 15%, mostly at mixed-radix lengths (f64 73728 to 98304, f32 147456 to 192000).
- Intel, 1 MiB − 1 on the 6975P-C and 8573C: this depends on the pages. Without radix 8, the lengths
  that it changes gained 4 to 11% with pages of 4 KiB on Linux, and lost 1 to 5% with pages of 2 MiB.
  On Windows they changed by −3 to +0.3%. With [radix 8](#radix-8-in-split-transforms-split_radix8_min_complex),
  only arrays of 1 and 8 MiB depend on it. Arrays of 1 MiB gain 1 to 23% then, with both page sizes.
- Ice Lake server, 512 KiB: +16 to +17% against 1 MiB on Windows too, with pages of 4 KiB. Arrays of
  576 KiB lose 4 to 12%.
- Intel, 2 MiB and more: the Xeons lost 5 to 11% on average, and up to 42% at single lengths. The
  i7-8700B was 2.5% (real) and 1.5% (complex) faster from 3 MiB on, but Xeons without a row of their
  own share its row.
- Zen, 1 MiB: only +2.8% (EPYC 7763, cl.exe), +8.4% (9V74) and +3.0% (9V45) against never splitting.
- Zen, real transforms: arrays of 8 to 10 MiB ran up to 15% faster unsplit. On average, 10 MiB was
  0.40% (7763, cl.exe), 0.08% (9V74) and 0.45% (9V45) better than 8 MiB. With 10.67 MiB and more,
  the 9V45 and 9V74 lost 6 and 12 to 14% at f32 real 2764800. The 7763 alone did better with 12 MiB:
  0.52% (cl.exe).
- Zen, complex transforms with 10 MiB: the 9V74 lost 0.4% on average, and 14% at f64 655360.
- X60: 128, 192 and 256 KiB were within 3% on average, except for complex f64 with 256 KiB (GCC 14,
  5% slower than 192 KiB). 128 KiB lost 15 to 20% at complex f64 10240, against not splitting it.
  512 KiB was 6 to 16% slower than 128 KiB.
- Apple, complex transforms with 4 MiB: +1% up to 10^6 points, −1 to −5% above.
- Cortex, 1 MiB: about the same on average, up to −10% at single lengths. The Pi 2 gained 17.7%
  (real) and 7.7% (complex) at 256 KiB, and 1.3% more at 128 KiB.

### Sweeps of a split transform: `split_level_sweeps_min_real`, `split_level_sweeps_min_complex`

These two count leaf blocks. With fewer blocks, one sweep moves the data through all levels of the
split, and also does a pass of the leaf blocks (real) or the last step (complex). That saves a sweep
over the array per level. But the sweep has a stream of memory accesses per leaf block, and some
cores do not keep up with that many. A real transform whose last pass has a radix other than 4 or 8
always takes a sweep per level.

- Default: never, so always one sweep. Against a sweep per level: real transforms from 1 MiB on +10
  to +18% on Intel, +3 to +10% on the M2. Complex ones +0.2 to +21% on Intel. On Zen, real f64
  transforms gained 6 to 19% even with 64 and 256 blocks (f32 lost up to 8.7% at 8388608 points).
- Zen, Hygon, Apple, complex transforms: per level from 25 blocks on. One sweep over 25 lost up to
  8.8% (EPYC 7763), 8.4% (9V45) and 4.5% (M2), but gained up to 2.6% on the A13. Over 16 it gained
  12.2% (9V45), 3.9% (7763), 7.7% (A13), and lost 1.8% on the M2.
- Neoverse N2, complex transforms: always per level with GCC and Clang. One sweep gained at most
  0.5% and lost 3.2 to 5.6% with 16 and 25 blocks. The Cobalt 100 with clang-cl gained 0.1 to 2.8%,
  so Windows takes one sweep. The other Neoverse cores were not measured, and take the default.
- Cortex, real transforms: per level from 25 blocks on. One sweep gained 2 to 10% with 4 and 16
  blocks, and lost up to 4.4% with 25 and up to 7.0% with 64 and 256 (MT6878). At 4194304 points it
  gained 1 to 11%.
- Cortex, complex transforms: always per level. One sweep lost 4.8 to 8.4% (f32) and 1 to 4.4%
  (f64), and 24.7% at f64 2097152.
- X60, complex transforms: always per level. One sweep took 9% (f32) and 29% (f64) more time on
  average, with splits from 128 KiB on. Real transforms: the default was 1 to 3% faster.

### Prefetches: `prefetch_min_real`, `prefetch_min_complex` (x86)

Out of the L1 cache, the passes wait for their stores: each writes 2 to 8 output streams. On the
Xeon 6975P-C, 40 to 50% of the cycles of a real transform stalled on a full store buffer. So the
passes prefetch each output stream 128 bytes ahead. A prefetch for reading was as good as one for
writing.

- Intel: from half the L1 data cache on. Out of L1, real transforms gained up to 43% and complex
  ones up to 23% (Xeon 6975P-C, 8573C, i7-8700B). In L1 the prefetches cost 0.5 to 5%. On the
  i7-8700B, 16 KiB was 0.6% better than 24 KiB from 1024 to 8192 points.
- Ice Lake server, complex transforms: from 1 MiB on. From 24 KiB on they cost f32 2.4% on average
  and up to 6% from 4096 to 65536 points. Without any, f64 lost up to 3% above 1 MiB. (Windows,
  cl.exe)
- AMD Zen: never. They cost the EPYC 7763 4 to 9% from 4096 to 65536 points.

The first pass of a backward real transform prefetches from half the threshold on: it writes an
array that the transform has not touched yet, and that is often not in the L1 cache. In a split
transform, this is the first pass of each leaf block. That gained 2 to 9% (f64 real 1920 to 2560,
Xeons).

Some code does not have these prefetches (the 256-bit elements below have one of another kind):

- builds whose compiler targets Zen (`-march=znver3`, or `native` on such a CPU);
- complex radix 5: f32 lost up to 2.6% (Xeon 6975P-C), about what f64 gained;
- f64 with eight lanes: 1 to 32% slower with them, at any distance from 128 to 512 bytes (Xeon
  8573C, 24 KiB to 1 MiB). There, each vector is a cache line;
- f64 real radix 3 and 4, in rows with one pair (`ido` = 3): most transforms of 6912 points and more
  were slower with them, by up to 3.3% (Xeon 6975P-C, 8573C, 8370C, i7-8700B). Only 3072 points
  gained, 0.9 to 4.1%. f32 has them there and gained from 6912 to 786432 points: 4 to 6.7% on the
  8573C, 0.8 to 4.9% on the 8370C (Ice Lake), 1.4 to 3.2% on the 6975P-C and 0.5 to 3.9% on the i7.

### Whole-line stores: `whole_lines_min_real`, `whole_lines_min_complex`

Most passes fill a 64-byte line of an output stream over several steps, between stores to other
streams. Many cores read a line from memory before they write a part of it. With whole-line stores,
a pass writes the line in one go, and a core can skip that read. With 16-byte vectors this takes two
elements per step.

| Row | Real | Complex | Measured (against never) |
|---|---|---|---|
| Xeon, Sapphire Rapids and later, without E-cores | 32 KiB | never | real: 6975P-C f32 +0.5 to +6.8%, f64 +2.2 to +9.9%; 8573C f32 +1.2 to +5.2%, f64 +3.5 to +15.2%. Real at 16 KiB: −5.2% (6975P-C, f32). Complex: within 2% |
| Ice Lake server | 32 KiB | 32 KiB | complex f32: +4.2 to +20.6% with GCC, −0.2% at 131072 points |
| Other Intel | never | never | i7-8700B: f32 real −4.0% on average, f64 real +1.7% |
| AMD Zen | never | never | EPYC 7763: f32 real −4.6 to −8.2%, f32 complex −2 to −3.9%. 9V45: up to −3.5% below 1 MiB, −1.2% on average with them from 1 MiB on. 9V74: +0.3% |
| Apple | 128 KiB | never | A13 f32 +1.6%, f64 +3.1%; M2 +0.8 and +1.3%. From 64 KiB: f64 −1.3 and −2.7% at 8192 points. Complex: A13 +0.3% at best, M2 −0.4 to 0% |
| Neoverse N2 | 16 KiB | 32 KiB | real f32 +3.2 to +13.1%, f64 +1.2 to +17.9%; complex f32 +4.0 to +11.5%, f64 within 0.5% |
| the same with clang-cl | 64 KiB | 1 MiB | Cobalt 100: real f32 +4.5%, f64 +4.2%; complex f32 +3.1%. At smaller sizes f32 lost up to 2.8% |
| Cortex, C1 | 128 KiB | 128 KiB | MT6878: real f32 +6.8%, f64 +7.8%, complex f32 +13.1%, f64 0. From 64 KiB: real f64 −3.5% at 8192 and 12288 points |
| SpacemiT X60 | 16 KiB | 16 KiB | GCC 14, 16384 points and less from 16 KiB on: real f32 up to +46%, f64 up to +38%, complex f32 up to +78%, complex f64 within the noise. From 8 KiB: real f32 −4% at 2048 to 3072 points |

The other Neoverse cores never take them. A Neoverse V3 lost up to 18%, and the rest were not
measured.

**32-bit builds.** The loops for whole lines hold twice as many vectors. 32-bit Arm has 16 vector
registers and 32-bit x86 has 8, so the loops spill to the stack. In 32-bit Arm builds, real
transforms never take them: the Cortex-A55 and A78 lost up to 10.5% with GCC and 32% with Clang, the
Cortex-A7 up to 12.9 points. Complex transforms take them from 1 MiB on with GCC (A55 0 to +9.8%,
A78 +0.9 to +7.3%), and never with Clang (up to −26.6%). With GCC, 512 KiB was as good as 1 MiB.
From 128 KiB on the A78 lost up to 6.6%, while the A7 gained 2.3% on average. 32-bit x86 never takes
them. That was not measured.

**RISC-V builds.** Two kinds of code never store whole lines, whatever the thresholds say. On the X60
they lost by them:

- the scalar code: f32 took up to 45% more time from 16 KiB on, real f64 up to 15% more;
- f64 from GCC where a vector takes two registers (`-march=rv64gcv` without `zvl256b`): real
  transforms took 20 to 55% more time with GCC 14, and 7 to 25% more in the cache with GCC 15. Clang
  19 gained.

### Radix 6 as the last pass: `radix6_max`

A real transform with a factor 3 ends with a radix-6 pass up to this size, and with radix 8 above.
This holds if the length divided by the number of lanes has an odd number of factors 2, three or
more, such as 384 = 4 · 96 with 96 = 2^5 · 3. The other lengths end with neither.

In the cache radix 6 was faster (384 points: f32 8 to 10% on two Xeons, 1% on the M2; f64 3 to 9%),
out of the cache slower (24576 points: 1 to 5%). The value is 32 KiB everywhere: 0, 8, 16 and 64 KiB
were within −1.4 and +0.4% of it on six machines.

This threshold changes the last bits of the results.

### 256-bit rows: `wide_rows_min_…`, `wide_rows_max_…` (x86-64, f32 with AVX2 and FMA)

The radix-4 passes with twiddles hold two rows of four lanes in a 256-bit register. That keeps 16
streams going instead of 8. Where whole-line stores apply, those run instead.

Since the transforms have eight lanes, no CPU uses these kernels, and [a default library does not
have them](#kernels-that-no-cpu-chooses). The thresholds are for four lanes, and were measured
without eight lanes.

- Up to 32 KiB. Beyond the L1 cache the streams fill the store buffer: without a limit, complex
  transforms of 6144 to 65536 points lost 4 to 18% (Xeon 6975P-C), 5 to 11% (8573C, clang-cl) and up
  to 16% (i7-8700B). The EPYCs changed by −18 to +7%. 16 KiB lost 1 to 15% at complex 3072 and 4 to
  12% at real 6144. At complex 4096 it gained 1.5 to 4.2% on the Xeons 6975P-C and 8573C, and lost
  1.2 to 19% elsewhere.
- From 0 on, except for real transforms on Zen 3 and Ice Lake server, from 4 KiB (1024 points) on.
  At 256 to 768 points, the EPYC 7763 lost 0.5 to 6.8% and the Xeon 8370C 1.6 to 6.1%. From 1024 to
  4096 they gained up to 9.8 and 14.1%. Zen 4 and Zen 5 gained 2 to 7% at the short lengths. Complex
  transforms below 4 KiB changed by −1.1 to +0.4% on the EPYC 7763 with Clang, and gained with GCC.
  On the 8370C they gained 2 to 13% from 256 points on (clang-cl).
- Never on cores that execute a 256-bit operation as two halves: Zen 1, Zen+, Hygon, and Intel's
  CPUs with E-cores only. None of them was measured. llvm-mca puts the row loops at 16.1 to 17.6
  cycles per butterfly on Zen 1, against 13.6 to 15.9 for the four-lane loops. It has no model of
  Intel's E-cores. Zen 2 takes the 256-bit rows, and was not measured either: llvm-mca expects 11.9
  to 12.6 cycles against 13.3 to 14.6.
- Real transforms built with GCC never take them: its code lost 4% (Xeon 6975P-C) and 12% (EPYC
  7763) at 256 points. `PFFFT_WIDE_REAL_ROWS` (`src/pffft_config.h`) switches them, for experiments.

Two rows per register need no shuffles between registers. Two elements of one row would need blended
twiddles. Clang also joins their half stores into 256-bit ones, and such stores cost f32 complex
transforms 2 to 8% in an experiment (Xeon 6975P-C).

### 256-bit elements: `wide_ri_min_complex`, `wide_ri4_max_…`, `wide_ri6_max_…`, `wide_ri8_max_…` (as above)

The last pass of a complex transform holds an element [re, im] in a 256-bit register.

- From 640 bytes (80 points) on. In smaller arrays, the 256-bit loads read what the pass before has
  just written with 128-bit stores, and the CPU cannot forward it from the store buffer: 32 points
  were 16% slower (Xeon 6975P-C).
- No upper limit. In radix 8, all 8 output lines of a step can fall into one set of the L1 cache.
  That is more than an 8-way cache holds (Zen 3, Zen 4), and cost 1.5 to 5% at such lengths (8192,
  32768, 40960, ...) on the EPYC 9V74. There the pass prefetches its output lines for writing, which
  won it back (−1.5 to +0.4% against four lanes). To store each output as two 128-bit halves also
  won it back, but cost 2 to 3 points at the other lengths. Builds that target Zen keep this
  prefetch, `PFFFT_DISABLE_PREFETCH` leaves it out.
- On all CPUs, also where a 256-bit operation takes two halves. None of those was measured. On Zen
  1, llvm-mca expects 7% fewer to 14% more cycles than with four lanes.

### Radix 8 in split transforms: `split_radix8_min_complex`

Split complex transforms of this size or more begin with radix 8 if they can
([architecture.md](architecture.md#split-transforms)). They need AVX2 and FMA. f32 also needs eight
lanes and a multiple of 512 points, and f64 a multiple of 128 points. The passes above the blocks go
through arrays that are not in the cache. There, one pass of radix 8 is faster than more passes of
radix 4, and it makes smaller blocks.

The rows for Intel (except CPUs with only E-cores) and for other x86 CPUs have 0 (always). All other
rows have "never". The row for other x86 CPUs was measured only on the i7-8700B.

This table compares radix 8 with "never", in one library and with the same split limit. It has the
average over the 21 to 26 lengths from 73728 to 4194304 points (f32) or from 36864 to 2097152 points
(f64) that change, for nine kinds of transform as [below](#eight-lanes-eight_lanes_max_complex). The
ranges are over GCC 14 and Clang 22. Windows has clang-cl, and macOS Apple Clang.

| CPU | Pages | f32 | f64 |
|---|---|---|---|
| Core i7-8700B, macOS | 4 KiB | +7.0% | +7.4% |
| Xeon 8370C, Linux | 4 KiB | +10.1 to +10.2% | +10.4 to +11.0% |
| Xeon 8370C, Linux | 2 MiB | +9.1 to +10.0% | +10.0 to +10.1% |
| Xeon 8573C, Linux | 4 KiB | +10.7 to +10.8% | +10.0 to +10.3% |
| Xeon 8573C, Linux | 2 MiB | +10.2 to +11.3% | +10.6 to +10.7% |
| Xeon 8573C, Windows | 4 KiB | +9.6% | +9.5% |
| Xeon 6973P-C, Linux | 4 KiB | +8.7 to +9.3% | +9.0 to +9.8% |
| Xeon 6973P-C, Linux | 2 MiB | +8.6 to +10.7% | +9.5 to +10.0% |

- Over all lengths that are split, also those whose factors stay the same, this is a gain of 5 to 9%.
- The best length of each run gains 16 to 31%. Seven lengths lose 2 to 4% on average: on the 8370C f32
  524288 and f64 192000 with pages of 4 KiB, and f32 983040 and 1310720 with pages of 2 MiB. On the
  6973P-C f32 983040 and f64 491520 with pages of 4 KiB, and f64 655360 with pages of 2 MiB.
- Every kind of transform gains on average on each CPU: 4 to 15%. Single lengths of one kind lose up to
  13%, most of them in place.
- **What decides the gain** is mostly what radix 8 saves: a level and a pass 12% on average, a pass 9 to
  10%. A level alone gains 11% with pages of 2 MiB on Linux and on Windows, but only 2% with pages of
  4 KiB on Linux and on macOS. If radix 8 only makes the blocks smaller, transforms gained 10% with
  pages of 4 KiB on Linux, and nothing with pages of 2 MiB.
- **The factors** (`Split::split_factors()`). A transform with one split level gets radix 8 only if
  this saves the level or a pass. Without this rule, f32 262144 was 5 to 7% slower on the 8573C
  (Windows), and such lengths did not gain on average. If the blocks are larger than 512 KiB, a second
  factor 8 takes the place of a factor 3, 4 or 5. Without it, f32 arrays of 18, 24 and 30 MiB
  changed by −12 to +12% on the 8573C. With it, arrays of these sizes gain 8 to 31%.
- **The split limit stays as it is.** With radix 8 and a limit of 512 KiB, the i7-8700B gained 6 to
  27% at arrays of 576, 640, 768 and 960 KiB. But arrays of 640 and 750 KiB lost up to 13% on the 8573C
  and the 6975P-C.
- **AMD:** the EPYCs split only above 8 MiB. Radix 8 gained 2 to 5% at four lengths there (EPYC 7763
  and 9V45) and nothing on the 9V74. Smaller blocks were slower.
- **Arm:** in a trial on the M2, radix 8 gained up to 3.5% at some f32 and f64 lengths and lost 8.5% at
  f64 4194304. Arm has no such passes.
- A setup takes 1 to 4% (f32) or 3 to 15% (f64) longer on average.

### Eight lanes: `eight_lanes_max_complex`

Complex transforms up to this size run with eight lanes, if their length is a multiple of 64. With 0,
no transform has eight lanes. f32 needs AVX2 and FMA, or RISC-V vector registers of 256 bits. f64
needs AVX-512.

- **f32 on x86-64:** eight lanes are split above `split_max_complex`, as four lanes are. "Never" means
  no limit.
- **f64, and f32 on RISC-V:** eight lanes are not split, whatever `split_max_complex` says. "Never"
  sets no limit of its own: then `split_max_complex` is the limit, and longer transforms have four
  lanes.

Against four lanes on x86-64, up to the split limit: f32 +24 to +48% on average per machine (i7-8700B
to EPYC 9V74), f64 +10 to +37% (EPYC 9V74, 9V45).

**Split f32 transforms on x86-64** gain less, because most of their time goes into memory. This table
compares them with four lanes that are split at the same limit (1 MiB on Intel, 8 MiB on AMD). It has
the average over the lengths from there to 4194304 points (Intel) or 8388608 points (AMD), 1, 3, 5, 9
and 15 times a power of two. Two values are two runs.

| CPU | GCC 14 | Clang 22 | Other compilers |
|---|---|---|---|
| i7-8700B | | | +19, +19% (Apple Clang) |
| Xeon Platinum 8370C | +18, +18% | +24, +24% | |
| Xeon Platinum 8573C | +12, +15% | +9, +12% | |
| Xeon 6973P-C | +15% | +13% | |
| EPYC 7763 | +9, +15% | +8, +12% | +12% (clang-cl) |
| EPYC 9V74 | +14% | +14% | |
| EPYC 9V45 | +11, +12% | +13, +12% | |

- The averages are over nine kinds of transform: both directions, ordered and unordered, in place and
  out of place, and a convolution. Of the single lengths, only 3932160 points lost, and only on the
  8370C: 3 to 5% with GCC. In place, forward and ordered, this length lost 9 to 15% there, and 4 to
  11% on the 8573C with Clang.
- On the Xeons 8370C and 8573C, a lower limit is better than with four lanes
  ([Splitting](#splitting-split_max_real-split_max_complex)). On the EPYCs, half and twice the limit
  were slower.
- A setup for eight lanes takes 11 to 18% longer on average at these lengths, and 28% longer on the
  EPYC 7763 with GCC. The table of twiddles has the same size.

**Split f64 transforms** stay with four lanes. On the EPYC 9V45, eight lanes gained 3% on average and
lost up to 5% at single lengths. On the Xeon 8573C they gained up to 17% with one or two split
levels, but lost 4 to 22% with three, from 1179648 points on: −2% on average.

On RISC-V (X60, f32): +55% with GCC 14 and +107% with Clang 19 on average over 21 lengths from 64 to
16384 points. All of these lengths gain. The gain is largest at 64 to 1024 points (GCC +65 to +120%,
Clang +121 to +223%). From 2048 points on, the whole-line stores make four lanes faster too, and GCC
gains less: 3 to 31% at 8192 and 16384 points. Segment instructions transpose the blocks, and
separate or interleave the real and imaginary parts. With shuffles instead, GCC gained much less.

- Never, on all CPUs not named here. In f64 the Xeons 6975P-C and 8573C lost 2 to 10% at 7 lengths
  from 32 KiB to 1 MiB, mostly where eight lanes need as many passes as four. A lower limit would
  lose up to 15% elsewhere, and it would apply to f32 too.
- 0 on Zen 1, Zen+, Hygon and Intel's E-cores (see the 256-bit rows). Not measured.
- 512 KiB − 1 on the X60. There, eight lanes without a split beat four lanes with one at each of
  10 lengths from 25600 to 64000 points: by 37% on average with GCC 14, by 63% with Clang 19. At
  65536 points GCC lost 19% and Clang gained 12%. At 98304 and 131072 points both lost, up to 52%.

**Real transforms** use eight lanes in single precision only, if their length is a multiple of 128
and they are not longer than this threshold and `split_max_real`. Longer ones are split, with four
lanes. Gain on x86-64 against four lanes with the 256-bit kernels, on average over 17 and 20 lengths,
ordered and unordered transforms, transforms in place and convolutions:

| CPU, GCC 14 / Clang 21 | 128 to 4096 points | 4608 to 131072 points |
|---|---|---|
| Xeon 6975P-C | 58 / 52% | 43 / 33% |
| Xeon 8573C | 59 / 53% | 40 / 31% |
| Xeon 8370C | 62 / 51% | 54 / 43% |
| i7-8700B (Apple Clang) | 55% | 36% |
| EPYC 7763 | 54 / 50% | 43 / 43% |
| EPYC 9V74 | 55 / 50% | 39 / 40% |
| EPYC 9V45 | 61 / 55% | 52 / 51% |

- With clang-cl on Windows, the gains are similar: 46 and 39% (EPYC 7763), 49 and 39% (EPYC 9V74).
- All of these lengths gain in both directions and with all compilers. The gain is the smallest at 128
  points: 15 to 36% on average, and 3 to 12% in place with GCC on the EPYCs.
- The limit fits. On AMD (10 MiB), eight lanes still gain 13 to 26% at 2621440 points. At 4194304
  points, eight lanes without a split would be 9% slower to 6% faster than four lanes with one. On
  Intel (1 MiB), they gain 19 to 41% at 196608 and 262144 points. Without a split, the i7-8700B
  would also gain up to 524288 points (13 to 37%), but lose up to 27% above. The Xeons would change by
  −9 to +15% at 327680 points, and lose up to 32% from 393216 points on.
- The prefetches and whole-line stores of the CPU's row fit eight lanes too. Without the prefetches,
  the Xeon 8573C lost 6%. Without the whole-line stores it lost 3 to 4%, and without both 30%.
- A setup takes 5 to 16% longer at most lengths, because the table of the roots ends at pi/8 there.
- `pffft_zreorder()` gains 15 to 57% on average from 1024 points on, depending on the CPU, the
  compiler and the direction, and up to twice the speed. It loses at the shortest lengths, because
  eight numbers of the spectrum are moved one by one. At 128 points it takes up to twice as long: up
  to 8 ns more with GCC and Clang, and up to 13 ns more with clang-cl. Backward, it also loses at 256
  and 384 points (up to 35%), and on the EPYC 9V45 up to 1024 points. At 7680 points it loses up to
  22% on the Xeons, and 5 to 7% with Clang on the EPYC 9V45. A few other cases lose 3 to 12%, all
  forward: 256 and 512 points with clang-cl on the EPYC 7763, 256 points with GCC on the EPYC 9V45,
  and 5120 points on the i7-8700B.
- The loops of `pffft_zreorder()` load two vectors and store them before they load the next two. Loops
  that loaded a whole block first lost up to 30% outside the L1 cache with GCC on the Xeons, because
  GCC changed the order of the stores. The two stores to a cache line must follow each other.
- `pffft_zconvolve()` is up to twice as fast in the L1 cache. On the EPYC 7763 it loses 2 to 5% at
  65536 and 262144 points.

On the X60, against four lanes:

- All 38 lengths from 128 to 16384 points gain. On average, up to 4096 points: 57 to 76% with GCC 14
  and 86 to 116% with Clang 19, depending on the kind of transform. Above: 27 to 37% and 53 to 65%.
- From 20480 to 49152 points (192 KiB, the split limit), Clang gains 11 to 85%. GCC gains up to 61%,
  but in the forward direction it loses up to 14% at 49152 points, and up to 8% at 40960 (ordered,
  out of place).
- With a higher limit, GCC lost 12 to 37% at 98304 and 122880 points, and Clang up to 30%. At 65536
  points it depended on the direction: −24 to +14% with GCC, −8 to +79% with Clang.
- A setup takes 8 to 19% longer, because the table of the roots ends at pi/8 there.

In f64, real transforms with eight lanes (AVX-512) were only a trial. Up to 4096 points they gained
45% on the EPYC 9V45, 25% on the Xeon 6973P-C and 12% on the Xeon 8370C. The EPYC 9V74 gained nothing
on average, and lost 18 to 23% at 128 points. Above 4096 points, the EPYCs gained 9 to 15%. The
Xeons changed by −2 to +6%, and the Xeon 6973P-C lost 10 to 16% at 8192 points. So f64 would need a
range of lengths for each CPU.

This threshold changes the order of the unordered spectrum and the last bits of the results. So does
`split_max_complex` where it is the limit of the eight lanes, and for f32 `split_max_real`.

## Choices that are the same on all CPUs

These are constants in the sources. The measurements are here for someone who wants to change them.

| Constant | Value | Why |
|---|---|---|
| `PF_PREFETCH_DIST` (`pass_policy.hpp`) | 128 bytes | It is a constant so that it becomes part of the instruction. An address computed at run time cost up to 5% (i7-8700B, Clang) |
| `RealPass<L, 4>::row_max_bytes` (`radix_real_4.hpp`) | 2 KiB | Up to this row length, a pass finishes a block before it starts the next, instead of three sweeps. 2 KiB was up to 3.4% faster than 512 bytes and 1 KiB (EPYC 7763, 9V45, 8192 and 16384 points) |
| `RealPass<L, 4>::block_loop_min_bytes` | 64 KiB on 64-bit Arm, else 0 | In the L1 cache these loops cost f32 1 to 3.4% with Clang (Neoverse N2, V3, a phone) and f64 1 to 5% on Apple. A few gained there: f64 up to 3.2% with GCC (Neoverse), f32 1.7% (M2) and 2.9% (the phone, below 256 points). Beyond it they gained 2 to 10% (Neoverse V3). On x86 they pay in the cache too, up to 11% (EPYC 7763, GCC) |
| `SplitTop::chunk_bytes` (`split_top.hpp`) | 128 KiB | The backward pass at the top of a split preprocesses this much of each block at a time. 64 to 512 KiB were equally fast on the M2, 16 to 256 KiB on the MT6878. Without chunks it was up to 12% slower than two sweeps (M2). With chunks of 2 KiB it was also slower than two sweeps |
| `SplitTop::chunk8_bytes` (`split_top.hpp`) | 64 KiB | The same for passes of radix 8. Their chunks are in the output array, so they need no other one. This matters most for ordered f32 transforms in place. Against radix 3 to 5, these gained 9 to 15% on average with chunks of 64 KiB, 7 to 14% with 16 KiB, and −6 to +10% with 4 KiB (Xeon 8573C on Windows, 6975P-C on Linux). With an array of 16 KiB on the stack for the chunks of all rows, as radix 3 to 5 have it, the change was −16 to +8%. With 64 KiB on the stack it was 0 to +11%, and with two sweeps +6 to +13% |
| `Split::end_write_streaming` (`split.hpp`) | 128 stores to 16 lines, before each block of 256 KiB or more, from two split levels on | Without it, a Cortex-A78 (MT6878, Clang) ran complex f64 transforms of 196608, 262144, 393216, 552960 and 1048576 points 10 to 18% slower, and 98304 points about 5%. 96 stores were enough. 64 stores, or 128 to one line, had no effect. Before blocks of 96 and 128 KiB the stores cost 4 to 8% (f32 196608 and 262144, f64 98304), and with one split level up to 12% (f64 65536). A call takes 0.12 µs on the A78, 0.2 µs on the A55 and 0.05 µs on the M2. Cortex-A55, Neoverse N2 and EPYC 7763: no difference |
| the limit for eight streams in `CplxSteps::zreorder` and `RealSteps::zreorder` (`steps_complex.hpp`, `steps_real8.hpp`) | 32 KiB, RISC-V only | `pffft_zreorder()` backward with eight lanes reads one stream after the other if the array is larger. The loop over eight streams took 2.5 times as long at 8192 points (X60, GCC, complex) and lost to four lanes there. Real transforms lost 16% at 16384 points, and gain 48% now. On x86-64, eight streams were faster at most lengths (f32 real) |
| `Setup::top_interleaved_min_length` (`setup.hpp`) | 48 points | From this length on, the first or last pass of a complex transform also separates or interleaves the real and imaginary parts. At 48 points that gained up to 22% (i7-8700B). At 32 it lost 3 to 8% (i7-8700B, Neoverse N2), but gained 6% on the Xeon 6975P-C and, in f64, on the Cobalt 100 (cl.exe) |

- **In the cache, one radix-8 pass, the last one** (`factors.hpp`). It needs no twiddles there. As
  8, 8, 8, 8, complex transforms of 16384 points ran 15 to 27% slower: a radix-8 butterfly with
  twiddles needs about 40 vectors at a time. At the top of a split, a pass takes most of its time for
  memory, and [radix 8 pays](#radix-8-in-split-transforms-split_radix8_min_complex) on Intel.
- **The top pass of a split transform is fused with the step before it** (`split_top.hpp`). The
  sweep that this saves took 4 to 7% of a transform out of the cache.
- **A split that keeps streams, and not the four-step algorithm** (`split.hpp`). That one needs
  strided access, which ran at 13 to 33 GB/s on the M2, against 50 to 87 GB/s for a copy.

Short transforms notice every step of the code around the passes. Some forms of that code were
simpler, but slower:

| Simpler form | Loss |
|---|---|
| Each kernel tests the size for its prefetches, instead of once per transform (`pass_policy.hpp`) | up to 4% at short lengths |
| One loop over all passes of the backward real transform, though the first pass has its own flags (`passes.hpp`) | 3 to 8% at 64 to 160 points (i7-8700B, Clang) |
| A transform in place with an even number of passes ends with a copy, instead of having one step that works in place (`transform.hpp`) | mostly 5 to 20% at the lengths with an even number of passes (M2, SpacemiT X60). Ordered real transforms still have the copy |
| A transform without a work array calls the code for one with a work array (`transform.hpp`) | up to 11% at f32 real 32 (M2) |
| `split_top_stack_ps` inline, so that every transform has its array on the stack (`split.hpp`) | up to 19% at the shortest lengths (i7-8700B, Clang) |
| The loops of the complex passes also do the step before the first pass, instead of loops of their own (`split_top.hpp`) | up to 3.4% at f64 in the cache (M2) |
| `pffft_zreorder` stores the two results of a complex element without variables between (`steps_complex.hpp`) | 17 to 22% for f64 backward up to 1024 points (M2, Clang) |
| `pffft_zreorder` unrolls its loop over the lanes also where a vector is two registers (`steps_complex.hpp`) | 7 to 11% for f64 backward from 12288 points, about 40% at 6144 (M2) |
| `pffft_zreorder` uses vectors also where a RISC-V vector is two registers: f64, `-march=rv64gcv` without `zvl256b` (`reorder.hpp`) | On the X60, up to 8.4 times as long with GCC, and up to 4.4 times with Clang. The vectors were faster only for complex 64 backward (3%, GCC 14). With `zvl256b`, `pffft_zreorder` still uses vectors: scalars lost up to 14% for complex forward, at many lengths from 2400 to 11520 |
| The stores of these scalar loops are not `volatile` (`reorder.hpp`) | up to 3 times as long backward (X60, f64). GCC 14 and 15 make vectors of the stores again |
| The sines of the complex radix-5 pass as static constants (`radix_complex_2_to_5.hpp`) | 4 to 8% backward at 400 to 12800 points (Cortex-A78, 32 bits, GCC 14) |
| `interleave2` and `uninterleave2` write their first output first (`pf_neon_f32.h`) | about 1% for f32 complex forward up to 2048 points (M2) |
| `copy_vectors` as one loop over single vectors (`transform.hpp`) | up to 4% (Cortex-A78), 5% (Neoverse N2) and 6% (EPYC 7763) for f32 in place, Clang. `memcpy` lost 9% at f32 real 32768 (M2) |
| With four lanes, functions of `CplxBlock` load and store the canonical order, not the loops themselves (`steps_complex.hpp`) | about 2% for ordered f64 backward and 0.3 to 0.6% for ordered f64 and f32 forward complex transforms of 96 to 1024 points (M2). Apple's Clang computes the addresses of the four streams in another way then. For f64 backward it also uses `LD2`, which is slower than `LDP` and `ZIP`, although the loop has 8 instructions fewer |
| The compiler orders the eight stores of a block in `cplx_reorder_preprocess` as it likes (`cplx_block4.hpp`) | up to 59% more time (median of 8 runs) for ordered backward f32 complex transforms of 4096 to 12288 points (M2). Apple's Clang stored the fifth and sixth vector first. The loss changes from run to run, and some runs have none. The functions for the shortest transforms do not fix the order: there, the fixed order costs up to 14% (f32, 64 points). It is only for Apple's CPUs: with Clang, it costs 1 to 3% for f32 on a Cobalt 100 and a Neoverse V3 |
| GCC orders the half-vector stores of `store_transpose8` as it likes (`pf_avx_f32.h`) | 8 to 11% for unordered backward f32 complex transforms from 4096 points (Xeon 8370C and 8573C). The fixed order costs about 1% at 512 to 1536 points (Xeon 8573C, 6975P-C). In order for both parts it would cost 2 to 3.5% there |
| A function of its own loads the complex block for four lanes, apart from its arithmetic (`cplx_block4.hpp`) | up to 2.6% for f64 split transforms on 32-bit Arm without NEON (Cortex-A55), 1.1% on a Cortex-A78. GCC 14 schedules the scalar code in another way then, and the last step has up to 49 more stack accesses per 16 elements |

## Kernels that no CPU chooses

The thresholds of a CPU choose the kernels that run there. Some kernels run on no CPU, whatever the
length is. A default library leaves out most of them. The rules are in `src/fft/chosen_kernels.hpp`:

| Left out | Where | Why no CPU chooses them |
|---|---|---|
| all whole-line stores | in a library with several [SIMD variants](platforms.md#simd-variants) for x86-64: the variant for SSE2 | only Intel's servers from Ice Lake on store whole lines. They have AVX2, so they run another variant |
| real passes of radix 4 with whole lines, but without prefetches | x86, builds with prefetches | on these servers, real transforms prefetch from half the L1 data cache on, and store whole lines only from 32 KiB on |
| the [256-bit rows](#256-bit-rows-wide_rows_min_-wide_rows_max_-x86-64-f32-with-avx2-and-fma) | x86-64 with AVX2 and FMA, `float` | every transform whose passes could use them has [eight lanes](#eight-lanes-eight_lanes_max_complex). The CPUs without eight lanes have no 256-bit rows either |
| complex passes of radix 4 with four lanes, whole lines and prefetches | the same | the long transforms that could use them have eight lanes, too |
| whole-line stores in the first pass of complex transforms with four lanes, if the pass is fused with the step before it | the same | the transforms with such a pass of radix 4 have eight lanes, too, except the one of 96 points, which is too short for whole lines. The CPUs without eight lanes do not store whole lines in complex transforms |

On Linux, x86-64, with GCC 14, this makes a program 71 KiB (`float`) or 28 KiB (`double`) smaller.

- **Your own thresholds** (`pffft_new_setup_tuned()`) can ask for a kernel that the library does not
  have. Then a similar kernel runs, with the same results to the last bit.
- **A virtual machine** can hide AVX2. Then the library runs the SSE2 variant, which has no
  whole-line stores.
- **All kernels:** the CMake option `PFFFT_ALL_KERNELS` keeps them. Without this option, `tune.py`
  would compare a kernel with itself.

If the thresholds change, other kernels can be needed. `tests/test_tuning_table.c` checks that the
rows for x86 fit all of these rules, except the one for the SSE2 variant.

## A library without the code for long transforms

The build option `PFFFT_DISABLE_LONG_TRANSFORMS` leaves out the code that makes transforms faster
only if their data do not fit in the L1 cache. The name does not mean that long lengths are refused:
all lengths still work. Long transforms only get slower. This code is left out:

| Code | Why it is only for long transforms |
|---|---|
| [the split](#splitting-split_max_real-split_max_complex), with its [sweeps](#sweeps-of-a-split-transform-split_level_sweeps_min_real-split_level_sweeps_min_complex) and [radix 8](#radix-8-in-split-transforms-split_radix8_min_complex) | without it, each pass of a long transform goes through the whole array in memory |
| [the prefetches](#prefetches-prefetch_min_real-prefetch_min_complex-x86) | in the L1 cache they cost time. The option leaves out all that `PFFFT_DISABLE_PREFETCH` leaves out, so nobody needs both |
| [the whole-line stores](#whole-line-stores-whole_lines_min_real-whole_lines_min_complex) | they save reads from memory |

The other kernels stay. The 256-bit elements, radix 6 and the eight lanes help short transforms too.
On 64-bit Arm, real passes of radix 4 have loops that run only from 64 KiB on
(`block_loop_min_bytes` [above](#choices-that-are-the-same-on-all-cpus)). They take 1 to 2 KiB per
precision. Without them, GCC changes the loops for short transforms in the same functions, so they
stay too. Complex transforms that are not split use some functions of `SplitTop`, so these stay as
well. On RISC-V, `pffft_zreorder()` with eight lanes has loops for arrays above 32 KiB. They take
less than 1 KiB, and stay.

A program that links the static library gets smaller. On Linux, x86-64, with GCC 14, pffft then adds
256 KiB to a program in single precision instead of 473, and 55 instead of 145 in a build for SSE2
only. [The builds of pffft](benchmarks.md#the-builds-of-pffft) has more numbers.

The default build uses this code from the array sizes in the next table on. Below them, both builds
run the same kernels. From them on, transforms get slower without the code. The sections above have
the gains that were measured for each part of it. An array of 1 KiB has 256 real or 128 complex
points in f32, and half as many in f64.

| Row | Real | Complex |
|---|---|---|
| Intel, other x86 | half the L1 data cache (16 or 24 KiB), backward a quarter | half the L1 data cache |
| Ice Lake server | the same | 32 KiB |
| AMD Zen, Hygon | above 10 MiB | above 8 MiB |
| Apple | 128 KiB | above 8 MiB |
| Neoverse N2 | 16 KiB | 32 KiB |
| the same with clang-cl | 64 KiB | 1 MiB |
| other Neoverse | never | above 8 MiB |
| Cortex, C1 | 128 KiB | 128 KiB |
| SpacemiT X60 | 16 KiB | 16 KiB |
| CPUs that are neither x86 nor Arm nor X60 | above 8 MiB | above 8 MiB |

Arm CPUs that the table does not name are like the Cortex cores on Android, and like the other
Neoverse cores elsewhere. In 32-bit Arm builds, the Cortex cores use the code above 256 KiB. There is
one more case on Zen 1 and Hygon, which have no eight lanes: f32 complex transforms of a multiple of
4096 points lose the prefetch of the [256-bit elements](#256-bit-elements-wide_ri_min_complex-wide_ri4_max_-wide_ri6_max_-wide_ri8_max_-as-above).

The thresholds `prefetch_min_*`, `whole_lines_min_*` and `split_*` select no kernels in such a
library. Only very small values of `prefetch_min_*` and `whole_lines_min_*` have an effect: as in
every build, they turn off the functions for [the shortest transforms](#the-shortest-transforms). The
limits `split_max_real` and `split_max_complex` do not limit the
[eight lanes](#eight-lanes-eight_lanes_max_complex): four lanes would not be split above these
limits. Some long transforms have eight lanes then, and four in the default build. The last bits of
their results and the order of their unordered spectrum are different. Their speed was not measured.
The last bits also differ for the transforms that the default build splits with
[radix 8](#radix-8-in-split-transforms-split_radix8_min_complex). They can differ for other split
complex transforms in f64 and on RISC-V.

## A library for named lengths

The build option `PFFFT_LENGTHS` names the lengths that a program needs. The library then has only
the code for these lengths:

```sh
cmake -B build -DPFFFT_LENGTHS="real:256,1024;complex:512"
```

The option is for programs that build pffft themselves. A package of pffft must not set it, because
the library would fail in programs that use other lengths. In a build by hand, define
`PFFFT_REAL_LENGTHS=256,1024` and `PFFFT_COMPLEX_LENGTHS=512` for the kernels instead.

**What the functions return.** The public headers do not change. The list is for both precisions.

| Function | Named length | Other length |
|---|---|---|
| `pffft_new_setup()`, `pffft_new_setup_tuned()` | a setup | NULL |
| `pffft_is_valid_size()` | 1 | 0 |
| `pffft_nearest_transform_size()`, upwards | the length | the next named length, or 0 if there is none |
| `pffft_nearest_transform_size()`, downwards | the length | the next named length, or the smallest one if all are longer |

If the list has only real or only complex lengths, the library has no transforms of the other kind.
The functions then treat all lengths of that kind as other lengths, and
`pffft_nearest_transform_size()` returns 0. `pffft_min_fft_size()` returns the same number as in a
library for all lengths.

**Errors.** CMake stops if the list is not written correctly. The compiler stops if no transform can
have a length, and its message names the length. Real lengths are multiples of 32 and complex ones
of 16. They have no prime factors but 2, 3 and 5, and are at most 67108864. Scalar code with one lane
also takes multiples of 2 and of 1.

**What is left out.**

- The kernels of radices that no named length has, and the split if no array is larger than 192 KiB.
  This is the smallest limit for the split in the table of CPUs.
- The layout with four or with eight lanes, if all lengths use the other one.
- If all arrays are smaller than 16 KiB: the code for long transforms, as with
  `PFFFT_DISABLE_LONG_TRANSFORMS`. Such an array has less than 4096 real or 2048 complex points in
  f32, and half as many in f64. Each precision is decided on its own.

**Fixed thresholds.** A library without the code for long transforms has the same thresholds on all
CPUs. It does not read the table of CPUs, and the linker can remove the table together with other
unused functions (`--gc-sections`, `-dead_strip`). This is different from the default build:

- Eight lanes are used where the length allows them, also on CPUs that have four lanes by default:
  Zen 1, Zen+, Hygon and Intel's CPUs with E-cores only. Nobody has measured the speed there. The
  results can differ from those of the default build in the last bits on these CPUs.
- Some Intel CPUs have prefetches in real backward transforms from 8 KiB on. A library with fixed
  thresholds has none.
- `pffft_default_tuning()` returns the fixed thresholds. `pffft_new_setup_tuned()` ignores all fields
  but `variant`.

With arrays from 16 KiB on, the table of CPUs chooses the thresholds as in the default build. Add
`PFFFT_DISABLE_LONG_TRANSFORMS` for fixed thresholds with these arrays too. The library is smaller
then, and [slower on some CPUs](#a-library-without-the-code-for-long-transforms).
`PFFFT_DISABLE_SHORT_TRANSFORMS` works together with `PFFFT_LENGTHS` too.

**Thresholds of the caller.** `pffft_new_setup_tuned()` ignores `radix6_max`, because another value
can need other radices. A transform is not split if the library has no code for the split. The results
are right with all thresholds.

**Results.** With the default thresholds, the results have the same bits as those of a library for
all lengths that is built with the same other options. There are two exceptions, because the number
of lanes can differ: the CPUs above, and the SpacemiT X60 with `PFFFT_DISABLE_LONG_TRANSFORMS` and
complex arrays of 512 KiB or more. `tests/named_lengths/check_named_lengths.cmake` compares both
libraries.

**PFFASTCONV** needs a real transform whose length is a power of two. Name this length N as a real
length, and give `pffastconv_new_setup()` a `blockLen` of N. The filter can have up to N/2 + 1
coefficients. With `PFFASTCONV_CPLX_SINGLE_FFT`, give it a `blockLen` of N/2, for filters of up to
N/4 + 1 coefficients. If the library does not have the length, `pffastconv_new_setup()` returns NULL.
It does not look for a longer named length.

**Tests.** In a build with this option, `ctest` runs the tests in `tests/named_lengths/` and
`tests/link/` only. The other tests need lengths that the library does not have. CMake says so.

[The builds of pffft](benchmarks.md#the-builds-of-pffft) has the sizes for some lengths.

## The shortest transforms

On some targets, the shortest lengths have functions of their own
([architecture.md](architecture.md#the-shortest-transforms)). The compiler's target decides, not the
CPU at run time: the table is in `src/fft/short_lengths.hpp`. `PFFFT_DISABLE_SHORT_TRANSFORMS`
leaves the functions out of the build. The thresholds of the 256-bit kernels have no effect on these
functions. In three cases, a setup runs the general code instead:

- Its tuning asks for prefetches or whole-line stores in arrays of this size.
- Its tuning leads to other factors: real 96 with a small `radix6_max`.
- It has four lanes, but the function is for [eight lanes](#eight-lanes-eight_lanes_max_complex):
  complex 64, f32 with AVX2 or with 256-bit RISC-V vectors, and f64 with AVX-512. CPUs for which
  `eight_lanes_max_complex` is 0 by default have no function there. Real 128 and 256 have functions
  for both, in f32 on x86-64.

Time saved against the general code in percent, GCC 14 / Clang 21: the mean of forward and backward,
ordered and unordered, in place and out of place. A negative number is a loss, "–" a length without
a function. EPYC runs the variant with AVX2 for f32 and with AVX-512 for f64. The X60 (`-march`
`rv64gcv_zvl256b`) has Clang 19. The M2 has Apple Clang, and its mean leaves out the unordered
transforms in place. For f32 real 128 and 256, both EPYCs run eight lanes.

| f32 | EPYC 9V74 | EPYC 9V45 | Neoverse N2 | M2 | SpacemiT X60 |
|---|---|---|---|---|---|
| real 32 | 19 / 27 | 17 / 23 | 8 / 9 | 27 | 22 / 23 |
| real 64 | 37 / 43 | 26 / 33 | 13 / 11 | 40 | 31 / 36 |
| real 96 | 28 / 31 | 18 / 23 | – | – | – |
| real 128 | 24 / 32 | 24 / 30 | – | – | – |
| real 256 | 11 / 13 | 11 / 13 | – | – | – |
| complex 16 | 37 / 39 | 37 / 39 | 25 / 23 | 43 | 35 / 34 |
| complex 32 | 22 / 23 | 19 / 19 | 13 / 11 | 32 | 27 / 17 |
| complex 48 | 21 / 23 | 17 / 17 | 8 / 4 | 23 | 12 / 13 |
| complex 64 | 20 / 22 | 15 / 15 | 3 / −1 | 18 | 16 / 19 |

| f64 | EPYC 9V74 | EPYC 9V45 | Neoverse N2 | M2 | SpacemiT X60 |
|---|---|---|---|---|---|
| real 32 | 18 / 30 | 15 / 24 | 5 / 2 | 21 | 15 / 21 |
| real 64 | 36 / 42 | 31 / 35 | 1 / −3 | 33 | 26 / 38 |
| real 96 | 24 / 32 | 20 / 25 | – | – | – |
| real 128 | 19 / 22 | 14 / 21 | – | – | – |
| real 256 | 15 / 21 | 16 / 21 | – | – | – |
| complex 16 | 30 / 35 | 29 / 34 | 10 / 16 | 36 | 25 / 35 |
| complex 32 | 19 / 24 | 18 / 21 | 5 / 5 | 24 | 18 / 17 |
| complex 48 | 15 / 23 | 12 / 17 | 2 / −1 | 7 | 8 / 11 |
| complex 64 | 17 / 15 | 18 / 18 | 2 / 0 | 9 | 6 / 9 |

- **64-bit Arm:** the list is for Apple's cores. The Neoverse N2 gains clearly only at the shortest
  lengths, and loses at f64 real 64: up to 10% in the slowest call, ordered backward. One stage of
  this transform already fills all 32 registers. Real 96, 128 and 256 gain on the M2, but not on the
  Neoverse N2 and V3, which lose up to 15%.
- **RISC-V, f64:** only for targets with vectors of at least 256 bits, such as `rv64gcv_zvl256b`. With
  `rv64gcv` and GCC 14, complex 16 took 27% longer and real 32 took 20% longer (SpacemiT X60). With
  `rv64gcv`, f32 saves 7 to 35%.
- **Longer ones** save too little for their code, 4 to 17 KiB each with four lanes: 1 to 15% at real
  512 and complex 96, 128 and 256 on x86-64.
- **SSE2** would save about as much as AVX2, but the functions are twice as large in f64. CPUs with
  AVX2 run that variant anyway.
- **Other targets** were not measured.

The code of all functions takes 79 to 88 KiB for f32 and 50 to 58 KiB for f64 on x86-64, 18 to 24 KiB
per precision on 64-bit Arm and 20 to 34 KiB on RISC-V. A library that dispatches at run time has this
in each variant with functions.

After a change of these functions, look at the code that GCC and Clang make. Seven details cost up to
40% at single lengths. The comments at their places in the source say what to avoid:

| Place | Without it |
|---|---|
| `alignas` of the arrays (`ShortTransform::short_forward`), AVX | loads and stores cross cache lines |
| one function per direction, `ShortTransform::hidden` | GCC loads all twiddles before a test and saves them on the stack |
| `BlockStore::whole` (`cplx_block8.hpp`), and `Short` in `steps_real8.hpp` | a load waits for two stores of half a vector, or for eight stores of a scalar |
| `ShortTransform::hidden_from_gcc`, real transforms with eight lanes | GCC 14 moves the halves of vectors through general-purpose registers, and real 128 forward takes 8 to 18% longer (EPYC 9V45) |
| `RealSteps::block_start` (`steps_real8.hpp`) computes with integers, the same transforms | Clang keeps the array in registers, and real 128 forward takes 6 to 12% longer |
| `ShortTransform::align_stack`, the same transforms | Clang, not GCC: saved registers can cross cache lines |
| `CplxBlock::load` and `store`, not a loop (`CplxSteps::cplx_finalize_loop`) | GCC makes a `memcpy`, and its loads wait for smaller stores |

## How to measure and choose

```sh
python3 benchmarks/tune.py                    # the thresholds (see --help); prints the table row
python3 benchmarks/tune.py --only split       # one of them
python3 benchmarks/compare_many.py base=HEAD x=HEAD --tune x=split=8m --sizes 1048576
```

- **Measure all values in one build.** Each value is a `--tune` of the same library, so all of them
  run the same code. One build per value would also measure where the linker puts the code.
- **Split thresholds that were not measured** follow from those that were. A transform depends on
  the threshold only through its number of split levels, so `benchmarks/split_sim.py` computes other
  thresholds from the results of a sweep. `--cases` lists the lengths that change. For complex
  transforms this needs a sweep without radix 8 (`radix8=never` in each `--tune`).
- **Change a row only for a clear gain:** more than half a percent of the geometric mean. All
  machines that share the row count the same.
- **Test mixed lengths before you decide,** such as 96000, 192000, 209952 and 1500000. `tune.py`
  measures 1, 3, 5, 9 and 15 times a power of two. With such lengths only, losses of 5 to 15% once
  went unseen.
- **Test the bits.** `radix6_max`, `eight_lanes_max_complex` and `split_radix8_min_complex` change
  them. So does `split_max_complex` where it is the limit of the eight lanes or where split transforms
  have radix 8, and for f32 `split_max_real`.
  These need the accuracy run in [accuracy.md](accuracy.md). All other thresholds must leave the
  bits equal: `accuracy.py master . --bits`.

**To add a CPU,** run `tune.py` twice on it. It builds a library with all kernels, so it also finds
thresholds that have no effect in a default library. Put the row that it prints above the rows that
match the CPU now, and add to this page the machine, the compiler, the date and the numbers. Please
send both outputs with the pull request.

Then run `ctest -R test_tuning_table` in a build for x86. If the test fails, a default library [does
not have](#kernels-that-no-cpu-chooses) a kernel that the new row asks for. The test says which rule
the row breaks. For example, a row with 256-bit rows, but no eight lanes, needs kernels that only
`PFFFT_ALL_KERNELS` keeps. Change the rule in `src/fft/chosen_kernels.hpp`. The test does not know
which CPUs have AVX2. So if a CPU without AVX2 gets whole lines, change the rule for them, too.

`tune.py` measures the 256-bit rows without eight lanes, because no pass can use them otherwise.
Their thresholds matter only if the row also switches eight lanes off.
