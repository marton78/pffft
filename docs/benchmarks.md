# Benchmark results

These are measurements from December 2026 and January 2027: pffft against other FFT libraries on ten
machines, and against pffft 1.1.0. The page [benchmarks/README.md](../benchmarks/README.md) says how
to measure yourself.

- [Compared with other libraries](#compared-with-other-libraries)
- [Compared with Julien Pommier's original (pffft 1.1.0)](#compared-with-julien-pommiers-original-pffft-110)
- [One chart per machine](#one-chart-per-machine)
- [How it was measured](#how-it-was-measured)

## Compared with other libraries

The table shows how many times as fast as each library pffft was. It is the geometric mean over 44
lengths from 32 to 2^20, real and complex, float and double. Above 1, pffft is faster. "-" means
that there is no such library on the machine.

| Machine | FFTW (measure) | FFTW (estimate) | vDSP | PocketFFT | KISS FFT | FFTPACK | Green FFT | Ooura's FFT |
|---|---|---|---|---|---|---|---|---|
| Apple M2, macOS | 1.08 | 1.47 | 1.06 | 2.26 | 5.45 | 2.83 | 3.14 | 2.48 |
| iPhone 11 Pro (A13), iOS | 1.13 | 1.53 | 1.17 | 2.35 | 5.38 | 2.63 | 3.32 | 2.65 |
| MediaTek MT6878, Android | 1.29 | 1.71 | - | 2.41 | 5.34 | 2.70 | 2.90 | 2.32 |
| Arm Neoverse N2, Linux | 1.36 | 1.85 | - | 2.10 | 5.40 | 3.04 | 5.37 | 2.60 |
| Microsoft Cobalt 100 (Neoverse N2), Windows, clang-cl | - | - | - | 2.71 | 5.19 | 2.87 | - | 2.56 |
| Intel Xeon 6975P-C, Linux | 0.93 | 1.44 | - | 2.58 | 9.53 | 3.63 | 6.49 | 3.73 |
| Intel Xeon Platinum 8573C, Windows, clang-cl | 1.13 | 2.05 | - | 4.29 | 7.37 | 3.44 | - | 2.99 |
| AMD EPYC 9V45, Linux | 1.03 | 1.97 | - | 2.27 | 10.72 | 4.18 | 8.56 | 4.38 |
| Intel Core i7-8700B, macOS (VM) | 1.18 | 1.93 | 1.07 | 2.99 | 6.92 | 3.25 | 4.46 | 2.23 |
| SpacemiT X60 (RISC-V), Linux | 1.23 | 2.44 | - | 2.27 | 5.66 | 3.04 | 4.16 | 1.89 |

The means cover fewer cases for some libraries. KISS FFT and Green FFT were measured in single
precision only. vDSP, Green FFT and Ooura's FFT can do powers of two only. `FFTW_MEASURE` ran up to
n = 65536.

The numbers in the following paragraphs cover the first nine machines. [RISC-V](#risc-v) has its own
section below.

**The portable libraries.** pffft was faster than PocketFFT, KISS FFT, FFTPACK, Green FFT and
Ooura's FFT in 4759 of 4760 cases. In the other one, Ooura's FFT was 1.7% faster: double precision
on the Core i7, at complex n = 524288. Results at such lengths vary from run to run there.

Three of the five have double precision. For long transforms (powers of two from 2^18), Ooura's FFT
is the closest of these on eight of the nine machines: on average, pffft was 1.10 to 1.85 times as
fast. On the EPYC 9V45, PocketFFT is the closest (1.50).

**FFTW** can plan a transform in different ways. `FFTW_ESTIMATE` plans at once, as pffft does.
`FFTW_MEASURE` tries several algorithms and takes the fastest, for up to a few seconds per length.
This time is not in the results, so they favour `FFTW_MEASURE`. The numbers in brackets, here and
for vDSP, are means as in the table. Single lengths can differ much from them.

- pffft was faster than `FFTW_ESTIMATE` on every machine with FFTW, in real (1.54 to 2.27) and
  complex transforms (1.25 to 2.01).
- Real transforms: pffft was faster than `FFTW_MEASURE` on every machine with FFTW: on the Arm
  machines (1.22 to 1.55), on the Core i7 (1.35), on the Xeon Platinum 8573C (1.24), on the EPYC
  9V45 (1.20) and on the Xeon 6975P-C (1.10). In double precision alone, they were as fast as each
  other on the Xeon 6975P-C (1.01).
- Complex transforms: `FFTW_MEASURE` was faster on the M2 (0.95), on the Xeon 6975P-C (0.79) and on
  the EPYC 9V45 (0.89). pffft was faster on the MediaTek phone (1.12) and the Neoverse N2 (1.19). On
  the Xeon Platinum 8573C (1.02), the iPhone (0.99) and the Core i7 (1.03), they were about as fast
  as each other.

**vDSP** is Apple's FFT.

- Single precision: vDSP was faster on Apple's chips (0.69 to 0.88), except for real transforms on
  the iPhone (1.04). It uses their AMX matrix unit, which all cores of a cluster share. So one
  thread at a time gains from AMX, while pffft runs on every core. AMX can also lower the clock of
  the chip: by up to 8% on the M2 and on the iPhone. The results count that against vDSP ([How it
  was measured](#how-it-was-measured)). On the Intel Mac, pffft was faster in real transforms
  (1.09), and they were about as fast as each other in complex ones (1.03).
- Double precision: pffft was faster on Apple's chips (1.28 to 1.70). On the Intel Mac, pffft was
  faster in real transforms (1.25) and slower in complex ones (0.93).

### RISC-V

The SpacemiT X60 is the CPU core of the Banana Pi BPI-F3, a single-board computer with the SpacemiT
K1 chip. Its vector registers have 256 bits, and it runs at 1.6 GHz.

- The portable libraries: pffft was faster in 533 of 536 cases. The other three are in double
  precision: Ooura's FFT was faster at complex n = 1024 (0.91) and 16384 (0.83), and equally fast at
  real n = 131072 (0.99).
- Real transforms: pffft was faster than `FFTW_MEASURE` on average (single precision 1.64, double
  1.16). They were equally fast at n = 20480 in double precision. At all other lengths, pffft was
  faster.
- Complex transforms, single precision (1.15): `FFTW_MEASURE` was faster at eight of 36 lengths, by
  far the most at n = 96 (0.56) and 160 (0.62). There, `FFTW_ESTIMATE` was faster too (0.63 and
  0.74). pffft has eight lanes only at multiples of 64 below 65536, and four at the other lengths.
- Complex transforms, double precision (1.03): `FFTW_MEASURE` was faster at 16 of 36 lengths. The
  largest difference was at n = 15360 (0.72).
- `FFTW_ESTIMATE` was faster only at complex n = 96 and 160 in single precision. On average, pffft
  was 2.44 times as fast.
- Above 16384 points, the times vary much: at real n = 131072 in double precision, the slowest trial
  of pffft took three times as long as the fastest. So the results of single lengths are uncertain
  there.

## Compared with Julien Pommier's original (pffft 1.1.0)

The single-precision FFT of version 1.1.0 was still Julien Pommier's code, apart from small changes.
So this comparison shows what a program gains if it moves from the original to this version. The
original has no double precision. There, the comparison is with the code that 1.1.0 had added.

The measured commit is c14802c, shortly after 1.1.0. It has the same transforms, but it also uses
NEON on 64-bit Arm. A default build of 1.1.0 did not. The comparison covers 45 lengths from 32 to
2^22. Both versions ran in one process and took turns.

![pffft vs 1.1.0 on Apple M2, iPhone 11 Pro and MediaTek MT6878](benchmarks/pffft-vs-1.1.0.svg)

![pffft vs 1.1.0 on Intel Xeon 6975P-C, Intel Core i7-8700B and AMD EPYC
7763](benchmarks/pffft-vs-1.1.0-x86.svg)

The table shows the average gain (arithmetic mean) over the lengths, real and complex, float and
double. The last column is the smallest gain of a single case.

| Machine | n below 4096 | n from 4096 | Smallest gain |
|---|---|---|---|
| Apple M2 | 51.7% faster | 33.8% faster | 5.9% (f64 complex 524288) |
| iPhone 11 Pro | 46.6% | 36.2% | 13.8% (f32 real 737280) |
| MediaTek MT6878 | 39.3% | 48.2% | 10.5% (f64 complex 65536) |
| Intel Xeon 6975P-C, GCC | 89.6% | 85.8% | 24.4% (f32 real 4000) |
| Intel Core i7-8700B, Clang | 84.7% | 60.5% | 19.3% (f64 real 1024) |
| AMD EPYC 7763, GCC | 72.4% | 45.9% | 12.5% (f64 real 737280) |
| SpacemiT X60, GCC (scalar code in 1.1.0) | 193.7% | 178.4% | 51.5% (f64 real 1024) |

For single precision alone, these averages are 32 to 56% on the Arm devices and 57 to 98% on the x86
machines. For double precision they are 35 to 49% and 35 to 92%.

The SpacemiT X60 is a special case. Version 1.1.0 has no vector code for RISC-V, so its row compares
vectors with scalar code. The charts, the averages for single and double precision and the largest
gains below leave it out.

The Core i7 and the EPYC are shared virtual machines, and their results at long lengths vary from
run to run. In five earlier runs on the Core i7, all of the same code, the averages from n = 4096
differed by up to 5 percentage points and the gains at single lengths by up to 36. The table shows
one run per machine. The Core i7 was measured twice with this version. In the first run, all
libraries were slower at long lengths, by up to 40%, and not by the same factor. So this page shows
the second one. The first one gave 84.5% below n = 4096 and 62.7% from there on.

The EPYC 7763 had two runs. The table and the chart show the second one. The first one gave 50.0%
from n = 4096. But above 2^20 points, its times were longer, on average by 36% for 1.1.0 and by 23%
for the new version, and they varied more between the trials. In the second run, complex transforms
in single precision from n = 48000 to 2^20 were up to 17% slower than in an earlier run with older
code. Timed side by side on such a machine, the versions are equally fast at these lengths, so the
code is not the cause.

Some of the largest gains:

- 295% at f32 real 32 and 289% at f64 real 32, both on the Core i7;
- 224% at f64 real 32 on the EPYC 7763, and 187% at f32 real 32 on the M2;
- 171% at f64 complex 256 on the Xeon, which uses eight lanes there;
- 155% at f32 real 524288 on the Xeon, where pffft now splits the transform into blocks;
- 136% at f32 real 2^20 on the MediaTek phone, for the same reason.

What made the difference:

- functions of their own for [the shortest transforms](tuning.md#the-shortest-transforms);
- fused multiply-adds, and faster transposes on NEON;
- a radix-8 or radix-6 last pass, which saves one pass at many lengths;
- the reordering of the spectrum in the same sweep as the first or last pass;
- long transforms that run in blocks, so that each block stays in the cache. On Intel's CPUs,
  complex ones can begin with radix 8;
- 256-bit and 512-bit vectors on x86-64, with eight lanes for many complex transforms, and in single
  precision for many real ones;
- prefetches and stores of whole cache lines, chosen for the CPU ([tuning.md](tuning.md));
- NEON code for double precision, where 1.1.0 emulated AVX;
- vector code for RISC-V, with eight lanes for many transforms in single precision;
- work that moved from the transform to the setup.

## One chart per machine

The charts show the speed in GFLOPS on a logarithmic scale over the length n. Higher is faster.

- **Solid lines** are the powers of two.
- **Dashed lines** are the other lengths.
- **Dotted lines** are the other lengths for a library that can do powers of two only (vDSP, Green
  FFT, Ooura's FFT). The input is padded with zeros to the next power of two: the flops of n in the
  time of that power of two.
- **Bands** around a line show the range over the trials: 3, and 9 on the SpacemiT X60 above 16384
  points.
- **Grey vertical lines** mark the lengths at which four arrays of n samples fill the L1, L2 and L3
  caches. That is about what a transform works on. They are missing where the cache sizes are not
  known, or where the length is not on the chart.

If cycles were counted, the subtitle gives the clock that converted them to time.

### Apple M2, macOS
![FFT speed on Apple M2](benchmarks/apple-m2-macos.svg)

### iPhone 11 Pro (A13), iOS
![FFT speed on iPhone 11 Pro](benchmarks/iphone-11-pro-ios.svg)

### MediaTek MT6878, Android
![FFT speed on MediaTek MT6878](benchmarks/mediatek-mt6878-android.svg)

### Arm Neoverse N2, Linux (GitHub runner)
![FFT speed on Arm Neoverse N2](benchmarks/neoverse-n2-linux.svg)

### Microsoft Cobalt 100, Windows (GitHub runner)
Built with clang-cl. FFTW is missing, because its CMake build, the only one for Windows, has no
NEON. Green FFT crashes on Windows.

![FFT speed on Microsoft Cobalt 100](benchmarks/cobalt-100-windows.svg)

### Intel Xeon 6975P-C, Linux (GitHub runner)
![FFT speed on Intel Xeon 6975P-C](benchmarks/xeon-6975p-c-linux.svg)

### Intel Xeon Platinum 8573C, Windows (GitHub runner)
Built with clang-cl and `/arch:AVX512`. FFTW has AVX2 only, because its CMake build has no AVX-512.

![FFT speed on Intel Xeon Platinum 8573C](benchmarks/xeon-platinum-8573c-windows.svg)

### AMD EPYC 9V45, Linux (GitHub runner)
![FFT speed on AMD EPYC 9V45](benchmarks/epyc-9v45-linux.svg)

### Intel Core i7-8700B, macOS (GitHub runner, VM)
In this run, the virtual machine was about 23% slower than in others, for all libraries alike. So
compare the libraries with each other, and not with the charts of other versions.

![FFT speed on Intel Core i7-8700B](benchmarks/core-i7-8700b-macos.svg)

### SpacemiT X60 (RISC-V), Linux (Banana Pi BPI-F3)
The times at long lengths vary much from run to run, so the bands are wide.

![FFT speed on SpacemiT X60](benchmarks/spacemit-x60-linux.svg)

## How it was measured

- **Speed.** GFLOPS count 5·n·log2(n) operations per complex transform and 2.5·n·log2(n) per real
  one, as benchFFT does. The time is half of a forward and backward pair, with ordered output. It is
  the fastest of many short batches, and the median of 3 trials. The SpacemiT X60 has 9 trials from
  three runs above 16384 points. pffft, FFTW and KISS FFT ran out of place, the other libraries in
  place.
- **Time.** On the M2, the iPhone, the MediaTek phone, the Neoverse N2 and the Xeon 6975P-C, the
  time is the number of CPU cycles at the median clock of the run. Elsewhere it is the measured
  time.
- **Clock.** Cycles are only fair if every library runs at the same clock. If a library lowers the
  clock by more than 2%, as vDSP does with AMX, its cycles are divided by the ratio of the clocks.
  [benchmarks/README.md](../benchmarks/README.md) explains the method and its limits.
- **Builds.** Each library was compiled from source with the best flags for the CPU: `-march=native`
  on Linux and macOS, `/arch:AVX512` with clang-cl on the Xeon Platinum 8573C, and the defaults on
  the Cobalt 100 and the phones. FFTW is version 3.3.10 with its SIMD code. vDSP is part of the
  system.
- **Builds for RISC-V.** GCC 14.2 with `-O3 -march=rv64gcv_zvl256b`. pffft also has
  `-ffp-contract=fast`, which its CMake build sets for RISC-V. FFTW has no code for RISC-V vectors,
  so it was built with its generic SIMD code of 128 and 256 bits. `FFTW_MEASURE` needs a timer, and
  FFTW has none for RISC-V, so one was added (`rdtime`). PocketFFT also has `-fno-tree-vectorize`
  for real transforms in single precision: GCC's automatic vector code stops with a bus error on
  this CPU. For the same reason, pffft 1.1.0 was built for `rv64gc`, without vectors.
- **Machines.** The M2 and the phones are real devices. So is the Banana Pi, but other users share
  it. The others are runners of GitHub, which are virtual machines on shared hosts.

The versions of pffft:

| Machines | Commit |
|---|---|
| Apple M2 | 2a5d736 |
| iPhone 11 Pro | 529a7aa |
| SpacemiT X60, real float transforms | ccadbef |
| SpacemiT X60, the others | cba52fc |
| MediaTek MT6878, Neoverse N2 and Cobalt 100 | aea74f8 |
| the EPYCs | ffc4adf |
| the Intel machines | e6ad51e |

2a5d736 adds one change to aea74f8, in ordered backward complex transforms. The M2 ran a slightly
older state of 2a5d736, which has the same machine code on Apple's CPUs. 529a7aa adds only changes
for RISC-V to 2a5d736. The chart for the Arm devices calls all three versions "master". cba52fc has
the same code as aea74f8. ccadbef adds eight lanes for real transforms in single precision on
RISC-V. The measured code was a slightly older state of it, which is as fast (0.2% difference on
average).

ffc4adf adds changes for x86-64: eight lanes for real transforms in single precision and for split
complex ones, earlier splits of complex transforms on the Xeon Platinum 8573C (and on the 8370C,
which is not on this page), and more prefetches in single-precision real transforms on Intel CPUs.
On 64-bit Arm, these changes do not alter the machine code of the transforms. On RISC-V, some loops
of real transforms with eight lanes use other registers, and one loop has two instructions less.
This was not timed. ffc4adf also contains a clean-up of the source code, which changed the machine
code of some functions around the passes.

e6ad51e adds radix 8 at the beginning of split complex transforms on Intel's CPUs
([tuning.md](tuning.md#radix-8-in-split-transforms-split_radix8_min_complex)). The EPYCs and the Arm
and RISC-V machines do not use it. The chart for the x86 machines calls both versions "master".

To repeat a measurement:

```sh
python3 benchmarks/run.py --fftw -o local.csv -- --trials 3  # the libraries, on this computer
python3 benchmarks/compare.py c14802c master -o cmp.csv      # two versions of pffft, fewer lengths
uv run --with matplotlib python3 benchmarks/plot.py local.csv -o local.png
```
