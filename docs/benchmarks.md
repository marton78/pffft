# Benchmark results

These are measurements from December 2026 and January 2027: pffft against other FFT libraries on ten
machines, and against pffft 1.1.0, and the compiled size of all of them. The page
[benchmarks/README.md](../benchmarks/README.md) says how to measure yourself.

- [Compared with other libraries](#compared-with-other-libraries)
- [Compared with Julien Pommier's original (pffft 1.1.0)](#compared-with-julien-pommiers-original-pffft-110)
- [Compiled size](#compiled-size)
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

## Compiled size

The table shows how much a program grows when it uses each library: code and constant data, in KiB.
The program does one forward and one backward transform, real and complex, in single precision. Its
length is known only at run time. Smaller is better. "-" means that the library was not built there
([why](#how-the-size-was-measured)).

| Platform | pffft | pffft 1.1.0 | FFTW | PocketFFT | KISS FFT | FFTPACK | Green FFT | Ooura's FFT |
|---|---|---|---|---|---|---|---|---|
| macOS, arm64 | 91 | 17 | 885 | 79 | 8.4 | 69 | 21 | 15 |
| macOS, x86-64 | 486 | 23 | 2821 | 121 | 15 | 101 | 28 | 20 |
| iOS, arm64 | 89 | 17 | 878 | 77 | 8.3 | 65 | 15 | 15 |
| Android, arm64 | 92 | 18 | 939 | 71 | 9.1 | 50 | 15 | 16 |
| Linux, x86-64 | 473 | 20 | 2888 | 98 | 11 | 65 | 85 | 32 |
| Linux, arm64 | 97 | 17 | 1154 | 73 | 7.7 | 50 | 41 | 22 |
| Linux, RISC-V | 412 | 34 | 681 | 32 | 5.2 | 20 | 32 | 22 |
| Linux, 32-bit Arm | 319 | 28 | 1129 | 32 | 5.0 | 20 | 36 | 20 |
| Linux, PowerPC (ppc64le) | 94 | - | 1196 | 87 | 10 | 62 | 54 | 29 |
| Windows, x86-64 | 608 | 23 | 2863 | 118 | 16 | 92 | - | 21 |
| Windows, arm64 | 97 | 16 | - | 70 | 7.8 | 56 | - | 14 |
| Cortex-M55 | 161 | 25 | 693 | 60 | 14 | 39 | 28 | 25 |
| WebAssembly | 111 | 30 | 597 | 108 | 16 | 79 | 26 | 25 |

- **pffft is larger than every library here except FFTW**, and on WebAssembly about as large as
  PocketFFT. FFTW is 1.7 to 13 times as large as pffft. KISS FFT is the smallest on every platform.
- **x86-64, RISC-V and 32-bit Arm** have the largest sizes, because a default build there contains
  the code several times, for several kinds of CPU. [The builds of pffft](#the-builds-of-pffft)
  shows how to get one copy.
- **pffft 1.1.0** was much smaller. The new version is 4 to 7 times as large where it has one copy,
  and 11 to 26 times on x86-64, RISC-V and 32-bit Arm. Much of [its
  speed](#compared-with-julien-pommiers-original-pffft-110) comes from more code.
  [Where the size comes from](#where-the-size-comes-from) has the details.
- **vDSP** is part of Apple's systems. A program that uses it contains no code of it, so the table
  has no column for it.

Double precision:

| Platform | pffft | pffft 1.1.0 | FFTW | PocketFFT | FFTPACK | Ooura's FFT |
|---|---|---|---|---|---|---|
| macOS, arm64 | 97 | 21 | 852 | 78 | 66 | 15 |
| macOS, x86-64 | 579 | 33 | 2626 | 126 | 93 | 22 |
| iOS, arm64 | 95 | 21 | 827 | 77 | 60 | 15 |
| Android, arm64 | 102 | 22 | 883 | 66 | 50 | 16 |
| Linux, x86-64 | 588 | 32 | 2716 | 68 | 53 | 30 |
| Linux, arm64 | 107 | 21 | 1057 | 57 | 38 | 20 |
| Linux, RISC-V | 216 | 31 | 663 | 31 | 20 | 21 |
| Linux, PowerPC (ppc64le) | 118 | - | 1087 | 64 | 48 | 25 |
| Windows, x86-64 | 646 | 36 | 2587 | 123 | 91 | 22 |
| Windows, arm64 | 105 | 20 | - | 61 | 54 | 14 |
| Cortex-M55 | 153 | 37 | 762 | 35 | 25 | 30 |
| WebAssembly | 126 | 39 | 613 | 98 | 52 | 27 |

KISS FFT and Green FFT are missing here: KISS FFT was compiled for single precision only, and Green
FFT has no double precision. 32-bit Arm was measured in single precision only, because FFTW has no
NEON code for double precision there.

**Only real or only complex transforms.** pffft, pffft 1.1.0 and FFTW choose the kind of transform
at run time, so the program contains both. In the other libraries, each kind has its own functions,
and the linker removes the unused ones. On macOS, arm64, a program with only complex transforms in
single precision grows by 27 KiB with FFTPACK instead of 69, and by 51 KiB with PocketFFT instead of
79.

**Compiled for size.** With `-Os` instead of `-O3`, PocketFFT, FFTPACK and KISS FFT shrink much more
than pffft:

| Platform | Option | pffft | pffft 1.1.0 | FFTW | PocketFFT | KISS FFT | FFTPACK | Green FFT | Ooura's FFT |
|---|---|---|---|---|---|---|---|---|---|
| Cortex-M55 | `-O3` | 161 | 25 | 693 | 60 | 14 | 39 | 28 | 25 |
| Cortex-M55 | `-Os` | 150 | 29 | 492 | 29 | 10.0 | 21 | 15 | 18 |
| WebAssembly | `-O3` | 111 | 30 | 597 | 108 | 16 | 79 | 26 | 25 |
| WebAssembly | `-Os` | 102 | 27 | 531 | 37 | 12 | 31 | 23 | 25 |

### Where the size comes from

The default build for x86-64 has two copies of the single-precision code, one for SSE2 and one for
AVX2. The table shows the parts of each copy, in KiB (Linux, GCC 14, built alone).

| Part | SSE2 | AVX2 |
|---|---|---|
| Kernels: one pass of the FFT each | 70 | 123 |
| Split of long transforms into blocks that fit into the cache | 36 | 71 |
| Functions for the shortest transforms | - | 78 |
| Steps before and after the passes, such as reordering the spectrum | 18 | 44 |
| Setup, tuning values, detection of the CPU | 15 | 29 |
| The rest | 7 | 14 |
| **Sum** | **145** | **358** |

Version 1.1.0 has 12 kernels with 12 KiB. The AVX2 copy has 87, because the same pass exists in
several versions: with four and eight lanes, with and without prefetches, and with another way to
store the results if the data is larger than the cache. The setup chooses the fastest version for
the length and the CPU. Eight lanes take 169 KiB of this copy, and the prefetches 81. These two
numbers overlap.

### The builds of pffft

Code and constant data in KiB, with `-O3`. "Program" is the program of the tables above, "library"
the whole static library with both precisions. On other systems with the same CPU, the sizes differ
by up to 15%.

| Platform | Build | Program, float | Program, double | Library |
|---|---|---|---|---|
| macOS, arm64 | default | 91 | 97 | 202 |
| macOS, arm64 | no short transforms | 72 | 74 | 159 |
| macOS, arm64 | no code for long transforms | 56 | 70 | 140 |
| macOS, arm64 | no short transforms, no code for long ones | 37 | 47 | 98 |
| macOS, arm64 | only real 1024 | 11 | 14 | 48 |
| macOS, arm64 | only complex 1024 | 7.9 | 15 | 39 |
| macOS, arm64 | only real 256, 480, 1024 and complex 512, 1024 | 23 | 41 | 82 |
| Linux, x86-64 | default | 473 | 588 | 1143 |
| Linux, x86-64 | SSE2 only | 145 | 194 | 370 |
| Linux, x86-64 | AVX2 only | 358 | 186 | 591 |
| Linux, x86-64 | no short transforms | 394 | 478 | 955 |
| Linux, x86-64 | no code for long transforms | 256 | 346 | 686 |
| Linux, x86-64 | no short transforms, no code for long ones | 176 | 237 | 498 |
| Linux, x86-64 | SSE2 only, no short transforms, no code for long ones | 55 | 94 | 180 |
| Linux, x86-64 | AVX2 only, no short transforms, no code for long ones | 115 | 53 | 216 |
| Linux, x86-64 | only real 1024 | 54 | 72 | 230 |
| Linux, x86-64 | SSE2, real 1024 only | 17 | 27 | 87 |
| Linux, x86-64 | AVX2, real 1024 only | 29 | 17 | 102 |
| Linux, x86-64 | only complex 1024 | 38 | 96 | 217 |
| Linux, x86-64 | SSE2, complex 1024 only | 13 | 31 | 77 |
| Linux, x86-64 | AVX2, complex 1024 only | 20 | 25 | 82 |
| Linux, x86-64 | only real 256, 480, 1024 and complex 512, 1024 | 129 | 266 | 486 |
| Linux, x86-64 | SSE2, real 256, 480, 1024 and complex 512, 1024 only | 34 | 108 | 179 |
| Linux, x86-64 | AVX2, real 256, 480, 1024 and complex 512, 1024 only | 82 | 72 | 207 |
| Linux, RISC-V | default | 412 | 216 | 708 |
| Linux, RISC-V | scalar code only | 117 | 109 | 260 |
| Linux, RISC-V | 256-bit RVV only | 165 | 102 | 314 |
| Linux, RISC-V | no short transforms | 347 | 182 | 609 |
| Linux, RISC-V | no code for long transforms | 296 | 167 | 541 |
| Linux, RISC-V | no short transforms, no code for long ones | 232 | 132 | 443 |
| Linux, RISC-V | scalar code only, no code for long transforms | 88 | 82 | 203 |
| Linux, RISC-V | 256-bit RVV only, no short transforms, no code for long ones | 89 | 45 | 181 |
| Linux, 32-bit Arm | default | 319 | - | 509 |
| Linux, 32-bit Arm | scalar code only | 157 | - | 324 |
| Linux, 32-bit Arm | NEON with FMA only | 83 | - | 228 |
| Cortex-M55 | default | 161 | 153 | 331 |
| Cortex-M55 | no code for long transforms | 88 | 111 | 216 |
| Cortex-M55 | Helium | 102 | 153 | 272 |
| Cortex-M55 | one lane | 34 | 34 | 59 |
| WebAssembly | default | 111 | 126 | 265 |
| WebAssembly | no code for long transforms | 60 | 86 | 172 |

- **One kind of CPU.** `TARGET_C_ARCH` builds one copy. Then the program runs only on CPUs that have
  its instructions. `PFFFT_SIMD_VARIANTS_FILE=` (empty) builds one copy for all CPUs, which is
  slower on newer ones. See [SIMD variants](platforms.md#simd-variants).
- **No short transforms.** `PFFFT_DISABLE_SHORT_TRANSFORMS` leaves out the functions for the
  shortest transforms. These lengths get slower. Only the code for AVX2, AVX-512, 64-bit Arm and
  RISC-V vectors has these functions.
- **No code for long transforms.** `PFFFT_DISABLE_LONG_TRANSFORMS` leaves out the code that only helps
  if the data do not fit in the L1 cache. All lengths still work, but long ones get slower. See
  [A library without the code for long
  transforms](tuning.md#a-library-without-the-code-for-long-transforms).
- **Only some lengths.** `PFFFT_LENGTHS` names the lengths of the library. It has no others. With
  only real or only complex lengths, the program has only transforms of this kind. In double
  precision, complex 1024 has an array of 16 KiB. From this size on, the library has the code for
  long transforms and the table of CPUs (3 KiB). See [A library for named
  lengths](tuning.md#a-library-for-named-lengths).
- **Single precision only.** `PFFFT_USE_TYPE_DOUBLE=OFF` makes the library smaller. It does not
  change a program that uses only `float`, because the linker leaves out the code for `double`
  anyway.
- **Cortex-M55.** By default, pffft computes with four values at a time, also without vector
  instructions. `PFFFT_USE_SCALAR_VECT=OFF` computes with one value at a time, in a fifth of the
  code. This page has no speeds for Cortex-M. Helium is [experimental](platforms.md#arm-cortex-m).

### The whole library

If the linker removes nothing, a program grows by about the whole static library. In single
precision, pffft's library is 6 to 22% larger than the numbers in the first table, for example
515 KiB instead of 473 on Linux, x86-64. It is still the second largest after FFTW on every
platform. `code_size.py` prints the sizes of all libraries.

### What the libraries can do

| Library | Precision | Lengths | SIMD code |
|---|---|---|---|
| pffft | float, double | 32 (real) or 16 (complex) times factors of 2, 3 and 5; 2 or 1 instead of 32 or 16 with one lane | SSE2, AVX2, AVX-512, NEON, RISC-V V, AltiVec, WebAssembly |
| pffft 1.1.0 | float, double | the same | SSE, AVX, NEON, AltiVec; WebAssembly through NEON |
| FFTW | float, double, long double | all | SSE2, AVX, AVX2, AVX-512, NEON, AltiVec, VSX |
| PocketFFT (C version) | float, double | all | none |
| KISS FFT | float or double, chosen at compile time; fixed point | all; even ones for real transforms | none for a single transform |
| FFTPACK | float or double, chosen at compile time | all | none |
| Green FFT | float | powers of two | none |
| Ooura's FFT | float or double, chosen at compile time | powers of two | none |

All of them have real and complex transforms. FFTW also has transforms in several dimensions, cosine
and sine transforms, and a planner that looks for the fastest algorithm. The planner can choose any
of FFTW's many generated functions at run time, so the linker keeps nearly all of them.

### How the size was measured

- **Program.** [code_size/main.c](../benchmarks/code_size/main.c) makes random numbers, transforms
  them forward and backward, and checks both results. The same program without an FFT is subtracted.
- **Linking.** The libraries are static. Each function has a section of its own, and the linker
  removes the unused ones (`--gc-sections`, `-dead_strip`, `/OPT:REF`). Without a section per
  function, it can only remove whole object files. On Linux, x86-64, pffft then grows a program by
  475 KiB instead of 473, FFTPACK by 75 instead of 65, and pffft 1.1.0 by 35 instead of 20.
- **What counts.** The sizes of the sections with code and with initialised data, which include
  tables of pointers. Unwind tables, symbols, debug information and what the dynamic linker needs do
  not count. The sizes are not rounded up to pages.
- **Functions of other libraries.** pffft, KISS FFT, FFTPACK and some others call `sin()` and
  `cos()`. On the desktop systems and phones, these come from the system and do not count. On
  Cortex-M55 and WebAssembly, the program contains the C library, so the functions that only the FFT
  needs do count. On Cortex-M55, these are 4 KiB for pffft, 7 for KISS FFT, 2 for FFTPACK and for
  pffft 1.1.0, 34 for FFTW, and none for PocketFFT, which computes sines itself. With a static C
  library on Linux, x86-64, pffft adds 12 KiB more than in the table, KISS FFT 12 more and FFTW 19
  more. No library adds a C++ runtime: pffft is written in C++, but does not need one.
- **Compilers.** macOS and iOS: Apple Clang 21.0.0. Android: Clang 18 of NDK 27.3. Linux: GCC 14.2.
  Windows: clang-cl 22.1.3. Cortex-M55: Arm GNU 16.2.1 with newlib. WebAssembly: Emscripten 7.0.5
  with `-msimd128`. The option is `-O3`, on Windows `/O2`. Another compiler can change a size much.
  On Linux, x86-64, Clang 18 makes 28 KiB of Green FFT instead of 85, 114 of PocketFFT instead of
  98, and 472 of pffft instead of 473.
- **Instructions.** Each library was built for all CPUs of the platform, and not for one CPU as for
  the speeds above. On x86-64, pffft has SSE2 and AVX2, and in double precision also AVX-512. FFTW
  has SSE2, AVX and AVX2 there; AVX-512 would add about 510 KiB to FFTW in double precision. FFTW
  also has NEON on Arm, VSX on PowerPC, and no vector code on RISC-V, Cortex-M55 and WebAssembly.
  For the speeds on RISC-V, FFTW had its generic SIMD code. Without NEON for double, it was built
  for single precision only on 32-bit Arm.
- **Versions.** pffft: the version that added `PFFFT_ALL_KERNELS`. The others: pffft 1.1.0 c14802c,
  FFTW 3.3.10, PocketFFT 78a0254, KISS FFT bf9eadc, Green FFT 0c1fc0e, Ooura's FFT 7128542. FFTPACK
  is the copy in `benchmarks/`. PocketFFT is its C version, as for the speeds.
- **Older numbers.** pffft was not measured again on Windows, Cortex-M55 and WebAssembly. The
  numbers there are for e6ad51e, and with `PFFFT_DISABLE_LONG_TRANSFORMS` for 1e6e584. The current
  version is smaller: its table of thresholds has only the rows for one architecture, and on x86-64
  it has [fewer kernels](tuning.md#kernels-that-no-cpu-chooses).
- **Missing.** FFTW's CMake build, the only one for Windows, has no NEON. Green FFT crashes on
  Windows. pffft 1.1.0 does not compile for 64-bit PowerPC (little-endian).
- **Checks.** The programs computed correct results on macOS, Linux, Windows, Cortex-M55 (QEMU) and
  WebAssembly (Node.js). Linux on other CPUs than x86-64 ran in QEMU, x86-64 on macOS in Rosetta.
  The programs for iOS and Android were built, but not run.

To repeat it, get the other libraries with `git submodule update --init`, then run
`python3 benchmarks/code_size.py --platform macos-arm64 --fftw -o sizes.csv`. `--list` prints the
other platforms, `--opt=-Os` compiles for size, and `--report` prints the tables of CSV
files.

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
