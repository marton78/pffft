# Benchmark results

These are measurements from December 2026: pffft against other FFT libraries on nine machines, and
against pffft 1.1.0. The page [benchmarks/README.md](../benchmarks/README.md) says how to measure
yourself.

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
| Apple M2, macOS | 1.06 | 1.45 | 1.02 | 2.23 | 5.35 | 2.81 | 3.01 | 2.40 |
| iPhone 11 Pro (A13), iOS | 1.11 | 1.50 | 1.14 | 2.33 | 5.29 | 2.60 | 3.17 | 2.53 |
| MediaTek MT6878, Android | 1.28 | 1.69 | - | 2.39 | 5.29 | 2.67 | 2.81 | 2.26 |
| Arm Neoverse N2, Linux | 1.35 | 1.84 | - | 2.09 | 5.37 | 3.02 | 5.24 | 2.55 |
| Microsoft Cobalt 100 (Neoverse N2), Windows, clang-cl | - | - | - | 2.69 | 5.09 | 2.85 | - | 2.51 |
| Intel Xeon 6975P-C, Linux | 0.86 | 1.34 | - | 2.39 | 8.43 | 3.37 | 5.48 | 3.33 |
| Intel Xeon Platinum 8573C, Windows, clang-cl | 1.07 | 1.98 | - | 4.26 | 6.99 | 3.35 | - | 2.84 |
| AMD EPYC 9V45, Linux | 0.96 | 1.83 | - | 2.11 | 9.31 | 3.86 | 6.93 | 3.86 |
| Intel Core i7-8700B, macOS (VM) | 1.11 | 1.82 | 0.98 | 2.83 | 6.37 | 3.07 | 3.87 | 2.03 |

The means cover fewer cases for some libraries. KISS FFT and Green FFT were measured in single
precision only. vDSP, Green FFT and Ooura's FFT can do powers of two only. `FFTW_MEASURE` ran up to
n = 65536.

**The portable libraries.** pffft was faster than PocketFFT, KISS FFT, FFTPACK, Green FFT and
Ooura's FFT in 4757 of 4760 cases. In the other three, Ooura's FFT was 3.3 to 12.3% faster: double
precision on the Core i7, at complex n = 262144 and 524288 and at real n = 2^20. The results at
these lengths vary from run to run there.

For long transforms in double precision (powers of two from 2^18), Ooura's FFT is the closest of the
five on eight of the nine machines: on average, pffft was 1.00 to 1.85 times as fast. On the EPYC
9V45, PocketFFT is the closest (1.51).

**FFTW** can plan a transform in different ways. `FFTW_ESTIMATE` plans at once, as pffft does.
`FFTW_MEASURE` tries several algorithms and takes the fastest, for up to a few seconds per length.
This time is not in the results, so they favour `FFTW_MEASURE`. The numbers in brackets, here and
for vDSP, are means as in the table. Single lengths can differ much from them.

- pffft was faster than `FFTW_ESTIMATE` on every machine with FFTW, in real (1.46 to 1.97) and
  complex transforms (1.22 to 2.05).
- Real transforms: pffft was faster than `FFTW_MEASURE` on the Arm machines (1.19 to 1.54), on the
  Core i7 (1.24), on the Xeon Platinum 8573C (1.13) and on the EPYC 9V45 (1.03). `FFTW_MEASURE` was
  faster on the Xeon 6975P-C (0.95).
- Complex transforms: `FFTW_MEASURE` was faster on Apple's chips (0.94 and 0.97), on the Xeon
  6975P-C (0.78) and on the EPYC 9V45 (0.90). pffft was faster on the MediaTek phone (1.11) and the
  Neoverse N2 (1.18). On the Xeon Platinum 8573C (1.01) and the Core i7 (1.00) they were as fast as
  each other.

**vDSP** is Apple's FFT.

- Single precision: vDSP was faster (0.67 to 0.95), except for real transforms on the iPhone (1.02).
  On Apple's chips it uses the AMX matrix unit, which all cores of a cluster share. So one thread at
  a time gains from it, while pffft runs on every core. AMX can also lower the clock of the chip: by
  up to 8.0% on the M2 and by 25% on the iPhone. The results count that against vDSP ([How it was
  measured](#how-it-was-measured)).
- Double precision: pffft was faster on Apple's chips (1.26 to 1.64). On the Intel Mac, pffft was
  faster in real transforms (1.19) and slower in complex ones (0.90).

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
| Apple M2 | 43.9% faster | 33.6% faster | 8.7% (f64 complex 524288) |
| iPhone 11 Pro | 39.2% | 38.1% | 13.7% (f32 real 737280) |
| MediaTek MT6878 | 34.6% | 49.3% | 13.0% (f64 complex 65536) |
| Intel Xeon 6975P-C, GCC | 73.9% | 74.6% | 19.4% (f32 real 1024) |
| Intel Core i7-8700B, Clang | 63.6% | 54.9% | 18.3% (f64 real 1024) |
| AMD EPYC 7763, GCC | 55.1% | 43.2% | 13.8% (f64 real 15360) |

For single precision alone, these averages are 32 to 57% on the Arm devices and 47 to 74% on the x86
machines. For double precision they are 33 to 42% and 40 to 82%.

The Core i7 is a shared virtual machine, and its results at long lengths vary from run to run. So
its row and its line in the chart combine five runs, and its bands are wider. From n = 4096, the
single runs gave between 54% and 59%.

Some of the largest gains:

- 212% at f32 real 32 and 205% at f64 real 32, both on the Core i7;
- 165% at f64 complex 256 on the Xeon, which uses eight lanes there;
- 153% at f32 real 524288 on the Xeon, where pffft now splits the transform into blocks;
- 136% at f32 real 2^20 on the MediaTek phone, for the same reason.

What made the difference:

- fused multiply-adds, and faster transposes on NEON;
- a radix-8 or radix-6 last pass, which saves one pass at many lengths;
- the reordering of the spectrum in the same sweep as the first or last pass;
- long transforms that run in blocks, so that each block stays in the cache;
- 256-bit and 512-bit vectors on x86-64, with eight lanes for many complex transforms;
- prefetches and stores of whole cache lines, chosen for the CPU ([tuning.md](tuning.md));
- NEON code for double precision, where 1.1.0 emulated AVX;
- work that moved from the transform to the setup.

## One chart per machine

The charts show the speed in GFLOPS on a logarithmic scale over the length n. Higher is faster.

- **Solid lines** are the powers of two.
- **Dashed lines** are the other lengths.
- **Dotted lines** are the other lengths for a library that can do powers of two only (vDSP, Green
  FFT, Ooura's FFT). The input is padded with zeros to the next power of two: the flops of n in the
  time of that power of two.
- **Bands** around a line show the range over the 3 trials.
- **Grey vertical lines** mark the lengths at which four arrays of n samples fill the L1, L2 and L3
  caches. That is about what a transform works on. They are missing where the cache sizes are not
  known.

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
![FFT speed on Intel Core i7-8700B](benchmarks/core-i7-8700b-macos.svg)

## How it was measured

- **Speed.** GFLOPS count 5·n·log2(n) operations per complex transform and 2.5·n·log2(n) per real
  one, as benchFFT does. The time is half of a forward and backward pair, with ordered output. It is
  the fastest of many short batches, and the median of 3 trials. pffft, FFTW and KISS FFT ran out of
  place, the other libraries in place.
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
- **Machines.** The M2 and the phones are real devices. The others are runners of GitHub, which are
  virtual machines on shared hosts.

The versions of pffft:

| Machines | Commit |
|---|---|
| iPhone 11 Pro | 1eb2ab9 |
| the other machines | 1c3703b |

1c3703b is the newer one. On the M2, it was 0.6% faster on average. The history of the project has
the transforms of 1eb2ab9 in commit c1f9c6d. The chart for the Arm devices calls both versions
"master".

To repeat a measurement:

```sh
python3 benchmarks/run.py --fftw -o local.csv -- --trials 3  # the libraries, on this computer
python3 benchmarks/compare.py c14802c master -o cmp.csv      # two versions of pffft, fewer lengths
uv run --with matplotlib python3 benchmarks/plot.py local.csv -o local.png
```
