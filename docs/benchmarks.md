# Benchmark results

These are measurements from December 2026: pffft against other FFT libraries on nine machines, and
against pffft 1.1.0. The page [benchmarks/README.md](../benchmarks/README.md) says how to measure
yourself.

- [Compared with other libraries](#compared-with-other-libraries)
- [Compared with pffft 1.1.0](#compared-with-pffft-110)
- [One chart per machine](#one-chart-per-machine)
- [How it was measured](#how-it-was-measured)

## Compared with other libraries

The table shows how many times as fast as each library pffft was. It is the geometric mean over 44
lengths from 32 to 2^20, real and complex, float and double. Above 1, pffft is faster. "-" means
that there is no such library on the machine.

| Machine | FFTW (measure) | FFTW (estimate) | vDSP | PocketFFT | KISS FFT | FFTPACK | Green FFT | Ooura's FFT |
|---|---|---|---|---|---|---|---|---|
| Apple M2, macOS | 1.05 | 1.44 | 1.01 | 2.22 | 5.31 | 2.79 | 2.97 | 2.37 |
| iPhone 11 Pro (A13), iOS | 1.11 | 1.50 | 1.14 | 2.33 | 5.29 | 2.60 | 3.17 | 2.53 |
| MediaTek MT6878, Android | 1.27 | 1.68 | - | 2.40 | 5.25 | 2.65 | 2.77 | 2.23 |
| Arm Neoverse N2, Linux | 1.34 | 1.84 | - | 2.09 | 5.30 | 3.03 | 5.25 | 2.57 |
| Microsoft Cobalt 100 (Neoverse N2), Windows, clang-cl | - | - | - | 2.67 | 5.05 | 2.83 | - | 2.49 |
| Intel Xeon 6975P-C, Linux | 0.85 | 1.33 | - | 2.38 | 8.35 | 3.34 | 5.42 | 3.30 |
| Intel Xeon Platinum 8573C, Windows, clang-cl | 1.06 | 1.94 | - | 4.11 | 6.77 | 3.27 | - | 2.77 |
| AMD EPYC 9V45, Linux | 0.94 | 1.81 | - | 2.08 | 9.31 | 3.81 | 6.83 | 3.79 |
| Intel Core i7-8700B, macOS (VM) | 1.07 | 1.80 | 0.96 | 2.79 | 6.25 | 3.04 | 3.84 | 2.03 |

The means cover fewer cases for some libraries. KISS FFT and Green FFT were measured in single
precision only. vDSP, Green FFT and Ooura's FFT can do powers of two only. `FFTW_MEASURE` ran up to
n = 65536.

**The portable libraries.** pffft was faster than PocketFFT, KISS FFT, FFTPACK, Green FFT and
Ooura's FFT in 4757 of 4760 cases. In the other three, Ooura's FFT was 1.2 to 5.6% faster: double
precision on the Core i7, at complex n = 524288 and 2^20 and at real n = 2^20. Ooura's FFT is the
closest at lengths that do not fit into the caches. It works in place, so it moves less data.

**FFTW** can plan a transform in different ways. `FFTW_ESTIMATE` plans at once, as pffft does.
`FFTW_MEASURE` tries several algorithms and takes the fastest, for up to a few seconds per length.
This time is not in the results, so they favour `FFTW_MEASURE`.

- pffft was faster than `FFTW_ESTIMATE` on every machine, in real (1.44 to 1.96) and complex
  transforms (1.22 to 2.01).
- Real transforms: pffft was faster than `FFTW_MEASURE` on every Arm machine (1.18 to 1.53), on the
  Core i7 (1.16) and on the Xeon Platinum 8573C (1.11). On the EPYC 9V45 they were as fast as each
  other.
- Complex transforms: `FFTW_MEASURE` was faster on Apple's chips (0.93 and 0.97), on the Xeon
  6975P-C (0.78) and on the EPYC 9V45 (0.88). pffft was faster on the MediaTek phone (1.11) and the
  Neoverse N2 (1.17).

**vDSP** is Apple's FFT.

- Single precision: vDSP was faster (0.65 to 0.95), except for real transforms on the iPhone (1.02).
  On Apple's chips it uses the AMX matrix unit, which all cores of a cluster share. So one thread at
  a time gains from it, while pffft runs on every core. AMX can also lower the clock of the chip: by
  up to 7.9% on the M2 and by 25% on the iPhone. The results count that against vDSP ([How it was
  measured](#how-it-was-measured)).
- Double precision: pffft was faster on Apple's chips (1.25 to 1.64). On the Intel Mac, pffft was
  faster in real transforms (1.16) and slower in complex ones (0.89).

## Compared with pffft 1.1.0

The single-precision FFT of pffft 1.1.0 (commit c14802c) is Julien Pommier's original code. So this
comparison shows what changed since then. It covers 45 lengths from 32 to 2^22. Both versions ran in
one process and took turns.

![pffft vs 1.1.0 on Apple M2, iPhone 11 Pro and MediaTek MT6878](benchmarks/pffft-vs-1.1.0.svg)

![pffft 9654181 vs 1.1.0 on Intel Xeon 6975P-C, Intel Core i7-8700B and AMD EPYC
7763](benchmarks/pffft-vs-1.1.0-x86.svg)

| Machine | n below 4096 | n from 4096 | Smallest gain |
|---|---|---|---|
| Apple M2 | 41.9% faster | 33.6% faster | 8.3% (f64 complex 524288) |
| iPhone 11 Pro | 39.2% | 38.1% | more than 8.3% |
| MediaTek MT6878 | 32.4% | 46.8% | 11.1% (f64 complex 2^22) |
| Intel Xeon 6975P-C, GCC | 71.2% | 74.9% | more than 13.8% |
| Intel Core i7-8700B, Clang | 59.6% | 51.8% | 13.8% (f64 real 1024) |

The chart for x86 also shows an AMD EPYC 7763. Those libraries were built with Microsoft's `cl.exe`,
which pffft no longer supports, so its numbers are not in the table.

The largest gains are:

- 195% at f32 real 32 on the Core i7;
- 161% at f64 complex 256 on the Xeon, which uses eight lanes there;
- 154% at f32 real 524288 on the Xeon, where pffft now splits the transform into blocks;
- 129% at f32 real 2^20 on the MediaTek phone, for the same reason.

What made the difference:

- fused multiply-adds, and faster transposes on NEON;
- a radix-8 or radix-6 last pass, which saves one pass at many lengths;
- the reordering of the spectrum in the same sweep as the first or last pass;
- long transforms that run in blocks, so that each block stays in the cache;
- 256-bit and 512-bit vectors on x86-64, with eight lanes for many complex transforms;
- prefetches and stores of whole cache lines, chosen for the CPU ([tuning.md](tuning.md));
- NEON instructions for double precision, which 1.1.0 emulated;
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
  caches. That is about what a transform works on.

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
The chart is in measured time, because the machine has no cycle counter for programs.

![FFT speed on AMD EPYC 9V45](benchmarks/epyc-9v45-linux.svg)

### Intel Core i7-8700B, macOS (GitHub runner, VM)
![FFT speed on Intel Core i7-8700B](benchmarks/core-i7-8700b-macos.svg)

## How it was measured

- **Speed.** GFLOPS count 5·n·log2(n) operations per complex transform and 2.5·n·log2(n) per real
  one, as benchFFT does. The time is half of a forward and backward pair, out of place, with ordered
  output. It is the fastest of many short batches, and the median of 3 trials.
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

| Machines | Commit | Difference to 9654181 |
|---|---|---|
| Xeon Platinum 8573C | 756d82d | other stores in the reordering, in this build |
| the other x86 machines | shortly before 9654181 | none in the machine code |
| the Arm machines | 1eb2ab9 | none in the machine code for Arm, except for the setup |

To repeat a measurement:

```sh
python3 benchmarks/run.py --fftw -o local.csv            # the libraries, on this computer
python3 benchmarks/compare.py c14802c master -o cmp.csv  # two versions of pffft
uv run --with matplotlib python3 benchmarks/plot.py local.csv -o local.png
```
