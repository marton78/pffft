# pffft benchmark results

Measured with [bench_fft](../benchmarks/README.md) in December 2026: pffft
(commit e53b979) against the FFT libraries it is usually compared with, on
nine machines, and against pffft 1.1.0, which is as fast as Julien
Pommier's original, on six. Every chart has a panel per precision (f32,
f64) and transform kind (real, complex). The charts per machine cover 44
lengths from 32 to 2^20: the powers of two and 28 other lengths with
factors 3 and 5. The comparisons with 1.1.0 cover 45 lengths from 32 to
2^22: the powers of two and 27 others, 11 of them from 192000 up.

## Summary

pffft's speed relative to each library: the geometric mean over the 176
cases of a machine (2 precisions × 2 kinds × 44 lengths) of the other
library's time over pffft's. Above 1, pffft is faster; "-" means the library
is not available there.

| Machine | FFTW (measure) | FFTW (estimate) | vDSP | PocketFFT | KISS FFT | FFTPACK | Green FFT | Ooura's FFT |
|---|---|---|---|---|---|---|---|---|
| Apple M2, macOS | 1.01 | 1.38 | 0.96 | 2.13 | 5.08 | 2.67 | 2.82 | 2.26 |
| iPhone 11 Pro (A13), iOS | 1.07 | 1.45 | 1.09 | 2.24 | 5.10 | 2.51 | 3.03 | 2.43 |
| MediaTek MT6878, Android | 1.24 | 1.64 | - | 2.35 | 5.05 | 2.58 | 2.66 | 2.14 |
| Arm Neoverse N2, Linux | 1.32 | 1.81 | - | 2.04 | 5.22 | 2.96 | 5.09 | 2.49 |
| Microsoft Cobalt 100 (Neoverse N2), Windows, clang-cl | - | - | - | 2.61 | 4.96 | 2.76 | - | 2.41 |
| Intel Xeon 6975P-C, Linux | 0.74 | 1.16 | - | 2.05 | 6.86 | 2.88 | 4.50 | 2.83 |
| Intel Xeon Platinum 8573C, Windows, clang-cl | 0.86 | 1.65 | - | 3.52 | 5.80 | 2.76 | - | 2.36 |
| AMD EPYC 9V45, Linux | 0.77 | 1.51 | - | 1.74 | 7.49 | 3.18 | 5.51 | 3.15 |
| Intel Core i7-8700B, macOS (VM) | 0.92 | 1.61 | 0.84 | 2.48 | 5.23 | 2.71 | 3.31 | 1.81 |

KISS FFT and Green FFT are measured in single precision only. vDSP, Green
FFT and Ooura's FFT do only powers of two, and `FFTW_MEASURE` runs only up
to n = 65536, so their means are over those cases.

- **Portable libraries.** pffft was faster than PocketFFT, KISS FFT,
  FFTPACK, Green FFT and Ooura's FFT in 4753 of the 4760 cases.
  - *Ooura's FFT*, 2 of the 7 exceptions, both in double precision at
    n = 2^20 on the Core i7, real and complex (5.1% and 1.9%). Ooura's FFT
    works in place, so out of cache it moves less data than pffft's ordered
    transform out of place. On the M2,
    the iPhone, the Neoverse N2 and the Cobalt 100, pffft was 1.4 to 2.1
    times as fast in double precision from 2^18 to 2^20, on the MediaTek
    phone 1.07 to 1.40 times, on the EPYC 9V45 1.18 to 2.31 times, on the
    Xeons 1.02 to 1.40 times and on the Core i7 1.03 to 1.31 times below
    2^20.
  - *PocketFFT*: 5 cases on the AMD EPYC 9V45, single-precision complex
    lengths that are not powers of two from 3200 to 72000, where pffft was
    up to 4.9% slower.
- **FFTW** plans a transform in one of several modes; two are measured here.
  `FFTW_ESTIMATE` plans at once, as pffft and the other libraries do.
  `FFTW_MEASURE` times candidate algorithms on the machine and keeps the
  fastest, which takes up to a few seconds per length. The benchmark leaves
  that planning time out, so the comparison favours `FFTW_MEASURE`: in an
  application its cost pays off only over many transforms of one length.
  - *Real transforms.* pffft was faster than `FFTW_ESTIMATE` on every
    machine (geometric means from 1.42 on the Xeon 6975P-C to 1.95 on the
    Neoverse N2), faster than `FFTW_MEASURE` on every arm64 machine (1.17
    on the M2, 1.25 on the iPhone, 1.43 on the MediaTek phone and 1.52 on
    the Neoverse N2), on the Core i7 (1.08) and on the Xeon Platinum 8573C
    (1.02).
  - *Complex transforms.* pffft was faster than `FFTW_ESTIMATE` everywhere
    but on the Xeon 6975P-C (1.19 to 1.68; 0.95 there). `FFTW_MEASURE` was
    faster on Apple's chips (pffft 0.86 and 0.91) and slower on the MediaTek
    phone (1.07) and the Neoverse N2 (1.14).
  - *x86.* `FFTW_MEASURE` was faster on the x86 machines (pffft 0.74 to
    0.92 over all its cases): FFTW has AVX2 and AVX-512 code, while pffft's
    single precision uses 4-wide SSE there (its double precision uses AVX).
- **vDSP**, Apple's FFT, was faster in single precision. On Apple's chips it
  hands single-precision FFTs to the AMX matrix unit, a coprocessor that
  the cores of a cluster share: one thread at a time benefits, while
  pffft's NEON code runs on every core. While AMX works, the chip can lower
  its clock: on the M2 by 7.5 to 8.0% for every single-precision FFT from
  n = 512 to 131072 (10.7% at complex 256) and by 5.7 to 7.3% above, on
  the iPhone 11 Pro by 22 to 25%, for real FFTs of n = 512 to 8192 (at
  4096 in one of the three trials).
  bench_fft charges vDSP for that (see
  [How it was measured](#how-it-was-measured)). In double precision, where
  vDSP lowered the clock hardly more than the other libraries, pffft was faster
  on Apple's chips (geometric means 1.16 to 1.61 per kind); on the Intel
  Mac it was faster in real transforms (1.07) and slower in complex ones
  (0.79).

## Performance improvements since Pommier's pffft

![pffft vs 1.1.0 on Apple M2, iPhone 11 Pro and MediaTek MT6878](benchmarks/pffft-vs-1.1.0.svg)

pffft 1.1.0 (here commit c14802c) predates the performance work of this
fork. Its single-precision FFT is Julien Pommier's original code, so its
speed is the speed of Pommier's pffft (which has no double precision). Since
then pffft has gained, among others, fused multiply-adds (NEON and x86 FMA),
NEON double precision with native intrinsics instead of an emulation, faster
NEON transposes, fast paths in the radix-3 and radix-4 real butterflies,
code layout that keeps the radix-3 and radix-5 real kernels out of line,
one pass fewer for the real and complex lengths whose n/4 has an odd power
of two (a radix-8 or radix-6 last pass in place of the radix-2 one), complex
butterflies that get the direction of the transform as a constant, the
reordering of the ordered transforms in the same sweep as their last or
first step, long transforms split into blocks that are transformed while
they are in cache, with the sweeps before and after them fused into their
first and last steps, real radix-4 passes that run short rows one at a time,
stores of whole cache lines where a core would otherwise read the lines it
is about to overwrite, and, on x86, prefetching of the output of the passes
out of L1 and double-precision AVX code with fewer shuffles. From which size
it splits, prefetches and stores whole lines is chosen for the CPU it runs on ("Thresholds
chosen for the CPU" in the README).

Both versions run in one process and take turns, batch by batch
(benchmarks/compare.py). Averaged over the 45 lengths, the current pffft
was 29 to 38% faster below n = 4096 (37.5% on the M2, 33.4% on the
iPhone, 28.7% on the MediaTek phone) and 29 to 44% faster from 4096 up
(28.8%, 34.4% and 43.6%), 38 to 62% above 2^20, and up to 120% at single
lengths (single-precision real n = 2^20 on the phone; 111% at
double-precision real n = 2^22 on the iPhone, 83% at single-precision real
n = 32 on the M2). It was faster at every length, by 9.4% at least on
Apple's chips and 10.8% on the phone. Over the 26 lengths this page
compared before (the powers of two to 2^20 and 10 others), the gain from
4096 up went from 11.0% to 26.0% on the M2, from 12.8% to 27.2% on the
iPhone and from 10.5% to 41.1% on the phone, below 4096 from 22.3% to
37.5%, from 21.9% to 33.4% and from 21.2% to 28.7%.

![pffft e53b979 vs 1.1.0 on Intel Xeon 6975P-C, Intel Core i7-8700B and AMD EPYC 7763](benchmarks/pffft-vs-1.1.0-x86.svg)

On x86 the work above for NEON doesn't apply; what does is FMA (where the
build targets AVX2 or newer), the radix-3 and radix-4 fast paths, the code
layout, the pass fewer, the constant direction, the reordering, the
splitting, the output prefetching, the whole-line stores (on Intel) and the
double-precision AVX code with fewer shuffles. On the Intel machines pffft
was faster than 1.1.0 at every length, by 10.9% at least (double-precision
real n = 1024 on the Core i7): below n = 4096 by 42.6% on the Xeon 6975P-C
(Linux, gcc) and 33.6% on the Core i7-8700B (macOS, Clang), from 4096 up by
60.1% and 40.4%. The largest gains are out of cache, where the splitting
works: up to 133% on the Xeon (single-precision real n = 524288) and 77% on
the Core i7 (single-precision real n = 2^21).

On the AMD EPYC 7763 (Windows, MSVC) pffft was 33.3% faster than 1.1.0
below n = 4096 and 27.6% from 4096 up, and faster at every length, by 3.0%
at least (single-precision real n = 256). pffft identifies the CPU at run time and gives AMD CPUs different
presets than Intel CPUs.

## Machines

How to read the charts: each shows one machine, with the speed in GFLOPS on
a log scale (higher is faster) over the transform length n.

- **Solid lines** are the powers of two.
- **Dashed lines** are the other lengths, which the library transforms as
  they are.
- **Dotted lines** are the other lengths for a library that only does powers
  of two (vDSP, Green FFT, Ooura's FFT): the flops of n in the time of the
  next power of two, as if the input were padded with zeros to it.
- **Bands** around a line show the range over the 3 trials.
- **Grey vertical lines** mark the lengths at which four arrays of n
  samples, about the working set of a transform, fill the L1 and L2 caches
  (and L3, where the system reports one).

Where cycles were counted, the subtitle gives the clock at which they were
converted to time.

### Apple M2, macOS
![FFT speed on Apple M2](benchmarks/apple-m2-macos.svg)

### iPhone 11 Pro (A13), iOS
![FFT speed on iPhone 11 Pro](benchmarks/iphone-11-pro-ios.svg)

### MediaTek MT6878, Android
![FFT speed on MediaTek MT6878](benchmarks/mediatek-mt6878-android.svg)

### Arm Neoverse N2, Linux (GitHub runner)
![FFT speed on Arm Neoverse N2](benchmarks/neoverse-n2-linux.svg)

### Microsoft Cobalt 100, Windows (GitHub runner)
Built with clang-cl, as the README recommends for Windows. FFTW is left out:
its CMake build, the one Windows can use, has no NEON. Green FFT crashes on
Windows.

![FFT speed on Microsoft Cobalt 100](benchmarks/cobalt-100-windows.svg)

### Intel Xeon 6975P-C, Linux (GitHub runner)
![FFT speed on Intel Xeon 6975P-C](benchmarks/xeon-6975p-c-linux.svg)

### Intel Xeon Platinum 8573C, Windows (GitHub runner)
Built with clang-cl, as the README recommends for Windows. FFTW is built
with its CMake build here, with AVX2: that build has no AVX-512 code, while
pffft and the other libraries were built with /arch:AVX512.

![FFT speed on Intel Xeon Platinum 8573C](benchmarks/xeon-platinum-8573c-windows.svg)

### AMD EPYC 9V45, Linux (GitHub runner)
This runner exposes no cycle counter, so the chart is in measured time.

![FFT speed on AMD EPYC 9V45](benchmarks/epyc-9v45-linux.svg)

### Intel Core i7-8700B, macOS (GitHub runner, VM)
![FFT speed on Intel Core i7-8700B](benchmarks/core-i7-8700b-macos.svg)

## How it was measured

- **Speed** is in GFLOPS, counting 5·n·log2(n) flops per complex transform
  and 2.5·n·log2(n) per real one (benchFFT's convention), for one transform:
  half a forward and backward pair, out of place, ordered output
  (pffft_transform_ordered). It is the fastest of many short batches,
  median of 3 trials.
- **Time.** Where the system lets a program count its CPU cycles (the M2,
  the iPhone, the MediaTek phone, the Neoverse N2 and the Xeon 6975P-C), a
  transform's time is its cycles at the median clock of the run, which
  keeps the clock's noise out. Elsewhere (Windows, macOS virtual machines,
  the EPYC 9V45) it is the measured time.
- **Clock.** Cycles are fair only if every library runs at the same clock.
  bench_fft compares the clock of each batch with that of the neighbouring
  batches of the other libraries; a library that lowers the clock by more
  than 2%, such as vDSP through AMX, is charged for the cycles it costs the
  others: its count is divided by the ratio of the clocks.
  [benchmarks/README.md](../benchmarks/README.md) explains the method and
  its limits.
- **Builds.** Every library was compiled from source with the same compiler
  and flags, the best for the CPU: -march=native with Clang and GCC (the M2,
  the Linux and macOS runners); on Windows with clang-cl (README, "On
  Windows, build with clang-cl"), /arch:AVX512 on the Xeon Platinum 8573C
  and the default on the Cobalt 100; the comparison with 1.1.0 on the EPYC
  7763 with MSVC and /arch:AVX2 (1.1.0 does not build with clang-cl). The
  phones were built with their toolchain's defaults (NEON). FFTW 3.3.10 was
  built with its SIMD code (NEON, AVX, AVX2, AVX-512 where the CPU has it),
  except on Windows, where its CMake build has AVX2 at most and no NEON
  (hence no FFTW on the Cobalt 100). vDSP is the system's Accelerate.
- **Versions.** pffft is commit e53b979. The Xeon 6975P-C and, in the
  comparison with 1.1.0, the EPYC 7763 (MSVC) measured a564f67, which
  differs from e53b979 in table rows these machines do not match and in the
  code below that 0b07f40 changed. The other results are those of 0b07f40:
  e53b979 changes only split thresholds, for AMD Zen (real arrays of more than
  8 and up to 10 MiB, longer than any length in the charts per machine) and
  for the Xeon 6975P-C, so no other chart or summary changes. Most machines
  measured 9f7c2a6, an earlier tree of the same change. 0b07f40 differs from
  it in code that only MSVC compiles, in a size test that compiles to the
  same code, in the first pass of split complex transforms, whose loops it
  puts in one function per radix and direction (the same loops, one more
  call, for MSVC's compile time), and in tuning rows none of these machines
  match (the Neoverse N2 under MSVC and clang-cl, x86 CPUs other than
  Intel's server cores, and 32-bit builds). Their
  CSV headers name the whole-line thresholds `lines_real` and
  `lines_complex`, as they were called then. The Cobalt 100 measured
  a1f1cc9 and the Core i7 512687b: they differ from 0b07f40 only in table
  rows these machines do not match, that size test and that first pass. The CSV headers give
  the default tuning each machine got (`tuning pffft:`) and what pffft
  identified the CPU as (`pffft_cpu:`).
  1.1.0 is commit c14802c. The phones and the M2 ran the benchmark
  locally; the other machines are GitHub-hosted runners (shared virtual
  machines), measured by .github/workflows/bench.yml. GitHub's
  ubuntu-26.04 and windows-2025 labels land on several Intel and AMD CPUs,
  some without a cycle counter; their runs were repeated until they ran on
  the CPUs above, the Xeon 6975P-C with a cycle counter.

To repeat a measurement:

```sh
python3 benchmarks/run.py --fftw -o local.csv            # this computer
python3 benchmarks/compare.py c14802c master -o cmp.csv  # two revisions
uv run --with matplotlib python3 benchmarks/plot.py local.csv -o local.png
```
