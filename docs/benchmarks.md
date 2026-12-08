# pffft benchmark results

Measured with [bench_fft](../benchmarks/README.md) in December 2026: pffft
(commit 8a6587b) against the FFT libraries it is usually compared with, on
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
| Apple M2, macOS | 1.04 | 1.43 | 0.99 | 2.20 | 5.27 | 2.76 | 2.92 | 2.33 |
| iPhone 11 Pro (A13), iOS | 1.10 | 1.49 | 1.14 | 2.30 | 5.25 | 2.57 | 3.12 | 2.50 |
| MediaTek MT6878, Android | 1.26 | 1.66 | - | 2.42 | 5.13 | 2.62 | 2.72 | 2.19 |
| Arm Neoverse N2, Linux | 1.34 | 1.83 | - | 2.08 | 5.31 | 3.01 | 5.20 | 2.54 |
| Microsoft Cobalt 100 (Neoverse N2), Windows, clang-cl | - | - | - | 2.63 | 5.14 | 2.78 | - | 2.43 |
| Intel Xeon 6975P-C, Linux | 0.74 | 1.18 | - | 2.12 | 7.10 | 2.98 | 4.69 | 2.97 |
| Intel Xeon Platinum 8573C, Windows, clang-cl | 0.89 | 1.70 | - | 3.63 | 5.93 | 2.85 | - | 2.45 |
| AMD EPYC 9V45, Linux | 0.79 | 1.55 | - | 1.78 | 7.69 | 3.26 | 5.78 | 3.27 |
| Intel Core i7-8700B, macOS (VM) | 1.01 | 1.66 | 0.87 | 2.58 | 5.52 | 2.80 | 3.31 | 1.83 |

KISS FFT and Green FFT are measured in single precision only. vDSP, Green
FFT and Ooura's FFT do only powers of two, and `FFTW_MEASURE` runs only up
to n = 65536, so their means are over those cases.

- **Portable libraries.** pffft was faster than PocketFFT, KISS FFT,
  FFTPACK, Green FFT and Ooura's FFT in 4757 of 4760 cases. The exceptions
  are all Ooura's FFT in double precision on the Core i7: real n = 32 (3.9%)
  and complex n = 524288 and 2^20 (0.7% and 1.1%). Ooura's FFT works in
  place, so out of cache it moves less data than pffft's ordered transform
  out of place. On the M2, the iPhone, the Neoverse N2 and the Cobalt 100,
  pffft was 1.4 to 2.1 times as fast in double precision from 2^18 to 2^20,
  on the MediaTek phone 1.11 to 1.33 times, on the EPYC 9V45 1.21 to 2.37
  times, on the Xeons 1.07 to 1.53 times and on the Core i7 0.99 to 1.41
  times.
- **FFTW** plans a transform in one of several modes; two are measured here.
  `FFTW_ESTIMATE` plans at once, as pffft and the other libraries do.
  `FFTW_MEASURE` times candidate algorithms on the machine and keeps the
  fastest, which takes up to a few seconds per length. The benchmark leaves
  that planning time out, so the comparison favours `FFTW_MEASURE`: in an
  application its cost pays off only over many transforms of one length.
  - *Real transforms.* pffft was faster than `FFTW_ESTIMATE` on every
    machine (geometric means from 1.41 on the Xeon 6975P-C to 1.95 on the
    Neoverse N2), faster than `FFTW_MEASURE` on every arm64 machine (1.17
    on the M2, 1.25 on the iPhone, 1.44 on the MediaTek phone and 1.52 on
    the Neoverse N2), on the Core i7 (1.17) and on the Xeon Platinum 8573C
    (1.03), and as fast on the EPYC 9V45 (0.99).
  - *Complex transforms.* pffft was faster than `FFTW_ESTIMATE` everywhere
    but on the Xeon 6975P-C (1.25 to 1.73; 0.99 there). `FFTW_MEASURE` was
    faster on Apple's chips (pffft 0.93 and 0.96) and slower on the MediaTek
    phone (1.10) and the Neoverse N2 (1.17).
  - *x86.* `FFTW_MEASURE` was faster on the x86 servers (pffft 0.74 to
    0.89 over all its cases; on the Core i7 1.01): FFTW has AVX2 and
    AVX-512 code, while pffft's single precision uses 4-wide SSE there (its
    double precision uses AVX).
- **vDSP**, Apple's FFT, was faster in single precision. On Apple's chips it
  hands single-precision FFTs to the AMX matrix unit, a coprocessor that
  the cores of a cluster share: one thread at a time benefits, while
  pffft's NEON code runs on every core. While AMX works, the chip can lower
  its clock: on the M2 by 5.3 to 6.1% for every single-precision FFT from
  n = 256 to 131072 (7.2% at real 16384) and by 4.3 to 5.8% above, on
  the iPhone 11 Pro by 23 to 25%, for real FFTs of n = 512 to 4096.
  bench_fft charges vDSP for that (see
  [How it was measured](#how-it-was-measured)). In double precision, where
  vDSP lowered the clock hardly more than the other libraries, pffft was faster
  on Apple's chips (geometric means 1.24 to 1.62 per kind); on the Intel
  Mac it was faster in real transforms (1.08) and slower in complex ones
  (0.87).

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
first and last steps and one sweep over all the levels of the split instead
of one per level, complex transforms that are not split with their
interleave sweeps fused into the first and last pass, real radix-4 passes
that run short rows one at a time,
stores of whole cache lines where a core would otherwise read the lines it
is about to overwrite, and, on x86, prefetching of the output of the passes
out of L1 and double-precision AVX code with fewer shuffles. From which size
it splits, prefetches and stores whole lines is chosen for the CPU it runs on ("Thresholds
chosen for the CPU" in the README).

Both versions run in one process and take turns, batch by batch
(benchmarks/compare.py). Averaged over the 45 lengths, the current pffft
was 30 to 39% faster below n = 4096 (39.2% on the M2, 36.6% on the
iPhone, 30.1% on the MediaTek phone) and 33 to 48% faster from 4096 up
(33.3%, 38.2% and 47.9%), 44 to 66% above 2^20, and up to 133% at single
lengths (single-precision real n = 2^20 on the phone; 124% at
double-precision real n = 2^22 on the iPhone, 92% on the M2). It was
faster at every length, by 6.8% at least on Apple's chips
(double-precision complex n = 524288 on the M2) and 13.3% on the phone.
Over the 26 lengths this page compared before (the powers of two to 2^20
and 10 others), the gain from 4096 up went from 11.0% to 30.5% on the M2,
from 12.8% to 31.2% on the iPhone and from 10.5% to 45.9% on the phone,
below 4096 from 22.3% to 39.2%, from 21.9% to 36.6% and from 21.2% to
30.1%.

![pffft 4905837 vs 1.1.0 on Intel Xeon 6975P-C, Intel Core i7-8700B and AMD EPYC 7763](benchmarks/pffft-vs-1.1.0-x86.svg)

On x86 the work above for NEON doesn't apply; what does is FMA (where the
build targets AVX2 or newer), the radix-3 and radix-4 fast paths, the code
layout, the pass fewer, the constant direction, the reordering, the
splitting with one sweep over its levels, the fused interleave sweeps of
complex transforms, the output prefetching, the whole-line stores (on
Intel) and the
double-precision AVX code with fewer shuffles. On the Intel machines pffft
was faster than 1.1.0 at every length, by 9.2% at least (double-precision
real n = 1024 on the Core i7): below n = 4096 by 48.2% on the Xeon 6975P-C
(Linux, gcc) and 39.8% on the Core i7-8700B (macOS, Clang), from 4096 up by
69.2% and 47.0%. The largest gains are out of cache, where the splitting
works: up to 145% on the Xeon (single-precision real n = 524288) and 104% on
the Core i7 (single-precision real n = 2^21).

On the AMD EPYC 7763 (Windows, MSVC) pffft was 35.6% faster than 1.1.0
below n = 4096 and 30.1% from 4096 up, and faster at every length, by 5.7%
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
- **Versions.** pffft is commit 8a6587b; the Core i7 measured its chart
  with it. The charts per machine of the M2, the iPhone, the MediaTek
  phone, the Cobalt 100 and the Xeon Platinum 8573C, and the comparisons
  with 1.1.0, measured 4905837, which differs from 8a6587b only in the real
  transforms that Arm's Cortex cores split into 25 to 31 blocks: none of
  the lengths measured here. The Neoverse N2, the Xeon 6975P-C and the
  EPYC 9V45 measured their charts with b7130de, which differs from 4905837
  in comments, in a macro that compiles to the same code, and in the tuning
  of complex transforms split over two levels or more (on AMD Zen and
  Apple's cores from 25 blocks at the end of the split, on the Neoverse N2
  with gcc and clang all of them): no length in those charts splits that
  far. The CSV headers give the default tuning each machine got (`tuning
  pffft:`) and what pffft identified the CPU as (`pffft_cpu:`).
  1.1.0 is commit c14802c. The phones and the M2 ran the benchmark
  locally; the other machines are GitHub-hosted runners (shared virtual
  machines), measured by .github/workflows/bench.yml. GitHub's
  ubuntu-26.04 and windows-2025 labels land on several Intel and AMD CPUs,
  some without a cycle counter, and windows-11-arm on a Cobalt 100 or a
  Cobalt 200 (Neoverse V3); their runs were repeated until they ran on
  the CPUs above, the Xeon 6975P-C with a cycle counter.

To repeat a measurement:

```sh
python3 benchmarks/run.py --fftw -o local.csv            # this computer
python3 benchmarks/compare.py c14802c master -o cmp.csv  # two revisions
uv run --with matplotlib python3 benchmarks/plot.py local.csv -o local.png
```
