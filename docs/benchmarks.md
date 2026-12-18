# pffft benchmark results

Measured with [bench_fft](../benchmarks/README.md) in December 2026: pffft
(commit 9654181) against the FFT libraries it is usually compared with, on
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
| Apple M2, macOS | 1.05 | 1.44 | 1.01 | 2.22 | 5.31 | 2.79 | 2.97 | 2.37 |
| iPhone 11 Pro (A13), iOS | 1.11 | 1.50 | 1.14 | 2.33 | 5.29 | 2.60 | 3.17 | 2.53 |
| MediaTek MT6878, Android | 1.27 | 1.68 | - | 2.40 | 5.25 | 2.65 | 2.77 | 2.23 |
| Arm Neoverse N2, Linux | 1.34 | 1.84 | - | 2.09 | 5.30 | 3.03 | 5.25 | 2.57 |
| Microsoft Cobalt 100 (Neoverse N2), Windows, clang-cl | - | - | - | 2.67 | 5.05 | 2.83 | - | 2.49 |
| Intel Xeon 6975P-C, Linux | 0.85 | 1.33 | - | 2.38 | 8.35 | 3.34 | 5.42 | 3.30 |
| Intel Xeon Platinum 8573C, Windows, clang-cl | 1.06 | 1.94 | - | 4.11 | 6.77 | 3.27 | - | 2.77 |
| AMD EPYC 9V45, Linux | 0.94 | 1.81 | - | 2.08 | 9.31 | 3.81 | 6.83 | 3.79 |
| Intel Core i7-8700B, macOS (VM) | 1.07 | 1.80 | 0.96 | 2.79 | 6.25 | 3.04 | 3.84 | 2.03 |

KISS FFT and Green FFT are measured in single precision only. vDSP, Green
FFT and Ooura's FFT do only powers of two, and `FFTW_MEASURE` runs only up
to n = 65536, so their means are over those cases.

- **Portable libraries.** pffft was faster than PocketFFT, KISS FFT,
  FFTPACK, Green FFT and Ooura's FFT in 4757 of 4760 cases. The exceptions
  are Ooura's FFT in double precision on the Core i7, at complex n = 524288
  and 2^20 and real n = 2^20 (1.2 to 5.6%). Ooura's FFT comes closest out of cache: it works in place, so it
  moves less data than pffft's ordered transform out of place. On the M2, the
  iPhone, the Neoverse N2 and the Cobalt 100, pffft was 1.4 to 2.1 times as
  fast as Ooura's FFT in double precision from 2^18 to 2^20, on the
  MediaTek phone 1.11 to 1.42 times, on the EPYC 9V45 1.30 to 2.57 times,
  on the Xeons 1.08 to 1.51 times and on the Core i7 0.95 to 1.36 times.
- **FFTW** plans a transform in one of several modes; two are measured here.
  `FFTW_ESTIMATE` plans at once, as pffft and the other libraries do.
  `FFTW_MEASURE` times candidate algorithms on the machine and keeps the
  fastest, which takes up to a few seconds per length. The benchmark leaves
  that planning time out, so the comparison favours `FFTW_MEASURE`: in an
  application its cost pays off only over many transforms of one length.
  - *Real transforms.* pffft was faster than `FFTW_ESTIMATE` on every
    machine (geometric means from 1.44 on the Xeon 6975P-C to 1.96 on the
    Neoverse N2), faster than `FFTW_MEASURE` on every arm64 machine (1.18
    on the M2, 1.27 on the iPhone, 1.45 on the MediaTek phone and 1.53 on
    the Neoverse N2), on the Core i7 (1.16) and on the Xeon Platinum 8573C
    (1.11), and as fast on the EPYC 9V45 (1.01).
  - *Complex transforms.* pffft was faster than `FFTW_ESTIMATE` everywhere
    (1.22 on the Xeon 6975P-C to 2.01 on the Xeon Platinum 8573C).
    `FFTW_MEASURE` was
    faster on Apple's chips (pffft 0.93 and 0.97) and slower on the MediaTek
    phone (1.11) and the Neoverse N2 (1.17).
  - *x86.* `FFTW_MEASURE` was faster on the Xeon 6975P-C and the EPYC
    9V45 (pffft 0.85 and 0.94 over all its cases), above all in complex
    transforms (0.78 and 0.88), and slower on the Xeon Platinum 8573C,
    whose FFTW has AVX2 at most (1.06; complex 1.01), and on the Core i7
    (1.07).
    FFTW has AVX2 and AVX-512 code. pffft runs complex transforms of a
    multiple of 64 points that it does not split with eight lanes: eight
    floats per register with AVX2 and FMA, eight doubles with AVX-512. Its
    other transforms keep four lanes per vector; in single precision, with
    AVX2 and FMA, it runs radix-4 passes of arrays up to 32 KiB (256 KiB
    built with MSVC; the real ones not with GCC, and on AMD Zen 3 and
    Intel's Ice Lake server cores, or with MSVC on any Zen, only from
    4 KiB) and its last complex passes on two vectors per 256-bit register,
    the other passes on 128-bit vectors (its double precision uses AVX).
- **vDSP**, Apple's FFT, was faster in single precision (pffft 0.65 to
  0.95 per kind), but for real transforms on the iPhone, where both were
  as fast (1.02). On Apple's chips it hands single-precision FFTs to the AMX matrix unit, a coprocessor that
  the cores of a cluster share: one thread at a time benefits, while
  pffft's NEON code runs on every core. While AMX works, the chip can lower
  its clock: on the M2 by 7.5 to 7.9% for every single-precision FFT from
  n = 512 to 131072 (complex from 256) and by 5.8 to 7.4% above, on the
  iPhone 11 Pro by 25%, for real FFTs of n = 512 and 1024.
  bench_fft charges vDSP for that (see
  [How it was measured](#how-it-was-measured)). In double precision, where
  vDSP lowered the clock hardly more than the other libraries, pffft was faster
  on Apple's chips (geometric means 1.25 to 1.64 per kind); on the Intel
  Mac it was faster in real transforms (1.16) and slower in complex ones
  (0.89).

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
is about to overwrite, the geometry of every pass worked out once, when the
setup is made, instead of at every transform, no stack allocation in a
transform given a work array, and, on x86, prefetching of the output of the passes
out of L1, double-precision AVX code with fewer shuffles and, where the build
targets AVX2 with FMA on x86-64, single-precision radix-4 passes (of arrays up
to 32 KiB, 256 KiB built with MSVC) and last complex passes at 256 bits (two four-lane vectors per
register), and, on x86-64, complex transforms with eight lanes (eight floats per
register with AVX2 and FMA, eight doubles with AVX-512). From which size
it splits, prefetches and stores whole lines is chosen for the CPU it runs on ("Thresholds
chosen for the CPU" in the README).

Both versions run in one process and take turns, batch by batch
(benchmarks/compare.py). Averaged over the 45 lengths, the current pffft
was 32 to 42% faster below n = 4096 (41.9% on the M2, 39.2% on the
iPhone, 32.4% on the MediaTek phone) and 34 to 47% faster from 4096 up
(33.6%, 38.1% and 46.8%), 45 to 65% above 2^20, and up to 129% at single
lengths (single-precision real n = 2^20 on the phone; 122% at
double-precision real n = 2^22 on the iPhone, 106% at single-precision
real n = 32 on the M2). It was faster at every length, by 8.3% at least on
Apple's chips (double-precision complex n = 524288 on the M2) and 11.1% on
the phone (double-precision complex n = 2^22). Over the 26 lengths this
page compared before (the powers of two to 2^20 and 10 others), the gain
from 4096 up went from 11.0% to 30.6% on the M2, from 12.8% to 31.2% on
the iPhone and from 10.5% to 45.2% on the phone, below 4096 from 22.3% to
41.9%, from 21.9% to 39.2% and from 21.2% to 32.4%.

![pffft 9654181 vs 1.1.0 on Intel Xeon 6975P-C, Intel Core i7-8700B and AMD EPYC 7763](benchmarks/pffft-vs-1.1.0-x86.svg)

On x86 the work above for NEON doesn't apply; what does is FMA (where the
build targets AVX2 or newer), the radix-3 and radix-4 fast paths, the code
layout, the pass fewer, the constant direction, the reordering, the
splitting with one sweep over its levels, the fused interleave sweeps of
complex transforms, the output prefetching, the whole-line stores (on
Intel), the pass geometry worked out at setup, no stack allocation with a
work array, the double-precision AVX code with fewer shuffles, the
single-precision passes at 256 bits and the complex transforms with eight
lanes. On the
Intel machines pffft was faster than 1.1.0 at every length, by 13.8% at
least (double-precision real n = 1024 on the Core i7): below n = 4096 by
71.2% on the Xeon 6975P-C (Linux, gcc) and 59.6% on the Core i7-8700B
(macOS, Clang), from 4096 up by 74.9% and 51.8%. The largest gains are in
complex transforms with eight lanes (161% on the Xeon at double-precision
n = 256), out of cache, where the splitting works, and at the shortest
lengths: out of cache up to 154% on the Xeon (single-precision real
n = 524288) and 109% on the Core i7 (single-precision real n = 2^21), at
real n = 32 111% on the Xeon (double precision) and 195% on the Core i7
(single precision).

On the AMD EPYC 7763 (Windows, MSVC) pffft was 51.5% faster than 1.1.0
below n = 4096 and 42.1% from 4096 up, and faster at every length, by 9.5%
at least (single-precision real n = 256). pffft identifies the CPU at run
time and gives AMD CPUs different presets than Intel CPUs.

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
- **Versions.** pffft is commit 9654181, except on the Xeon Platinum
  8573C: its chart and row are of commit 756d82d, which changes the stores
  of the reorder kernels in its build (clang-cl, /arch:AVX512). The other x86 machines measured an
  earlier revision that builds to the same machine code wherever pffft has
  SIMD: the two differ only in a preprocessor condition that builds without
  SIMD read. The other machines measured 1eb2ab9; its library code differs from
  9654181's only in the x86 code, the tuning struct, table and setup,
  comments and the source of functions that build to the same machine
  code. The CSV headers give the default
  tuning each machine got (`tuning pffft:`) and what pffft identified the
  CPU as (`pffft_cpu:`).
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
