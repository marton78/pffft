# Benchmarks

`bench_fft` measures how long one FFT takes, for pffft and for other FFT libraries. It runs on this
computer, on an Android phone or on an iPhone. The Python tools in this folder build it, run it and
compare the results.

| I want to | See |
|---|---|
| compare pffft with other libraries | [Quick start](#quick-start) |
| know whether a change made pffft faster | [Comparing versions](#comparing-versions) |
| know whether to trust a number | [How it measures](#how-it-measures) |
| measure on a phone | [Phones](#phones) |
| measure on a CPU that I do not have | [Other CPUs, on GitHub's runners](#other-cpus-on-githubs-runners) |
| measure pfdsp | [The mixers: bench_pfdsp](#the-mixers-bench_pfdsp) |
| find the best thresholds for a CPU | [docs/tuning.md](../docs/tuning.md#how-to-measure-and-choose) |
| know whether a loss comes from the place of the code | [docs/code-layout.md](../docs/code-layout.md) |
| check that the machine code did not change | [Codegen gate](#codegen-gate) |

## Quick start

The other libraries are git submodules (`git submodule update --init`). Without them, bench_fft has
pffft and FFTPACK, and vDSP on Apple systems.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target bench_fft --config Release
build/benchmarks/bench_fft --sizes 1024,1152 --prec f32 --xform real
```
```
f32 real: CPU cycles per transform, fastest batch
        n        pffft     fftpack     kissfft   pocketfft       green        vdsp
     1024       1680.4      5384.2     12022.8      4799.9      4738.0      1219.2
     1152*      2085.2      8006.6     13214.8      6420.1           -           -
```

The default run took about 40 seconds on an Apple M2, and 2 to 4 minutes with FFTW (`run.py
--fftw`). Building FFTW for the first time takes about 2 minutes more.

`*` marks a length that is not a power of two, `-` a length that the library cannot do. Without
options, bench_fft runs the powers of two from 32 to 2^20 and 28 other lengths, in both precisions,
real and complex. `--help` lists the options, `--list` the libraries. Visual Studio and Xcode put
the program into `build/benchmarks/Release/`.

## The tools

The tools need Python 3.9 or later, and only plot.py needs a package (matplotlib 3.7). They build in
`build_bench_cache/`. `--help` lists all options.

| Tool | What it does |
|---|---|
| `run.py` | builds and runs bench_fft, prints the tables, saves them as CSV |
| `compare.py` | compares two versions of pffft |
| `compare_many.py` | compares any number of versions, tunings, places of the code |
| `accuracy.py` | compares the results of two versions ([docs/accuracy.md](../docs/accuracy.md)) |
| `tune.py`, `split_sim.py` | find thresholds ([docs/tuning.md](../docs/tuning.md#how-to-measure-and-choose)) |
| `layout.py`, `function_order.py` | show and change the place of the code ([docs/code-layout.md](../docs/code-layout.md)) |
| `codegen.py`, `codegen_gate.py` | compare machine code ([docs/codegen-gate.md](../docs/codegen-gate.md)) |
| `plot.py` | draws the charts |
| `build_fftw.py` | builds FFTW with SIMD |
| `ci_dispatch.py` | runs measurements on GitHub's runners |

```sh
python3 benchmarks/run.py --fftw -o local.csv            # all libraries on this computer, with FFTW
python3 benchmarks/run.py --target android -o phone.csv
python3 benchmarks/run.py -- --sizes 1024,4096 --prec f32 --trials 3   # after --: options of bench_fft
uv run --with matplotlib python3 benchmarks/plot.py local.csv phone.csv -o devices.png
```

run.py and compare.py build for this computer's CPU (`TARGET_C_ARCH=native`, `auto` on RISC-V). For the default build
with several SIMD variants, give `--cmake`: `run.py --cmake=-DTARGET_C_ARCH=none`, `compare.py
--cmake '*=-DTARGET_C_ARCH=none'`. On Windows, the tools use clang-cl.

plot.py draws GFLOPS over n, so that lengths compare fairly: 5·n·log2(n) operations for a complex
transform, 2.5·n·log2(n) for a real one. `--time` and `--per-cycle` select another scale,
`--engines` the libraries. For a CSV of compare.py, plot.py draws how much faster B was than A.

## Comparing versions

```sh
python3 benchmarks/compare.py master .                       # the working tree against master
python3 benchmarks/compare.py master . --sizes 64,1024 --prec f32 -o cmp.csv
python3 benchmarks/compare.py master master                  # the noise
python3 benchmarks/compare_many.py master a=HEAD~1 b=HEAD --sizes 64,1024   # each commit of a branch
python3 benchmarks/compare_many.py base=HEAD s8m=HEAD --tune s8m=split=8m --sizes 1048576   # a threshold
```

compare.py builds both versions as shared libraries and loads them into one bench_fft, where they
take turns. Every version from `fde5014` on works. `.` is the working tree. Each version builds with
its own defaults: 1.0.0 and 1.1.0 have no NEON on 64-bit Arm.

- **"B vs A"** is how much faster B is: the median over 3 launches of 2 trials each, and the range.
  A positive number means that B is faster.
- **"B-A"** is the difference per transform in cycles or ns. If it is the same for all n, it is a
  cost per call. If it grows with n, it is a cost per point.
- **"instr B-A"** is the difference in instructions, where the system counts them. A slower
  transform with the same instructions waits for something: often memory, or the place of the code.
- **The losses** follow the tables: every case in which B is at least 2% slower (`--loss`).

Options that compare.py and compare_many.py share (compare.py names the versions `A` and `B`, `*` is
all of them):

| Option | Effect |
|---|---|
| `--cmake B="ARGS"` | builds one version with other CMake arguments. For another compiler, set C and C++: `-DCMAKE_C_COMPILER=clang -DCMAKE_CXX_COMPILER=clang++` |
| `--tune B=SPEC` | changes the thresholds of one version (`bench_fft --help`). `variant=2` forces SIMD variant 2. The report says which variant ran |
| `--target T` | `android` or `ios` |
| `-o FILE`, `--report FILE` | saves the results, prints them again |

compare_many.py has some more:

| Option | Effect |
|---|---|
| `--pads LIST`, `--orders LIST` | varies the place of the code ([docs/code-layout.md](../docs/code-layout.md)) |
| `--kinds LIST`, `--directions LIST` | several calls of the same libraries, also with `--pads` and `--orders`: `ordered`, `in-place`, `no-work`, `unordered`, `zreorder`, `zconvolve`, `setup` and others (`--help`); `forward` and `backward` alone |
| `--order-offset LABEL=N` | with `--orders`: other random orders for one version. A version given twice then shows what the place of the code changes |
| `--in-place` | also in place. That uses two arrays instead of four, so the caches fill at larger n |
| `--no-work` | also without a work array: the transform takes one from the stack |
| `--workload unordered`, `--workload convolve` | the transform in the internal order, or a block of a convolution |

compare_many.py measures real transforms only, unless you give `--xform real,cplx`. compare.py
measures both kinds.

A version named twice is loaded twice. That shows the noise within the same run.

## How it measures

- **Cycles, not time.** Cycles do not change when the CPU lowers its clock, as long as the data is
  in the caches. macOS, iOS, Linux and Android let a program count them. Otherwise the CSV says
  `counter: none`, and the tables show ns.
- **The fastest of many short batches.** A batch runs forward and backward pairs for about 300 µs.
  Other programs can only make a batch slower, so the fastest one is the closest to the real cost.
  Short batches also keep a phone cool.
- **All libraries in one process.** They take turns in random order, batch by batch. So a
  disturbance hits all of them.
- **Several trials.** The place of the arrays in memory changes the speed, by up to 2.5% at small n.
  `--trials 3` repeats each case with new setups and arrays, and the table shows the median. Use it
  for numbers that you publish.
- **Fast cores only.** On Linux and Android, the thread stays on the fastest core (`--cpu N` for
  another one). Apple's systems do not allow that. There, a batch that touched an efficiency core
  does not count in cycles.
- **A check before.** Each library first has to transform random data correctly.

**Counting on Linux** needs `kernel.perf_event_paranoid` at 2 or lower (`sudo sysctl
kernel.perf_event_paranoid=2`). In a container, the seccomp profile has to allow `perf_event_open`.

### A library that lowers the clock

A library can slow down the whole chip. On Apple's chips, vDSP does this with the AMX matrix unit,
by up to 25% on the iPhone 11 Pro. AVX-512 does it on some Intel CPUs. Cycles alone do not show
that. So bench_fft compares the clock of each batch with that of the neighbouring batches of other
libraries. If a library lowers the clock by more than 2%, its cycles are converted to the clock of
the others. The columns `ghz` and `clock` of the CSV show it. This needs at least two libraries in
the run.

Page faults count in the same way, because Linux counts only the cycles of the program, not those of
the kernel. PocketFFT allocates memory in every transform, so this concerns it at large n.

### Which differences are real

- On an Apple M2, two copies of the same library differed by at most 0.5% from n = 128 on, and by at
  most 1% below. On other machines, measure it: `compare.py master master`.
- **Short transforms:** the place of the code alone can change the speed by up to 12%
  ([docs/code-layout.md](../docs/code-layout.md)).
- **Transforms that do not fit into the caches:** memory takes the same time at any clock, so cycles
  depend on the clock there. Look at the ns too.

## Codegen gate

A change that must not change the machine code is checked by comparing the code itself.
`.github/workflows/codegen-gate.yml` does it for every pull request, `codegen_gate.py` on a Linux
computer. [docs/codegen-gate.md](../docs/codegen-gate.md) explains both.

## The libraries

| Engine | Library | Precisions | Lengths |
|---|---|---|---|
| `pffft` | this source tree, ordered transform | f32, f64 | 2^a·3^b·5^c; real: multiple of 32, complex: of 16 |
| `pffft-ip`, `pffft-un` | the same in place, or in the internal order; only with `--engines` | f32, f64 | as pffft |
| `pffft@L` | a shared library, `--lib L=PATH` | those it has | as pffft |
| `fftpack` | `src/fftpack.c` | f32, f64 | any |
| `fftw-est`, `fftw-meas` | FFTW 3.3.10, planned with `FFTW_ESTIMATE` or `FFTW_MEASURE` | f32, f64 | any; `fftw-meas` up to 65536 (`--fftw-measure-max`) |
| `kissfft` | KISS FFT | f32 | any, real: even |
| `pocketfft` | PocketFFT | f32, f64 | any |
| `green` | Green FFT; not on Windows, where it crashes | f32 | powers of two |
| `ooura` | Takuya Ooura's `fftsg.c` | f32, f64 | powers of two |
| `vdsp` | Apple Accelerate | f32, f64 | powers of two |
| `mkl` | Intel oneMKL; never tried with bench_fft | f32, f64 | any |

`FFTW_MEASURE` tries several algorithms before the first transform, for up to a few seconds. That
time is not in the results.

**FFTW** is not taken from the system, because packages can lack SIMD. Homebrew's does on Apple
Silicon. `run.py --fftw` and `compare.py --fftw` build it. For your own CMake build:

```sh
python3 benchmarks/build_fftw.py --prefix build_bench_cache/fftw-local
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DPFFFT_USE_BENCH_FFTW=ON \
      -DFFTW3_ROOT=$PWD/build_bench_cache/fftw-local
```

**CMake options.** All of them are ON, except FFTW and MKL.

| Option | Library |
|---|---|
| `PFFFT_USE_FFTPACK` | `fftpack` |
| `PFFFT_USE_BENCH_KISS`, `_POCKET`, `_GREEN`, `_OOURA` | the submodules |
| `PFFFT_USE_BENCH_VDSP` | `vdsp`, on Apple systems |
| `PFFFT_USE_BENCH_FFTW` | `fftw-est` and `fftw-meas`; needs `FFTW3_ROOT` |
| `PFFFT_USE_BENCH_MKL` | `mkl`; the compiler has to find its libraries and `<mkl/mkl_dfti.h>` |

`ctest --test-dir build -R bench_fft` checks each library and runs a short measurement.

## Phones

**Android** needs `adb`, a phone with USB debugging, and an Android NDK. The tools look for the NDK
in `$ANDROID_NDK`, `$ANDROID_NDK_HOME` and the `ndk/` folder of the SDK. `--target android:SERIAL`
selects one of several phones, and `--target android:SERIAL/armeabi-v7a` the 32-bit build. The files go to `/data/local/tmp/pffft-bench/` and are deleted at the
end, so start one run at a time per phone. `--fftw` needs an arm64-v8a phone.

**iOS** needs a Mac with Xcode, and an iPhone that is paired and in Developer Mode. `xcrun devicectl
list devices` shows it, and `--target ios:DEVICE` selects it by name or identifier. The keychain
needs a development certificate and the profile "iOS Team Provisioning Profile: \*" with this
iPhone. Xcode makes both when it signs any app for this iPhone automatically. Keep the iPhone
unlocked. The app stays on it. To remove it:

```sh
xcrun devicectl device uninstall app --device UDID com.example.pffft.bench
```

**A 32-bit Raspberry Pi** is a normal Linux computer for the tools, but its compilers do not enable
NEON: `--cmake="-DTARGET_C_ARCH=armv7-a -DTARGET_C_EXTRA=neon_vfpv4"`.

## Other CPUs, on GitHub's runners

`.github/workflows/bench.yml` runs the tools on GitHub's runners. It starts only by hand: from the
Actions tab, or with `gh`. The workflow comes from the default branch, and `--ref` selects the code
to measure.

```sh
gh workflow run bench.yml --ref my-branch -f runners=ubuntu-26.04-arm,macos-26-intel -f compare="origin/master HEAD"
gh run watch
gh run download <run id> --dir bench-results
```

Each runner uploads its CSV files and a description of its CPU. `-f compare_args`, `-f many` and `-f
many_args` pass options to compare.py and compare_many.py.

| Runner | CPU | Cycles |
|---|---|---|
| `ubuntu-26.04` | Intel Xeon 6975P-C, 8573C; AMD EPYC 9V45, 9V74, 7763 | on some machines |
| `ubuntu-26.04-arm` | Arm Neoverse N2 | yes |
| `windows-2025` | AMD EPYC 7763, 9V74, 9V45; Intel Xeon 8573C, 8370C, 6973P-C | no |
| `windows-11-arm` | Microsoft Cobalt 100, sometimes Cobalt 200 | no |
| `macos-26-intel` | Intel Core i7-8700B | no |

The default list of the workflow also has `macos-26`, a virtual machine on Apple silicon.

- **You cannot choose the CPU.** `ci_dispatch.py` starts the workflow again until each CPU of a
  table has done its part. A run on another CPU ends after a few seconds. Put all measurements for
  one CPU into one entry, because some CPUs come up rarely. The top of the script describes the
  table.

  ```sh
  python3 benchmarks/ci_dispatch.py table.json ci-out --ref my-branch
  ```

- **The runners are noisy,** because other users share the hosts. Compare a result with the noise of
  the same job.
- **Call it `origin/master`.** There is no local `master` on a runner.
- **The default build on `ubuntu-26.04`:** its GCC targets AVX2 by default. To measure the build for
  a plain x86-64, add `-march=x86-64 -mtune=generic` to the C and C++ flags.
- **To choose a default and measure it in one run,** give the candidates as `--tune` of one library,
  next to master. Then the numbers of the winner are already there.
- **On Windows,** FFTW is built with its own CMake, which has no AVX-512 and no NEON. So FFTW is
  missing on Arm.

## CSV

`bench_fft --csv FILE` writes the results, `--csv -` prints them between `#BEGIN-CSV` and
`#END-CSV`. `benchmarks/results.py` reads them. There is a row per library, precision, kind, length
and trial. The lines with `#` describe the machine and the run.

```
# pffft-bench 1
# date: 2026-11-11T19:57:30Z
# os: macOS 26.5.2
...
engine,prec,xform,n,trial,pairs,batches,clean,ns,ns_median,cycles,cycles_median,instructions,mflops,ghz,clock
pffft,f32,real,1024,0,304,100,100,480.127,493.970,1681.586,1682.602,10811.535,53319.3,3.5038,0.9998
```

| Column | Meaning |
|---|---|
| `pairs` | forward+backward pairs per batch |
| `batches`, `clean` | batches run; batches counted in cycles (all on the fast cores) |
| `ns`, `ns_median` | time per transform: fastest batch, median batch |
| `cycles`, `cycles_median` | the same in CPU cycles, over clean batches; empty without a counter or a clean batch |
| `instructions` | per transform, in the fastest clean batch |
| `mflops` | (5 complex, 2.5 real) · n · log2(n) / `ns` · 1000 |
| `ghz` | the clock of the clean batches (cycles per ns, median) |
| `clock` | that clock relative to the batches of other engines around them, median; below 0.98 the cycles were charged for it ([above](#a-library-that-lowers-the-clock)); empty with one engine or without a counter |

## The mixers: bench_pfdsp

`bench_pfdsp` measures the mixers, carrier generators and CIC decimators of pfdsp in the same way.
It compares shared libraries, given with `--lib LABEL=PATH`. compare.py does the building:

```sh
python3 benchmarks/compare.py master . --bench mixers
python3 benchmarks/compare.py master . --bench mixers --funcs shift_math_cc,cicddc_cu8_c --sizes 1024
```

Or by hand:

```sh
cmake -S . -B build-shared -DBUILD_SHARED_LIBS=ON && cmake --build build-shared --target PFDSP
cmake --build build --target bench_pfdsp
build/benchmarks/bench_pfdsp --lib a=build-shared/libpfdsp.so --sizes 64,1024 --funcs shift_math_cc
```

- **The length n** counts samples per call, complex ones for complex data. For the CIC decimators,
  it counts input samples. The default is 64, 256, 1024, 8192 and 1048576. The largest one still
  fits into a large L2 or L3 cache, so memory needs a larger `--sizes`.
- **Some functions need a multiple** of 4, 8, 16 or 128 samples. bench_pfdsp skips the other lengths.
  `--list` prints the rules.
- **The results of the libraries must agree.** Otherwise bench_pfdsp says so and exits with status
  1. There is no reference, so two libraries with the same mistake pass. `shift_table_cc` differs
     between older and newer versions, because older ones always used entry 0 of the table.
- **An older library** can lack some functions. bench_pfdsp skips them.
- **In the CSV,** `xform` is the function, `prec` the type of its data, and `pairs` the number of
  calls per batch.
- `--tune`, `--prec`, `--xform` and `--fftw` do not work with `--bench mixers`.

**SIMD variants.** compare.py builds for this CPU. The default build needs `TARGET_CXX_ARCH=none`,
and picks its variant at run time. The column `simd` says which one ran, but bench_pfdsp cannot
force one. This shows what the choice at run time costs, and what it gains over the baseline:

```sh
python3 benchmarks/compare.py . . --bench mixers --cmake A=-DTARGET_CXX_ARCH=x86-64-v3 --cmake B=-DTARGET_CXX_ARCH=none
python3 benchmarks/compare.py . . --bench mixers --cmake "A=-DTARGET_CXX_ARCH=none -DPFFFT_SIMD_VARIANTS_FILE=" \
    --cmake B=-DTARGET_CXX_ARCH=none
```

In a table for `ci_dispatch.py`, the entry's `compare_args` also apply to a comparison of the
mixers. So give this one its own `--sizes`, and put it into an entry without `--prec`, `--xform`,
`--tune` and `--fftw`.

## Older benchmarks

`bench_pf_mixer_float` and `bench_pf_conv_float` measure pfdsp and the direct convolution of
`pf_conv`, with one program per architecture option.
