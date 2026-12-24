# bench_fft: the FFT benchmark

`bench_fft` measures what one FFT costs, for pffft and other FFT libraries,
side by side in one process, on this computer, an Android phone attached with
adb, or an iPhone attached to a Mac. It answers three questions:

1. How fast is pffft compared with other FFT libraries?
2. How does the cost change with the length n: are powers of two much cheaper
   than other lengths, and where do the caches show?
3. Did a change make pffft faster or slower?

`bench_pfdsp` does the same for pfdsp, the mixers, carrier generators and
CIC decimators (section "bench_pfdsp: the mixers" below). The other two
programs here, `bench_pf_mixer_float` and `bench_pf_conv_float`, measure the
mixers (PFDSP) and the direct convolution kernels of `pf_conv`, one build per
architecture option; the rest of this file is about bench_fft.

## Quick start

`bench_fft` is built with the benchmarks, which are on by default:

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

`*` marks lengths that are not powers of two; `-` means the engine does not
support the length. Without options bench_fft runs the default sweep: powers
of two from 32 to 2^20 and 28 picked other lengths from 96 to 1000000, both
precisions, real and complex. The picked lengths take one to six passes of
radix 3 and 5 (odd parts 3, 5, 9, 15, 25, 45, 75, 125, 225, 375, 1125, 3125,
9375 and 15625), so that each shows its cost. On an M2, in cache, f32 real
lengths ran per n·log2(n) from 6% slower to 11% faster than the powers of two
around them with one such pass, 5-10% slower with two, 8-14% with three; out
of cache most ran faster than their neighbours (1000000: 15%). `--sizes
nonpow2` gives 3, 5, 9 and 15 times every power of two instead, `--sizes all`
adds the powers of two.
`--help` lists the options, `--list` the engines of the build. With Visual
Studio or Xcode, which build several configurations, the program is
`build/benchmarks/Release/bench_fft`.

The Python tools (Python 3.9 or later, standard library only) build bench_fft
for a target in `build_bench_cache/`, run it there and handle the results:

```sh
python3 benchmarks/run.py -o local.csv                   # this computer, default sweep
python3 benchmarks/run.py --fftw -o local.csv            # also FFTW, built by benchmarks/build_fftw.py
python3 benchmarks/run.py --target android --fftw -o android.csv
python3 benchmarks/run.py --target ios --fftw -o ios.csv
python3 benchmarks/run.py -- --sizes 1024,4096 --prec f32 --trials 3   # after --: bench_fft options
python3 benchmarks/compare.py master .                   # the working tree against master
python3 benchmarks/compare.py c14802c master --target android -o cmp.csv
python3 benchmarks/compare.py master master --cmake B=-DPFFFT_DISABLE_PREFETCH=ON  # without the prefetches
python3 benchmarks/compare.py master . --bench mixers     # pfdsp (bench_pfdsp) instead of pffft
python3 benchmarks/compare_many.py master a=HEAD~2 b=HEAD~1 c=HEAD --sizes 32,64,1024 -o many.csv
python3 benchmarks/compare_many.py base=HEAD s8m=HEAD --tune s8m=split=8m --sizes 1048576  # a tuning
python3 benchmarks/tune.py                               # the best thresholds for this CPU
uv run --with matplotlib python3 benchmarks/plot.py local.csv -o local.png
uv run --with matplotlib python3 benchmarks/plot.py local.csv --engines pffft -o pffft.png
uv run --with matplotlib python3 benchmarks/plot.py local.csv android.csv -o devices.png
uv run --with matplotlib python3 benchmarks/plot.py mac-cmp.csv ios-cmp.csv --names 1.1.0,1.3.1 -o cmp.png
```

- **run.py** prints the tables and saves the CSV with `-o`. `--cmake=ARGS`
  builds bench_fft (pffft and every other engine) and, on Windows, FFTW with
  more CMake arguments. On Windows the tools build with clang-cl (`-T
  ClangCL`) unless the arguments name another toolset: pffft is not built
  with MSVC (cl.exe). bench_fft options after `--` take the form `--opt
  value`. run.py and compare.py build for this computer's CPU:
  `TARGET_C_ARCH=native` (-march=native; with clang-cl /arch:AVX512 or AVX2
  where the CPU has them), for pffft, the other engines
  and FFTW alike; the CSV header says `target_arch`. Phones get the default
  of their toolchain.
- **compare.py** builds both revisions as shared libraries with their own
  CMake (any revision from `fde5014` on; `.` is the working tree), loads both
  into one bench_fft and prints the cost of A and B per case, and "B vs A":
  B's speed-up over A (A's cost over B's), the median over 3 launches of 2
  trials each (`--launches`, `--trials`), with its range. Positive means B is
  faster. "B-A" is the difference per transform (of the medians, in cycles
  or ns): constant over n, it is a cost per call; growing with n, a cost per
  point. Where instructions are counted (Linux), "instr B-A" gives their
  difference too: a cycle difference without one is layout or a stall.
  Under the tables, the losses: every case where B is 2% or more slower
  (`--loss`), with its range, as the Losses section of a PR lists them.
  `--cmake A="ARGS"` (B, or `*` for both) builds a side with more CMake
  arguments: two compilers, e.g.
  `--cmake B="-DCMAKE_C_COMPILER=clang -DCMAKE_CXX_COMPILER=clang++"` (both,
  as the kernels are C++ and the build refuses two different compilers);
  `accuracy.py` takes the same option. `--tune A=SPEC` (B,
  or `*`) changes a side's tuning as `bench_fft --tune` does: e.g.
  `--tune B=variant=2` times B's SIMD variant 2, and bench_fft refuses to
  start if B's library cannot run it on this CPU. The report says which
  SIMD variant each side ran (the CSV's `simd` column). `accuracy.py`
  takes `--tune` too (docs/accuracy.md: "SIMD variants").
  `--fftw` adds FFTW as a reference. `compare.py X X` shows the noise floor
  (with equal tunings).
  `-o` saves the measurements of all launches as one CSV, for plot.py;
  `--report FILE` prints the tables of such a CSV again.
  Each revision builds with its own defaults, so v1.0.0 and v1.1.0 get no
  NEON on arm64.
- **compare_many.py** does the same for any number of revisions, each an
  engine `pffft@LABEL` (`LABEL=REV`, or the revision itself), and prints
  each one's speed-up over the first: one commit per engine separates the
  effects of the commits of a branch in one run. A revision given twice is
  loaded twice, which shows the noise floor inside the run. `--tune
  LABEL=SPEC` makes the setups of `pffft@LABEL` with a changed tuning (as
  `bench_fft --tune`, see `--help`): e.g. `split=8m`, `prefetch=never`. A
  label with a `--tune` loads its commit's library itself, so that tunings
  of one commit run the same code; `variant=K` forces SIMD variant K, and the
  report starts with the variant each revision ran. `--cmake LABEL="ARGS"`
  builds a label's library with more CMake arguments (`*` for every
  label), e.g. a generic x86 build or `-DPFFFT_DISABLE_PREFETCH=ON`.
  `--pads LIST` compares revisions at matched code layouts, `--orders LIST`
  at other orders of their functions (see "Code layout" below). `--in-place` times every revision in place too
  (`pffft-ip@LABEL`), which keeps two arrays live instead of four: where a
  result depends on how much data stays in cache, it moves between them.
  `--no-work` times every revision without a work array too
  (`pffft-nw@LABEL`): the transform then makes its own, on the stack.
  `--workload unordered` times `pffft_transform()` instead
  (`pffft-un@LABEL`), `--workload convolve` one block of a fast
  convolution (`pffft-cv@LABEL`: forward, `pffft_zconvolve()`, backward).
- **layout.py** shows where the code of a library lies: its functions'
  addresses, `loops LIB`: where the loops start (modulo 64 and 32), and
  `diff A B`: which functions two libraries have different code in, with
  the addresses taken out.
- **tune.py** sweeps each threshold of pffft's tuning (split, prefetch,
  whole-line stores and level sweeps, for real and complex transforms each,
  the prefetch on x86 only; radix-6)
  over its range in one build, every value a `--tune` of the
  same library, and prints per kind and precision the speed of each value
  against the CPU's default, the best one, and the row for
  `src/pffft_tuning.h` (README: "Thresholds chosen for the CPU").
  `--quick` for a first look; run it twice for a row.
- **split_sim.py** gives split thresholds that were not measured from a
  sweep of those that were: a transform depends on the threshold only
  through its split depth, so a threshold's time per case is that of the
  measured thresholds with the same depth in the same run. `split_depth`
  (a program built from the library's own sources, split_depth.c) gives the
  depths. E.g. `split_sim.py sweep.csv --candidate incl=split=1048575 --cases
  s1m`: would splitting from 1 MiB on, 1 MiB arrays included, beat the
  measured 1 MiB, and where.
- **plot.py** draws speed against n, higher is faster: GFLOPS, counting
  5·n·log2(n) flops per complex transform and 2.5·n·log2(n) per real one
  (benchFFT's convention), so that lengths compare fairly. Where cycles were
  counted, the time per transform is its cycles at the median clock of the
  run (the subtitle says which): free of the clock's noise, and still in
  GFLOPS, which compare across devices; elsewhere it is the measured time.
  `--time` takes the measured time throughout, `--per-cycle` plots flops per
  CPU cycle. A panel per precision and transform kind; per engine a solid
  line through the powers of two and a dashed one through the other lengths,
  with a band for the range over trials. vdsp, green and ooura, which do only powers
  of two, get a dotted line there as if padded: the flops of n at the cost of
  the next power of two. Vertical lines mark where 4 arrays of n samples fill
  a cache (a rough guide), if the CSV header gives cache sizes and all files
  give the same. `--engines` picks engines. Several files are overlaid, one
  marker shape each. CSVs of `compare.py -o` give B's speed-up over A per n,
  higher is better, with the range over launches and trials, one color per
  file (device); `--names 1.1.0,1.3.1` names the revisions. It needs
  matplotlib 3.7 or later.

With everything built, the default sweep took 37 s on an Apple M2. With
`--fftw` it took 2 min 21 s there, 4 min 11 s on an Android phone (MT6878) and
2 min 39 s on an iPhone 11 Pro; compare.py took 36 s, 75 s and 49 s. Building
FFTW the first time takes about 2 minutes per target.

## How it measures, and why

- **CPU cycles, not time.** Where the system lets a program count its own
  cycles (macOS, iOS, Linux, Android), costs are in cycles per transform.
  While the data fits in the caches, cycles do not change when the clock is
  throttled; the M2's clock ranged from 0.6 to 3.4 GHz during tests, which is
  what made time-based results noisy. Time (ns) is recorded too, and is all
  there is on Windows or when the CSV header says `counter: none`.
- **The fastest of many short batches.** A batch runs forward+backward pairs
  for about 300 µs (`--batch-us`). Interference only ever adds time, so the
  fastest batch estimates the true cost. Short batches also keep a fanless
  device from heating up.
- **Everything in one process, interleaved.** The engines of a case take turns
  batch by batch in random order, for 100 rounds or about 1 s. Whatever the
  machine does hits all of them alike. Another pffft revision is one more
  engine, loaded as a shared library (`--lib LABEL=PATH`).
- **Trials.** Where the arrays and tables land in memory moves results by up
  to ±0.5% near the L1 size, and by up to ±2.5% at small n, where an engine
  can gain just from being created after another. `--trials T` repeats each
  case with fresh engines, created in a random order, and arrays shifted by
  random amounts; tables show the median. Use `--trials 3` for figures you
  publish: a single trial can spike.
- **Clean batches.** Apple systems cannot pin a thread to a core: bench_fft
  asks for the performance cores, and a batch that touched an efficiency core
  counts for time but not for cycles (bench_fft says how many did). On Linux
  and Android the thread is pinned to the fastest core (`--cpu N` picks
  another), and cycles are counted only when it is pinned. Linux allows
  counting only with `kernel.perf_event_paranoid` at 2 or lower (Debian and
  Ubuntu set more; `sudo sysctl kernel.perf_event_paranoid=2`) and, in a
  container, a seccomp profile that allows `perf_event_open`.
- **Costs that cycles do not show.** bench_fft records the clock (cycles
  per ns) of every clean batch and compares it with that of the batches of
  other engines just before and after it, so that the system changing the
  clock does not count. An engine whose median ratio is more than 2% below 1
  is charged its cycles at the others' clock, which makes it compare by time;
  the CSV columns `ghz` and `clock` show this. Other engines stay within 0.04%
  of 1 on an M2 (90th percentile), 1.5% at most. Two causes were found:
  - On Apple chips the clock drops while the AMX matrix unit works: for vDSP
    f32 FFTs from n = 256 or 512, by 7.7% on the M2 and up to 25% on the
    iPhone 11 Pro; by about 23% for a small sgemm. It stays down as long as
    AMX works (as low after 20 ms of vDSP as after 300 µs) and recovers some
    40 µs after; unlike FFTW's planning it is no one-time cost. AVX-512 slows
    Intel cores the same way.
  - Linux counts user-space cycles only. PocketFFT allocates a work array in
    every transform; at n from about 5000 the page faults that costs, in the
    kernel, made its batches look 2-41% slower in time than in cycles on an
    Android phone (MT6878).

  On the iPhone 1.2% of the cases of other engines, all at n of 262144 and
  more, were charged 2-6% for reasons not found.
- **Self-check.** Before timing, every engine must transform random data
  correctly; one that fails is dropped with a message, and bench_fft exits
  with a nonzero status.

With `compare.py master master` (3 launches of 2 trials), two copies of the
same library differed by at most 0.49% for n ≥ 128 on the M2 (0.06% on
average) and by at most 0.93% below. In earlier runs with 5 trials in one
launch it was 0.36% with 8 busy processes running, 0.62% on the iPhone and
0.75% on the Android phone (1.31% out of cache). Under the same 8 busy
processes, three runs of the old benchmark spread by 11% (pffft, f32 real,
n = 1024, MFLOPS), three runs of bench_fft by 0.001% (cycles). A real change
stands out: from c14802c to master, f32 real n = 1024 gets 6.0 to 6.3% cheaper
on the M2 and the Android phone, 9.4% on the iPhone.

What it cannot do:

- **Out of cache**, memory takes the same time at any clock, so cycles depend
  on the clock there. The CSV has both; for large n check the ns too.
- **Small n.** Up to a few hundred, single trials of identical code differ by
  up to about ±2.5%, and medians by up to 1%. Trust a difference there only
  when it is larger than the range of `compare.py X X` at that n.
- **Alone, an engine that slows the clock** has nothing to be compared with:
  run it with at least one other engine (`--engines vdsp` alone counts its
  cycles at its own clock; the `clock` column is then empty).

## Code layout

The same instructions run at different speeds at different addresses, and a
change moves all the code after it. For short transforms that alone moves the
speed by up to 16% on an EPYC 7763 and 6% on a Neoverse N2, under 2% on recent
Intel and Apple cores. `compare_many.py --pads LIST` (e.g. `--pads spread`)
tells it from what a change does: it builds every revision with its code moved
by each pad (`layout_pad.cmake`, for any revision) and compares the revisions
pad by pad, with a verdict per case (`slower*`: at every layout, beyond the
spread that layout causes; `layout`: the sign depends on the layout).
`--orders LIST` (e.g. `--orders spread`) varies what the pads cannot, where
the functions lie relative to each other: it builds every revision with its
functions in other orders, the code of each unchanged (`function_order.py`,
GCC and Clang).
`layout.py` shows where a library's functions and loops lie and which
functions two builds differ in, and `bench_fft --events` counts hardware
events (Linux). [docs/code-layout.md](../docs/code-layout.md) explains why,
how, and what was found.

## Codegen gate

Changes that should not change the generated code (moving code, turning
macros into functions or templates, compiling the sources as C++) are
checked by comparing the code itself, function by function, and the bits
of the results. `.github/workflows/codegen-gate.yml` runs on every pull
request, whatever its base branch, and builds three revisions: a pinned
reference (`.github/codegen-reference`: the kernels as C++17, after the C
tree before the port of the internals to C++), the merge base and the head.
Each revision is checked out into the same directory and built for each target
in the same build directory, so that no path differs. The script creates both
directories (`source` in `--src`, `build` in `--work`) and deletes them at the
end. The results (`gate` below) can lie inside the repository: the script does
not count them as part of the working tree. It deletes old results only in a
directory `gate/NAME` that has the script's file `.codegen-gate` and otherwise
only the directories of targets. It deletes those with all that is in them:
keep no files of your own there.

```sh
python3 benchmarks/codegen.py diff A.a B.a          # two builds of a library, function by function
python3 benchmarks/codegen.py selftest --cc "clang --target=aarch64-linux-gnu"
python3 benchmarks/codegen_gate.py targets          # the targets, and which this machine builds
python3 benchmarks/codegen_gate.py build gate --rev ref=master --rev head=. --accuracy \
    --targets clang-x86_64,gcc-aarch64
python3 benchmarks/codegen_gate.py report gate --pairs ref:head
```

`codegen.py` pairs the objects by name (`pffft.c.o` and `pffft.cpp.o` are
one) and the functions by the function of the source they belong to
(`symbols.py`: a C++ name demangled, without its scope and parameters,
without the suffixes of compiler clones), so a C function pairs with itself
compiled as C++ in an unnamed namespace. A kernel that became a template
instance has another name: `.github/codegen-renames` maps its old name to
the instance's (`^passf4_ps$=passf4<0>`), and the report renames the older
side of each pair with it, the functions and the targets of their calls
and relocations, so that the instance is compared with the kernel it
replaced and its callers stay the same.

An x86-64 object can hold a function for four and for eight lanes. The name of
the one for eight lanes ends in `/8` (`passf8<0>/8`), so the two never pair
with each other. The report fails if an object has functions for eight lanes
on one side only. Older revisions compiled a second file for eight lanes
(`pffft_eight.cpp`). The tools read its object as part of the first one
(`pffft`) and give its functions the same names. Two older files against one
new file show some differences that are no change of the kernels: the
functions through which the first file called the second are local now
(`EightApi`) or gone, their callers call other functions, and most functions
have other data near their own. All rules for these names are in `symbols.py`.
The renames see a name without its `/8`.

A function with two names (GCC's identical code folding makes one of
`passf4_ps` and `passf4_ln_ps` where whole-line stores do not apply) goes by
the one that comes first renamed, whichever llvm-objdump shows. It compares
the code (llvm-objdump, addresses taken out) and, apart from it, what every
relocation resolves to: constants by all their bytes and the alignment of
their section (less than the constant may need fails, any other change is for
review), tables of pointers by what the pointers point to, Arm's literal pools
inside a function by their words. Where the code differs, the data is compared
as the set of what the relocations point to. This set includes the functions
of the object that the code calls, also without a relocation. So a call to
another function fails at level 2 too. Another number of calls of a function,
or another order of the calls, is for review. What is only near the data a
function loads (a digest of its section) is compared apart, as another order of
the functions moves it. A loop's length is counted on the whole function, from
the target of a backward branch to the branch (from the relocation where it
gives the target, as on RISC-V). An instruction that llvm-objdump does not
decode is an error (Cortex-M55's FP64 needs `--objdump-arg=--mcpu=cortex-m55`),
but on PowerPC, whose traceback and jump tables inside the code read as such.
The names are compared as well: each function and data object, and each second
name of a function, with its binding, its visibility and the flags of its
section. The comparison reads ELF, COFF (clang-cl) and WebAssembly; Mach-O
needs `--code-only`, which sees no change of a table, a constant or an
alignment. What the comparison leaves out on purpose (where things are placed,
no-ops, unwinding tables, ...) is listed at the top of `codegen.py`. The
self-test compiles pairs of small sources. The comparison must report each pair
for the pair's own reason, or as the same.

The report (`gate/report.md`, and the job's summary) has a line per target
and pair: level 1 (Clang: x86-64 with its SSE baseline and the x86-64-v3
and v4 variants, x86-64-v3 and v4 builds, arm64, WebAssembly, clang-cl)
must be identical (a function whose code differs only by the no-ops
inside it, padding that moves its branches, counts as identical but for
padding); level 2 (GCC: x86-64, x86-64-v3, aarch64, armhf,
ppc64le, rv64gcv, arm-none-eabi) may differ where the loops and the stack
accesses are the same (so a constant that an instruction holds, AArch64's
`fmov d0, #2.0`, may change there unseen by the code comparison: the bits
tell it, and the report says where there are none). Other code is for review:
the job fails on it only with `--strict`. It fails on other data (a constant,
a pointer in a table, an alignment), on a global function or data object or an object on one
side only (a local one, which comes and goes with the code, and other
data only near a function's own are for review), on a name with another binding
or visibility, if a target named in
`--targets` cannot be built here, if a revision does not build or its
`test_accuracy` fails (its code is still compared), if a revision or a target
that was asked for has no results, if the results of `test_accuracy` are
missing on one side or not complete, if nothing was
compared, if the contraction changed (whether the compiler fuses a multiply
and an add within one expression and across statements, probed in float and
in double with the flags of each source of the libraries: a silent change of
the floating-point policy), or if
the bits changed: `test_accuracy`'s hashes of every case, natively or under
qemu, and `accuracy.py BASE HEAD --bits` on the x86-64 and arm64 runners.
PowerPC is compared little-endian: big-endian ELFv1 calls through function
descriptors, which the comparison does not follow (`c-cpp.yml` runs the
big-endian builds' tests under qemu).

A second table has, per ELF target and library: the exports (the functions
that the public headers declare with an export macro and the library
defines; one removed fails, one added is for review), the bytes of code
(more than 5% larger is for review), the order of the functions within
each object (another order, which moves the code, is for review) and the
build time (more than 25% and 2 s longer is for review).

The job also runs the link checks of the tests (`tests/link/CMakeLists.txt`),
each with a fixture that it must fail on, natively on the x86-64 and arm64
runners, with GCC's link-time optimisation, and with clang-cl (COFF):

- `check_variant_comdat_pffft` (`tests/check_variant_comdat.cmake`): the
  objects of pffft's SIMD variants define no weak or COMDAT code and no name
  that another object of the library defines, either of which the linker may
  take for the other copy. Fixtures:
  a function template that the baseline's and the variant's objects both
  instantiate, in a library of either member order; a function that both
  define.
- `check_runtime_refs` (`tests/check_runtime_refs.cmake`): libpffft and
  libpffastconv use nothing of the C++ runtime (new and delete, exceptions,
  RTTI, guards and static initialisation, the standard library, Windows'
  directives for it) and nothing outside the C runtime's allowlist of the
  platform. Fixture: a library with an object that calls `operator new`.
- `check_lto_odr_pffft` (GCC, a build with
  `CMAKE_INTERPROCEDURAL_OPTIMIZATION`, `tests/check_lto_link.cmake`): the
  library's objects, every variant and both precisions, link with
  `-Werror=odr -Werror=lto-type-mismatch` in the archive's order and
  reversed. Fixtures: two definitions of the setup under
  one name (C++), a union declared differently in two objects (C).
- `check_avx_moves_*`: no aligned 32-byte or 64-byte moves on memory in the
  AVX variants, and code with eight lanes in those that should have it.

Its `consumers` job builds and installs the libraries (Release and Debug,
static and shared, with and without link-time optimisation; GCC and Clang
on Linux, Apple's clang, clang-cl) and runs
`tests/consumer/check_consumers.cmake` on each: the installed CMake targets
ask for no C++, a static library uses nothing of the C++ runtime and a
shared one loads no C++ library, and a program in C (`consumer.c`, which
references every function that the headers export) builds and runs with
`find_package` and with `add_subdirectory`, in a project of C alone and in
one of C and C++, linked with the C compiler, and with the C compiler alone:

```sh
cc -std=c99 -c consumer.c -Iprefix/include -DPFFFT_STATIC_DEFINE -DPFFASTCONV_STATIC_DEFINE
cc consumer.o prefix/lib/libpffastconv.a prefix/lib/libpffft.a -lm
cmake -DSRC=. -DWORK=/tmp/consumers [-DCONFIG=Debug] [-DSHARED=ON] [-DLTO=ON] -P tests/consumer/check_consumers.cmake
```

With `-DINJECT_CXX=ON` (`tests/consumer/inject_cxx.cmake`) an object of
C++ that calls `operator new` joins libpffft, and the script must fail.

## Engines

| Engine | Library | Precisions | Lengths | Notes |
|---|---|---|---|---|
| `pffft` | this tree, `pffft_transform_ordered` | f32, f64 | 2^a·3^b·5^c; real: multiple of 32, complex: of 16 | |
| `pffft-ip` | this tree, `pffft_transform_ordered` in place | f32, f64 | as pffft | one array and the work array, as Ooura's FFT and FFTPACK run; only with `--engines` |
| `pffft-un` | this tree, `pffft_transform` | f32, f64 | as pffft | the spectrum in pffft's internal order: no reordering; only with `--engines` |
| `pffft@L` | a pffft shared library, `--lib L=PATH`, `pffft_transform_ordered` | those it has | as pffft | what compare.py measures |
| `pffft-ip@L` | the same library, in place | those it has | as pffft | one array and the work array; only with `--engines` (compare_many.py `--in-place`) |
| `fftpack` | `src/fftpack.c` | f32, f64 | any | |
| `fftw-est`, `fftw-meas` | FFTW 3.3.10 from `FFTW3_ROOT` | f32, f64 | any; `fftw-meas` up to `--fftw-measure-max` (65536) | FFTW_ESTIMATE plans from a cost model, at once, as pffft sets up; FFTW_MEASURE plans by timing candidate algorithms first (about 5 s at n = 262144 on an M2, outside the timing), an advantage no other engine takes |
| `kissfft` | submodule `kissfft` | f32 | any (real: even) | |
| `pocketfft` | submodule `pocketfft` | f32, f64 | any | |
| `green` | submodule `greenffts` | f32 | powers of two | not on Windows, where it crashes |
| `ooura` | submodule `ooura`, Takuya Ooura's split-radix `fftsg.c` | f32, f64 | powers of two | |
| `vdsp` | Apple Accelerate | f32, f64 | powers of two | Apple only; f32 from n = 256 or 512 slows the clock while it runs, and is charged for it (see above) |
| `mkl` | Intel oneMKL | f32, f64 | any | not yet run with bench_fft |

Every library is built from source, except vDSP, which is part of the
operating system, and MKL, a vendor binary. FFTW is never taken from the
system: a package manager may build it without SIMD (Homebrew's on Apple
Silicon has none), which would understate it. `benchmarks/build_fftw.py` builds it
with NEON, or SSE2, AVX and AVX2 on x86-64, plus AVX-512 where the CPU has it
(pffft has no AVX-512 code); `run.py --fftw` and `compare.py --fftw` call it
for their target. For a CMake build:

```sh
python3 benchmarks/build_fftw.py --prefix build_bench_cache/fftw-local
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DPFFFT_USE_BENCH_FFTW=ON \
      -DFFTW3_ROOT=$PWD/build_bench_cache/fftw-local
```

## Devices

**Android:** `adb` on the PATH, the phone attached with USB debugging allowed,
and an Android NDK: `$ANDROID_NDK`, `$ANDROID_NDK_HOME`, or the newest in the
`ndk/` directory of `$ANDROID_HOME`, `~/Library/Android/sdk` or
`~/Android/Sdk`. `--target android:SERIAL` picks one of several phones. A run
copies its files to `/data/local/tmp/pffft-bench/` and deletes the directory
at the end, so run one at a time per phone. `--fftw` needs an arm64-v8a phone.
Cycles need perf_event access from the adb shell (the CSV header then says
`counter: perf_event`); the phone tested here (Android 16) allowed it as it
came. With `counter: none` the results are in ns.

**iOS:** a Mac with Xcode, and the iPhone attached, paired and in Developer
Mode (`xcrun devicectl list devices` shows it). `--target ios:DEVICE` takes a
UDID, identifier or name. Signing needs a development certificate in the
keychain and the wildcard profile "iOS Team Provisioning Profile: \*" that
lists the phone; Xcode makes it when it signs any app for that phone with
automatic signing. Keep the phone unlocked while it runs. The app,
`com.example.pffft.bench`, stays installed; remove it with
`xcrun devicectl device uninstall app --device UDID com.example.pffft.bench`.

## Other CPUs, on GitHub's runners

`.github/workflows/bench.yml` runs the sweep, and optionally compare.py, on
GitHub-hosted runners: by default x86_64 and arm64 Linux, Apple-silicon and
Intel macOS, x86_64 and arm64 Windows. It runs only when started by hand,
from the Actions tab or with gh, once the workflow is on the default branch:

```sh
gh workflow run bench.yml --ref my-branch -f runners=ubuntu-26.04-arm,macos-26-intel -f compare="v1.3.0 HEAD"
gh run watch
gh run download <run id> --dir bench-results
uv run --with matplotlib python3 benchmarks/plot.py bench-results/bench-ubuntu-26.04-arm/ubuntu-26.04-arm.csv -o arm.png
```

Each runner uploads an artifact `bench-<runner>` with the CSVs and what the
system says about its CPU (`<runner>-system.txt`); the workflow draws no
plots. Runners are virtual machines that others share, so expect more noise
than at home; a Linux VM may expose no cycle counter, and Windows has none
(the CSV header says `counter: none`; plots then take the measured time). On Windows
build_fftw.py uses FFTW's CMake build, which has SSE2, AVX and
AVX2 but no AVX-512 and no NEON: FFTW is left out on Windows ARM64.

`-f compare_args=...` passes options to compare.py, `-f many="a=master
b=HEAD"` (and `many_args`) runs compare_many.py as well.

A runner label lands on one of several CPUs: ubuntu-26.04 and windows-2025
on Intel Xeon and AMD EPYC machines of several generations, some of which
come up once in 30 runs. `benchmarks/ci_dispatch.py` runs the workflow
until each CPU of a table has done its part: every run gets the table as
the input `by_cpu`, does the part of the CPU it lands on, and ends after a
few seconds on any other CPU. Give a CPU everything it should measure in
one entry (sweep, compares, compare_many, and as many more compare_many.py
runs as it needs, "rounds"); a later run of an entry does only the parts
still missing. The script's docstring shows the table:

```sh
python3 benchmarks/ci_dispatch.py table.json ci-out --ref my-branch
```

When a run is to decide a default and also measure it, give the candidates
as `--tune` variants of one library in a compare_many.py round, next to
master: whichever wins, its numbers against master come from that run, and
changing the default afterwards is a change of data, not of the code that
was measured.

## CSV

`bench_fft --csv FILE` writes the results; with `--csv -` they go to stdout
between the lines `#BEGIN-CSV` and `#END-CSV`. `benchmarks/results.py` reads them.

```
# pffft-bench 1
# date: 2026-11-11T19:57:30Z
# os: macOS 26.5.2
...
engine,prec,xform,n,trial,pairs,batches,clean,ns,ns_median,cycles,cycles_median,instructions,mflops,ghz,clock
pffft,f32,real,1024,0,304,100,100,480.127,493.970,1681.586,1682.602,10811.535,53319.3,3.5038,0.9998
```

The `#` lines describe the machine and the run (date in UTC, os, cpu,
counter, the known cache sizes, compiler, pffft_simd, trials, seed, ...).
There is one row per engine, precision (`f32`, `f64`), transform kind
(`real`, `cplx`), `n` and trial:

| Column | Meaning |
|---|---|
| `pairs` | forward+backward pairs per batch |
| `batches`, `clean` | batches run; batches counted in cycles (all on the fast cores) |
| `ns`, `ns_median` | time per transform: fastest batch, median batch |
| `cycles`, `cycles_median` | the same in CPU cycles, over clean batches; empty without a counter or a clean batch |
| `instructions` | per transform, in the fastest clean batch |
| `mflops` | (5 complex, 2.5 real) · n · log2(n) / `ns` · 1000 |
| `ghz` | the clock of the clean batches (cycles per ns, median) |
| `clock` | that clock relative to the batches of other engines around them, median; below 0.98 the cycles were charged for it (see above); empty with one engine or without a counter |

## bench_pfdsp: the mixers

`bench_pfdsp` times the 30 hot loops of pfdsp (`pf_mixer.h`, `pf_carrier.h`,
`pf_cic.h`) in pfdsp shared libraries, side by side in one process, with
bench_fft's method: batches of calls on the same block, the fastest batch in
cycles, the libraries taking turns in random order, several trials. It links
no pfdsp of its own: every library comes from `--lib LABEL=PATH` and is the
engine `pfdsp@LABEL`; a function that a library lacks (an older revision) is
skipped for it, with a note. Each library's state is made by its own init
functions (rate 0.0123 cycles per sample, phase 0; CIC decimation 16), and a
stateful loop's state runs on from call to call, as in a stream.

```sh
cmake -S . -B build-shared -DBUILD_SHARED_LIBS=ON && cmake --build build-shared --target PFDSP
cmake --build build --target bench_pfdsp
build/benchmarks/bench_pfdsp --lib a=build-shared/libpfdsp.so --sizes 64,1024 --funcs shift_math_cc
```

`--sizes` (default 64, 256, 1024, 8192 and 1048576) gives
the block length n in samples, complex samples for complex data; for the
CIC decimators n counts input samples, and a call makes n/16 outputs.
A function skips a size that breaks its length rule (`--list` prints the
rules): the SSE loops hang unless n is a multiple of 4, and
`shift_limited_unroll_inp_c` unless it is one of 128 in older libraries
(the benchmark keeps that rule); the recursive
oscillators need 8, the generators 4.
The `_sse_` loops run only where the library's
`have_sse_shift_mixer_impl()` says they exist (in older libraries only
with SSE, or NEON through sse2neon). The largest default size, 2 to 16 MB a block, is for the outer
caches, not for memory: it fits a large L2 or L3 (16 MB on an Apple M2, 32 MB
on an AMD EPYC 9V45), so a test of memory bandwidth needs a larger `--sizes`.
The input is random (floats in [-1, 1), any 16- or 8-bit value) and is copied
in before each trial, and for an in-place loop again every 10000 calls,
between batches: the recursive oscillators do not keep the magnitude
exactly, so that a block they work on in place grows or shrinks with every
call. In the first trial each library makes one call on the same input, and
the outputs must agree, the floats within rounding, the 16-bit values
exactly; a disagreement, or NaN, infinity or a value left unwritten, is noted
on stderr and makes the exit status 1. Nothing checks the outputs against a
reference: two libraries that are wrong alike pass. `shift_table_cc` took
table index 0 for every sample in older libraries, so its outputs disagree
between an older library and a newer one.

The CSV is bench_fft's (`--csv`, below), with `# bench: pfdsp` and a
`# lib LABEL: PATH` line per library in the header: `xform` names the
function, `prec` its element type (`f32` for float and complex float data,
`s16`, `cs16` for complex 16-bit, `cu8`), `pairs` counts calls per batch,
and the costs are per call; `mflops` is empty. `simd` is the library's
`pfdsp_default_variant()`, where it has one.

`compare.py --bench mixers` compares two revisions of pfdsp the way it
compares pffft: it builds bench_pfdsp from the working tree and each
revision's libpfdsp (CMake target `PFDSP`, shared, in build directories of
their own), and prints a table per function, per call, with the losses
under them. `--funcs` and `--sizes` go to bench_pfdsp, `--cmake`,
`--launches`, `--trials`, `-o`, `--report` and `--loss` work as for the FFT;
`--fftw`, `--tune`, `--prec` and `--xform` are refused. The local target
builds C and C++ for this CPU (`TARGET_C_ARCH` and `TARGET_CXX_ARCH`
native; with clang-cl `AVX512` or `AVX2`, as the CPU has them), so a side that
is to be the default build needs `TARGET_CXX_ARCH=none`; e.g. master's
default build against master built for x86-64-v3:

```sh
python3 benchmarks/compare.py origin/master origin/master --bench mixers \
    --cmake A=-DTARGET_CXX_ARCH=none --cmake B=-DTARGET_CXX_ARCH=x86-64-v3
python3 benchmarks/compare.py master . --bench mixers --funcs shift_math_cc,cicddc_cu8_c --sizes 1024
```

A revision whose default build dispatches at run time (README, "x86-64:
runtime SIMD dispatch") runs the mixers and carrier generators of x86-64-v3
on a CPU that has it, and bench_pfdsp cannot force a variant (the `simd`
column says which one ran). Its plain baseline then needs
`-DPFFFT_SIMD_VARIANTS_FILE=` (empty) as well, and the cost of the dispatch is the
dispatch build against the code built for x86-64-v3 without it:

```sh
python3 benchmarks/compare.py master . --bench mixers \
    --cmake A=-DTARGET_CXX_ARCH=x86-64-v3 --cmake B=-DTARGET_CXX_ARCH=none
```

In a `ci_dispatch.py` table such a compare is an entry of `compares` with
these options in its `args`. The workflow puts the entry's `compare_args`
before every compare's `args`: give a mixers compare its own `--sizes` (the
last one counts), and do not put it in an entry whose `compare_args` has
`--prec`, `--xform`, `--tune` or `--fftw`. On the ubuntu-26.04 runners gcc targets AVX2
by default (AGENTS.md, "Runtime SIMD dispatch"), so there the default side
is the plain x86-64 baseline only with the flags spelled out:

```sh
python3 benchmarks/compare.py origin/master origin/master --bench mixers \
    --cmake "A=-DTARGET_CXX_ARCH=none '-DCMAKE_CXX_FLAGS=-march=x86-64 -mtune=generic'" \
    --cmake B=-DTARGET_CXX_ARCH=x86-64-v3
```

On the Windows runners the compiler is clang-cl, which translates
x86-64-v3 to its `-march` (behind `/clang:`); `AVX2` gives `/arch:AVX2`.

## CMake options and tests

| Option | Default | Effect |
|---|---|---|
| `PFFFT_BUILD_BENCHMARKS` | ON if pffft is the top-level project | builds bench_fft, and the mixer and convolution benchmarks in `benchmarks/` |
| `PFFFT_USE_TYPE_FLOAT`, `PFFFT_USE_TYPE_DOUBLE` | ON | the precisions bench_fft has |
| `PFFFT_USE_FFTPACK` | ON | `fftpack` |
| `PFFFT_USE_BENCH_KISS`, `_POCKET`, `_GREEN`, `_OOURA` | ON | `kissfft`, `pocketfft`, `green`, `ooura`, if the submodule is there (`git submodule update --init`) |
| `PFFFT_USE_BENCH_VDSP` | ON (Apple only) | `vdsp` |
| `PFFFT_USE_BENCH_FFTW` | OFF | `fftw-est`, `fftw-meas`; needs `FFTW3_ROOT`, a prefix made by `build_fftw.py` |
| `PFFFT_USE_BENCH_MKL` | OFF | `mkl`; MKL's libraries and `<mkl/mkl_dfti.h>` must be on the compiler's paths |

`ctest --test-dir build -R bench_fft` (with Visual Studio or Xcode add
`-C Release`) runs the two smoke tests, `bench_fft_smoke` (table, n = 64, 96,
128) and `bench_fft_csv` (CSV, n = 64, 96): every engine's self-check and a
short timing, under a second each. A build with `-DBUILD_SHARED_LIBS=ON` also
runs `bench_pfdsp_smoke`: every pfdsp function once, briefly, at n = 128.
