# PFFFT Agent Guidelines

This guide provides build commands, testing procedures, and code style conventions for the PFFFT project.

## Build Commands

```bash
# Configure with CMake (Release build, default)
mkdir build && cd build
cmake -DCMAKE_BUILD_TYPE=Release ..

# Configure with specific compiler (clang example)
CC=/usr/bin/clang CXX=/usr/bin/clang++ cmake -DCMAKE_BUILD_TYPE=Debug ..

# Configure with specific options
cmake -DPFFFT_USE_TYPE_FLOAT=ON -DPFFFT_USE_TYPE_DOUBLE=ON -DPFFFT_USE_SIMD=ON ..

# Build all targets
cmake --build . --parallel
# or
make -j$(nproc)

# Build specific target
cmake --build . --target PFFFT
make PFFFT
```

## Test Commands

```bash
# Run all tests via CTest
ctest

# Run all tests with verbose output
ctest -V

# Run a specific test by name
ctest -R test_fft_factors
ctest -R test_pffft_float
ctest -R test_pffft_double
ctest -R test_pfconv_lens_symetric
ctest -R test_pf_conv                  # the kernels of bench_pf_conv_float
ctest -R test_pfdsp                    # pfdsp's mixers, carriers and CIC against references
ctest -R test_fused_rounding           # the multiply-adds of the SIMD backends that promise it round once

# Run specific test executable directly (after build)
./test_fft_factors
./test_pffft_float
./test_pffft_double
./test_pffastconv --no-bench --quick

# Run the FFT benchmark (see benchmarks/README.md)
ctest -R bench_fft                                      # its smoke tests
./benchmarks/bench_fft --sizes 1024,1152 --prec f32     # pffft against the other libraries
./benchmarks/bench_pfdsp --lib a=PATH/libpfdsp.so          # pfdsp's hot loops in shared libraries
./benchmarks/bench_pf_mixer_float
./benchmarks/bench_pf_conv_float

# Measure a change against master (from the repository root)
python3 benchmarks/compare.py master .

# Check its accuracy against master (see "Accuracy checks" below)
python3 benchmarks/accuracy.py master . --bits    # must give master's bits
python3 benchmarks/accuracy.py master .           # may differ, must not be less accurate

# Debug with AddressSanitizer (must rebuild)
cmake -DPFFFT_USE_DEBUG_ASAN=ON ..
cmake --build .
ctest
```

## Accuracy checks

`benchmarks/accuracy.py REV_A REV_B` builds both revisions and measures their
error against an exact (double-double) FFT on the same random inputs, forward
and backward, and checks bit for bit that split and unsplit builds, in-place
and out-of-place, ordered and transform + reorder agree; docs/accuracy.md
describes it. Accuracy depends on the instruction set and the compiler, not
on the CPU model, so unlike timing it needs neither the phones nor the GitHub
runners for most changes. Which check a change needs:

- **Every change:** `ctest` runs `test_accuracy` and `test_accuracy_split`
  (under a second): the bitwise equivalences and absolute error limits of the
  build at hand. CI runs them on every backend it builds, emulators included.
- **Changes that move data but compute nothing new** (reordering, loads and
  stores, prefetch, loop structure, unrolling, thresholds that choose between
  paths that give the same bits): `accuracy.py master . --bits`. B must give
  master's bits in every case. No exact transform is computed: seconds.
- **Changes to the arithmetic** (FMA placement, another radix or factor
  order, twiddles, scaling): while iterating, `accuracy.py master . --sizes
  LIST --max 65536` with the lengths the change touches (seconds); before the
  PR, the full default run (all lengths to 2^22, a few minutes on an M2),
  once per instruction set whose code changed: NEON natively on an Apple
  Mac, SSE/AVX/FMA on the same Mac under Rosetta (configure with
  `-DCMAKE_OSX_ARCHITECTURES=x86_64` and run with `ROSETTA_ADVERTISE_AVX=1`;
  accuracy needs no timing). Add one gcc run (an x86 or Arm Linux runner),
  as gcc's code differs most from clang's (pffft's kernels are built with
  -ffp-contract=on, where gcc 14 and later fuse `a*b+c` within one
  expression as clang and clang-cl do, and earlier gcc does not fuse; for
  RISC-V, CMake sets -ffp-contract=fast). On
  Windows the tools build with clang-cl (`-T ClangCL`): pffft is not built
  with MSVC (cl.exe).
  The phones run the same NEON code with the same compiler: not needed.
- **Twiddles or anything in the setup:** the full run in both precisions;
  they affect every length.
- **The eight-lane code** (x86-64, complex): the full run with `--no-split`
  and `--xform cplx`, as the split library runs four lanes, plus
  `--bits --tune B=eight=0` for the four-lane code; under Rosetta for AVX2,
  on an AVX-512 runner for double (docs/accuracy.md, "Eight lanes").

Judge the forward and backward errors only. The round trip is shown, not
judged: the backward pass uses the forward pass's twiddles conjugated, so
their errors largely cancel in it. Do not compare double precision against
another FFT library in double (PocketFFT, FFTW): their error is the size of
pffft's and correlated with it, which rewards resembling them rather than
being accurate.

## Thresholds that depend on the CPU

Some choices pay on one CPU and cost on another: from which array size a
transform is split into blocks that fit the cache, from which size the
passes prefetch what they write (x86), up to which size a real
transform ends with a radix-6 pass, from which size passes store whole
cache lines, when a split transform sweeps level by level, and in which
sizes single precision on x86-64 (AVX2 and FMA) runs its radix-4 passes on
two rows per 256-bit register. They are not compile-time constants:
`pffft_new_setup()` takes them from `pffft_default_tuning()`, which
identifies the CPU (x86: `cpuid`; Arm: the MIDR of the fastest core; Apple:
`sysctl`) and takes the first matching row of `src/pffft_tuning.h`
(`pffft_tuning_t` in `pffft_types.h`; `pffft_cpu_describe()` says which row). A
program can pass its own to `pffft_new_setup_tuned()`. Two build options are
left: `PFFFT_DISABLE_PREFETCH`, which leaves the prefetching code out, and
`PFFFT_DISABLE_WIDE`, which leaves out the 256-bit kernels of single precision
on x86-64 (AVX2 and FMA). Those kernels are generic code in
`src/fft/` (`L::wide`); the x86 intrinsics they use are
operations of the backend, `src/simd/pf_sse1_float.h` (`SseF32x4::Wide`),
which another backend can provide too. Which arrays run them is tuning too
(`wide_rows_*` for the row kernels, `wide_ri_min_complex` and
`wide_ri*_max_complex` for the [re | im] kernels of the last complex pass).
One more macro of `src/fft/butterflies.hpp` is for experiments, not an option:
`PFFFT_WIDE_REAL_ROWS` (0: no row kernels for real transforms; the default
with gcc).

- **Measure thresholds in one build.** Every value of a threshold is a
  `--tune` of the same library (`bench_fft --tune LABEL=SPEC`,
  `compare_many.py base=HEAD x=HEAD --tune x=split=8m`), so that all values
  run the same code side by side; never one build per value, which mixes
  the threshold with code layout. `benchmarks/tune.py` sweeps all of them on
  one machine and prints the table row they make.
- **Values that were not measured:** a transform depends on the split
  threshold only through its split depth, so `benchmarks/split_sim.py`
  gives any split threshold from a sweep of others, exactly, without a new
  run (`--candidate NAME=SPEC`, `--cases REF` for the lengths that change).
- **Choosing a default:** every machine weighs the same; change a row only
  where a value beats the current one clearly (tune.py: by more than half a
  point of the geometric mean), and then compare it with master at the
  docs' lengths (the powers of two and mixed ones such as 96000, 192000,
  209952, 1500000) before deciding: a sweep's lengths (1, 3, 5, 9, 15 times
  2^k) once hid losses of 5 to 15% at mixed-radix lengths. Say in the table's
  comment which machines a row rests on, with the numbers.
- **Bits:** the split and prefetch thresholds choose between ways that give
  the same results (`accuracy.py master . --bits`); `radix6_max` and
  `eight_lanes_max_complex` change the arithmetic, so a change to them needs
  the full accuracy run (eight lanes: `--no-split`, docs/accuracy.md).
- **Code layout:** the same code at another address can move a short
  length by 5 to 16% on some machines (EPYC 7763 with either compiler,
  Neoverse N2, Core i7-8700B, EPYC 9V45; under 2% on the Xeons 6975P-C and
  8573C and on Apple). Call a loss layout only with the matched-layout
  control: `compare_many.py master . --pads spread` on that machine, next to
  an A/A run (`master m2=master --pads spread`) for the noise. A loss is
  real if it is `slower*` (every pad, beyond both bands), beyond the A/A
  noise of its case, and the kernels were sampled (the run's "layout:"
  lines); layout if the verdict is `layout`. On x86, judge with Clang or
  clang-cl: GCC's own alignment leaves most kernels where they are at every
  pad. Code the change did not touch that loses at every pad (`layout.py
  diff`), with the same instructions, lost by where it now lies relative to
  other code, which the pads do not vary (on the Raspberry Pi 2, more
  instruction-cache refills: `--events l1i_cache_refill`): `--orders
  spread` varies it (GCC and Clang), with the same verdicts. See
  docs/code-layout.md.

## Runtime SIMD dispatch (x86-64, 32-bit Arm, 64-bit RISC-V, PowerPC)

A build for x86-64, 32-bit Arm, 64-bit RISC-V or big-endian PowerPC without
`TARGET_C_ARCH` compiles the variants of the table `PFFFT_SIMD_VARIANTS_FILE`
(default the architecture's: `src/variants/x86_64.cmake`, which says what a
line holds, `src/variants/armv7.cmake`, `src/variants/rv64.cmake` or
`src/variants/ppc.cmake`) besides the
compiler's baseline, and runs the best the CPU has: on x86-64 (SSE1, SSE2)
x86-64-v3 (`SSE1/x86_64_v3`, `AVX/x86_64_v3`), and for double x86-64-v4 on
CPUs with AVX512-VBMI2 too (`AVX/x86_64_v4`, eight lanes for complex
transforms; VBMI2 is the one feature a variant may require without its
flags enabling it, `PF_X86_RUNTIME_ONLY`); on 32-bit Arm for Linux,
Android or FreeBSD, where the compiler targets no NEON (4xScalar), NEON for
float only (`NEON/armv7_neon`, and `NEON/armv7_neon_vfpv4` on CPUs with
VFPv4); on 64-bit RISC-V for Linux or Android, where the compiler targets no
V (4xScalar; not with GCC before 14 or Clang before 16, which compile the RVV
backend to scalar code), RVV for both precisions (`RVV/rv64_v`, chosen by
`riscv_hwprobe`'s V 1.0 and `AT_HWCAP`'s V, which says the process may use
it; neither alone); on big-endian PowerPC (32- and 64-bit) for Linux or
FreeBSD, where the compiler targets no AltiVec (4xScalar), AltiVec for float
only (`ALTIVEC/ppc_altivec`, `-maltivec` added to the baseline's flags; it
needs 16-byte buffers, where 4xScalar works with less in release builds). A variant
is a line of the table (id; precisions `f32`, `f64` or `f32,f64`;
requirements as `PF_X86_*`, `PF_ARM_*`, `PF_RV_*` or `PF_PPC_*` bits joined with `|`, which must
name every feature the flags enable; flags; the bits, their detection and
what the compiler's flags enable are in `src/cpu_features/<arch>.h`, which
`src/pf_cpu_features.h` includes for the architecture built) and a one-line source per
precision, `src/variants/<id>_f32.cpp`, `<id>_f64.cpp`. The variants are
numbered per precision (`PFFFT_F32_VARIANT_k`, `PFFFT_F64_VARIANT_k`): on
x86-64 float has two and double three, on 32-bit Arm and PowerPC double has
one. Which x86 CI runners run `x86_64_v4` depends on where a job lands
(`.github/scripts/x86-v4.sh`).
`src/pffft_dispatch.h` explains the rest; README, "x86-64: runtime SIMD
dispatch". Builds with `TARGET_C_ARCH` (the benchmark tools' local builds use
`native`), with `-DPFFFT_SIMD_VARIANTS_FILE=` (empty) or for other
architectures have one variant and must keep master's kernels at master's
addresses: check a change to `pffft.cpp`, `pffft_double.cpp`,
`pffft_precision_impl.h`, `pffft_priv_impl.hpp` or a file of `src/fft/` with
`layout.py diff` against master. `pffft_validate_simd_impl.h` must keep its line
count: `__LINE__` reaches code there (the asserts of `validate_*`). On 32-bit
Arm only builds that dispatch may call
`getauxval()` (`PF_CPU_FEATURES_ARM_DETECT`): a new import grows the dynamic
tables of an armhf ELF shared library, which lie in front of its code, and
moves every function. On 64-bit RISC-V likewise only they detect
(`PF_CPU_FEATURES_RISCV_DETECT`: `riscv_hwprobe` by `ecall`, and
`getauxval()`), and on PowerPC (`PF_CPU_FEATURES_PPC_DETECT`:
`getauxval()`), so that every other build keeps its code.

PFDSP dispatches its mixers and carrier generators the same way, by the C++
settings (`TARGET_CXX_ARCH`, `TARGET_CXX_EXTRA`, `CMAKE_CXX_FLAGS`): variants
`x86-64` (`pf_mixer.cpp`, `pf_carrier.cpp` themselves) and `x86-64-v3`
(`src/pfdsp_variant_x86v3_*.cpp`, which include them; the flags and the
requirements of the table's line x86_64_v3, `PFDSP_REQUIRES_X86V3`; the
table's other lines are left out); on 32-bit Arm `scalar` and `NEON`
(`src/pfdsp_variant_armv7neon_*.cpp`, the line armv7_neon,
`PFDSP_REQUIRES_ARMV7NEON`), each with names of
its own (`src/pfdsp_dispatch_names.h`) and a table; the public functions and
the choice are in `src/pfdsp_dispatch*.{h,cpp}`. `pf_cic.cpp` has one copy.
A function added to `pf_mixer.cpp` or `pf_carrier.cpp` goes into the
X-macro list of `pfdsp_dispatch_mixer.h` or `pfdsp_dispatch_carrier.h` and
into `pfdsp_dispatch_names.h`. In builds without dispatch the
`#ifdef PFDSP_DISPATCH` lines of `pf_mixer.cpp` and `pf_carrier.cpp` are
preprocessed away, so those files compile as before the dispatch existed;
the X-macro lists still build the one variant's table
(`pfdsp_dispatch_mixer.cpp`, `pfdsp_dispatch_carrier.cpp`).

- **Measuring a dispatch build:** give its label `-DTARGET_C_ARCH=none` (the
  local target pins `native`) and force a variant with `--tune X=variant=K`
  (`bench_fft` refuses a variant the library cannot run); the `simd` column
  of the CSVs says what each setup ran. The ubuntu-26.04 runners' gcc targets
  AVX2 by default: give every label `-march=x86-64 -mtune=generic` there.
- **Measuring pfdsp:** `compare.py --bench mixers` (benchmarks/README.md,
  "bench_pfdsp"). The local target pins `TARGET_CXX_ARCH` too, so a dispatch
  or default build needs `A=-DTARGET_CXX_ARCH=none` (likewise B); with
  clang-cl `TARGET_CXX_ARCH` takes `/arch:` values, so x86-64-v3 is `AVX2`
  there (or `x86-64-v3`, which goes behind `/clang:`). A pfdsp variant cannot be forced: `simd` says which one
  ran. Cost: the dispatch build against master at x86-64-v3; gain: against
  master's default build. On the ubuntu-26.04 runners spell out
  `-DCMAKE_CXX_FLAGS=-march=x86-64 -mtune=generic` too.
- **32-bit Arm:** the Raspberry Pi 2 (`ssh raspi`, Raspbian: gcc 14
  defaults to ARMv6 with VFP, clang 19 to ARMv7-A with VFPv3; both
  installed). Cost: the dispatch build against master with
  `-DCMAKE_C_FLAGS='-march=armv7-a -mfpu=neon'` (`CMAKE_CXX_FLAGS` too for
  pfdsp); gain: against master's default build; `--prec f32` (double has
  one variant). Labels need `-DTARGET_C_ARCH=none -DTARGET_C_EXTRA=none
  -DTARGET_CXX_ARCH=none`; clang `-DCMAKE_C_COMPILER=clang
  -DCMAKE_CXX_COMPILER=clang++`.
- **64-bit RISC-V:** no CPU with V at hand, so no timing; QEMU checks the
  choice and the tests per VLEN (CI's riscv64 jobs, and
  `qemu-riscv64 -cpu rv64,v=true,vlen=128,vext_spec=v1.0`; `rv64,v=false`
  for the baseline). A variant's bits: master with
  `-DTARGET_C_ARCH=rv64gcv` against the dispatch build forced to it
  (`bench_fft --accuracy --bits-only --tune B=variant=2` under qemu;
  `accuracy.py` has no qemu target).
- **PowerPC:** no PowerPC at hand, so no timing; QEMU checks the choice and
  the tests (CI's PowerPC job; `qemu-ppc -cpu G3` for the baseline, `7400`
  for AltiVec). Debian's cross compilers: its ppc64 gcc targets POWER4
  without AltiVec, while Ubuntu's targets POWER7 (no dispatch) and its C
  library faults on older CPUs. qemu's `970` and `power5+` clear 32 bytes
  with `dcbz`, where glibc's `memset` expects 128: tests fail there on
  master too, so run 64-bit tests on `power7` (the variant's code has no
  VSX). A variant's bits: master with `-DCMAKE_C_FLAGS=-maltivec` against
  the dispatch build forced to it (`bench_fft --accuracy --bits-only --tune
  B=variant=2 --prec f32` under qemu). `TARGET_C_ARCH` gives `-mcpu` there
  (GCC and Clang for PowerPC have no `-march`).
- **The tests** run once per variant (`--variant=K`, skipped where the CPU cannot
  run it; tests of both precisions run a precision's default where it has
  fewer variants; `test_simd_variants --expect-count-f32=N
  --expect-count-f64=N`); `test_pffft_align16` checks buffers aligned to 16 bytes and to
  the smallest alignment that a variant takes (4 bytes for float with NEON on 64-bit
  Arm and with WebAssembly SIMD), and
  `check_avx_moves_<id>` that a variant's double precision has no aligned
  32-byte moves.
  `test_pfdsp` runs every pfdsp variant the CPU can run in one process
  (through `pfdsp_variant_table(k)`): the mixers against
  double-precision references, the carrier generators bit for bit; CIC runs
  once, against a double-precision reference. `--expect-count=N
  --expect-default=NAME` fail it unless the library has N variants and this
  CPU gets NAME (CI checks the choice so). CI's armhf job runs under
  qemu-arm with `cortex-a7` (NEON, VFPv4), `cortex-a9` (NEON) and
  `cortex-a9,neon=off,vfp-d32=off` (no NEON; qemu refuses `neon=off` alone),
  the riscv64 jobs with `rv64,v=false` and with V at VLEN 128, 256 and 1024
  (qemu's plain `rv64` has no V), the PowerPC job with `G3` (no AltiVec),
  `7400` and `e600` (32-bit), and `power5+` (no AltiVec), `970` and `power7`
  (64-bit; tests on `power7` only), and a `TARGET_C_ARCH=7400` build's tests
  on `7400`.
- **No weak or COMDAT symbols in the variant objects** of pfdsp (x86-64-v3,
  NEON; `check_pfdsp_variant_comdat`) and of pffft
  (`check_variant_comdat_pffft`, `tests/link/`), and no name that another
  object defines too (`tests/check_variant_comdat.cmake`): an inline function
  of C++ or of a header
  that the compiler leaves out of line is such a symbol; compiled with AVX2
  (NEON) in the variant, the linker may keep that copy for the baseline's
  callers too, which then fault on a CPU without it. A Debug build keeps
  every inline function out of line, so there an overload of the C++ library
  such as `fabs(float)` is enough: call the C function (`fabsf`, `fabs` of a
  `double`). The check reads the static library's symbols (nm, objdump) and is
  registered in static dispatch builds, Debug included, without LTO or ASan.
- **No C++ runtime in libpffft and libpffastconv** (`check_runtime_refs`):
  a C program links them with a C compiler and linker alone, so every symbol
  they use is on the C runtime's allowlist of the platform
  (`tests/check_runtime_refs.cmake`), none is of the C++ runtime, and no
  object has a global constructor. In a GCC build with link-time
  optimisation, `check_lto_odr_pffft` links the library's objects with
  `-Werror=odr -Werror=lto-type-mismatch` in both orders. Each of these
  checks has a fixture in `tests/link/` that it must fail on.
  The codegen gate's `consumers` job builds C programs against the
  installed and the in-tree libraries, and with the C compiler alone
  (`tests/consumer/check_consumers.cmake`, `benchmarks/README.md`); a
  function exported by the headers must be referenced in
  `tests/consumer/consumer.c`.
- **Code shared by the copies:** `pffft_common.c` calls only hidden functions
  (on ELF a call to an exported one adds a PLT entry, which moves all the
  code), and between copies only pointers and scalars pass.

## Benchmarking on GitHub's runners

`.github/workflows/bench.yml` measures CPUs we do not own. It runs only when
started by hand, from the default branch's copy of the workflow, with
`--ref` picking the code (`benchmarks/README.md`, "Other CPUs"). Each label
lands on one of several CPUs:

| Label | CPUs (how often) |
|---|---|
| ubuntu-26.04 | Xeon 6975P-C (about 1 run in 30), Xeon Platinum 8573C, EPYC 9V45, 9V74, 7763 |
| windows-2025 | EPYC 7763, 9V74, 9V45, Xeon Platinum 8573C, 8370C, 6973P-C (clang-cl) |
| macos-26-intel | Core i7-8700B |
| ubuntu-26.04-arm | Neoverse N2 |
| windows-11-arm | Cobalt 100, now and then Cobalt 200 (clang-cl) |

Only the Linux runners count cycles (perf), and not every Linux VM (the EPYC
7763 came up without a counter); the others are timed in ns, and the VMs are
shared, so expect noise and repeat a loss before working on it. A runner can
be noisy for a whole job (a Xeon 8573C once moved by 10% between rounds of
one job): trust a narrow band only next to an A/A of the same job.

- **clang-cl** (Visual Studio's `-T ClangCL`, clang 22 with lld-link) is
  the Windows compiler: MSVC (cl.exe) is not supported, and CMake refuses
  it. The tools pass `-T ClangCL` on Windows unless `--cmake` names another
  toolset; `--pads` works with it. clang-cl 22.1 for ARM64 crashes with
  `-falign-loops`.

- **Use every landing once.** `benchmarks/ci_dispatch.py TABLE.json OUT`
  dispatches the workflow until every CPU of the table has done its entry:
  the sweep (`run.py --fftw`, for the docs), compares (`compare.py`, e.g.
  `origin/master HEAD` and `c14802c HEAD` for 1.1.0) and "rounds" (more
  `compare_many.py` runs). A run that lands on a CPU without an entry ends
  in seconds; a later run of an entry does only its missing parts. Plan
  everything a CPU must measure for the round before launching: a rare CPU
  may not come back for hours.
- **Deciding and measuring in one run:** if a run is to choose a default
  and also give the PR's numbers, put the candidates as `--tune` variants
  of one library next to `origin/master` in a round. Changing the table
  afterwards is then a change of data, not of the measured code. A default
  changed after the final compares otherwise needs those compares again.
- **On the runner,** `master` is `origin/master`.
- **Scratch branches:** push the code to measure as `scratch/<topic>`, with
  a commit on top for anything only the measurement needs, and delete the
  branch when the data is in. Keep the CSVs and the dispatch table
  (`build_bench_cache/` is ignored by git: back it up).
- **Local devices** (`--target android[:serial]`, `ios[:udid]`) run the same
  scripts; an iPhone must be unlocked to install. A 32-bit Raspberry Pi
  needs `--cmake="-DTARGET_C_ARCH=armv7-a -DTARGET_C_EXTRA=neon_vfpv4"` for
  NEON (tune.py) and takes hours per sweep.

## Code Style Guidelines

### Language Standards

- **C**: C99 standard (set in CMakeLists.txt), no C extensions
- **C++**: C++17 for the kernels of pffft (`cmake/kernel_cxx.cmake`), C++11 for PFDSP;
  `pffft.hpp` must also compile as C++98
- Use `#pragma once` for C++ header guards
- Use standard include guards `#ifndef HEADER_H / #define HEADER_H / #endif` for C headers

### File Organization

- C headers: `.h` (e.g., `pffft.h`, `pffastconv.h`)
- C++ headers: `.hpp` (e.g., `pffft.hpp`)
- C sources: `.c` (e.g., `pffft_common.c`, `pffft_dispatch.c`)
- C++ sources: `.cpp` (e.g., `pffft.cpp`, the kernels behind the C interface; `pf_mixer.cpp`, `pf_conv.cpp`)
- SIMD headers: `simd/pf_*.h`
- Tests: `test_*.c` and `test_*.cpp`
- Benchmarks: `bench_*.c` and `bench_*.cpp`

### Naming Conventions

#### Types in the C++ files of the kernels (`src/**/*.hpp`)
```cpp
// CamelCase, and declared with using, never typedef. The same holds for
// member types and the type parameters of templates.
using Scalar = typename L::Scalar;
struct SplitPos { ... };
```
CI checks these rules with clang-tidy (`.clang-tidy`) and the format of the
files with clang-format (`.clang-format`), both in the versions of
`.github/clang-tools.txt`. By hand:
```bash
python3 -m venv ~/clang-tools && . ~/clang-tools/bin/activate
pip install -r .github/clang-tools.txt
cmake -S . -B build_style -DCMAKE_EXPORT_COMPILE_COMMANDS=ON
python3 .github/scripts/check_cxx_style.py build_style
```
The variants with eight lanes are only in a build for x86-64 (on an Apple Mac:
`-DCMAKE_OSX_ARCHITECTURES=x86_64`). A new `.hpp` that no source of the build
includes fails the check's `--self-test`.

#### Types and Structs in C
```c
// C structs: typedef struct name_s { ... } name_t;
typedef struct PFFFT_Setup PFFFT_Setup;
typedef struct complexf_s { float i; float q; } complexf;

// Enums: snake_case
typedef enum { PFFFT_FORWARD, PFFFT_BACKWARD } pffft_direction_t;
typedef enum { PFFFT_REAL, PFFFT_COMPLEX } pffft_transform_t;
```

#### Functions
```c
// Public API: lowercase with underscores
pffft_new_setup()
pffft_transform()
pffft_destroy_setup()
pffastconv_apply()

// Internal functions: similar naming or with prefixes
```

#### Variables and Parameters
```c
// Parameters: camelCase for C++ functions, snake_case for C functions
float shift_math_cc(const complexf *input, complexf* output, int input_size);

// Local variables: camelCase or snake_case (be consistent within file)
float phaseIncrement;
int input_len;
```

#### Macros
```c
// UPPERCASE with underscores
#define PFFFT_FORWARD 0
#define M_PI 3.14159265358979323846
#define ALWAYS_INLINE(return_type) __attribute__((always_inline))
```

### Imports and Includes

```c
// Include own header first
#include "pffft.h"

// Then standard headers
#include <stddef.h>
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <stdint.h>

// Use <...> for system headers, "..." for project headers
```

### Formatting

- Indentation: 2 spaces (consistent with existing codebase)
- Max line length: ~80-100 characters (check existing patterns)
- Opening braces: Same line for functions, structures, etc.
- Space after keywords: `if (`, `while (`, `for (`, `switch (`
- No space before parentheses in function calls: `func(arg)`
- Spaces around operators: `a = b + c`
- Pointer declarations: `float *ptr` or `float* ptr` (be consistent per file)
- Alignment: 16 bytes for float buffers, 32 for double buffers on x86 (the headers'
  contract; use `pffft_aligned_malloc()`, which aligns to 64)

### Memory Management

```c
// Use provided aligned allocation functions for SIMD buffers
void *pffft_aligned_malloc(size_t nb_bytes);
void pffft_aligned_free(void *ptr);

// For fast convolution
void *pffastconv_malloc(size_t nb_bytes);
void pffastconv_free(void *ptr);

// Always check for NULL after allocation
void *buf = pffft_aligned_malloc(size);
if (!buf) { /* handle error */ }
```

### Error Handling

- Return error codes or NULL for allocation failures
- Use assertions for internal consistency checks
- Document error conditions in function comments
- For user-facing APIs, return meaningful error codes

### Comments and Documentation

```c
/* Copyright header with license info at top of files */

/*
 * Multi-line comments for describing blocks of code
 * Use for explaining algorithms or complex logic
 */

// Single-line comments for brief explanations
// Use for describing variable purpose or short code blocks

// Function documentation: describe parameters, return values, behavior
/*
   Perform a Fourier transform.
   The z-domain data is stored in the most efficient order.
   Transforms are not scaled: PFFFT_BACKWARD(PFFFT_FORWARD(x)) = N*x.
   Input and output may alias.
*/
void pffft_transform(...);
```

### SIMD-Specific Guidelines

- Code is platform-independent via SIMD abstraction macros
- The vector types come from the backend's struct (`src/simd/pf_ops.h`):
  - `Vec`: every pointer or reference to a buffer. A pointer to `Reg` there is undefined
    behaviour for float on 64-bit Arm and WebAssembly.
  - `Reg`: a local variable that holds a vector.
- Never write intrinsics directly in main code - use macros
- The macros name the operations of the backend's struct
  (`src/simd/pf_ops.h` says what it has, and why the shared code writes the
  macros)
- SIMD size is retrieved via `pffft_simd_size()` (returns 4 or 1)
- Always align buffers to the SIMD vector size: 16 bytes for float, 32 for double on x86

### Constants and Magic Numbers

```c
// Define constants rather than magic numbers
#define EXPECTED_DYN_RANGE  140.0
#define DEG_ERR_LIMIT   1E-4
#define MAG_ERR_LIMIT  1E-6

// For math constants
#ifndef M_PI
  #define M_PI 3.14159265358979323846
#endif
```

### Compiler-Specific Code

```c
// Detect compiler with preprocessor
#if defined(_MSC_VER)
#  define COMPILER_MSVC
#elif defined(__GNUC__)
#  define COMPILER_GCC
#endif

// Use compiler attributes for optimization hints
#if defined(COMPILER_GCC)
#  define ALWAYS_INLINE(return_type) inline return_type __attribute__((always_inline))
#  define NEVER_INLINE(return_type) return_type __attribute__((noinline))
#elif defined(COMPILER_MSVC)
#  define ALWAYS_INLINE(return_type) __forceinline return_type
#  define NEVER_INLINE(return_type) __declspec(noinline)
#endif
```

### CMake Configuration

- Add new sources to appropriate lists in CMakeLists.txt
- Use `target_compile_definitions()` for preprocessor defines
- Use `target_link_libraries()` for dependencies
- Enable warnings with `target_activate_c_compiler_warnings()` or `target_activate_cxx_compiler_warnings()`
- Set C/C++ standard via `set_property(TARGET name PROPERTY C_STANDARD 99)`

### Testing Guidelines

- Write tests in `test_*.c` or `test_*.cpp` files
- Add tests via `add_test()` in CMakeLists.txt
- Use `assert()` for validation in test code
- Run full test suite before committing changes
- Test both float and double precision when applicable

## Common Build Configurations

```bash
# Default build with float and double
mkdir build && cd build && cmake .. && make

# Float-only build
cmake -DPFFFT_USE_TYPE_DOUBLE=OFF ..

# Double-only build
cmake -DPFFFT_USE_TYPE_FLOAT=OFF ..

# Build without SIMD
cmake -DPFFFT_USE_SIMD=OFF ..

# Debug build with AddressSanitizer
cmake -DCMAKE_BUILD_TYPE=Debug -DPFFFT_USE_DEBUG_ASAN=ON ..

# Build benchmarks with FFTW comparison (from the repository root; never a system FFTW)
python3 benchmarks/build_fftw.py --prefix build_bench_cache/fftw-local
cmake -S . -B build -DPFFFT_USE_BENCH_FFTW=ON -DFFTW3_ROOT=$PWD/build_bench_cache/fftw-local
```

## Platform-Specific Notes

- Windows: clang-cl (`-T ClangCL`; `/arch:AVX2` etc. for SIMD) or MinGW;
  CMake refuses MSVC (cl.exe)
- Windows MinGW: Cross-compilation scripts available
- macOS: Works with native toolchain; Accelerate framework optional
- Linux: Works with GCC or Clang; standard `libm` linked by default
