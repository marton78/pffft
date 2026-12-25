
---

# PFFFT: A Pretty Fast FFT

---

<!-- toc -->

- [Brief description](#brief-description)
- [Origin and design](#origin-and-design)
- [The code](#the-code)
- [CMake](#cmake)
- [Using pffft in your CMake project](#using-pffft-in-your-cmake-project)
- [Performance and architecture notes](#performance-and-architecture-notes)
- [Benchmarks](#benchmarks)
- [History and changes](#history-and-changes)
- [Appendix: upstream commit map](#appendix-upstream-commit-map)

<!-- tocstop -->

---

## Brief description

PFFFT does 1D Fast Fourier Transforms, of single and double precision real
and complex vectors. It is fast, correct, and small. The license is BSD-like.

PFFFT was written by Julien Pommier; his original library is hosted on
[Bitbucket](https://bitbucket.org/jpommier/pffft/). This fork adds
double precision, further SIMD backends, a C++ wrapper, CMake support,
fast convolution, and a few DSP functions. Changes made to the original since
the fork have been cherry-picked where applicable, see the
[upstream commit map](#appendix-upstream-commit-map).

It supports these platforms and SIMD instruction sets:

- **x86 and x86-64** (PCs, Intel Macs, servers): SSE for float; SSE2, or AVX
  with `-mavx`, for double. Fused multiply-add with FMA3, e.g. via
  `-march=haswell` or `/arch:AVX2`. On x86-64 with AVX2 and FMA, float runs
  some passes at 256 bits, two four-lane vectors per register: radix-4
  passes of arrays up to 32 KiB (a
  [threshold chosen for the CPU](#thresholds-chosen-for-the-cpu-prefetching-splitting-radix-6-whole-line-stores-level-sweeps-256-bit-rows);
  the real ones not with GCC) and the last complex passes, with the same
  results as without them where the compiler fuses a multiply and an add only
  within one expression, as in CMake's builds for x86-64
  ([contraction](docs/accuracy.md)); `PFFFT_DISABLE_WIDE` leaves them out.
  Complex transforms whose length is a multiple of 64 run with
  [eight lanes](#thresholds-chosen-for-the-cpu-prefetching-splitting-radix-6-whole-line-stores-level-sweeps-256-bit-rows) instead, in an order of
  their own: float with AVX2 and FMA, double with AVX-512. On x86-64
  a build that chooses no target compiles the compiler's baseline,
  x86-64-v3 (FMA, the 256-bit passes and eight lanes of float, and AVX for
  double) and, for double, x86-64-v4 (AVX-512 and its eight lanes, on CPUs
  from Ice Lake and Zen 4 on) and runs the best one the CPU has: see
  [runtime SIMD dispatch](#x86-64-runtime-simd-dispatch).
- **64-bit ARM** (Apple Silicon Macs, iPhone and iPad, Android arm64-v8a,
  Raspberry Pi 3 and later with a 64-bit OS, ARM servers): NEON for float and
  double, with fused multiply-add.
- **32-bit ARM** (Android armeabi-v7a, Raspberry Pi 2 and later with a 32-bit
  OS): NEON for float, with fused multiply-add on VFPv4; double runs the scalar
  code. Where the compiler targets no NEON (Debian and Ubuntu armhf, Raspberry
  Pi OS), a build that chooses no target compiles the scalar code and NEON
  for float and runs NEON where the CPU has it: see
  [runtime SIMD dispatch on 32-bit ARM](#32-bit-arm-runtime-simd-dispatch).
- **WebAssembly** (browsers, Node.js, WASI): WASM SIMD for float and double,
  optionally with Relaxed SIMD multiply-add.
- **64-bit RISC-V**: RVV 1.0 for float and double where the compiler enables
  the vector extension (toolchains for the RVA23 profile). Where it does not
  (distributions built for RV64GC), a build for Linux that chooses no target
  compiles the scalar code and RVV and runs RVV where the CPU has it: see
  [runtime SIMD dispatch on 64-bit RISC-V](#64-bit-risc-v-runtime-simd-dispatch).
- **PowerPC**: AltiVec for float; double runs the scalar code. Where the
  compiler targets no AltiVec (32-bit PowerPC, Debian's big-endian ppc64), a
  build for Linux or FreeBSD that chooses no target compiles the scalar code
  and AltiVec for float and runs AltiVec where the CPU has it: see
  [runtime SIMD dispatch on PowerPC](#powerpc-runtime-simd-dispatch).
- **ARM Cortex-M microcontrollers**: scalar code; an experimental, opt-in
  Helium backend for float on Cortex-M55 and Cortex-M85.

On any other platform with a C++17 compiler, e.g. ESP32 microcontrollers, it
runs portable scalar code. On ESP32, Espressif's
[ESP-DSP](https://github.com/espressif/esp-dsp) is likely faster, as it is
optimized for those chips.

CI runs the tests on Linux and Windows (clang-cl and MinGW) on x86-64,
on macOS and Windows (clang-cl) on 64-bit ARM, on WebAssembly, and
under emulation on 32-bit ARM, RISC-V and Cortex-M55.

PFFASTCONV does fast convolution (FIR filtering), of single precision
real vectors, utilizing the PFFFT library.

PFDSP contains a few other signal processing functions: mixers, carrier
generation, and a CIC filter.


## Origin and design

PFFFT started from the venerable FFTPACK v4, which is available on NETLIB.
FFTPACK v4 was written in 1985, by Dr Paul Swarztrauber of NCAR. It performs
well, but it is not competitive with the fastest FFT libraries, which take
advantage of SIMD instructions.

The idea was to take this Fortran FFTPACK v4 code, translate it to C,
modify it to use SSE instructions, and check that the
final performance is not completely ridiculous when compared to other
SIMD FFT libraries. Translation to C was performed with [f2c](
http://www.netlib.org/f2c/). The resulting file was a bit edited in
order to remove the thousands of gotos that were introduced by
f2c. The result is in `src/fftpack.h` and `src/fftpack.c`: a complete
translation of [FFTPACK](
http://www.netlib.org/fftpack/), with the discrete cosine transform
and the test program. There is no license information in the netlib
repository, but the FFTPACK v5 curators confirmed to Julien Pommier that
the [same terms do apply to FFTPACK v4](
http://www.cisl.ucar.edu/css/software/fftpack5/ftpk.html). This is a
"BSD-like" license; it is compatible with proprietary projects.

The idea was not to break speed records, but to get a decently fast
FFT that is at least 50% as fast as the fastest FFT -- especially on
slow computers.

PFFFT can be used in a real-time context as the FFT functions do not
perform any memory allocation -- that is why they accept a 'work'
array in their arguments.

PFFFT also supports fast 1D convolution: it provides "unordered" FFTs, which
skip reordering the output (see `pffft_transform()` vs.
`pffft_transform_ordered()`), and a Fourier-domain convolution operation.

[README.pommier.md](README.pommier.md) tells the full story, in his words.


## The code

The FFT API is very very simple, just make sure that you read the comments in
`include/pffft/pffft.h` (float) and `include/pffft/pffft_double.h` (double),
and in `include/pffft/pffft_types.h`, which both include.
A simple C++ wrapper is available in `include/pffft/pffft.hpp`; see
`examples/` for C and C++ examples.

Transform lengths must be of the form N = 2^a * 3^b * 5^c, and a multiple
of 32 for real or 16 for complex transforms (unless both `PFFFT_USE_SIMD`
and `PFFFT_USE_SCALAR_VECT` are off).
`pffft_nearest_transform_size()` finds the nearest valid length.

The PFFASTCONV API is also very simple, just make sure that you read the comments
in `include/pffft/pffastconv.h`.


## CMake

CMake builds the libraries `PFFFT`, `PFFASTCONV` and `PFDSP` (files
`libpffft`, `libpffastconv` and `libpfdsp`), static unless `BUILD_SHARED_LIBS`
is set. PFFASTCONV and PFDSP need `PFFFT_USE_TYPE_FLOAT`.
On Debian/Ubuntu Linux, `sudo apt-get install build-essential cmake` is all
you need.

There are several CMake options to modify library size and optimization.
You can explore all available options with `cmake-gui` or `ccmake`.

Some of the options:
* `PFFFT_USE_TYPE_FLOAT` to activate single precision 'float' (default: ON)
* `PFFFT_USE_TYPE_DOUBLE` to activate 'double' precision float (default: ON)
* `PFFFT_USE_SIMD` to use SIMD (SSE/AVX/NEON/ALTIVEC/WASM SIMD/RVV) CPU features (default: ON)
* `PFFFT_USE_SCALAR_VECT` to emulate 4-wide vectors in scalar code when no SIMD is available (default: ON)
* `PFFFT_USE_WASM_RELAXED_SIMD` to use WebAssembly Relaxed SIMD multiply-add instructions, which may be fused when supported by the runtime (default: OFF)
* `PFFFT_USE_HELIUM` to use the experimental ARM Helium (MVE) backend (default: OFF)
* `PFFFT_SIMD_VARIANTS_FILE`, on x86-64, 32-bit ARM, 64-bit RISC-V and
  big-endian PowerPC without `TARGET_C_ARCH` (PFDSP: `TARGET_CXX_ARCH`): the
  table of the SIMD variants to compile besides the compiler's baseline, of
  which each CPU runs the best it has (default: the architecture's,
  `src/variants/x86_64.cmake` with x86-64-v3 (and x86-64-v4 for double), `src/variants/armv7.cmake` with
  NEON for float, `src/variants/rv64.cmake` with RVV,
  `src/variants/ppc.cmake` with AltiVec for float; a relative path
  is from the source directory; empty: no dispatch; see
  [runtime SIMD dispatch](#x86-64-runtime-simd-dispatch))
* `INSTALL_PFFFT`, `INSTALL_PFFASTCONV`, `INSTALL_PFDSP` to install the
  respective library (default: ON, OFF, OFF). PFFASTCONV uses PFFFT, so
  `INSTALL_PFFASTCONV` needs `INSTALL_PFFFT`
* `TARGET_C_ARCH` / `TARGET_CXX_ARCH` to set the target architecture: a
  `-march` value for gcc/clang (e.g. `haswell`, `armv7-a`, `rv64gcv`, or
  `native`; on PowerPC an `-mcpu` value, e.g. `7400` or `power8`); clang-cl takes
  either an `/arch` value (e.g. `AVX2` or `armv8.2`) or gcc's (e.g.
  `native`). On 64-bit RISC-V,
  `auto` enables the vector extension if the build machine has it (see
  below). Default: `none`, the compiler's default
* `TARGET_C_EXTRA` / `TARGET_CXX_EXTRA` to add a preset of gcc/clang options,
  e.g. `neon_vfpv4` or `neon_rpi4_a72` (32-bit ARM NEON), or `apple_m1`

The SIMD backend follows the compiler's target flags: NEON is used whenever
the compiler enables it (by default on AArch64 and on Android's armeabi-v7a;
on other 32-bit ARM targets e.g. with `-mfpu=neon`, or one of the
`TARGET_C_EXTRA=neon_*` presets), WASM SIMD with `-msimd128`, and RVV with a
`-march` that includes `v`. pffft builds with the toolchain's target flags.
On WebAssembly it adds `-msimd128` (and `-mrelaxed-simd` with
`PFFFT_USE_WASM_RELAXED_SIMD`); otherwise a SIMD instruction set is enabled
with the compiler's own flags, e.g. through `TARGET_C_ARCH` /
`TARGET_C_EXTRA`. `cmake` prints the backend it detected.

Options can be passed to `cmake` at command line, e.g.
```
cmake -DPFFFT_USE_TYPE_FLOAT=OFF -DPFFFT_USE_TYPE_DOUBLE=ON
```

**C++17 compiler to build, C to consume.** pffft's kernels are compiled as
C++17, behind its C interface; the rest of the library is C99. Building it
needs a C and a C++ compiler of the same kind (both GCC, both Clang, ...),
which CMake checks. The SIMD backend and the variants follow the flags of
the kernels, which are C++: `CMAKE_CXX_FLAGS`, and `TARGET_C_ARCH` and
`TARGET_C_EXTRA`, which set pffft's C and C++ code alike;
`pffft_common.c` and `pffft_dispatch.c` take `CMAKE_C_FLAGS`. Give both
flags the same machine options (`-m...`, `/arch:`): CMake warns where
they differ. Programs that use it need neither C++ nor its runtime:
the headers are C, and the library links with a C compiler, also as a
shared library or an installed CMake package:
```
c++ -std=c++17 -fno-exceptions -fno-rtti -c ...         # building pffft: the kernels
cc  -std=c99 -c consumer.c                               # a program that uses it
cc  consumer.o libpffft.a -lm -o consumer
```

A typical build, here with clang instead of the default compiler:
```
mkdir build
cd build
CC=clang CXX=clang++ cmake -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=~ ..
cmake --build .                   # or simply: make
ctest                             # to execute some tests - including benchmarks
cmake --build . --target install  # or simply: [sudo] make install
```

**On Windows, build with clang-cl** (or MinGW). Microsoft's compiler
(cl.exe) is not supported: CMake refuses it. Visual Studio ships Clang as
clang-cl (the "C++ Clang tools for Windows" component); the build type is
chosen at build time:
```
cmake -B build -T ClangCL -DTARGET_C_ARCH=AVX2
cmake --build build --config Release
ctest --test-dir build -C Release
```
(`-A ARM64` on ARM; ARM64EC is not built, as clang's `arm_neon.h` does not
compile for it. `TARGET_C_ARCH` takes `/arch` values, e.g. `AVX2` or
`armv8.2`, and gcc's, e.g. `native`. The Visual Studio generators need CMake
3.20 or later. With Ninja: `-DCMAKE_C_COMPILER=clang-cl -DCMAKE_CXX_COMPILER=clang-cl`.) Programs that
use pffft may still be built with cl.exe: the headers are plain C. That
holds for pffft built and installed on its own: a project of cl.exe that
includes pffft's sources (add_subdirectory, FetchContent) builds it with
cl.exe too, which CMake refuses. When
both still built it, pffft built with clang-cl was faster than with
cl.exe on the three CPUs measured (EPYC 7763, Xeon Platinum 8573C, Cobalt
100): on average by 23% in single precision and 5% in double, as accurate
([per length](docs/benchmarks/clangcl-vs-msvc-windows.svg)).

With [Emscripten](https://emscripten.org/) for WebAssembly (requires the [Emscripten SDK](https://emscripten.org/docs/getting_started/downloads.html)):

```sh
mkdir build
cd build
emcmake cmake ..
cmake --build .
ctest
```

With [WASI-SDK](https://github.com/WebAssembly/wasi-sdk), or any other clang
toolchain targeting `wasm32`/`wasm64`:

```sh
cmake -S . -B build \
  -DCMAKE_TOOLCHAIN_FILE=$WASI_SDK_PATH/share/cmake/wasi-sdk.cmake \
  -DWASI_SDK_PREFIX=$WASI_SDK_PATH \
  -DPFFFT_BUILD_TESTS=OFF -DPFFFT_BUILD_BENCHMARKS=OFF -DPFFFT_BUILD_EXAMPLES=OFF
cmake --build build
```

The tests, benchmarks, and examples don't build out of the box under WASI.
They call `clock()`, which needs `-D_WASI_EMULATED_PROCESS_CLOCKS` in the C
flags and `-lwasi-emulated-process-clocks` in the linker flags. The C++
tests also use exceptions, which WASI-SDK doesn't support by default. With the
clock flags and `-DCMAKE_CROSSCOMPILING_EMULATOR=wasmtime`, the C tests build
and pass under [wasmtime](https://wasmtime.dev/).

WASM SIMD is enabled automatically for any WebAssembly target: Emscripten,
WASI-SDK, or plain clang with `CMAKE_SYSTEM_PROCESSOR` set to `wasm32` or
`wasm64`. See
[Performance and architecture notes](#performance-and-architecture-notes) for
the Relaxed SIMD option and the non-CMake build flags.

## Using pffft in your CMake project

pffft can be included as a dependency in your CMake project via `FetchContent` or `add_subdirectory()`. When used this way, tests, benchmarks, examples, and the standalone `uninstall` helper target are off by default, so pffft won't pollute your build or ctest runner with unnecessary targets or cause target-name collisions.

pffft needs CMake 3.10 or later, and 3.20 or later with a generator for
several configurations (Visual Studio, Ninja Multi-Config).

### FetchContent (CMake 3.14+)

```cmake
include(FetchContent)

FetchContent_Declare(pffft
    GIT_REPOSITORY https://github.com/marton78/pffft.git
    GIT_TAG master
)
FetchContent_MakeAvailable(pffft)

target_link_libraries(my_app PRIVATE PFFFT::PFFFT)
```

### add_subdirectory

If you have pffft checked out as a subdirectory or git submodule:

```cmake
add_subdirectory(pffft)

target_link_libraries(my_app PRIVATE PFFFT::PFFFT)
```

Set pffft's options (see [above](#cmake)) before `add_subdirectory()` or
`FetchContent_MakeAvailable()`:

```cmake
set(PFFFT_USE_TYPE_DOUBLE OFF)
```

pffft takes such ordinary variables with CMake 3.13 or later. They win over a
value in the cache or on the command line. With an older CMake, use
`set(... CACHE BOOL "" FORCE)`.

Choose the target architecture (`CMAKE_OSX_ARCHITECTURES`, compiler flags)
before `add_subdirectory()`: pffft chooses its SIMD variants when it is
configured. If your project sets the property `OSX_ARCHITECTURES` of `PFFFT`
afterwards, an architecture that pffft did not know gets no variants, and a
change from x86-64 to arm64 fails to build.

Other settings of the target `PFFFT` can follow later. Compile options,
definitions and include directories reach the kernels. With CMake 3.19 or
later, so do properties such as `INTERPROCEDURAL_OPTIMIZATION` and
`MSVC_RUNTIME_LIBRARY` (CMake ignores the latter if your project requires a
version older than 3.15).

### Available targets

| Target | Description |
|---|---|
| `PFFFT::PFFFT` (or `PFFFT`) | FFT library (float and/or double, depending on options) |
| `PFFASTCONV` | Fast convolution library |
| `PFDSP` | DSP utilities (mixer, carrier generation, CIC filter) |

### Build control options

When pffft is the top-level project, these default to `ON`. When included as a subdirectory, they default to `OFF`:

* `PFFFT_BUILD_TESTS` — Build test executables and register CTest tests. These
  include `test_simd_float`/`test_simd_double`, which run the SIMD backend's
  self-test (`test_pffft_float --test-simd`); they pass trivially when SIMD is
  compiled out
* `PFFFT_BUILD_BENCHMARKS` — Build benchmark executables
* `PFFFT_BUILD_EXAMPLES` — Build example programs


## Performance and architecture notes

Compiler- and architecture-specific tips for getting the best performance out
of pffft.

### x86-64: runtime SIMD dispatch

A build for x86-64 that chooses no target (`TARGET_C_ARCH` and
`TARGET_C_EXTRA` `none`, the default) compiles pffft once per SIMD variant: by
default for the compiler's baseline (SSE for float, SSE2 for double), for
x86-64-v3, the level of
Intel Haswell (2013) and AMD Excavator (2015) and later, with FMA and AVX2
(`-march=x86-64-v3`, with clang-cl `/arch:AVX2`), and for double
also for x86-64-v4, AVX-512 (`-march=x86-64-v4`, `/arch:AVX512`), on CPUs
that have AVX512-VBMI2 too: Intel's from Ice Lake (2019) on and AMD's from
Zen 4 (2022) on, not Skylake-SP, Cascade Lake and Cooper Lake, whose clock drops under
512-bit load. `pffft_new_setup()`
picks the best variant the CPU runs: float runs the same SSE code with VEX
encoding and fused multiply-adds, and some of its passes at 256 bits
(`SSE1/x86_64_v3`), double AVX with fused multiply-adds (`AVX/x86_64_v3`),
and on CPUs with x86-64-v4 its complex transforms with
[eight lanes](#thresholds-chosen-for-the-cpu-prefetching-splitting-radix-6-whole-line-stores-level-sweeps-256-bit-rows)
of 512 bits and the rest with AVX-512's 32 registers (`AVX/x86_64_v4`).
Against `AVX/x86_64_v3`, measured on five such CPUs with gcc, clang, MSVC
and clang-cl, complex transforms with eight lanes got 10% (EPYC 9V74,
clang-cl) to 28% (EPYC 9V45, clang) faster on average, the rest of double
precision 0.1% to 2.7%; the Xeons lose 2 to 10% at some complex lengths
from 8192 to 65536, as with eight lanes in builds for AVX-512.
Packages built once for many machines, by distributions, conda-forge, pip
wheels and the like, so get FMA, the 256-bit passes of single precision and
256-bit or 512-bit double precision where the CPU has them. `cmake` prints the variants of each
library, or why it does not dispatch:

```
-- Runtime SIMD dispatch for PFFFT: float: SSE1 + x86_64_v3, double: SSE2 + x86_64_v3 + x86_64_v4 (x86_64_v3: -march=x86-64-v3; x86_64_v4: -march=x86-64-v4)
-- Runtime SIMD dispatch for PFDSP: x86-64 + x86-64-v3 (mixer, carrier; x86-64-v3: -march=x86-64-v3)
```

The CPU must have the whole x86-64-v3 set (AVX, AVX2, FMA, F16C, BMI1, BMI2,
LZCNT, MOVBE and x86-64-v2 below them), and the operating system must save
the AVX registers (for x86-64-v4 also AVX-512 F, DQ, CD, BW, VL and VBMI2,
and the AVX-512 registers); pffft checks once per process.

- **Which builds dispatch:** x86-64 builds with SIMD and without
  `TARGET_C_ARCH`, whose compiler flags (`CMAKE_CXX_FLAGS` included, as
  distributions pass them) leave a variant of the table to dispatch to: a
  variant whose features the flags enable already is left out. A compiler
  whose default target is x86-64-v3, or flags such as `-march=x86-64-v3`,
  leave x86-64-v4 for double (`float: SSE1, double: AVX + x86_64_v4`), and
  so does Clang's `-march=native` on a CPU without AVX-512; flags such as
  `-march=x86-64-v4`, or `-march=native` on a CPU with AVX-512, give one
  variant, which then has it all. GCC's `-march=native` turns off what the
  CPU lacks (`-mno-avx512f`), which no variant's flags turn on again: on a
  CPU without AVX-512 it gives one variant too.
  `TARGET_C_ARCH`, `-DPFFFT_SIMD_VARIANTS_FILE=` (empty), 32-bit x86, other
  architectures (but 32-bit ARM, below) and universal macOS builds build one
  variant as before.
- **Choosing the variants:** each architecture has a table of them, in
  order of preference, one line each: its id, its precisions, the CPU
  features it needs and its compiler flags. x86-64's,
  `src/variants/x86_64.cmake`, has `x86_64_v3`, and `x86_64_v4` (AVX-512)
  for double only: single precision with AVX-512 was no faster where we
  measured it. A build with other variants copies the table, edits it and
  names the copy, here with `x86_64_v4` for single precision too:

  ```
  pffft_variant(x86_64_v3  f32,f64  PF_X86_V3                     "-march=x86-64-v3" "/arch:AVX2")
  pffft_variant(x86_64_v4  f32,f64  PF_X86_V4|PF_X86_AVX512VBMI2  "-march=x86-64-v4" "/arch:AVX512" "/arch:AVX512 -mno-prfchw")
  ```
  ```
  cmake -DPFFFT_SIMD_VARIANTS_FILE=/path/to/variants.cmake ...
  ```

  The precisions are `f32`, `f64` or both: a variant of one precision
  leaves the other with fewer variants, numbered on their own. The flags
  are those of GCC and Clang, then of clang-cl; a compiler without flags
  leaves the variant out (a table of older versions, with a column for
  MSVC and one for clang-cl, still works: clang-cl takes its own column,
  or MSVC's where its own is empty, as before). The
  CPU features are the `PF_X86_*` bits of
  `src/cpu_features/x86.h` joined with `|`, psABI levels and single features
  alike (`PF_X86_V3|PF_X86_AVX512F`); the CPU must have all of them. They
  must name every feature the variant's flags enable, those they imply
  included (`-mavx -mfma` enables SSE3 to SSE4.2 and POPCNT too): the
  compiler warns where they do not. The flags must enable every feature
  named but AVX512-VBMI2 (`PF_X86_RUNTIME_ONLY`), which tells CPU
  generations apart. A variant with a new id needs a source
  per precision, `src/variants/<id>_f32.cpp` or `<id>_f64.cpp`, one line each
  (`#include "../pffft.cpp"`, `#include "../pffft_double.cpp"`).

  The baseline is variant 1, the others of its precision follow in the order of the table:
  the last one the CPU runs is the default, and its number is k below. `cmake`
  leaves out a variant whose features the compiler's own flags have already,
  and one the compiler does not compile with its flags. A variant whose flags
  enable more than the features it names, or a feature that pffft does not
  detect (such as the AVX-512 extensions of `-march=znver4`), never runs
  unless the baseline's flags enable it too; compiling it warns (also where
  the baseline's flags, such as `-mgfni`, bring the extra feature). Each variant runs the kernels of
  the backend its flags select (SSE for float; SSE2 or AVX for double): a
  higher level changes the code the compiler makes of them, not the vector
  width. Besides, a variant runs complex transforms with eight lanes where its
  flags enable AVX2 and FMA (float) or AVX-512F and FMA (double). A variant's
  name is its backend's, then its id (`AVX/x86_64_v3`); the baseline's is the
  backend's (`SSE2`).
- **Which variant runs:** `pffft_default_variant()` names the one
  `pffft_new_setup()` takes on this CPU, and `pffft_simd_arch()` its SIMD
  backend (`SSE1`, `SSE2`, `AVX`: the values it has always had);
  `pffft_variant_in_use(setup)` names the one a setup runs, and
  `pffft_variant_name(k)` the k-th built in (1 the baseline; NULL past the
  last). The same for `pffftd_`, and in the C++ wrapper.
- **Forcing a variant:** set `variant` in the tuning to k (0: the best this CPU
  runs, what `pffft_default_tuning()` gives, so that a tuning saved on one
  machine works on any other) and call `pffft_new_setup_tuned()`, which returns NULL if the CPU
  cannot run k or the build lacks it. `bench_fft --tune variant=K` runs a
  variant, and the tests run once per variant.
- **Results** can differ in the last bit between CPUs that run different
  variants, as fused multiply-adds round once where a multiply and an add
  round twice. Each variant is checked against an exact FFT, and within each
  the usual equivalences hold bit for bit (in place or not, ordered or
  reordered; split or not where both run the same number of lanes).
- **Alignment:** the contract stays as the headers say: 16 bytes for float,
  32 bytes for double on x86. Buffers of doubles aligned to 16 bytes, which
  the SSE2 baseline has always taken (and `malloc` gives), work with the AVX
  variant too: it loads and stores with unaligned instructions, which cost
  nothing on aligned data.
- **Building by hand** (without CMake): the kernels (all sources but
  `pffft_common.c` and `pffft_dispatch.c`, which are C) are C++17, compiled
  with `-fno-exceptions -fno-rtti`, with GCC `-ffp-contract=on` (but for
  RISC-V, where CMake asks for `-ffp-contract=fast`), with Clang
  `-fno-finite-loops`: GCC's default for C++, `-ffp-contract=fast`, may give
  the transform other bits in place than out of place (`docs/accuracy.md`,
  "Contraction"), and C++ lets Clang assume that loops end. `pffft_common.c` holds functions of both precisions; a build of one precision defines `PFFFT_COMMON_NO_DOUBLE`
  (or `PFFFT_COMMON_NO_FLOAT`) for it. A build by hand that dispatches
  follows the table: it defines for all its sources `PFFFT_DISPATCH`,
  `PFFFT_F32_VARIANT_1`, `_2`, ... and `PFFFT_F64_VARIANT_1`, `_2`, ... the
  ids of each precision's variants in order, and `PFFFT_REQUIRES_<id>` the
  CPU features of each; it adds `src/pffft_dispatch.c`, and each variant's
  sources compiled with its flags and `PFFFT_VARIANT_ID=<id>`. With GCC or
  Clang and x86_64_v3:

  ```
  CF="-O2 -Isrc -Iinclude/pffft -Iinclude -DPFFFT_DISPATCH -DPFFFT_F32_VARIANT_1=x86_64_v3 -DPFFFT_F64_VARIANT_1=x86_64_v3 -DPFFFT_REQUIRES_x86_64_v3=PF_X86_V3"
  CXXF="$CF -std=c++17 -fno-exceptions -fno-rtti -fno-finite-loops"  # Clang; GCC: -ffp-contract=on
  cc $CF -std=c99 -c src/pffft_common.c src/pffft_dispatch.c
  c++ $CXXF -c src/pffft.cpp src/pffft_double.cpp
  c++ $CXXF -march=x86-64-v3 -DPFFFT_VARIANT_ID=x86_64_v3 -c src/variants/x86_64_v3_f32.cpp src/variants/x86_64_v3_f64.cpp
  ar rcs libpffft.a *.o
  ```

  Eight lanes need no definition: a source compiled for x86-64 with AVX2 and
  FMA (float) or AVX-512F and FMA (double) runs complex transforms with them,
  also in a build that does not dispatch (`c++ -O3 -march=native ... -c
  src/pffft.cpp`, with the C++ flags above). GCC's `-mavx512f` does not enable
  FMA: add `-mfma`. The headers say what the order of the unordered output
  means for a program. Earlier versions, built by hand without
  `PFFFT_EIGHT_TWIN`, ran four lanes. To get exactly their results, set
  `eight_lanes_max_complex` to 0 in the tuning (`pffft_new_setup_tuned()`).
  `PFFFT_DISABLE_WIDE` gives the same results, but slower in single precision:
  it leaves out the 256-bit kernels too, not only the eight lanes.

  With clang-cl: `/std:c++17 /GR- /EHs-c- /TP` for the kernels (not
  `-fno-finite-loops`), `/D_USE_MATH_DEFINES` too, and `/arch:AVX2` for the sources of
  x86_64_v3 (and `/arch:AVX512 -mno-prfchw` for those of x86_64_v4). Where the
  compiler's own flags enable every variant's features already
  (`-march=native` on a CPU with AVX-512), CMake does not dispatch;
  `pffft_dispatch.c` warns a build by hand, which still works but gains
  nothing.
  PFDSP by hand needs `src/pfdsp_dispatch*.cpp` too, for `pfdsp.h`; one
  that dispatches defines `PFDSP_DISPATCH`, `PFDSP_VARIANT_X86V3` and
  `PFDSP_REQUIRES_X86V3` (the requirements of x86_64_v3) for all its
  sources, and adds `src/pfdsp_variant_x86v3_mixer.cpp` and
  `src/pfdsp_variant_x86v3_carrier.cpp` compiled with the flags of
  x86_64_v3.
- **PFDSP:** the mixers (`pf_mixer.h`) and the carrier generators
  (`pf_carrier.h`) dispatch too, by the same rules applied to the C++
  settings (`TARGET_CXX_ARCH`, `TARGET_CXX_EXTRA`, `CMAKE_CXX_FLAGS`), between
  the variants `x86-64` and `x86-64-v3` (the table's line x86_64_v3, with its
  flags and requirements; pfdsp has no other variant and leaves the table's
  other lines out), chosen once per process at the first call.
  `pfdsp_default_variant()` (`pfdsp.h`) names the variant this CPU runs, and
  `pfdsp_variant_name(k)` the k-th built in (1 the baseline; NULL past
  the last); a build without dispatch has one, named for its target
  (`x86-64`, `x86-64-v3`, `x86`, `NEON`, `AltiVec`, `RVV`, `WASM-SIMD`,
  `Helium` or `scalar`); on 32-bit ARM the
  variants are `scalar` and `NEON` (below). A variant cannot be
  forced. The carrier generators give the same bits in every variant. The
  mixers' results can differ between CPUs beyond the last bit, as x86-64-v3
  fuses multiplies and adds; in most of them the difference grows with the
  block length, as each sample's phase builds on the last. The CIC decimators
  (`pf_cic.h`) do not dispatch: x86-64-v3 gave them no consistent gain.

### 32-bit ARM: runtime SIMD dispatch

The compilers of hard-float distributions target no NEON: Debian's and
Ubuntu's armhf ARMv7-A with VFPv3-D16, Raspberry Pi OS's ARMv6, on which
pffft runs float in its scalar code (`4xScalar`). A 32-bit ARM build for
Linux, Android or FreeBSD that chooses no target compiles float three
times, for that baseline, with `-march=armv7-a -mfpu=neon`
(`NEON/armv7_neon`) and with `-mfpu=neon-vfpv4` (`NEON/armv7_neon_vfpv4`:
fused multiply-adds, for the CPUs with VFPv4: Cortex-A7, A15, A17, and
ARMv8 CPUs running 32-bit code), and `pffft_new_setup()` runs the best the
kernel reports (`AT_HWCAP`, once per process). Double has no 32-bit NEON
backend: it keeps the scalar code, its only variant. pfdsp's mixers and
carrier generators dispatch likewise, between `scalar` and `NEON`. `cmake`
says so:

```
-- Runtime SIMD dispatch for PFFFT: float: 4xScalar + armv7_neon + armv7_neon_vfpv4, double: 4xScalar (armv7_neon: -march=armv7-a -mfpu=neon; armv7_neon_vfpv4: -march=armv7-a -mfpu=neon-vfpv4)
-- Runtime SIMD dispatch for PFDSP: scalar + NEON (mixer, carrier; NEON: -march=armv7-a -mfpu=neon)
```

- **The table** is `src/variants/armv7.cmake`, the CPU features the
  `PF_ARM_*` bits of `src/cpu_features/arm32.h` (`PF_ARM_V7`, `PF_ARM_NEON`,
  `PF_ARM_VFPV4`); everything else is as on x86-64 (above).
- **Which builds dispatch:** those whose compiler targets no NEON with
  VFPv4. Where it targets NEON without VFPv4 (`-mfpu=neon` in
  `CMAKE_CXX_FLAGS`; Android's armeabi-v7a), float dispatches between NEON and
  NEON with VFPv4, and pfdsp does not; where it targets both (ARMv8 flags,
  `-mfpu=neon-vfpv4`) or with a `TARGET_C_ARCH`, the build has one variant
  as before. Soft-float
  compilers (armel) do not take the NEON flags and do not dispatch, nor
  bare-metal builds (Cortex-M and Cortex-R: no kernel to report the CPU's
  features) and builds with `PFFFT_USE_SCALAR_VECT=OFF` (plain scalar code
  lays out the spectrum differently).
- **Alignment:** float buffers must be aligned to 8 bytes, and to 16 bytes on
  Android, as `pffft.h` says: with less, the NEON variants stop with a bus
  error, where the scalar code worked. Debug builds assert the alignment (the
  scalar variant asserts 16 bytes).
- **Speed** (float, against the same compiler's default build, mean per
  length class over the lengths of `docs/benchmarks.md`): on a Raspberry Pi 2
  (Cortex-A7, Raspberry Pi OS) +5 to +15% with GCC 14 for real transforms
  and −1 to +14% for complex ones, +12 to +33% with Clang 19; on a phone's
  Cortex-A78 and Cortex-A55 running 32-bit code (Debian-like ARMv7-A
  VFPv3-D16 baseline, GCC 13 and Clang 18) +43 to +122%. NEON with VFPv4
  is 3 to 6% faster than NEON on the Cortex-A55, about as fast on the
  others. pfdsp's carrier generators gain up to several times, its mixers
  are about even or gain (the recursive oscillators up to 75% with Clang).
- **Results:** NEON gives the scalar code's bits; NEON with VFPv4's fused
  multiply-adds about 4.5% smaller errors (both checked against an exact
  FFT). NEON on ARMv7 also flushes subnormal numbers to zero.
- **Compiler:** the NEON copy is compiled by the same compiler; clang's NEON
  code is better than gcc's ([ARMv7: prefer clang](#armv7-32-bit-arm-prefer-clang-over-gcc)).

### 64-bit RISC-V: runtime SIMD dispatch

Distributions built for RV64GC (Debian, Fedora, Ubuntu before 25.10) compile
for CPUs without the vector extension, on which pffft runs its scalar code
(`4xScalar`). A 64-bit RISC-V build for Linux or Android that chooses no
target compiles both precisions twice, for that baseline and with
`-march=rv64gcv` (`RVV/rv64_v`), and `pffft_new_setup()` runs RVV where the
kernel reports the vector extension 1.0 and lets the process use it
(`riscv_hwprobe` and `AT_HWCAP`, Linux 6.4 and later, once per process). `cmake` says so:

```
-- Runtime SIMD dispatch for PFFFT: float: 4xScalar + rv64_v, double: 4xScalar + rv64_v (rv64_v: -march=rv64gcv)
```

- **The table** is `src/variants/rv64.cmake`, the CPU features the `PF_RV_*`
  bits of `src/cpu_features/rv64.h` (`PF_RV_GC`, which are M, A, F, D and C,
  and `PF_RV_V`); everything else is as on x86-64 (above).
- **Which builds dispatch:** those whose compiler targets no V. Toolchains
  for the RVA23 profile (Ubuntu 25.10 and later) enable V already, and builds
  with a `TARGET_C_ARCH` (`auto` included) have one variant, as before. GCC
  before 14 and Clang before 16 compile the RVV backend to scalar code (see
  below): with them the build does not dispatch. Nor do builds for other
  systems (no `riscv_hwprobe`) and builds with `PFFFT_USE_SCALAR_VECT=OFF`.
  pfdsp does not dispatch: its `_sse_` mixers use RVV where the compiler's
  flags enable V.
- **The vector length:** `-march=rv64gcv` assumes no more than V's minimum
  VLEN of 128 bits, so the variant runs on every CPU with V (tested under
  QEMU with VLEN 128, 256 and 1024). A table line with a `zvlNNNb` would not
  run where VLEN is smaller: pffft does not detect VLEN, and leaves such a
  variant out at run time.
- **Detection:** V needs both `riscv_hwprobe`'s V and `AT_HWCAP`'s.
  `riscv_hwprobe` reports V only for version 1.0, while boards with T-Head
  cores set `AT_HWCAP`'s V bit for their incompatible vector extension
  0.7.1. `AT_HWCAP` reports V only where this process may use it, while
  `riscv_hwprobe` does not say: the kernel can turn V off per process
  (`prctl(PR_RISCV_V_SET_CONTROL)`, `sysctl abi.riscv_v_default_allow`). A
  kernel without `riscv_hwprobe` (before 6.4) runs the baseline.
- **Speed:** not measured: no RISC-V CPU with V was at hand. The variant's
  code is that of a build with `-DTARGET_C_ARCH=rv64gcv`.
- **Results:** the baseline gives the bits of a default build, RVV those of a
  build with `-march=rv64gcv` (checked under QEMU); between the two, the
  last bits differ for some sizes, as between other backends.

### PowerPC: runtime SIMD dispatch

The compilers for 32-bit PowerPC and Debian's for big-endian 64-bit
PowerPC (POWER4) target no AltiVec, on which pffft runs float in its scalar
code (`4xScalar`). A big-endian PowerPC build for Linux or FreeBSD that
chooses no target compiles float twice, for that baseline and with
`-maltivec` added to its flags (`ALTIVEC/ppc_altivec`), and
`pffft_new_setup()` runs AltiVec where the kernel reports it (`AT_HWCAP`,
once per process): on the PowerPC 7400 and later G4s, the 970 (G5), and
POWER6 and later. Double has no AltiVec backend: it keeps the scalar code,
its only variant. `cmake` says so:

```
-- Runtime SIMD dispatch for PFFFT: float: 4xScalar + ppc_altivec, double: 4xScalar (ppc_altivec: -maltivec)
```

- **The table** is `src/variants/ppc.cmake`, the CPU feature the
  `PF_PPC_ALTIVEC` bit of `src/cpu_features/ppc.h`; everything else is as on
  x86-64 (above).
- **Which builds dispatch:** those whose compiler targets no AltiVec.
  Little-endian `ppc64le` has AltiVec always, and compilers whose default CPU
  has it (Ubuntu's cross compiler for ppc64, which targets POWER7) build the
  AltiVec backend as before; so does Clang for 64-bit big-endian PowerPC,
  which enables AltiVec whatever `-mcpu` says. Nor do builds with a
  `TARGET_C_ARCH`, builds for other systems and builds with
  `PFFFT_USE_SCALAR_VECT=OFF`. pfdsp does not dispatch: its `_sse_` mixers
  use AltiVec where the compiler's flags enable it.
- **Alignment:** without VSX, AltiVec loads and stores whole 16-byte blocks:
  it ignores the low four bits of an address. Buffers must be aligned to 16
  bytes, as `pffft.h` says (`pffft_aligned_malloc()` and glibc's `malloc()`
  give that). With less, the AltiVec variant gives wrong
  results without any error, where the scalar code worked; debug builds
  assert the alignment.
- **Speed:** not measured: no PowerPC was at hand. The variant's code is
  that of a build with `-maltivec` in its flags.
- **Results:** the baseline gives the bits of a default build, AltiVec those
  of a build with `-maltivec` (checked under QEMU, 32- and 64-bit); between
  the two, the last bits differ and the round-trip errors are of the same
  size, as between other backends.

### x86: enable FMA

A build that dispatches at run time (above) gets FMA on every CPU that has
it. In a build with one variant, the fused multiply-add paths are
**opt-in**, and the default does not get them. The complex multiply at the
heart of `pffft_zconvolve*()` and of every radix pass uses pffft's
multiply-add macros `VMADD`/`VNMADD`. They compile to a real FMA instruction
only when the compiler guarantees FMA3:

| compiler | how to enable |
| --- | --- |
| gcc / clang | `-DTARGET_C_ARCH=haswell` or `x86-64-v3` (or a later `-march` value), likewise `TARGET_CXX_ARCH` |
| clang-cl | `-DTARGET_C_ARCH=AVX2`, likewise `TARGET_CXX_ARCH` |

Without it, each fused operation costs a separate multiply plus add. Measured
on the `pffft_zconvolve_accumulate()` inner loop, identical for gcc 12 and
clang 14, x86-64 and i686, float (SSE) and double (AVX): **20 floating point
operations per iteration instead of 12**.

```
cmake -DTARGET_C_ARCH=haswell -DTARGET_CXX_ARCH=haswell ..
```

This is not the default on purpose: FMA3 requires an Intel Haswell (2013) or
AMD Piledriver CPU, so enabling it unconditionally would break older hardware;
on x86-64 the default build dispatches instead. `cmake` prints a reminder when
a build without dispatch has no FMA.

Note that FMA changes results by up to one ULP, since it rounds once where the
separate multiply and add round twice.

### Thresholds chosen for the CPU: prefetching, splitting, radix 6, whole-line stores, level sweeps, 256-bit rows

Some of pffft's choices pay on one CPU and cost on another: whether the
passes prefetch what they write, from which size long transforms are split
into blocks that fit the cache, up to which size real transforms end
with a radix-6 pass, from which size the passes store whole cache lines,
up to how many blocks a split transform moves its data between the
levels of the split in one sweep, and in which sizes single precision on
x86-64 runs its radix-4 passes two rows per 256-bit register.
`pffft_new_setup()` takes them for the CPU it runs on, from a table of kinds
of CPU,
[src/pffft_tuning.h](src/pffft_tuning.h): on x86 by vendor,
family and model (`cpuid`), on Arm by the implementer and part number of the
fastest core (Linux and Android: `/proc/cpuinfo`, Windows: the registry), on
Apple's chips by their vendor. A table row gives each threshold in bytes, or
as a fraction of a cache size (the level sweeps' in blocks). So one portable
build does the right thing on Intel and AMD CPUs alike, and on an Arm phone
and an Arm server alike.

A program can read them, change them and make a setup with its own:

```c
pffft_tuning_t t;
pffft_default_tuning(&t, sizeof t); /* what this CPU gets */
t.split_max_real = 8 << 20;         /* bytes per array; (size_t)-1: never */
PFFFT_Setup *s = pffft_new_setup_tuned(N, PFFFT_REAL, &t);
```

`pffft_cpu_describe()` tells which row matched and why, e.g. `x86
AuthenticAMD family 0x19 model 0x1, L1d 32 KiB, L2 512 KiB, L3 32 MiB: AMD
Zen`. The thresholds choose between ways that give the same results bit for
bit, except `radix6_max` and `eight_lanes_max_complex`, which change the
results in the last bits: pass fixed values if a program needs the same bits
on every CPU. The C++ wrapper has
`Fft::defaultTuning()` and takes a `pffft::Tuning` in its constructor and in
`prepareLength()`.

**A CPU the table does not know** gets the row of its architecture (on Arm,
that of Android or of the servers). To measure the best thresholds of a CPU
and get the row to add, run

```
python3 benchmarks/tune.py
```

which sweeps every threshold in one build (some minutes); please send the row
with the output of two runs in a pull request.

**Prefetching (x86).** Out of L1, the passes of the FFT are bound by their
stores. pffft therefore prefetches the output of each pass over an array of
at least `prefetch_min_real` or `prefetch_min_complex` bytes (half the L1
data cache on Intel CPUs, 24 KiB on its Xeons), 128 bytes ahead (all passes
but the radix-5 one of complex transforms and the first pass of a forward
real transform, which writes a single stream); the first pass of a backward
real transform, which writes a buffer the transform has not touched yet, from
half of it. On Intel CPUs (Xeon 6975P-C, Xeon Platinum 8573C, Core i7-8700B),
real transforms out of L1 ran up to 43% faster and complex ones up to 23%;
[docs/benchmarks.md](docs/benchmarks.md) has the details. AMD Zen CPUs did
not gain from it (with gcc up to 6% slower, with MSVC up to 14% at single
lengths), so they do not prefetch. Complex transforms on Intel's Ice Lake
Xeons prefetch only from 1 MiB on: below that they ran up to 6% faster
without.

The prefetching code is left out of the build where the compiler targets
Zen (`-DTARGET_C_ARCH=znver3` and the like, or `native` on a Zen CPU with a
compiler that knows it), and with

```
cmake -DPFFFT_DISABLE_PREFETCH=ON ..
```

(`-DPFFFT_DISABLE_PREFETCH` without CMake), for
a build that runs only on CPUs that do not prefetch. One prefetch stays in the
builds for Zen: the radix-8 [re | im] pass of single precision at 256 bits
prefetches its output lines for writing where they alias in an 8-way L1 data
cache (see [256-bit [re | im] kernels](#thresholds-chosen-for-the-cpu-prefetching-splitting-radix-6-whole-line-stores-level-sweeps-256-bit-rows));
`PFFFT_DISABLE_PREFETCH` leaves that out too. It is not faster by
itself: the code moves around the code that is left, so single lengths
change either way (on an AMD EPYC 7763 with MSVC from -9.5% to +14% at
n = 64 and 96, elsewhere within a few percent).

**Long transforms: splitting.** pffft runs the passes of an FFT one after the
other, each over the whole array. That is fast while the data fits in the
cache, but for long transforms every pass has to go through main memory. So
for arrays larger than `split_max_real` or `split_max_complex` bytes, the
transform is split into 3, 4 or 5 independent shorter transforms,
recursively until they fit in the cache, which are then processed one after
the other. This divide and conquer approach makes transforms of 2^20 points
and more up to 27% faster on ARM (the most on an Android phone and on Apple's
chips, hardly at all on Arm's Neoverse servers), and 20-39% faster on Intel
CPUs. The best size differs a lot, and not with the cache sizes alone: about
1 MiB on Intel, 8 MiB on Apple's chips and on AMD Zen (10 MiB for real
transforms), 256 KiB on a phone's Cortex cores; Arm's Neoverse servers split
only complex transforms, from 8 MiB. Splitting needs SIMD.

**Split transforms: one sweep over all the levels.** A transform split over
several levels moves its data into the blocks of each level and back: a real
one deinterleaves its input into the blocks before their FFTs (forward) and
interleaves the blocks' output after them (backward), a complex one
interleaves the output of each level's blocks. pffft does that for all the
levels in one sweep over the array instead of one per level: for real
transforms whose leaf blocks (the blocks that are not split further) start
with a radix-8 or radix-4 pass, in the same sweep as that pass, for complex
ones in the same sweep as the transform's last step. That sweep reads or
writes a stream per leaf block, more than some cores keep up with, so from
`split_level_sweeps_min_real` or `split_level_sweeps_min_complex` leaf blocks
on (these two count blocks, not bytes) the transform sweeps level by level.
Against a sweep per level, at the default split thresholds, real transforms
from 1 MiB on ran 10 to 18% faster on Intel's machines and 3 to 10% on an
Apple M2, complex ones up to 21% on Intel. Complex transforms sweep level by
level from 25 leaf blocks (two levels of 5) on AMD Zen and Apple's cores,
where one sweep lost up to 8.8% (EPYC 7763), and always on the Neoverse N2
built with gcc or clang (one sweep: 0.5% faster at best, up to 5.6% slower);
on a phone's Cortex cores, real transforms from 25 leaf blocks and complex
ones always (a MediaTek MT6878's Cortex-A78 lost up to 4.4% with one sweep
over 25 blocks, 3 to 7% over 64 and more, and up to 25% in complex
transforms).

**Whole-line stores.** Most passes write several output streams, each a vector
or two at a time between stores to the others, so a 64-byte cache line of a
stream fills over several steps. Many cores read a line from memory before
they write part of it (write-allocate), which reads the output once more. From
`whole_lines_min_real` or `whole_lines_min_complex` bytes on, the radix-4 passes, the
deinterleave of split real transforms and the reorder of ordered forward
transforms store each stream a whole line at a time, so that a core can skip
that read; the results are the same bits. With SSE and NEON's 16-byte vectors
that takes two elements per step; f64 with AVX or NEON's two-register vectors
already writes whole lines in most of these places. Against never, real
transforms from 32 KiB on ran up to 15% faster on Intel's Xeons (f64; f32 up
to 7%); on a phone's Cortex-A78 cores (MediaTek MT6878), real and f32 complex
ones from 128 KiB 7 to 13% on average; on a Neoverse N2, real and complex ones from 16
and 32 KiB up to 18% (built with clang-cl, from 64 KiB and 1 MiB:
the Cobalt 100, the same core under Windows, lost up to 7% at the smaller
sizes); on Apple's cores, real ones from 128 KiB up to 5% (f64; f32 up to
3%). On x86, complex transforms take
them on Intel's Ice Lake Xeons only (with gcc up to 21% faster from 32 KiB).
AMD Zen CPUs,
Intel's other cores and the other Neoverse cores never take them: an EPYC 7763
(Zen 3) lost 5 to 8% with them, a Core i7-8700B 4% in single-precision real
transforms, a Neoverse V3 up to 18%. Builds for 32-bit ARM and 32-bit x86
have half the vector registers or fewer, and the loops that store two elements
per step spill to the stack: running 32-bit code, the phone's Cortex-A55 and
A78 and a Raspberry Pi 2's Cortex-A7 lost up to 32% in real transforms with
them. So 32-bit ARM builds never take them for real transforms, and take them
for complex ones from 1 MiB with gcc (up to 10% faster) and never with clang
(clang lost up to 27%); 32-bit x86 builds never take them.

**256-bit row kernels.** On x86-64, single precision built for AVX2 and FMA
runs its radix-4 passes with twiddles on two rows per 256-bit register, with
the same results, in arrays from `wide_rows_min_real` or
`wide_rows_min_complex` up to `wide_rows_max_real` or `wide_rows_max_complex`
bytes, unless whole-line stores apply there too (they take precedence); in
the others, on 128-bit vectors. They keep twice the streams of the
128-bit loops going, which beyond the L1 data cache fills the store buffer:
without a limit, complex transforms from 6144 to 65536 points lost up to 18%
against 32 KiB on a Xeon 6975P-C, a Xeon Platinum 8573C and a Core i7-8700B
with gcc, clang and clang-cl, so they take them up to 32 KiB. Built with gcc, real
transforms never take them: gcc's code for them lost on Intel and AMD alike
(up to 12% on an EPYC 7763). AMD Zen 3 and Intel's Ice Lake server cores
take them for real transforms only from 4 KiB (1024 points): on an EPYC
7763 they lost up to 6.8% (clang-cl) and 5.6% (clang) below that and won up
to 8.7 (clang-cl) to 9.8% (clang) from it, on a Xeon Platinum 8370C 6.1%
below and up to 14% from it (MSVC and clang-cl); on the EPYCs 9V74 (Zen 4) and 9V45
(Zen 5), clang and clang-cl gained up to 7% at real 256 to 768.
CPUs that execute 256-bit operations as two 128-bit halves (AMD Zen 1 and
Zen+, Hygon, Intel's E-core-only Xeons and Alder Lake-N) do not take them at
all: none of them was measured, and llvm-mca's Zen 1 model puts the row
loops at more cycles than the 128-bit ones.

**256-bit [re | im] kernels.** In the same builds, the last pass of a complex
transform (radix 4, 6 or 8, without twiddles) holds each element as
[re | im] in a 256-bit register, with the same results, in arrays from
`wide_ri_min_complex` bytes up to `wide_ri4_max_complex`,
`wide_ri6_max_complex` or `wide_ri8_max_complex`, by the radix of that pass.
They start at 640 bytes (complex N = 80): in arrays of 512 bytes and less,
their 256-bit loads read what the pass before wrote with 128-bit stores, and
store forwarding fails (complex N = 32 was 16% slower on a Xeon 6975P-C).
They have no upper limit.

```
cmake -DPFFFT_DISABLE_WIDE=ON ..
```

(`-DPFFFT_DISABLE_WIDE` or `/DPFFFT_DISABLE_WIDE` without CMake) builds single
precision without any 256-bit kernels, the row kernels and the [re | im] ones
of the last complex passes alike: its passes stay at 128 bits, as on other
targets. It leaves out the eight lanes of both precisions too (below).

**Eight lanes.** On x86-64, complex transforms whose length is a multiple of
64 and whose arrays have at most `eight_lanes_max_complex` bytes, and are
not split (`split_max_complex`), run with eight lanes: single precision
built for AVX2 and FMA (x86-64-v3) in 256-bit registers, double precision
built for AVX-512F and FMA in 512-bit ones (in a build that dispatches, its
`x86_64_v4` variant). The passes are pffft's usual ones on
vectors of eight; the step between the lanes and the order of the output is
an 8 x 8 transpose and a radix-8 DFT where four lanes have a 4 x 4 one and a
radix-4 one. Their unordered output (`pffft_transform()`) is in another
order than four lanes' (the headers say what that means for a program), and
their results differ in the last bits; `eight_lanes_max_complex` = 0 turns
them off. Other lengths, real transforms and split ones run four lanes.
Measured in one library with `eight_lanes_max_complex` at its default and
at 0 (so code placement plays no part), at the lengths that run eight
lanes: single precision was 24% (Core i7-8700B) to 48% (EPYC 9V74) faster
on average per machine and compiler, and faster at every length, by 6.6%
at least; double precision with AVX-512 10% (EPYC 9V74, clang-cl) to 37%
(EPYC 9V45, MSVC) faster, up to 96%. Eight lanes gain most where they need
one pass over the data fewer than four lanes. In double precision the
Xeons (6975P-C, Platinum 8573C) were 2 to 10% slower at 7 lengths from 32
KiB to 1 MiB (n = 2048 to 65536), at all but one of them where eight lanes
need as many passes as four. The unordered transform and the fast
convolution gained about as much as the ordered one.

### ARMv7 (32-bit ARM): prefer clang over gcc

On 32-bit ARM, **gcc emits very inefficient assembly**, with a lot more
operations than clang does. Counts of vector load/store instructions over the
whole float translation unit, both at `-O3 -march=armv7-a -mfpu=neon`:

| | 64-bit `vldr`/`vstr` | 128-bit `vld1`/`vst1` |
| --- | --- | --- |
| gcc 12.2 | 1600 | 344 |
| clang 14 | 181 | 797 |

GCC's bad code generation affects roughly 19 functions, including the hot ones
(`real_finalize`, `real_preprocess`, `cplx_finalize`,
`zreorder`, the radix-4 passes `passf4` and `radf4`, ...). This caveat applies to all versions
including GCC 16.1 (newest at time of writing), so this is not about old toolchains.

There is a GCC [ticket](https://gcc.gnu.org/bugzilla/show_bug.cgi?id=43725)
reporting this since 2010 and it hasn't been fixed since. No flag changes it
(fourteen combinations were tried, including `-mtune=cortex-a9/a15`, `-mcpu=...`,
`-mfpu=neon-vfpv4`, `-mvectorize-with-neon-quad`, `-m[no-]unaligned-access`, `-O2`,
and the Raspberry Pi 3/4 presets). It doesn't seem like this problem is ever going
to be fixed, see [this comment](https://gcc.gnu.org/bugzilla/show_bug.cgi?id=43725#c1)
by the ARM maintainer. So we recommend to **use Clang when targeting ARMv7**.

`cmake` prints a reminder when it sees gcc targeting ARMv7. Note that this applies
only to 32-bit ARM, on AArch64 both compilers are fine.

### 64-bit ARM: targets without unaligned memory access

Normal builds need nothing from this section: do not add `-mstrict-align` to
them. They take float buffers aligned to 4 bytes and run at full speed.

OpenBSD is the exception: Clang compiles there as with this option by default,
so float buffers must be aligned to 16 bytes.

Some targets cannot access misaligned addresses, for example boot loaders and
firmware that runs before the MMU is on. Their code has to be compiled with
`-mstrict-align` already. If pffft is part of such a build:

- Float buffers must be aligned to 16 bytes. `pffft_aligned_malloc()` gives such
  buffers. (The mixers of `pfdsp` still take buffers of any alignment.)
- With CMake, no other setting is needed.
- With GCC and without CMake, also add `-U__ARM_FEATURE_UNALIGNED`. GCC defines
  this macro in spite of `-mstrict-align`, and pffft then cannot see that the
  option is set. The results are still correct, but the transforms are two to
  four times slower.

### WebAssembly: SIMD backend and Relaxed SIMD

pffft has a dedicated WASM SIMD backend using native `wasm_simd128.h`
intrinsics for both float and double precision.

> **Performance tip:** enable [Relaxed SIMD](https://github.com/WebAssembly/relaxed-simd) for a measured **6-11% throughput gain** on FFT sizes of 1024 and up, on [runtimes that support it](https://caniuse.com/mdn-webassembly_relaxed-simd) (e.g. V8/Chrome, Node.js):
>
> ```sh
> emcmake cmake -DPFFFT_USE_WASM_RELAXED_SIMD=ON ..
> ```
>
> This uses relaxed multiply-add instructions, which the runtime may fuse into a single-rounding FMA, or fall back to a two-rounding multiply followed by add/subtract. It is **off by default** because relaxed SIMD results are not guaranteed bit-identical across engines or hardware (unlike the default WASM SIMD path); enable it only if your application tolerates ULP-level differences between runtimes.

If you build for WebAssembly without the bundled CMake config (e.g. a raw
`emcc`/`clang`/Makefile/Bazel invocation), compile with `-msimd128` to select
the WASM SIMD backend.

### RISC-V: RVV vector backend

The RVV 1.0 vector backend in `src/simd/pf_rvv_impl.h` (both precisions) is used
when the compiler enables the vector extension, V. Toolchains for the RVA23
profile (e.g. Ubuntu 26.04's) do so by default; for others, a build for Linux
that chooses no target compiles it besides the scalar code and runs it where
the CPU has V ([runtime SIMD dispatch](#64-bit-risc-v-runtime-simd-dispatch)),
or pass a `-march` with `v`, e.g. `-DTARGET_C_ARCH=rv64gcv
-DTARGET_CXX_ARCH=rv64gcv`. Such a build runs only on CPUs with V. The
backend is written with GCC vector types, which gcc 14 and later (and clang
16 and later) turn into RVV instructions; gcc 13 compiles them to scalar
code, which `cmake` reports as `RVV (scalar code)`, with a warning.

`-DTARGET_C_ARCH=auto -DTARGET_CXX_ARCH=auto` enables V if the build machine
has it, like `-march=native` does elsewhere. It adds nothing if the compiler
already enables V with the build's flags, `CMAKE_C_FLAGS` and those of the
build type. Otherwise it runs a probe built with `-march=rv64gcv`;
if the probe runs, the build gets `-march=rv64gcv`, and in a native build on
hardware with `VLEN >= 256` (e.g. Spacemit X100) also the matching
`zvlNNNb`, so the compiler can emit single 4-wide double-precision vector
ops. If the probe fails, the compiler's default is kept. As `auto` chooses
the `-march` itself, combining it with an `-march` or `-mcpu` in the
compiler flags is an error; use `none` to keep the one in the flags. An
`-march` that `auto` can't recognise, e.g. inside a complex generator
expression in a parent project's compile options, still takes precedence.

When cross-compiling, the probe runs under `CMAKE_CROSSCOMPILING_EMULATOR`;
without one, `auto` keeps the compiler's default. With QEMU, enable V
explicitly, e.g.
`-DCMAKE_CROSSCOMPILING_EMULATOR="qemu-riscv64-static;-L;/usr/riscv64-linux-gnu;-cpu;rv64,v=true,vlen=256,vext_spec=v1.0"`.
Distributions that build their riscv64 libraries for the RVA23 profile (e.g.
Ubuntu 26.04) need an RVA23 CPU model to run anything, e.g.
`-cpu;rva23u64,vlen=256`. Use `qemu-riscv64` from the `qemu-user` package
there, which no longer ships a `-static` binary.

### PowerPC: AltiVec backend

The AltiVec backend (`src/simd/pf_altivec_float.h`) is **float only**: there
is no AltiVec double-precision backend, so double precision runs the scalar
code on PowerPC. It works on big- and little-endian targets and doesn't need
VSX (with VSX, as on every `ppc64le`, it loads unaligned data with one
instruction). It is selected when the compiler defines `__ALTIVEC__`, which is
the default on little-endian `ppc64le`. On big-endian PowerPC, a build for
Linux or FreeBSD that chooses no target compiles it besides the scalar code
and runs it where the CPU has AltiVec ([runtime SIMD
dispatch](#powerpc-runtime-simd-dispatch)); or choose a CPU with AltiVec,
e.g. `-DTARGET_C_ARCH=7400` (on PowerPC it gives `-mcpu`), or pass
`-maltivec` in `CMAKE_C_FLAGS` and `CMAKE_CXX_FLAGS`, for a build that runs only on such CPUs.

To check that the backend is active, look for `float: ALTIVEC` in CMake's
"Detected SIMD backend" line (in a build that dispatches, `ppc_altivec` in
its "Runtime SIMD dispatch" line), and run `test_pffft_float --test-simd`
(also registered as the `test_simd_float` ctest test).

### Arm Cortex-M: experimental Helium backend

On Cortex-M cores pffft runs its portable scalar code by default. Armv8.1-M
cores with Helium (MVE), such as Cortex-M55 and Cortex-M85, can use the
**experimental** float backend in `src/simd/pf_helium_float.h` with
`-DPFFFT_USE_HELIUM=ON` (outside CMake: `-DPFFFT_ENABLE_HELIUM` with
`-mcpu=cortex-m55` or similar). It is tested for correctness under QEMU, but
has not been benchmarked on hardware, so it may well be slower than the scalar
code; measurements are welcome. Double precision stays scalar, as MVE has no
double-precision lanes. Float buffers must be aligned to 8 bytes with Helium,
as `pffft.h` says. Debug builds assert it (the scalar code, which double uses,
asserts 32 bytes for double and 16 for float); `pffft_aligned_malloc()` gives
more than either.

The tests can be run on QEMU's Cortex-M55 board with `arm-none-eabi-gcc`
(with newlib) and `qemu-system-arm`:

```
cmake -B build_m55 -DCMAKE_TOOLCHAIN_FILE=tests/cortex-m55/toolchain.cmake -DPFFFT_USE_HELIUM=ON
cmake --build build_m55
ctest --test-dir build_m55 -E "^bench_"
```

The `bench_*` tests are excluded because they allocate about 1 GiB.

## Benchmarks

pffft is faster than most FFT libraries: on nine machines, from phones to
servers, arm64 and x86, it beat PocketFFT, KISS FFT, FFTPACK, Green FFT and
Ooura's FFT at nearly every length. Only FFTW and Apple's vDSP are often
faster; PocketFFT is at one single-precision length on an AMD EPYC 9V45,
by 0.6%.
Thanks to performance fixes, pffft is now on average 39 to 42% faster than
Julien Pommier's original below n = 4096 on Apple's arm64 chips, and 34 to
38% faster at larger n (up to 2^22); on x86 with Intel CPUs, 55 to 56% and
52 to 69%.
[docs/benchmarks.md](docs/benchmarks.md) has the details.

`bench_fft` measures pffft against other FFT libraries (FFTPACK, FFTW,
KissFFT, PocketFFT, Green FFT, Ooura's FFT, Apple's vDSP and Intel's MKL), across transform
lengths, and against other revisions of pffft, on this computer, an attached
Android phone or an attached iPhone. [benchmarks/README.md](benchmarks/README.md)
explains how to use it and how it measures.

```
python3 benchmarks/run.py -o local.csv           # build and run the benchmark here
python3 benchmarks/compare.py master .           # the working tree against master
```

### Git submodules for Green-, Kiss-, Pocket- and Ooura's FFT
The benchmarks compare against other FFT libraries. Sources for [Green-](https://github.com/hayguen/greenffts),
[Kiss-](https://github.com/hayguen/kissfft),
[Pocket-FFT](https://github.com/hayguen/pocketfft)
and [Ooura's FFT](https://github.com/hayguen/OouraFFT)
can be downloaded directly with the sources of this repository - using git submodules:
```
git clone --recursive https://github.com/marton78/pffft.git
```

`--recursive` fetches the submodules too.
You can also retrieve them later:
```
git submodule update --init
```

### FFTW and MKL
The benchmark never uses a system [FFTW](http://www.fftw.org/), which may be
built without SIMD. `run.py --fftw` and `compare.py --fftw` build FFTW with
`benchmarks/build_fftw.py`. For a CMake build, run
`python3 benchmarks/build_fftw.py --prefix <dir>` and configure with
`-DPFFFT_USE_BENCH_FFTW=ON -DFFTW3_ROOT=<dir>`.

To compare with Intel's [oneMKL](https://www.intel.com/content/www/us/en/developer/tools/oneapi/onemkl.html),
install it and use cmake option `-DPFFFT_USE_BENCH_MKL=ON`.

## History and changes
This is a fork of Julien Pommier's pffft on
[Bitbucket](https://bitbucket.org/jpommier/pffft/). His README, as of upstream
commit `0979688`, is kept in [README.pommier.md](README.pommier.md).

Git history shows the following first commits of the major contributors:
* Julien Pommier: November 19, 2011
* Marton Danoczy: September 30, 2015
* Hayati Ayguen: December 22, 2019
* Dario Mambro: March 24, 2020
* George Hilliard: March 15, 2025
* Gunj Joshi: April 1, 2025
* Aleksey Vaneev: December 20, 2025
* Sergi Granell: February 26, 2026
* Michael Neuling: May 26, 2026
* Piotr Kubaj: September 29, 2026

There are a few other contributors not listed here.

The main changes on top of the original include:
* improved benchmarking, see [https://github.com/hayguen/pffft_benchmarks](https://github.com/hayguen/pffft_benchmarks)
* double support
* AVX support for double
* runtime SIMD dispatch on x86-64, 32-bit ARM, 64-bit RISC-V and big-endian PowerPC: the compiler's baseline and x86-64-v3 (and x86-64-v4 for double), NEON, RVV or AltiVec in one library
* NEON double, a dedicated WASM SIMD, RISC-V RVV, and ARM Helium backends
* C++ headers (wrapper)
* additional API helper functions
* additional library for fast convolution
* const-correct setup arguments for all transform functions
* zero-phase convolution support for linear-phase FIR filters
  (`pffft_zconvert_zp()` / `pffft_zconvolve_zp()`, see `include/pffft/pffft.h`);
  with default scaling the forward transform -> zconvolve_zp ->
  backward pipeline yields the circular convolution at unit gain
* unscaled frequency-domain multiply `pffft_zconvolve()` and `pffft_zconvolve_scale()`
* CMake support
* CTest

**Upgrading C++ programs that use `pffft.hpp`.** Older versions of pffft had
kernels in C. When you move from such a version to one with C++17 kernels, do
two things:
* Compile all objects of the program with the new header. `pffft::Tuning` and
  `pffft::TransformType` name the types of the C interface now, not copies of
  them in `pffft::detail`. So a function that takes one of them has another
  symbol than before. If one object defines such a function and another one
  calls it, both must have the same header, or they do not link.
* Write `PFFFT_REAL`, `PFFFT_COMPLEX`, `pffft_new_setup()` and the other names
  of the C interface without `pffft::detail::`. That namespace no longer has them.

The original repository has also continued to evolve independently, receiving
portability fixes and warning cleanups from various contributors. Those changes
have been cherry-picked into this fork where applicable. See the
[Appendix: upstream commit map](#appendix-upstream-commit-map) for a full
commit-by-commit comparison.


## Appendix: upstream commit map

The table below lists every non-merge commit on
[jpommier/pffft master](https://bitbucket.org/jpommier/pffft/) after
the last common ancestor (`16490be`, _"added numbers for the tegra K1"_,
2014-09-03). The *Ours* column gives the commit in this fork that ports the
change or made it unnecessary; `--` means there is no such commit, and *Notes*
says why.

| Date | Upstream | Author | Change | Ours | Notes |
|------|----------|--------|--------|------|-------|
| 2016-09-22 | `74d7261` | Julien Pommier | Add 64-bit ARM support | `3673ac0` | |
| 2020-10-15 | `e7de7c2` | Gregor Jasny | Fix 32-bit x86 iOS simulator define | `66ba262` | |
| 2021-05-07 | `82f5a59` | Julien Pommier | Add MKL to benchmark, update results | `e44faf5` | benchmark only |
| 2021-05-07 | `57b818a` | Julien Pommier | Remove old README.txt | -- | already absent |
| 2021-05-11 | `ed78751` | Julien Pommier | Fix compilation when SIMD not available | -- | handled by restructured code |
| 2021-12-01 | `ccd5628` | Mike Hommey | Add missing `#include <altivec.h>` | `b5f1aaa` | cherry-picked |
| 2021-12-02 | `233c266` | Dan Horák | Fix AltiVec vector initialization syntax | `ea9ccdf` | cherry-picked |
| 2021-12-02 | `d3fd82b` | Dan Horák | Fix ppc/ppc64 detection for GCC | `dbaaf40` | cherry-picked |
| 2022-02-15 | `7914df2` | Yair Chuchem | Fix Xcode 13.2.1 warnings | `617dbd9` | cherry-picked (comma-to-semicolons portion; `(void)` part was already done) |
| 2023-03-26 | `045c091` | Yair Chuchem | Fix `-Wshadow` in `pffft_zreorder` | `843d253` | cherry-picked |
| 2023-08-17 | `7ed8b4c` | Julien Pommier | Shorter test time on ARM | -- | test-only; our test infrastructure differs |
| 2023-08-17 | `1adf4b9` | Julien Pommier | Remove `f` suffixes for double-precision safety | `9c0c63c` | cherry-picked |
| 2023-10-11 | `f2455bf` | Nick Dowell | Fix clang `-Wstrict-prototypes` | `f41361d` | already done (void signatures) |
| 2024-03-19 | `17b6d50` | Yair Chuchem | Extract duplicated twiddle code | `2b5b658` | cherry-picked |
| 2024-04-08 | `180c2d6` | Yair Chuchem | Fix `-Wshadow` in `zconvolve_accumulate` | `c8259be` | cherry-picked |
| 2024-11-20 | `c43a62c` | Chris Robinson | Check AltiVec is enabled before using it | `b04ffaa` | cherry-picked |
| 2024-11-25 | `3e10d3b` | Fabian Greffrath | Better SIMD capability checks | `81e6fc3` | cherry-picked (SSE portion; NEON uses CMake option) |
| 2024-11-26 | `8873dd4` | Fabian Greffrath | Define `_USE_MATH_DEFINES` | `1e139d9` | mitigated differently (constants defined directly) |
| 2024-11-29 | `a9fdee9` | Julien Pommier | Add arm64ec support on Windows | `06c8002` | cherry-picked (adapted for split SIMD files) |
| 2024-11-29 | `c0ef461` | Julien Pommier | Replace `long long` with `size_t` | `20a6015` | already uses `uintptr_t` |
| 2024-11-29 | `a8a8013` | Julien Pommier | Enable WASM SIMD support | `ec031bd` | cherry-picked |
| 2024-11-29 | `de2c855` | Julien Pommier | Whitespace cleanup | -- | cosmetic only |
| 2024-11-29 | `6d6a123` | Julien Pommier | `ifac` overflow protection, N validation | `d16aab2` | cherry-picked (library portions) |
| 2024-11-29 | `02fe771` | Julien Pommier | Guard `_USE_MATH_DEFINES` redefinition | -- | not needed (constants defined directly) |
| 2025-02-12 | `0d7449a` | Dan Raviv | Fix MSVC `/fp:strict` C2099 errors | `4d1c78d` | cherry-picked |
| 2025-12-19 | `c306b13` | Julien Pommier | Fix implicit double-to-float conversions | `31be131` | cherry-picked (fftpack.c portion) |
| 2026-01-05 | `0979688` | Julien Pommier | Fix alignment for small `size_t` platforms | `a9786ad` | already uses `uintptr_t` |
