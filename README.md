# PFFFT: a pretty fast FFT

pffft computes one-dimensional Fast Fourier Transforms of real and complex data, in single and
double precision. It is small, needs no other library, and uses the SIMD instructions of the CPU.
The license is BSD-like. The interface is plain C, with an optional C++ wrapper.

Two small libraries come with it: PFFASTCONV for fast convolution (FIR filters), and PFDSP with
mixers, carrier generators and a CIC decimator.

| | |
|---|---|
| **Lengths** | *N* = *M* · 2^a · 3^b · 5^c, up to 2^26. *M* is 32 for real and 16 for complex transforms (scalar code with one lane: 2 and 1) |
| **SIMD** | SSE, AVX2 and AVX-512 (x86), NEON (Arm), WebAssembly SIMD, RVV (RISC-V), AltiVec (PowerPC); scalar code elsewhere |
| **Build** | CMake 3.10, a C and a C++17 compiler: GCC, Clang, clang-cl or MinGW |
| **Use** | a C99 or C++98 compiler. A program needs no C++ runtime |

## Quick start

```sh
git clone https://github.com/marton78/pffft.git
cd pffft
cmake -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=$HOME/pffft-install
cmake --build build
ctest --test-dir build                  # optional: the tests, and short runs of the benchmarks
cmake --build build --target install
```

```c
/* example.c */
#include <stdio.h>
#include <pffft/pffft.h>

int main(void) {
  const int N = 1024;
  PFFFT_Setup *setup = pffft_new_setup(N, PFFFT_REAL);           /* NULL if N is not valid */
  float *x = (float *)pffft_aligned_malloc(N * sizeof(float));
  float *X = (float *)pffft_aligned_malloc(N * sizeof(float));
  float *work = (float *)pffft_aligned_malloc(N * sizeof(float));
  if (!setup || !x || !X || !work) return 1;
  for (int i = 0; i < N; ++i) x[i] = (float)(i % 8);

  pffft_transform_ordered(setup, x, X, work, PFFFT_FORWARD);     /* X: the spectrum */
  printf("F(0) = %g, F(N/2) = %g\n", X[0], X[1]);
  pffft_transform_ordered(setup, X, x, work, PFFFT_BACKWARD);    /* x: N times the input */

  pffft_aligned_free(work);
  pffft_aligned_free(X);
  pffft_aligned_free(x);
  pffft_destroy_setup(setup);
  return 0;
}
```

```sh
cc -std=c99 example.c -I$HOME/pffft-install/include -L$HOME/pffft-install/lib -lpffft -lm -o example
```

(On some systems the library is in `lib64`.) In a CMake project:

```cmake
find_package(pffft CONFIG REQUIRED)              # or add_subdirectory(), see below
target_link_libraries(my_app PRIVATE PFFFT::PFFFT)
```

## Upgrading

Version 2.0 is a rewrite of the library's internals in C++17. All functions of the C interface stay.
If you move from an older version:

- **Building needs a C++17 compiler,** of the same kind as the C compiler. Programs that use pffft
  can stay in C, and still link with the C compiler.
- **On Windows, build with clang-cl or MinGW.** CMake refuses Microsoft's compiler (cl.exe).
  Programs that use an installed pffft may still be built with it ([Windows](#windows)).
- **`find_package(pffft 1.3)` does not find version 2.** Ask for version 2.0, or for no version.
- **If you build without CMake,** the list of sources and flags has changed ([Building by
  hand](#building-by-hand)). A program that calls the self-test of the SIMD code
  (`validate_pffft_simd()`, ...) also needs the files of the self-test.
- **The unordered spectrum can have another order,** also on another CPU with the same library. Do
  not store it or compare it. The ordered spectrum is as before.
- **`pffft_zreorder()` is slower at a few lengths** on x86-64 CPUs with AVX2, mainly for real
  transforms of 128 to 384 points in single precision. At 128 points it can take twice as long.
  Ordered transforms are not slower.
- **Results can differ in the last bits,** also between CPUs ([The same results
  everywhere](#the-same-results-everywhere)).
- **Lengths above 2^26 are not valid.** `pffft_is_valid_size()` is false for them. For *N* above
  2^26, `pffft_nearest_transform_size()` returns 0 if you ask for the next higher length. Older
  versions gave longer lengths there, but no setup for them.
- **Some targets need a stricter alignment:** 16 bytes for `float` on OpenBSD for 64-bit Arm and in
  64-bit Arm builds with `-mstrict-align`. On 32-bit Arm with NEON, 8 bytes were always needed, and
  16 on Android. The headers now say so.
- **The phase of most mixers of PFDSP is more exact.** They compute it in `double`, so that it
  hardly drifts in a long signal. The recursive oscillators are as before. The field
  `phase_increment` of `shift_addfast_data_t` and `shift_unroll_data_t` is now a `double`, so
  compile programs that use them with the new header. `shift_math_cc()` and `shift_table_cc()` give
  slightly different results if you split a signal into several calls.
- **C++ programs that use `pffft.hpp`:** compile all objects with the new header, or functions that
  take a `pffft::Tuning` or `pffft::TransformType` do not link. Write the names of the C interface,
  such as `PFFFT_REAL`, without `pffft::detail::`.

## Using the library

[include/pffft/pffft.h](include/pffft/pffft.h) describes all functions for `float`.
[pffft_double.h](include/pffft/pffft_double.h) has the same ones for `double`, with the prefix
`pffftd_`. The most important rules:

- **Lengths:** `pffft_nearest_transform_size()` finds a valid one.
- **Scaling:** there is none. A forward and a backward transform multiply the data by *N*.
- **Real transforms:** the ordered spectrum has *N*/2 complex numbers. The first one holds F(0) in
  its real part and F(*N*/2) in its imaginary part.
- **Alignment:** use `pffft_aligned_malloc()`, or read in the header what your platform needs.
- **Real time:** transforms allocate no memory. Give them a work array: without one they use the
  stack, which can overflow at long lengths.
- **Threads:** several threads can use one setup, each with arrays of its own.
- **Convolution:** `pffft_transform()` leaves the spectrum unordered, which is faster.
  `pffft_zconvolve()` multiplies two such spectra. For FIR filters of any length use
  [pffastconv.h](include/pffft/pffastconv.h). It is for `float` only.

[include/pffft/pffft.hpp](include/pffft/pffft.hpp) is a C++ wrapper with vectors that have the right
alignment. It is a header only, for C++98 and later. Define `PFFFT_ENABLE_DOUBLE` before you include
it for `double`, and also `PFFFT_ENABLE_FLOAT` for both precisions. [examples/](examples) has
programs in C and C++.

PFDSP has three headers: [pf_mixer.h](include/pffft/pf_mixer.h) (frequency shifts),
[pf_carrier.h](include/pffft/pf_carrier.h) and [pf_cic.h](include/pffft/pf_cic.h).
[pfdsp.h](include/pffft/pfdsp.h) has the functions that name its SIMD variants.

## Building

### Options

Give them to `cmake` as `-D<option>=<value>`; `ccmake` and `cmake-gui` list all of them.

| Option | Default | Meaning |
|---|---|---|
| `PFFFT_USE_TYPE_FLOAT`, `PFFFT_USE_TYPE_DOUBLE` | ON | the precisions to build. PFFASTCONV and PFDSP need float. A program that links the static library contains only the precisions that it uses, also if both are built |
| `BUILD_SHARED_LIBS` | OFF | shared libraries instead of static ones |
| `TARGET_C_ARCH` | `none` | build pffft for one kind of CPU: `native`, `haswell`, `armv7-a`, `rv64gcv` ... This is a value of `-march`, on PowerPC of `-mcpu`, with clang-cl also of `/arch` (`AVX2`). `none`: for every CPU of the compiler's target, with [several variants](#one-library-for-all-cpus) where possible |
| `TARGET_CXX_ARCH` | `none` | the same for PFDSP and the convolution benchmark |
| `TARGET_C_EXTRA`, `TARGET_CXX_EXTRA` | `none` | a preset of more flags, such as `neon_vfpv4` or `neon_rpi4_a72` on 32-bit Arm |
| `PFFFT_SIMD_VARIANTS_FILE` | by architecture | the table of SIMD variants. Empty: one variant only |
| `PFFFT_USE_SIMD` | ON | OFF: scalar code |
| `PFFFT_USE_SCALAR_VECT` | ON | without SIMD, compute with four lanes. OFF: one lane, which allows shorter lengths |
| `PFFFT_USE_WASM_RELAXED_SIMD` | OFF | [WebAssembly](docs/platforms.md#webassembly): fused multiply-add |
| `PFFFT_USE_HELIUM` | OFF | the experimental backend for [Cortex-M55 and M85](docs/platforms.md#arm-cortex-m) |
| `PFFFT_DISABLE_PREFETCH` | OFF | x86: leave out the [prefetches](docs/tuning.md#prefetches-prefetch_min_real-prefetch_min_complex-x86). pffft uses them only on CPUs where they help, so this only makes the library smaller |
| `PFFFT_DISABLE_WIDE` | OFF | x86-64: leave out the 256-bit kernels of single precision and the [eight lanes](docs/tuning.md#eight-lanes-eight_lanes_max_complex) of both precisions. 64-bit RISC-V: leave out the eight lanes of single precision |
| `PFFFT_DISABLE_SHORT_TRANSFORMS` | OFF | x86-64 with AVX2, 64-bit Arm, RISC-V with V: leave out the functions for [the shortest transforms](docs/tuning.md#the-shortest-transforms). They save up to 43% of the time, and take 18 to 88 KiB per precision and SIMD variant |
| `PFFFT_DISABLE_LONG_TRANSFORMS` | OFF | leave out [the code that helps only if the data do not fit in the L1 cache](docs/tuning.md#a-library-without-the-code-for-long-transforms): the split into blocks, the whole-line stores and the prefetches (so it includes `PFFFT_DISABLE_PREFETCH`). Long lengths still work. They only get slower: on Intel's CPUs from about half the L1 data cache on (4096 to 6144 real points of `float`), on AMD Zen only above 8 MiB. On x86-64 Linux, a program gets 220 KiB (`float`) or 240 KiB (`double`) smaller |
| `PFFFT_LENGTHS` | empty | the only lengths that the library can transform, for example `real:256,1024;complex:512`. The code that only other lengths need is left out. For programs that build pffft themselves; packages must not set it. [Details](docs/tuning.md#a-library-for-named-lengths) |
| `PFFFT_ALL_KERNELS` | OFF | keep [the kernels that pffft chooses on no CPU](docs/tuning.md#kernels-that-no-cpu-chooses) in this build. `tune.py` needs them to measure a new CPU |
| `INSTALL_PFFFT`, `INSTALL_PFFASTCONV`, `INSTALL_PFDSP` | ON, OFF, OFF | what `install` installs. PFFASTCONV needs PFFFT |
| `PFFFT_BUILD_TESTS`, `PFFFT_BUILD_BENCHMARKS`, `PFFFT_BUILD_EXAMPLES` | ON; OFF inside another project | what to build besides the libraries |

Choose the compilers with `CC` and `CXX`. The SIMD code follows the flags of the C++ compiler, so
give `CMAKE_C_FLAGS` and `CMAKE_CXX_FLAGS` the same machine options. `cmake` prints the SIMD backend
that it detected.

### Windows

Visual Studio has clang-cl as the component "C++ Clang tools for Windows". For Visual Studio
and Ninja Multi-Config, pffft needs CMake 3.20:

```
cmake -B build -T ClangCL
cmake --build build --config Release
ctest --test-dir build -C Release
```

Add `-A ARM64` on Arm. ARM64EC does not work. With Ninja, use `-DCMAKE_C_COMPILER=clang-cl
-DCMAKE_CXX_COMPILER=clang-cl`.

A program built with cl.exe can use pffft if pffft was built and installed on its own. It cannot
include pffft's sources with `add_subdirectory()` or `FetchContent`, because its compiler would then
build them.

### In your CMake project

Besides `find_package()`, you can build pffft as a part of your project. Then its tests, benchmarks
and examples are off by default.

```cmake
include(FetchContent)            # CMake 3.14 or later
FetchContent_Declare(pffft GIT_REPOSITORY https://github.com/marton78/pffft.git GIT_TAG master)
set(PFFFT_USE_TYPE_DOUBLE OFF)   # options first
FetchContent_MakeAvailable(pffft)
target_link_libraries(my_app PRIVATE PFFFT::PFFFT)
```

or, with the sources in a folder or submodule, `add_subdirectory(pffft)`.

- **Targets:** `PFFFT::PFFFT`, `PFFASTCONV` and `PFDSP`. In an installed package, the last two are
  `PFFFT::PFFASTCONV` and `PFFFT::PFDSP`.
- **Options:** set them before `add_subdirectory()` or `FetchContent_MakeAvailable()`. With a CMake
  older than 3.13, use `set(... CACHE BOOL "" FORCE)`.
- **Architecture:** choose it before, too (`CMAKE_OSX_ARCHITECTURES`, compiler flags). pffft picks
  its SIMD variants when it is configured. If you set `OSX_ARCHITECTURES` on the target afterwards,
  a new architecture gets no variants, and a change from x86-64 to arm64 does not build.
- **Other settings of the target** can follow later. Compile options and definitions reach the
  kernels. But pffft's own flags for exceptions, RTTI and (with GCC) floating-point contraction come
  after your options. Properties such as `INTERPROCEDURAL_OPTIMIZATION` reach the kernels with CMake
  3.19 or later.

### Building by hand

Without CMake, compile the kernels, which are C++17, and the C files. For one kind of CPU:

```sh
cc  -O3 -std=c99 -Iinclude -Iinclude/pffft \
    -c src/pffft_common.c src/dispatch/pffft_dispatch_f32.c src/dispatch/pffft_dispatch_f64.c
c++ -O3 -std=c++17 -fno-exceptions -fno-rtti -Iinclude -Iinclude/pffft \
    -c src/pffft_f32.cpp src/pffft_f64.cpp
ar rcs libpffft.a pffft_f32.o pffft_f64.o pffft_common.o pffft_dispatch_f32.o pffft_dispatch_f64.o
```

These are the flags for Clang. With GCC, add `-ffp-contract=on` to the C++ flags: GCC's default can
give a transform other bits in place than out of place. (Except on RISC-V, where CMake asks for
`-ffp-contract=fast`.) With clang-cl, use `/std:c++17 /GR- /EHs-c- /TP /D_USE_MATH_DEFINES`.

- Add the flags of your CPU, such as `-march=native`.
- For scalar code, add `-DPFFFT_SIMD_DISABLE=1` to the C++ flags. For scalar code and on a CPU
  without SIMD, add `-DPFFFT_SCALVEC_ENABLED=1` too, as CMake does. The scalar code has one lane
  otherwise.
- For a smaller library, add `-DPFFFT_DISABLE_SHORT_TRANSFORMS` or `-DPFFFT_DISABLE_LONG_TRANSFORMS`
  to the C++ flags, or both (see [Options](#options)). `PFFFT_LENGTHS` is
  `-DPFFFT_REAL_LENGTHS=256,1024 -DPFFFT_COMPLEX_LENGTHS=512` there.
- If you need only `float`, leave out `src/pffft_f64.cpp` and `src/dispatch/pffft_dispatch_f64.c`. For
  only `double`, leave out `src/pffft_f32.cpp` and `src/dispatch/pffft_dispatch_f32.c`.
- On Windows, the headers declare the functions of a DLL. For a static library, define
  `PFFFT_STATIC_DEFINE` for its sources and for the programs that use it (`PFFASTCONV_STATIC_DEFINE`
  for PFFASTCONV and `PFDSP_STATIC_DEFINE` for PFDSP). For a DLL, define `PFFFT_EXPORTS` for its
  sources (`PFFASTCONV_EXPORTS`, `PFDSP_EXPORTS`).
- PFFASTCONV is one more C file, `src/pffastconv.c`.
- pffft's self-test of its SIMD code (`validate_pffft_simd_ex()` and its relatives, which pffft's own
  tests call) is in files of its own: `src/selftest/selftest_f32.cpp` and `src/selftest/selftest_f64.cpp`.
  Leave them out if your program does not call it. Otherwise compile them with the same flags as the
  kernels.

[docs/platforms.md](docs/platforms.md#several-variants-by-hand) shows a build by hand with several
variants, and PFDSP.

## One library for all CPUs

A build without `TARGET_C_ARCH` runs on every CPU of the compiler's target. Where that target lacks
SIMD instructions that many CPUs have, CMake compiles pffft several times, and each setup runs the
best **variant** for its CPU:

| Target | Variants |
|---|---|
| x86-64 | SSE; x86-64-v3 (AVX2, FMA: Intel from 2013, AMD from 2015); for double also x86-64-v4 (AVX-512: Intel from Ice Lake, but not hybrid CPUs; AMD from Zen 4) |
| 32-bit Arm (Linux, Android, FreeBSD) | scalar code, NEON, NEON with FMA; for float |
| 64-bit RISC-V (Linux, Android) | scalar code, RVV 1.0 (float only), RVV 1.0 with registers of 256 bits |
| big-endian PowerPC (Linux, FreeBSD) | scalar code, AltiVec; for float |

64-bit Arm, WebAssembly and little-endian PowerPC need no variants: their baseline has SIMD. `cmake`
prints what it does:

```
-- Runtime SIMD dispatch for PFFFT: float: SSE1 + x86_64_v3, double: SSE2 + x86_64_v3 + x86_64_v4 (...)
```

`pffft_default_variant()` names the variant for this CPU, and `pffft_variant_in_use()` that of a
setup. PFDSP does the same for its mixers and carrier generators on x86-64 and 32-bit Arm.
[docs/platforms.md](docs/platforms.md) has the details for each architecture: which builds have
variants, how to change the table, and advice for compilers.

### The same results everywhere

Variants round differently: a fused multiply-add rounds once, a product and a sum round twice. So
the last bits depend on the CPU. If a program needs the same bits on every CPU, build with
`-DPFFFT_SIMD_VARIANTS_FILE=` (empty) and give each setup a fixed tuning. The fields that change the
bits are listed in [pffft_types.h](include/pffft/pffft_types.h).

For `double`, this is not enough if `sin()` and `cos()` of the C library depend on the CPU, because
pffft computes its twiddle factors with them. Those of glibc on x86-64 do: they give other last bits
on CPUs with fused multiply-add. For `float`, rounding hides nearly all such differences.

Within one setup, the results have the same bits in place and out of place, and for an ordered
transform and an unordered one followed by a reordering.

### Tuning

Some choices are faster on one CPU and slower on another, such as the size from which a transform is
split into blocks that fit in the cache. `pffft_new_setup()` takes the best known values for the CPU
it runs on. A program can change them:

```c
pffft_tuning_t t;
pffft_default_tuning(&t, sizeof t);  /* the values for this CPU */
t.split_max_real = 8 << 20;          /* bytes per array */
PFFFT_Setup *s = pffft_new_setup_tuned(N, PFFFT_REAL, &t);
```

[docs/tuning.md](docs/tuning.md) explains the values, and how to measure those of a CPU that pffft
does not know.

### Targets without unaligned memory access

Some targets cannot access misaligned addresses: OpenBSD on 64-bit Arm, and firmware that is
compiled with `-mstrict-align`. There, float buffers need an alignment of 16 bytes. If you use GCC
with `-mstrict-align` and without CMake, also add `-U__ARM_FEATURE_UNALIGNED`: the transforms are
two to four times slower without it. Do not add `-mstrict-align` to other builds.

## Speed

pffft was faster than PocketFFT, KISS FFT, FFTPACK, Green FFT and Ooura's FFT at nearly every length
on ten machines from phones to servers, one of them a RISC-V board. FFTW and Apple's vDSP are faster
in some cases and slower in others. Against Julien Pommier's original, single-precision transforms
are on average 32 to 56% faster on three Arm devices, and 57 to 98% on three x86 machines. Double
precision, which the original does not have, gained 35 to 49% and 35 to 92% since version 1.1.0.
In single precision, pffft adds about 90 KiB to a program on 64-bit Arm and about 500 KiB on
x86-64, where it has code for several kinds of CPU: less than FFTW, but more than the other portable
libraries.
[docs/benchmarks.md](docs/benchmarks.md) has the results and how they were measured,
[benchmarks/README.md](benchmarks/README.md) how to run the benchmarks yourself.

## More documents

| Document | For |
|---|---|
| [docs/platforms.md](docs/platforms.md) | builds for a certain architecture, SIMD variants |
| [docs/tuning.md](docs/tuning.md) | the choices that depend on the CPU, and new CPUs |
| [docs/architecture.md](docs/architecture.md) | finding your way in the source |
| [docs/glossary.md](docs/glossary.md) | the terms and the names of variables in the source |
| [docs/accuracy.md](docs/accuracy.md) | how the results of two versions are compared |
| [docs/benchmarks.md](docs/benchmarks.md) | benchmark results, compiled size |
| [benchmarks/README.md](benchmarks/README.md) | running benchmarks |
| [docs/codegen-gate.md](docs/codegen-gate.md) | naming and checking the changes of the machine code |
| [docs/code-layout.md](docs/code-layout.md) | speed that depends on where the linker puts the code |
| [AGENTS.md](AGENTS.md) | contributing: the rules for changes |

## Origin

pffft was written by Julien Pommier. His original is on
[Bitbucket](https://bitbucket.org/jpommier/pffft/), and [README.pommier.md](README.pommier.md) is
his own description. This fork added double precision, more SIMD backends and runtime dispatch, the
C++ wrapper, PFFASTCONV, PFDSP, CMake, and much of the speed. It takes over changes of the original
([docs/upstream.md](docs/upstream.md)).

The algorithm comes from FFTPACK v4, written in 1985 by Dr Paul Swarztrauber of NCAR and available
on [NETLIB](http://www.netlib.org/fftpack/). Julien Pommier translated it to C with
[f2c](http://www.netlib.org/f2c/) and gave it SIMD instructions. `benchmarks/fftpack.c` is a complete
translation, with the discrete cosine transform. His aim was not to break speed records, but a
decently fast FFT: at least half as fast as the fastest one.

Major contributors, with the date of their first commit:

- Julien Pommier: November 19, 2011
- Marton Danoczy: September 30, 2015
- Hayati Ayguen: December 22, 2019
- Dario Mambro: March 24, 2020
- George Hilliard: March 15, 2025
- Gunj Joshi: April 1, 2025
- Aleksey Vaneev: December 20, 2025
- Sergi Granell: February 26, 2026
- Michael Neuling: May 26, 2026
- Piotr Kubaj: September 29, 2026

## License

pffft has the license of FFTPACK, which is BSD-like and allows use in proprietary software. The text
is at the top of [include/pffft/pffft.h](include/pffft/pffft.h) and in [LICENSE.txt](LICENSE.txt).
NETLIB's FFTPACK v4 has no license text, but the curators of FFTPACK v5 confirmed to Julien Pommier
that the [same terms](http://www.cisl.ucar.edu/css/software/fftpack5/ftpk.html) apply to it.

The mixers, the carrier generators and the CIC filter of PFDSP are under the BSD 3-Clause License,
also in [LICENSE.txt](LICENSE.txt).
