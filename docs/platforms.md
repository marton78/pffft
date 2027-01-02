# Platforms and SIMD variants

For someone who builds pffft for a certain architecture, for many CPUs at once, or with other
variants than the default ones. [README.md](../README.md#building) has the general build.

- [SIMD variants](#simd-variants)
- [x86 and x86-64](#x86-and-x86-64)
- [32-bit Arm](#32-bit-arm)
- [64-bit Arm](#64-bit-arm)
- [64-bit RISC-V](#64-bit-risc-v)
- [PowerPC](#powerpc)
- [WebAssembly](#webassembly)
- [Arm Cortex-M](#arm-cortex-m)

| Architecture | float | double | Fused multiply-add |
|---|---|---|---|
| x86, x86-64 | SSE; eight lanes with AVX2 and FMA | SSE2, AVX; eight lanes with AVX-512 | with FMA3 |
| 32-bit Arm | NEON | scalar code | with VFPv4 |
| 64-bit Arm | NEON | NEON | yes |
| WebAssembly | WASM SIMD | WASM SIMD | with Relaxed SIMD |
| 64-bit RISC-V | RVV 1.0; eight lanes with 256-bit registers | RVV 1.0 | yes |
| PowerPC | AltiVec | scalar code | yes |
| Arm Cortex-M55, M85 | Helium, experimental | scalar code | yes |
| others, such as ESP32 | scalar code | scalar code | if the compiler makes them |

The backend follows the flags of the C++ compiler. On ESP32, Espressif's
[ESP-DSP](https://github.com/espressif/esp-dsp) is probably faster, as it is written for these
chips.

## SIMD variants

A build that chooses no target compiles pffft for the compiler's default target, the **baseline**,
and again for each **variant** in the table of the architecture,
`src/variants/<architecture>.cmake`. `pffft_new_setup()` takes the last variant in the table that
the CPU and the operating system can run. pffft checks that once per process.

There is only one variant

- with `TARGET_C_ARCH` or `TARGET_C_EXTRA`;
- with `-DPFFFT_SIMD_VARIANTS_FILE=` (empty) or `PFFFT_USE_SIMD=OFF`;
- on architectures without a table, and in universal builds for macOS;
- if the flags of the compiler enable the features of all variants already.

`cmake` prints the variants, or why there is only one.

**Which variant runs.** `pffft_default_variant()` names the one of this CPU,
`pffft_variant_in_use()` that of a setup, and `pffft_variant_name(k)` number k of the library. The
baseline is number 1. To force a variant, set the field `variant` of the tuning to k and call
`pffft_new_setup_tuned()`. It returns NULL if the CPU cannot run it.

**Results.** Two variants can differ in the last bits. Within a variant, a transform has the same
bits in place and out of place, and ordered or reordered afterwards.

**PFDSP** has variants of the mixers and the carrier generators, on x86-64 (`x86-64-v3`) and on
32-bit Arm (`NEON`). It takes them from the same tables, by the C++ settings (`TARGET_CXX_ARCH`,
`CMAKE_CXX_FLAGS`). `pfdsp_default_variant()` and `pfdsp_variant_name(k)` name them. They cannot be
forced. The carrier generators give the same bits in each variant. The mixers do not: in most of
them, the difference grows with the length of the block.

### Another table

Copy the table of the architecture, change it, and give it to CMake:

```sh
cmake -B build -DPFFFT_SIMD_VARIANTS_FILE=/path/to/variants.cmake
```

A line has the id of the variant, its precisions, the CPU features that it needs, and its flags for
GCC and Clang and for clang-cl. This table has x86-64-v4 for single precision too:

```cmake
pffft_variant(x86_64_v3  f32,f64  PF_X86_V3                     "-march=x86-64-v3"  "/arch:AVX2")
pffft_variant(x86_64_v4  f32,f64  PF_X86_V4|PF_X86_AVX512VBMI2  "-march=x86-64-v4"  "/arch:AVX512 -mno-prfchw")
```

The comment at the top of `src/variants/x86_64.cmake` has the rules. The most important ones:

- The features are bits of `src/cpu_features/<architecture>.h`. They must name everything that the
  flags enable. A variant whose flags enable more warns when it is compiled, and runs only where the
  baseline has the same feature. `-march=znver4` is an example, as pffft does not detect all of its
  extensions.
- A new id needs two sources for each precision in `src/variants/`: `<id>_f32.cpp` with the line
  `#include "../pffft_f32.cpp"`, or `<id>_f64.cpp` with `#include "../pffft_f64.cpp"`, and its
  self-test `selftest_<id>_f32.cpp` or `selftest_<id>_f64.cpp`. Copy the self-test of another variant
  and change the name in it.

### Builds by hand with MinGW

With GCC for 64-bit Windows, use `-Og` and not `-O0` for the C++ sources. At `-O0`, this compiler stops
with an internal error in the code for AVX and AVX-512. CMake adds `-Og` for the build type `Debug`.

In all builds with this compiler, give the C++ sources `-Wa,-muse-unaligned-vector-move` (binutils 2.38 or
later), as CMake does. Some versions of the compiler write AVX vectors to the stack as if it were aligned
to 32 bytes. It is aligned to 16 only, so a program can crash.

The GCC project has fixed both problems in the development version of GCC 17. GCC 15 and 16 still have
them. We have not tested GCC 17 yet, so use both options with every version, also with GCC 17.

### Several variants by hand

A build without CMake does what the table says. All sources get `PFFFT_DISPATCH`, and include a header
that you write, `pffft_variants.h`: the variants of each precision, the best one last, and the features
that each needs. The sources of a variant also get its flags and its id. For x86-64 with Clang:

```sh
mkdir -p variants
cat > variants/pffft_variants.h << 'EOF'
#define PFFFT_F32_VARIANTS(X) X(x86_64_v3)
#define PFFFT_F64_VARIANTS(X) X(x86_64_v3) X(x86_64_v4)
#define PFFFT_REQUIRES_x86_64_v3 (PF_X86_V3)
#define PFFFT_REQUIRES_x86_64_v4 (PF_X86_V4|PF_X86_AVX512VBMI2)
EOF
CF="-O3 -DPFFFT_DISPATCH -Ivariants -Isrc -Iinclude -Iinclude/pffft"
CXXF="$CF -std=c++17 -fno-exceptions -fno-rtti"   # GCC: also -ffp-contract=on
cc $CF -std=c99 -c src/pffft_common.c src/dispatch/pffft_dispatch_f32.c src/dispatch/pffft_dispatch_f64.c
c++ $CXXF -c src/pffft_f32.cpp src/pffft_f64.cpp
c++ $CXXF -march=x86-64-v3 -DPFFFT_VARIANT_ID=x86_64_v3 -c src/variants/x86_64_v3_f32.cpp src/variants/x86_64_v3_f64.cpp
c++ $CXXF -march=x86-64-v4 -DPFFFT_VARIANT_ID=x86_64_v4 -c src/variants/x86_64_v4_f64.cpp
ar rcs libpffft.a *.o
```

Every variant in the lists needs its object. A precision without variants has an empty list, as in
`#define PFFFT_F64_VARIANTS(X)`.

`pffft_dispatch_f32.c` has the public functions for `float`, `pffft_dispatch_f64.c` those for `double`.
Without the second one, programs that use `double` do not link.

The self-test of the SIMD code is left out here. A program that calls it (`validate_pffft_simd_ex()`
and its relatives) needs for each of these files, except `pffft_common.c`, the one with `selftest_` at
the start of its name, with the same flags: `src/selftest/selftest_f32.cpp`,
`src/variants/selftest_x86_64_v3_f32.cpp`, `src/selftest/selftest_dispatch_f32.c` and so on.

Where the baseline is scalar code (32-bit Arm, RISC-V, PowerPC), all C++ sources also need
`-DPFFFT_SCALVEC_ENABLED=1`. Otherwise the baseline has one lane and the variants have four.

PFDSP needs its three `src/dsp/pf_*.cpp` and `src/dsp/pfdsp_dispatch*.cpp`. For variants on x86-64, all of
its sources get `-DPFDSP_DISPATCH -DPFDSP_VARIANT_X86V3 -DPFDSP_REQUIRES_X86V3=PF_X86_V3`, and
`src/dsp/pfdsp_variant_x86v3_mixer.cpp` and `src/dsp/pfdsp_variant_x86v3_carrier.cpp` are added with the
flags of the variant. With GCC, `-fno-math-errno` makes three of its mixers faster on RISC-V.

## x86 and x86-64

**Variants** on x86-64 (32-bit x86 has none):

| Variant | Runs on | What it adds |
|---|---|---|
| baseline, `SSE1` and `SSE2` | every x86-64 CPU | |
| `x86_64_v3` | Intel from Haswell (2013), AMD from Excavator (2015) | fused multiply-add. float: 256-bit passes, eight lanes. double: AVX |
| `x86_64_v4`, double only | Intel from Ice Lake (2019), but not hybrid CPUs (Alder Lake and later), AMD from Zen 4 (2022) | eight lanes for complex transforms, 32 registers |

- `x86_64_v4` needs AVX512-VBMI2 besides the level x86-64-v4. So it does not run on Skylake-SP,
  Cascade Lake and Cooper Lake, which lower their clock for 512-bit instructions.
- Against `x86_64_v3`, complex transforms with eight lanes were 10 to 28% faster on average on five
  CPUs, all others 0.1 to 2.7%. The Xeons lost 2 to 10% at some lengths. Single precision with
  AVX-512 was no faster than `x86_64_v3`.
- If the flags of the compiler enable x86-64-v3, `x86_64_v4` is the only variant left for double.
  `-march=native` with GCC turns off what the CPU lacks, so it always gives one variant.

**A build for one kind of CPU** gets fused multiply-add only if you ask for it: with
`-DTARGET_C_ARCH=haswell`, `x86-64-v3` or later (clang-cl: `AVX2`), and the same `TARGET_CXX_ARCH`
for PFDSP. Without it, the inner loop of a convolution takes 20 operations instead of 12. GCC's
`-mavx512f` does not enable FMA. Add `-mfma`.

**Alignment.** Buffers of doubles need 32 bytes. Some builds also work with 16 bytes, which `malloc`
gives, but do not rely on that.

**Eight lanes** need no option: every source that is compiled for x86-64 with AVX2 and FMA (float) or
AVX-512F and FMA (double) has them. They run the complex transforms whose length is a multiple of
64, and in single precision the real ones whose length is a multiple of 128. The limit is
`eight_lanes_max_complex` in the tuning. By default, complex float transforms have no limit, and the
others have the split limit. To get the results and the order of four lanes, set this field to 0.
`PFFFT_DISABLE_WIDE` does so too, but makes single precision slower, because it also leaves out the
256-bit passes.

## 32-bit Arm

**Variants,** for float: the baseline, `NEON/armv7_neon` and `NEON/armv7_neon_vfpv4`, which has
fused multiply-add (Cortex-A7, A15, A17, and 64-bit CPUs that run 32-bit code). The compilers of
Debian, Ubuntu and Raspberry Pi OS do not enable NEON, so their baseline is scalar code. Android's
does.

- Builds for Linux, Android and FreeBSD have variants. Compilers for soft-float (armel) and bare
  metal do not. Neither do builds with `PFFFT_USE_SCALAR_VECT=OFF`.
- **Speed** against the scalar baseline: on a Raspberry Pi 2 (Cortex-A7) −1 to +15% with GCC 14 and
  +12 to +33% with Clang 19, on a phone's Cortex-A78 and A55 +43 to +122%.
- NEON flushes subnormal numbers to zero on these CPUs.

**Alignment.** Float buffers need 8 bytes with NEON, and 16 on Android. With less, the program stops
with a bus error.

**Use Clang.** GCC generates poor NEON code for 32-bit Arm: it copies vectors in halves, with 1600
64-bit loads and stores in the float kernels, against 181 with Clang (GCC 12.2, Clang 14). GCC 16.1
does the same, and no flag changes it. The [bug
report](https://gcc.gnu.org/bugzilla/show_bug.cgi?id=43725) is from 2010. `cmake` prints a reminder.

## 64-bit Arm

NEON is a part of the architecture, so there are no variants, and nothing to choose. Float buffers
need an alignment of 4 bytes, doubles of 16.

README.md describes [targets without unaligned memory
access](../README.md#targets-without-unaligned-memory-access).

## 64-bit RISC-V

**Variants:**

| Variant | Runs on |
|---|---|
| baseline, `4xScalar` | every CPU of the compiler's target: scalar code for RV64GC |
| `RVV/rv64_v`, float only | the vector extension V 1.0 |
| `RVV/rv64_v256` | V 1.0 with vector registers of 256 bits or more |

- Builds for Linux and Android have variants. If the compiler enables V already, as toolchains for
  the RVA23 profile do, the baseline is `RVV`, and `rv64_v256` is the only variant.
- The RVV backend needs GCC 14 or Clang 16. Older ones compile it to scalar code, so there are no
  variants with them, and `cmake` reports `RVV (scalar code)` for a build with V.
- The variants run where the kernel reports V 1.0 (`riscv_hwprobe`, Linux 6.4) and allows it for the
  process (`AT_HWCAP`). The incompatible version 0.7.1 of T-Head cores does not count.
- Some containers refuse `riscv_hwprobe` with the error `EPERM`. Then pffft takes V from `AT_HWCAP`,
  if the kernel has Linux's own support for vectors (6.5) and `vsetvli` behaves as in version 1.0. If
  the container answers with `ENOSYS`, pffft runs the baseline.
- **Eight lanes** need registers of 256 bits and GCC 14 or Clang 17. `rv64_v256` runs many transforms
  of floats with them, complex and real, and so does a build for one kind of CPU with
  `-march=rv64gcv_zvl256b`. [tuning.md](tuning.md#eight-lanes-eight_lanes_max_complex) has the
  conditions and the gains. `PFFFT_DISABLE_WIDE` leaves them out.
- **Why two variants:** only `rv64_v256` has the eight lanes. The rest is the same source code. But
  `rv64_v` must work with registers of 128 bits, and for that GCC takes a detour through the stack
  for some operations. On a SpacemiT K1 (X60 cores, 256 bits), with four lanes everywhere,
  `rv64_v256` took 23 to 27% less time for float transforms with GCC 14, 18 to 22% less with GCC 15,
  and 10 to 11% less with Clang 19. These are means over 16 to 16384 points, real and complex.
- **Double with registers of 128 bits runs the baseline.** Each vector would take two registers. On
  the K1, such code was 38% slower than the scalar baseline with GCC 14, and only 4 and 2% faster
  with GCC 15 and Clang 19. The scalar code from Clang 19 is now 15% faster than in this comparison,
  so the baseline is the better choice there too. A build whose compiler enables V, for example with
  `-march=rv64gcv`, has the vector code as its baseline. If your CPU has registers of 256 bits, add
  `_zvl256b`.
- A variant with `zvl512b` or more never runs, because pffft does not detect longer registers.

**`-DTARGET_C_ARCH=auto`** (and `TARGET_CXX_ARCH`) is the `native` of RISC-V: it enables V if the
build machine has it, and `zvlNNNb` for longer vectors. It runs a small program for that. In a cross
build the program runs under `CMAKE_CROSSCOMPILING_EMULATOR`, and without one the compiler's default
is kept. `auto` excludes `-march` and `-mcpu` in the compiler flags.

**QEMU** needs a CPU with V, for example:

```sh
-DCMAKE_CROSSCOMPILING_EMULATOR="qemu-riscv64-static;-L;/usr/riscv64-linux-gnu;-cpu;rv64,v=true,vlen=256,vext_spec=v1.0"
```

The libraries of Ubuntu 26.04 need `-cpu;rva23u64,vlen=256` and the program `qemu-riscv64`.

## PowerPC

**Variants,** for float: the baseline, which is scalar code, and `ALTIVEC/ppc_altivec` (PowerPC 7400
and later G4, G5, POWER6 and later).

- Big-endian builds for Linux and FreeBSD have them, if the compiler does not enable AltiVec
  already. `ppc64le` always does, and so does Clang for 64-bit PowerPC.
- For a build for one kind of CPU, use `-DTARGET_C_ARCH=7400` or the like, which gives `-mcpu`.
- The speed has not been measured on hardware.

**Alignment.** Float buffers need 16 bytes. AltiVec ignores the low bits of an address, so with less
the results are wrong, without an error. A debug build of pffft checks the alignment.

## WebAssembly

CMake enables WASM SIMD (`-msimd128`) for each WebAssembly target. Add the flag in other build
systems.

With [Emscripten](https://emscripten.org/docs/getting_started/downloads.html):

```sh
emcmake cmake -B build
cmake --build build
ctest --test-dir build
```

With [WASI-SDK](https://github.com/WebAssembly/wasi-sdk), or another Clang for `wasm32`:

```sh
cmake -B build \
  -DCMAKE_TOOLCHAIN_FILE=$WASI_SDK_PATH/share/cmake/wasi-sdk.cmake -DWASI_SDK_PREFIX=$WASI_SDK_PATH \
  -DPFFFT_BUILD_TESTS=OFF -DPFFFT_BUILD_BENCHMARKS=OFF -DPFFFT_BUILD_EXAMPLES=OFF
cmake --build build
```

The tests need `-D_WASI_EMULATED_PROCESS_CLOCKS` in the C flags, `-lwasi-emulated-process-clocks` in
the linker flags, and `-DCMAKE_CROSSCOMPILING_EMULATOR=wasmtime`. The C++ tests use exceptions,
which WASI-SDK does not support by default.

**Relaxed SIMD** (`-DPFFFT_USE_WASM_RELAXED_SIMD=ON`) made transforms from 1024 points on 6 to 11%
faster, on [runtimes that have it](https://caniuse.com/mdn-webassembly_relaxed-simd). It is off by
default, because the runtime decides whether it rounds once or twice. So the last bits can differ
between runtimes.

## Arm Cortex-M

These cores run the scalar code. The Cortex-M55 and M85 have the vector extension Helium. pffft has
an **experimental** backend for it, for float: `-DPFFFT_USE_HELIUM=ON` with a compiler that targets
such a core, or `-DPFFFT_ENABLE_HELIUM -mcpu=cortex-m55` without CMake. It gives correct results
under QEMU, but nobody has measured its speed on hardware. It may be slower than the scalar code.
Float buffers need an alignment of 8 bytes.

To run the tests on QEMU's Cortex-M55 board, with `arm-none-eabi-gcc`, newlib and `qemu-system-arm`:

```sh
cmake -B build_m55 -DCMAKE_TOOLCHAIN_FILE=tests/cortex-m55/toolchain.cmake -DPFFFT_USE_HELIUM=ON
cmake --build build_m55
ctest --test-dir build_m55 -E "^bench_"      # the benchmarks need about 1 GiB of memory
```
