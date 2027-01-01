# Guidelines for changes

For everyone, human or agent, who changes pffft. [docs/architecture.md](docs/architecture.md) is the
map of the source, [README.md](README.md) the documentation for users.

## Build and test

```sh
cmake -B build                          # a Release build of everything
cmake --build build --parallel
ctest --test-dir build                  # all tests
ctest --test-dir build -R test_pffft    # some of them

cmake -B build_asan -DCMAKE_BUILD_TYPE=Debug -DPFFFT_USE_DEBUG_ASAN=ON    # with the address sanitizer
cmake -B build_x86 -DCMAKE_OSX_ARCHITECTURES=x86_64                       # x86-64 on an Apple Mac
```

On an Apple Mac, x86-64 programs run under Rosetta, with `ROSETTA_ADVERTISE_AVX=1` for AVX2. It has
no AVX-512.

The tests run once per SIMD variant that the CPU has. A new test goes into `tests/CMakeLists.txt`,
for both precisions if it applies to both. A new source or header goes into the lists in
`CMakeLists.txt`.

## Which checks a change needs

| Change | Check |
|---|---|
| every one | `ctest` |
| moves data, but computes nothing new: order, loads and stores, prefetches, loops, most thresholds | `python3 benchmarks/accuracy.py master . --bits`: the results must have master's bits |
| arithmetic: fused operations, radices, the order of the factors, twiddles, scaling | `python3 benchmarks/accuracy.py master .`: the results must not be less accurate |
| any code that a transform runs | `python3 benchmarks/compare.py master .`: the speed |
| any code of the library | `python3 benchmarks/codegen_commits.py check HEAD~`: only the functions that the commit message names may change |

**Accuracy** ([docs/accuracy.md](docs/accuracy.md)):

- While you work, a few lengths are enough: `--sizes LIST --max 65536`. Do the full run before the
  pull request: a few minutes.
- Do it once per instruction set whose code changed, and once with GCC, whose code differs most from
  Clang's. The CPU model does not matter. An Apple Mac does NEON, and x86 up to AVX2 under Rosetta.
- On x86-64 with AVX2, and on RISC-V with 256-bit registers, run the check twice: with
  `--tune '*=eight=0,radix8=never'` for four lanes, and with `--no-split --tune '*=split=never'` for
  eight lanes. Without these options it fails. docs/accuracy.md has two more runs for split
  transforms: with eight lanes, and with a radix 8. Eight lanes of double need a CPU with AVX-512.
- Judge the forward and the backward error, not the round trip: there, the errors of the twiddles
  largely cancel.
- Do not judge double precision against another library in double precision. Its errors are as large
  as pffft's.

**Machine code** ([docs/codegen-gate.md](docs/codegen-gate.md)):

- CI compares each commit of a pull request with its parent. A commit that changes machine code names
  the functions in its message, exactly: `Codegen: x86 f32: radf3<1>, radb3<1>`.
- Write these lines from what you expect, before you run the check. If it fails, find out why. Do not
  just copy the lines that it proposes.
- Do not merge the base into a branch. Rebase the branch.

**Speed** ([benchmarks/README.md](benchmarks/README.md)):

- Look at the machine code of the hot loops before you measure, with GCC and Clang.
- Measure on more than one kind of CPU. `.github/workflows/bench.yml` runs on GitHub's runners.
- A loss at a few short lengths can come from the place of the code in memory. Do not call it that
  without the test in [docs/code-layout.md](docs/code-layout.md).
- Values of thresholds are measured in one build:
  [docs/tuning.md](docs/tuning.md#how-to-measure-and-choose).

## Rules for the code

**Language.** The kernels (`src/*.cpp`, `src/*.hpp`, `src/fft/`, `src/simd/`, `src/variants/`,
`src/selftest/`) are C++17, PFDSP (`src/dsp/`) is C++11, the rest is C99. The public C headers must
compile as C99, `pffft.hpp` as C++98. In `src/`, a header that only C++ files can include ends in `.hpp`. The SIMD backends in `src/simd/`
are the exception.

**The library links no C++ runtime.** A C program links pffft with a C compiler alone. So there are
no exceptions, no RTTI, no global constructors, and no `new` but the one of `Setup`. The test
`check_runtime_refs` has the list of allowed symbols.

**The public interface is stable.** It is C, and its functions exist for float (`pffft_`) and double
(`pffftd_`). `tests/check_public_headers.cmake` checks that both headers say the same. New fields go
at the end of `pffft_tuning_t`. Each exported function is called in `tests/consumer/consumer.c`.

**SIMD.** Code outside `src/simd/` has no intrinsics. It uses the macros of `src/simd/pf_ops.h`
(`VADD`, `VMADD`), and the types of the layout:

- `Vec` for each pointer or reference to a buffer;
- `Reg` for each local variable that holds a vector;
- `Scalar`, never `float`: that compiles in the double copies too, and loses precision.

Never let a template deduce the vector type. `src/fft/layout.hpp` says why.

**Floating point.** The compiler may fuse a product and a sum only within one expression
(`-ffp-contract=on`). Two ways to compute the same result must have the same expressions, so that
they have the same bits.

**Style.** `.clang-format`, `.clang-tidy` and `.github/scripts/check_cxx_style.py` have the rules
for the C++ files. The C++ files of the kernels (`*.hpp`) also have names of types in CamelCase,
`using` instead of `typedef`, 100 columns. In all C++ files (the script lists the headers of `src/`
which C sources include, which are not C++ files in this sense):

- no C casts. Numbers are converted as `T(x)`, pointers with `static_cast`, `reinterpret_cast` or
  `const_cast`.
- a class that declares one of the destructor, the copy and the move operations declares all five.
- an empty line between definitions, before the comment of a class, between `#endif` and `#if`,
  and around a `#define` of more than one line.
- `<cstddef>`, `<cstring>` and so on, not the headers of C. The exception is `<math.h>` in `src/`:
  with `<cmath>`, Microsoft's compiler writes into the object that it needs the C++ library, and
  then programs in C cannot use the static library.
- `//` comments. `/* */` stays in macros of more than one line, for `/*name=*/` and unused
  parameters, and in the headers that C files include. In `src/`, a comment of more than 12 lines is
  a `/** */` block.
- each file of `src/` starts with its copyright and SPDX lines, then a `/** */` block with `@file`
  and `@brief`.
- each function, class and constant of `src/` has a `///` or `/** */` comment, a function with
  `@tparam`, `@param` and `@returns`. Use the terms of [docs/glossary.md](docs/glossary.md).
- a `using` for a type such as `typename L::Vec` that a function or class spells twice. For the
  types of a layout, `src/fft/layout.hpp` has short names: `Vec_t<L>`, `Reg_t<L>` and so on. Only
  these end in `_t`, like those of the standard library.
- a `.hpp` or `.cpp` file includes the headers of all that it uses, and no others. A header that is
  needed but not seen as used gets `// IWYU pragma: keep`.

The C++ files of `tests/`, `benchmarks/` and `examples/` follow the rules on casts, comments,
empty lines and the names of the C headers.

To run the check of the CI:

```sh
python3 -m venv ~/clang-tools && . ~/clang-tools/bin/activate
pip install -r .github/clang-tools.txt
cmake -B build_style -DCMAKE_EXPORT_COMPILE_COMMANDS=ON
python3 .github/scripts/check_cxx_style.py build_style
```

This checks only the code that the build compiles. The eight lanes are in builds for x86-64 and
RISC-V: on an Apple Mac, add `-DCMAKE_OSX_ARCHITECTURES=x86_64`.

**Comments and documents.** Write short sentences. Say what the code does not show: the contract,
the reason, the unit. Measurements go into [docs/tuning.md](docs/tuning.md). Say each thing in one
place and link to it.

## Rules for SIMD variants

[docs/platforms.md](docs/platforms.md#simd-variants) says what variants are, `src/dispatch/pffft_dispatch.h`
how they are built.

- Only pointers and scalars pass between the copies of the kernels. A vector would be passed in
  different ways.
- In an ELF library, `pffft_dispatch_f32.c` and `pffft_dispatch_f64.c` call only hidden functions of the
  kernels.
- No object refers to the kernels of both precisions, and `pffft_common.c` to none: a program that
  links the static library would contain both. The tests `check_one_precision_*` look for that.
- Nothing outside the files `selftest_*` refers to the self-test, not even the table of a variant:
  every program that links the static library would contain it. The test `check_no_self_test` looks
  for that.
- **A variant's object must not define a symbol that another object defines too,** and no weak one.
  An inline function that the compiler does not inline is such a symbol. The linker keeps one copy,
  perhaps the one with AVX2, and the program then crashes on a CPU without it. In a Debug build,
  calling `fabs(float)` of the C++ library is enough for that: use the C function `fabsf`. The tests
  `check_variant_comdat_pffft` and `check_pfdsp_variant_comdat` look for such symbols.
- CPU features and their detection are in `src/cpu_features/`. Builds without variants must not
  detect anything on Arm, RISC-V and PowerPC.
- PFDSP: a function added to `pf_mixer.cpp` or `pf_carrier.cpp` also goes into the list in
  `src/dsp/pfdsp_dispatch_mixer.h` or `src/dsp/pfdsp_dispatch_carrier.h`, and into
  `src/dsp/pfdsp_dispatch_names.h`.

To test and measure them:

- `--tune X=variant=K` forces variant K of label X. The benchmark tools build for the CPU at hand by
  default: give a label `-DTARGET_C_ARCH=none` to get the variants.
- Some compilers target more than x86-64 by default, such as the GCC of GitHub's ubuntu-26.04
  runners. Give each label `-march=x86-64 -mtune=generic` there.
- To compare the bits of a variant, build the other side for its instruction set, such as
  `-DTARGET_C_ARCH=rv64gcv`.
- `test_simd_variants --expect-count-f32=N` and `test_pfdsp --expect-count=N --expect-default=NAME`
  test which variants the library has and which one the CPU gets.
- CI runs 32-bit Arm, RISC-V and PowerPC under QEMU, with CPU models with and without the vector
  unit: see `.github/workflows/c-cpp.yml`. QEMU says nothing about speed. Its `970` and `power5+`
  have a bug in `dcbz` that breaks 64-bit PowerPC tests, so use `power7`.
