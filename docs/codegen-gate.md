# The codegen gate

Some changes must not change the machine code: moving code to another file, giving a function a new
name, or turning copies into a template. This page is for someone who makes such a change, or whose
pull request the gate rejects. The gate compares the code of two versions function by function, and
the bits of their results.

- [Running it](#running-it)
- [Reading the report](#reading-the-report)
- [What it compares](#what-it-compares)
- [Names](#names)
- [Link and install checks](#link-and-install-checks)

## Running it

`.github/workflows/codegen-gate.yml` runs on every pull request. It compares three versions: the
reference in `.github/codegen-reference`, the merge base, and the head. To run it yourself, use
Linux with the cross compilers that the workflow installs:

```sh
python3 benchmarks/codegen_gate.py targets          # the targets, and what is missing for them
python3 benchmarks/codegen_gate.py build gate --rev base=master --rev head=. --accuracy \
    --targets clang-x86_64,clang-arm64
python3 benchmarks/codegen_gate.py report gate --pairs base:head
```

On a Mac, build both versions yourself and compare the libraries. That covers the code, but not the
constants:

```sh
python3 benchmarks/codegen.py diff --code-only A/libpffft.a B/libpffft.a
```

The gate builds all versions in the same directory, so that no path differs. The results are in
`gate/`. The script deletes the folders of its own targets there, so keep no files of your own in
them. The full list of rules and options is at the top of `benchmarks/codegen_gate.py` and
`benchmarks/codegen.py`.

## Reading the report

`gate/report.md`, also the summary of the job, has a row per target and pair.

| Level | Compilers | The code must be |
|---|---|---|
| 1 | Clang: x86-64 (also for v3 and v4), arm64, WebAssembly; clang-cl | identical, except for no-ops inside a function |
| 2 | GCC: x86-64 (also for v3), AArch64, 32-bit Arm, ppc64le, RISC-V, Cortex-M | the same in the loops and in the stack accesses |

**The gate fails if**

- a constant, a pointer in a table or an alignment changed;
- a global function or an exported function is gone, or a name has another binding or visibility;
- the compiler fuses multiplications and additions in another way than before;
- the bits of the results changed: `test_accuracy` for every target that can run it, and
  `accuracy.py --bits` on x86-64 and arm64;
- a version does not build, a test fails, a result is missing, or nothing was compared.

**These are for review** and fail only with `--strict`:

- other code than the level allows;
- a local function that is only on one side;
- another order of the functions, which can change the speed ([code-layout.md](code-layout.md));
- a new exported function;
- more than 5% more code, or a build that takes 25% longer.

At level 2, a different number inside an instruction passes the comparison of the code. Only the
bits show it. The report says where there are no bits to compare.

## What it compares

`codegen.py` reads the output of `llvm-objdump` and leaves out the addresses. It resolves each
relocation: a constant to its bytes, a pointer to its target, a call to the name of the function. It
leaves out where things are placed, no-ops between functions, and unwind tables. The list is at the
top of the file.

- It reads ELF, COFF (clang-cl) and WebAssembly. Mach-O needs `--code-only`, which does not see
  changes of data.
- An instruction that `llvm-objdump` cannot decode is an error. For the FP64 of the Cortex-M55, add
  `--objdump-arg=--mcpu=cortex-m55`.
- PowerPC is compared as little-endian code only.
- `codegen.py selftest` compiles pairs of small sources, and checks that each difference is found.

## Names

The tools pair functions by name, without scope, parameters and the suffixes of compiler clones
(`benchmarks/symbols.py`).

- **A function with a new name** needs a line in `.github/codegen-renames`: the old name, then the
  new one (`^passf4_ps$=passf4<0>`).
- **A function for eight lanes** has `/8` at the end (`passf8<0>/8`). It is never compared with the
  one for four lanes. The renames see the name without `/8`.
- **Older versions** compiled the functions for eight lanes in a file of their own
  (`pffft_eight.cpp`). The tools read its object as part of `pffft`. Against a newer version, the
  few functions that connected the two files differ or are gone, and so do the calls to them.

## Link and install checks

The same workflow also checks what the libraries need when they are linked. Each check, except that of
the AVX moves, has a test that it must fail on (`tests/link/CMakeLists.txt`).

| Check | What it makes sure of |
|---|---|
| `check_variant_comdat_pffft` | the objects of the SIMD variants define no name twice, and no weak code. Otherwise the linker could use AVX2 code for the baseline |
| `check_no_self_test` | a program that links the static library contains the self-test of the SIMD operations only if it calls it |
| `check_one_precision_*` | a program that links the static library and uses one precision contains no transforms of the other |
| `check_runtime_refs` | the libraries use nothing of the C++ runtime, and only known functions of the C library |
| `check_lto_odr_pffft` | with link-time optimisation, all definitions of a type agree (GCC) |
| `check_avx_moves_*` | the AVX variants have no aligned 32-byte or 64-byte moves, and eight lanes where they should |

The `consumers` job installs the libraries (Release and Debug, static and shared, with and without
link-time optimisation) and uses them from a C program: with `find_package`, with
`add_subdirectory`, and with the C compiler alone. To run it yourself (it works in a new directory in
`WORK`):

```sh
cmake -DSRC=. -DWORK=/tmp/consumers -P tests/consumer/check_consumers.cmake
cmake -DSRC=. -DWORK=/tmp/consumers -DCONFIG=Debug -DSHARED=ON -DLTO=ON -P tests/consumer/check_consumers.cmake
```

CMake ignores a `-D` after `-P`.
