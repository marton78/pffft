# The codegen gate

The gate protects the machine code against changes that nobody intended. It compares each commit of a
pull request with its parent, function by function, and the bits of their results. The commit message
says which code changes. The gate fails if other code changes, and also if a function in the list does
not change.

This page is for someone who changes the kernels, or whose pull request the gate rejects.

- [Naming the changes](#naming-the-changes)
- [When the gate fails](#when-the-gate-fails)
- [Running it](#running-it)
- [What counts as a change](#what-counts-as-a-change)
- [Which commits it checks](#which-commits-it-checks)
- [What it compares](#what-it-compares)
- [Names](#names)
- [Comparing any two versions](#comparing-any-two-versions)
- [Link and install checks](#link-and-install-checks)

## Naming the changes

A commit that changes no machine code needs nothing. Any other commit names the changes in its
message:

```
Prefetch in the short rows of real radix 3, in single precision

The loops for short rows did not prefetch their output yet. ...

Codegen: x86 f32: radf3<1>, radb3<1>
```

The text of the message gives the reason. Write the lines before you know the result: if the gate
fails, the change did something else than you expected.

`Codegen: TARGETS [PLACES]: NAME, NAME, ...`

| Part | Meaning |
|---|---|
| targets | one or more groups (`x86`, `arm64`, `armhf`, `cortex-m`, `ppc64le`, `riscv`, `wasm`), targets (`gcc-armhf`) or wildcards (`gcc-*`, `*`) |
| places | nothing, or `f32`, `f64`, or the name of a source without its ending (`pf_mixer`) |
| `radf3<1>` | the code or the data of this function changes. A data object has a name too |
| `+helper`, `-helper` | only the commit has the function, only its parent has it |
| `[bits]` | the results have other bits |
| `[cases]` | `test_accuracy` has other cases, or another SIMD variant runs them |
| `[contraction]` | the compiler fuses multiplications and additions in another way |
| `[exports]` | the libraries export other functions |
| `+[pf_new]`, `-[pf_old]` | an object that is new or gone |

- **The list must be exact.** Each name must change on at least one target of *each* group, and in
  each precision that the line names. Nothing may change anywhere else.
- **A platform of its own** gets a line of its own: `Codegen: gcc-armhf f64: radf5<0>`. Any number of
  lines is allowed, so a long list takes several.
- **Wildcards** in names are `*` and `?`. Each must match something. `*` alone stands for all functions
  and data objects, but not for the names in brackets: those must be written out.
- **White space** in names does not count. Outside of brackets, leave it out: `-Cobalt100"` means the
  string constant `Cobalt 100`, which clang-cl shows as a data object.
- **A function with a new name** is not a change: `Codegen-Rename: old<*> -> new<*>`.
- **A revert** needs lines too. `git revert` does not copy them, and the same functions change back.
- A line that the gate cannot read is an error. So is a line that looks like a misspelled `Codegen:`.
  Do not start the subject of a commit with `Codegen:`, because the gate reads it as a line.

## When the gate fails

The job **each commit changes the code that its message names** has a summary with a row for each
commit. For a commit that fails, it lists what changed without a line and which lines are wrong. It
also has the right lines, ready to copy. For every change, also an accepted one, it says on which
targets. The mark **other data** means a constant or a table.

- **The change was not intended:** fix the commit.
- **The change is right:** put the lines into the message, with `git commit --amend`, or
  `git rebase -i` and `reword` for an older commit. Then `git push --force-with-lease`. The gate has the
  results of the old commits in its cache. It builds nothing again if only messages changed.
- **A merge in the branch:** rebase the branch instead.

No line accepts a build or a test that fails, a result that is missing, or a comparison of nothing.

## Running it

On Linux with the cross compilers that `.github/workflows/codegen-gate.yml` installs:

```sh
python3 benchmarks/codegen_commits.py check origin/master   # the commits of this branch
python3 benchmarks/codegen_commits.py check HEAD~           # the last commit
python3 benchmarks/codegen_commits.py check HEAD~ --targets clang-x86_64-v3,gcc-aarch64
python3 benchmarks/codegen_gate.py targets                  # the targets, and what is missing for them
```

It prints the same report. It checks commits, not the working tree. Its results stay in
`build_codegen/`, so that the next run builds only what is new. You can delete that directory.

It takes the targets that it can build. It says which ones it did not judge: a name that changes only
there may still be wrong. An Apple Mac has few of them, so use a Linux container there.

Two commits with the same sources are built once, and all versions in the same directory, so that no
path differs. `benchmarks/codegen_commits.py` has the full list of rules at its top.

## What counts as a change

| Level | Compilers | The code must be |
|---|---|---|
| 1 | Clang: x86-64 (also for v3 and v4), arm64, WebAssembly; clang-cl | identical, except for no-ops inside a function |
| 2 | GCC: x86-64 (also for v3), AArch64, 32-bit Arm, ppc64le, RISC-V, Cortex-M | the same in the loops and in the stack accesses |

What level 2 tolerates is no change. A line that names such a function fails, and the report says why.
At level 2, a different number inside an instruction passes the comparison of the code. Only the bits
show it. The report says where there are no bits to compare.

These are changes too: a constant, a pointer in a table, an alignment, and the binding or the
visibility of a name. A function's clones and its `.cold` part belong to it.

The bits are those of `test_accuracy`, for every target that can run it. On x86-64, it always runs the
AVX2 code (the variant for x86-64-v3), because not every runner of GitHub has AVX-512.

The jobs **bits and tests on ...** also compare the results of the merge base and the head on x86-64
and arm64, with `accuracy.py --bits`. If a commit between them accepts other `[bits]` on one of these,
its job runs `accuracy.py` without `--bits`: the head must not be less accurate. Only the job on x86-64
can cover the bits of the AVX-512 code (x86-64-v4), if its runner has AVX-512.

**Only reported** are

- another order of the functions, which can change the speed ([code-layout.md](code-layout.md)). It
  follows from the code, and nobody can foresee what GCC makes of it;
- other constants near those of a function;
- more than 5% more code.

The time that a build takes is not compared: the versions can come from different computers.

## Which commits it checks

The commits from the merge base to the head, along the first parent. It leaves out

- a commit from before this gate: its parent does not have `benchmarks/codegen_commits.py`;
- a merge commit with the same tree as the merged branch. The commits of that branch are not checked
  here, but in its own pull request.

Any other merge fails, because the gate could not say where its changes come from.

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

- **A function with a new name** needs a line `Codegen-Rename:` in the message of the commit.
  `.github/codegen-renames` has the older names, for comparisons with old versions.
- **A function for eight lanes** has `/8` at the end (`passf8<0>/8`). It is never compared with the
  one for four lanes. The renames see the name without `/8`.
- **Older versions** compiled the functions for eight lanes in a file of their own
  (`pffft_eight.cpp`). The tools read its object as part of `pffft`. Against a newer version, the
  few functions that connected the two files differ or are gone, and so do the calls to them.

## Comparing any two versions

`codegen_gate.py` compares two versions without any commit messages, such as a release and the working
tree. It has the targets, the builds and the comparisons that `codegen_commits.py` uses.

```sh
python3 benchmarks/codegen_gate.py build gate --rev base=master --rev head=. --accuracy \
    --targets clang-x86_64,clang-arm64
python3 benchmarks/codegen_gate.py report gate --pairs base:head
```

`gate/report.md` has a row per target and pair. ❌ marks what fails: a change of data, of names, of
exports, of contraction or of bits. ⚠️ marks what is for review, and fails only with `--strict`: other
code, a local function on one side, another order, more code, a build that takes 25% longer. The script
deletes the folders of its own targets in `gate/`, so keep no files of your own in them.

On a Mac, build both versions yourself and compare the libraries. That covers the code, but not the
constants:

```sh
python3 benchmarks/codegen.py diff --code-only A/libpffft.a B/libpffft.a
```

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

The jobs **C consumers (...)** install the libraries (Release and Debug, static and shared, with and
without link-time optimisation) and use them from a C program: with `find_package`, with
`add_subdirectory`, and with the C compiler alone. To run it yourself (it works in a new directory in
`WORK`):

```sh
cmake -DSRC=. -DWORK=/tmp/consumers -P tests/consumer/check_consumers.cmake
cmake -DSRC=. -DWORK=/tmp/consumers -DCONFIG=Debug -DSHARED=ON -DLTO=ON -P tests/consumer/check_consumers.cmake
```

CMake ignores a `-D` after `-P`.
