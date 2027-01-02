# Source map

How the transforms in `src/` are built: for someone who wants to find their way in the code, or add
a radix, a SIMD backend or a threshold. Each file in `src/fft/` starts with a comment that says what
the file holds, why, and how it works. This page says how the files fit together.
[glossary.md](glossary.md) explains the terms and the names of variables, such as lane, leg, `ido`
and `wa`. [tuning.md](tuning.md) is about the thresholds, [code-layout.md](code-layout.md) about the
machine code.

## Copies

pffft is compiled several times from the same source. Each copy has one **precision** (float is f32,
double is f64) and one set of SIMD instructions.

| Step | File |
|---|---|
| The translation unit of a copy | `src/pffft_f32.cpp` (f32) or `src/pffft_f64.cpp` (f64) |
| The switches of a build, and what follows from the compiler and the target | `src/pffft_config.h` |
| The names of the C functions of the copy | `src/pffft_names.h` |
| The implementation, of the files below | `src/pffft_priv_impl.hpp` |
| The self-test of the copy, a translation unit of its own | `src/selftest/selftest_f32.cpp` or `src/selftest/selftest_f64.cpp` |

Each header in `src/` includes what it uses and compiles alone, for float and the baseline if nothing
else is defined, so that an editor can check it. The tests compile each of them so
(`pffft_headers_alone` in `tests/CMakeLists.txt`). The headers of `src/fft/` are nevertheless parts of
one translation unit per copy: their types follow from the precision and the SIMD instructions of
the copy. Everything that depends on the copy is in an
unnamed namespace, so that the copies do not collide in the linker.

Without runtime dispatch, a library has one copy per precision. With it, there is a **baseline**,
compiled with the compiler's own flags, and one more copy per **variant** and precision:
`src/variants/<architecture>.cmake` lists the variants, and `src/variants/<id>_f32.cpp` is the
translation unit. A setup starts with a pointer to the function table of its copy, through which the
public functions call it. Only pointers and scalars pass between copies.

The public functions that deal with the variants are in `src/dispatch/pffft_dispatch_f32.c` (f32) and
`src/dispatch/pffft_dispatch_f64.c` (f64). Both include `src/dispatch/pffft_dispatch_impl.h`. With runtime
dispatch, these are all functions that make a setup or use one. Without it, they are only
`pffft_new_setup_tuned()`, `pffft_default_variant()`, `pffft_variant_in_use()` and
`pffft_variant_name()`: the copy itself has the others.

A static link takes whole objects. So no object refers to the copies of both precisions: a program
that uses one precision gets no code of the other. The tests `check_one_precision_float` and
`check_one_precision_double` make sure of that.

The self-test (`src/selftest/selftest_simd.hpp`, `selftest_ops.hpp`) checks the SIMD operations of its
copy. It is compiled with the same flags, from the same files with `PFFFT_VALIDATE_ONLY` defined. A variant has `src/variants/selftest_<id>_f32.cpp`, and
`src/selftest/selftest_dispatch_f32.c` and `src/selftest/selftest_dispatch_f64.c` have the public functions
of the self-tests. No other object refers to these: a program that links the static library gets the
self-test only if it calls it. The test `check_no_self_test` makes sure of that.

`src/pffft_common.c` is compiled once. It detects the CPU, reads the table of thresholds
(`src/pffft_tuning.h`) and has the functions that serve both precisions. It refers to no copy.

## Backend and layout

A **backend** is a struct with the operations of one instruction set, one scalar type and one number
of lanes, such as `NeonF32x4`. `src/simd/pf_ops.h` lists the operations. The preprocessor picks the
backend from the compiler's flags (`src/simd/pf_f32.h`, `src/simd/pf_f64.h`), and names it
`PF_OPS`. Without SIMD instructions, the backend is scalar code with four lanes or one lane.

A **layout** (`src/fft/layout.hpp`) is a backend with a number of lanes. All kernels and drivers
are templates of the layout `L`. It gives them the vector type `L::Vec`, the operations `L::Ops`,
and constants for what the layout can do. `SimdLayout<Lanes>` is a layout of the backend that the
preprocessor picked.

| Layout | Lanes | Transforms |
|---|---|---|
| `MainLayout` | 4, or 1 in the one-lane scalar code | all. Long ones are split |
| `EightLayout` | 8: f32 with AVX2 and FMA or with 256-bit registers on RISC-V, f64 with AVX-512 | complex, length a multiple of 64. Long ones are split in f32 on x86-64; the others have a limit. f32 also real, length a multiple of 128, up to a limit, never split |

## What happens in a transform

With *v* lanes, a transform of length *N* is *v* transforms of length *n* = *N*/*v*, which run side
by side: lane *j* holds the values *x*[*j* + *v·m*]. Another step combines the lanes.

| Forward | Backward |
|---|---|
| complex only: separate real and imaginary parts (uninterleave) | **preprocess**: split the spectrum into the lanes; an ordered one is reordered first |
| the passes: a mixed-radix FFT of length *n* on vectors | the passes |
| **finalize**: combine the lanes; an ordered transform then reorders the result | complex only: interleave the real and imaginary parts |

The steps alternate between two arrays, the output and the work array. Neighbouring steps are often
fused into one sweep over the data, because a sweep costs time out of the cache. The one-lane code
has only the passes and the reordering.

The driver chooses the array for the first step by the number of steps, so that the last step writes
the output. In place, that array can be the input. Then one step works in place: the first pass of a
complex transform, finalize or preprocess without the reordering, or with one lane the reordering.
Some transforms have no such step and end with a copy: with four or eight lanes the ordered real
ones, with one lane the complex and the unordered real ones.

The kernels and the code around them are in class templates, most with a file of their own:

| Files in `src/fft/` | Content |
|---|---|
| `api.hpp` | `Api`: the functions of the API for a number of lanes. The C functions of the copy, which choose `MainApi` or `EightApi` |
| `setup.hpp`, `factors.hpp` | `Setup`: the twiddles, the plan and the route of a transform; the order of the factors |
| `direction.hpp` | `Direction`: the C++ name of `pffft_direction_t`, and the sign of a transform |
| `aligned_memory.hpp` | `AlignedMemory`: owns a block of the library's aligned memory |
| `twiddles.hpp` | How the twiddles are computed: `Roots`, one octant of the roots of unity as the table for the others |
| `transform.hpp` | `Transform`: which steps run, and in which array |
| `short_lengths.hpp`, `short_transform.hpp` | the table of the shortest lengths; `ShortTransform`: a function for each of them |
| `passes/passes.hpp` | `Plan`, `Pass`; `Passes`: the loops over the passes of a plan |
| `passes/radix.hpp`, `passes/radix_*.hpp` | `CplxPass<L, P>`, `RealPass<L, P>`: the kernels of radix P |
| `passes/pass_policy.hpp`, `passes/butterflies.hpp` | the flags of a pass; what kernels share |
| `steps/steps_complex.hpp` | `CplxSteps`: finalize, preprocess and zreorder of the complex transforms |
| `steps/steps_real.hpp`, `steps/steps_real4.hpp`, `steps/steps_real8.hpp` | `RealSteps`: finalize, preprocess and zreorder of the real transforms; its interface, and the versions for four and for eight lanes |
| `steps/cplx_block.hpp`, `steps/cplx_block4.hpp`, `steps/cplx_block8.hpp` | `CplxBlock`: a block of the complex finalize and preprocess; its interface, and the versions for four and for eight lanes |
| `steps/reorder.hpp` | `Reorder`: between the internal and the canonical order |
| `steps/pair_access.hpp` | `PairMoves`: the canonical order by pairs of scalars, for the steps that also reorder |
| `split.hpp`, `split_top.hpp` | `Split`, `SplitTop`: transforms that do not fit in the cache |
| `convolution.hpp` | `Convolution`: products of two spectra |
| `named_lengths.hpp`, `named_radices.hpp` | which code a library for named lengths (`PFFFT_LENGTHS`) needs |
| `sizes.hpp`, `math_constants.hpp` | the valid lengths; pi and the square roots, where `math.h` lacks them |

### Setup, plan and route

`Setup::make_setup()` decides everything that does not depend on the data:

- the **factors** of *n* (`factors.hpp`), each 3, 4, 5, 6 or 8, and with one or eight lanes also
  2;
- the **plan**: one `Pass` per factor, with its radix, `l1`, `ido`, twiddles and flags;
- the **route**: which driver runs the transform, and in which array it ends;
- the **functions** of the shortest lengths, if there are any for the plan.

No transform changes the setup.

### Passes and flags

A pass of radix *p* combines *p* inputs at a time. `l1` is the product of the factors before it,
`ido` that of the factors after it. The pass structs pick a kernel, a function out of line, by the
**flags** of the pass:

| Flag | The kernel |
|---|---|
| `PASS_PREFETCH` | prefetches its output, with a SIMD backend that can (x86) |
| `PASS_PREFETCH_IF_FIRST` | the same in the first pass of a backward real transform, which prefetches from half the threshold on |
| `PASS_WHOLE_LINES` | stores whole 64-byte lines. With eight lanes, the forward radix-8 pass of real transforms also loads them whole |
| `PASS_TWO_ROWS` | holds two rows of four lanes per 256-bit register. Only a library with `PFFFT_ALL_KERNELS` has such kernels |
| `PASS_RE_IM_4`, `PASS_RE_IM_6`, `PASS_RE_IM_8` | holds each element [re, im] in a 256-bit register, in the last complex pass of this radix |

`Setup::pass_flags()` compares the size of the array with the thresholds of the tuning. All kernels of
a pass give the same bits. `with_flags()` makes the flags a template argument, so a kernel does not
test them in its loops. A library leaves out most of the kernels that the thresholds choose on no
CPU (`chosen_kernels.hpp`, [tuning.md](tuning.md#kernels-that-no-cpu-chooses)).

### The shortest transforms

A short transform spends much of its time around the arithmetic: in the calls of the kernels, at the
start and the end of their loops, and in loads that wait for stores. So on some targets the shortest
lengths have a function of their own per direction (`short_transform.hpp`). `ShortPlan` has the plan
of such a length as constants, and the compiler inlines all steps and unrolls most loops.

- The functions contain no arithmetic of their own. They call the `body` functions of the kernels and
  of the steps, so the results have the bits of the general code
  ([except](accuracy.md#contraction) with GCC's default `-ffp-contract=fast`).
- The table in `short_lengths.hpp` says which lengths have functions on which target. The other
  targets have none, and no code for them.
- `find_short_functions()` compares the plan of a new setup with that of the function. So a setup
  runs the general code if its tuning leads to other factors, to a split, to prefetches, to
  whole-line stores, or to four lanes where the function has eight.
- A function reads all of its input before it writes the output. So it also works in place. It has
  its arrays on the stack and does not use the work array.

`tests/test_short_transforms.c` compares the functions with the general code.

### Split transforms

In a transform that does not fit in the cache, every pass would go through memory. So the drivers in
`split.hpp` transform one block of the array at a time. A pass of radix *p* at the top divides the
array into *p* blocks. A block that is still larger than the threshold (`split_max_real`,
`split_max_complex`) is divided again, as long as at least two passes are left for its own blocks:
each division is a **level**. The blocks at the end are the **leaf blocks**. The elements are put in
order in one sweep for all levels together (**composed**), or in one sweep per level
(`split_level_sweeps_min_real`, `_complex`). `SplitTop` fuses the top pass of a complex transform
with the step before it. The build option `PFFFT_DISABLE_LONG_TRANSFORMS` leaves all this out
(`long_transform_code` in `pffft_config.h`). The results have the same bits as without the split,
with one exception:

**Radix 8 at the top.** On x86-64 with AVX2, a split complex transform can begin with one or more
passes of radix 8 (`split_radix8_min_complex`, [tuning.md](tuning.md)). `Split::split_factors()`
chooses the factors then, and not `factorize_complex()`. The blocks are smaller, or the transform
has fewer levels. The other factors change the last bits. This is a second kind of radix-8 pass: it
has twiddles, and is part of `SplitTop`. `CplxPass<L, 8>` has none and can only be the last pass.

### A library for named lengths

With the build option `PFFFT_LENGTHS`, the library has only the lengths of a list. All decisions at
run time stay as they are, but the compiler knows their possible results. It factorizes the named
lengths, and the code for the other results is left out:

- `named_needs()` says whether a layout has real, complex and split transforms. The members
  `has_real`, `has_complex` and `has_split` of `layout.hpp` follow it.
- `NamedRadices` has the radices of the named lengths. The code that chooses the kernel of a pass
  reads it.
- `long_transform_code` in `pffft_config.h` is false if all arrays are small. The thresholds are then
  constants (`fixed_thresholds`).

The kernels do not know about the option. In a library for all lengths, these constants say that
everything is needed. [tuning.md](tuning.md#a-library-for-named-lengths) describes the limits.

## How to add ...

After each of these, run the tests, and see [benchmarks/README.md](../benchmarks/README.md) for the
measurements.

### a radix

1. Write the specialisations `CplxPass<L, P>` and `RealPass<L, P>`, with the functions that
   `radix.hpp` lists. Include a new file in `src/fft/passes/passes.hpp`, and add it to
   `PFFFT_FFT_HEADERS` in `CMakeLists.txt`.
2. Add P to the lists of `CplxPassRadices` in `radix.hpp`: one for four lanes, one for the others.
3. Let `factorize_real()` and `factorize_complex()` in `factors.hpp` use it. For a new prime factor,
   also change `RadixCounts` there and `has_valid_factors()` in `sizes.hpp`, and the lengths that
   `pffft.h` and `pffft_double.h` describe.
4. `tests/test_fft_factors.c` tests the lengths, `tests/test_twiddles.cpp` the twiddles.
   [accuracy.md](accuracy.md) says how to test the results: a change of the factors changes their
   last bits.

Optional: `SplitTop` and `Split::SplitSweepRadices` list the radices of their fused sweeps. Other
radices run without the fusion.

### a SIMD backend

1. Write a header in `src/simd/` with a struct of the operations. Start from
   `src/simd/pf_wasm_f32.h`, a short one, and `src/simd/pf_ops.h`, the description. The header
   defines `PF_OPS`, `SIMD_SZ` and `VARCH`, the name of the backend. It is empty if the compiler's
   flags do not have the instructions.
2. Add a condition on the compiler's flags to `src/simd/pf_f32.h` or `src/simd/pf_f64.h`, which
   include one backend, and add the header to the lists in `CMakeLists.txt`.
3. If the backend needs compiler flags, add them in `cmake/target_optimizations.cmake`. For runtime
   dispatch, add a line to `src/variants/<architecture>.cmake`, two sources per precision (the
   variant and its self-test), and the bits of the CPU features to `src/cpu_features/`. The comment
   in `src/variants/x86_64.cmake` describes a line.
4. `test_pffft --test-simd` tests the operations. `tests/test_pffft_align16.c` has the
   alignment that a backend needs. Describe that in `pffft.h` or `pffft_double.h` too.

### a threshold

1. Add a field at the end of `pffft_tuning_t` in `include/pffft/pffft_types.h`: callers may have
   been compiled with the older, shorter struct.
2. Add a column to `tuning_row` in `src/pffft_tuning.h`, a value to each row and to each list of
   thresholds that rows share, and the line that copies it to `pffft_priv_cpu_tuning()` in
   `src/pffft_common.c`.
3. Use it when the setup is made (`Setup::kind_of()`). A flag of the passes goes into
   `pass_policy.hpp` and `Setup::pass_flags()`.
4. Let the benchmarks change it: `bench_tuning` in `benchmarks/bench.h`, the option `--tune`
   (`benchmarks/accuracy.c`, `benchmarks/engines.c`) and `THRESHOLDS` in `benchmarks/tune.py`.
   `tune.py --selftest` fails if one of them does not know the field.
5. Say in [tuning.md](tuning.md) what it does and which measurements its values come from.

If the value of an existing threshold changes, a CPU can need a kernel that the library leaves out.
`tests/test_tuning_table.c` finds that for x86.
