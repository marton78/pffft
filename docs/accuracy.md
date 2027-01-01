# Accuracy checks

This page is for someone who changes the arithmetic of pffft or the way the data moves.
`benchmarks/accuracy.py` compares two versions of pffft on the same random inputs.

- A change that only moves data has to give **the same bits** (`--bits`).
- A change of the arithmetic, such as another place of an FMA, another order of the radices or other
  twiddles, may change the bits. But it must not be **less accurate**.

Which check a change needs, and on which platform, is in [AGENTS.md](../AGENTS.md).

- [Commands](#commands)
- [What the tool measures](#what-the-tool-measures)
- [When the check fails](#when-the-check-fails)
- [SIMD variants](#simd-variants)
- [Eight lanes](#eight-lanes)
- [Contraction](#contraction)
- [The twiddles](#the-twiddles)
- [The reference](#the-reference)
- [The tolerances](#the-tolerances)
- [Without a second version](#without-a-second-version)

## Commands

```sh
python3 benchmarks/accuracy.py master .                  # on this computer
python3 benchmarks/accuracy.py master . --bits           # the same bits as master, much faster
python3 benchmarks/accuracy.py master . --target rosetta --tune '*=eight=0'   # x86-64 under Rosetta, on an Apple Mac
python3 benchmarks/accuracy.py master . -v               # print every length, not only the bad ones
```

**On x86-64 with AVX2, and on RISC-V with 256-bit registers, check four and eight lanes separately**
([Eight lanes](#eight-lanes)).
Without `--tune '*=eight=0'` or `--no-split`, the check fails there: the split library gives other
bits.

**Both sides have to run the same kind of code.** Otherwise the tool compares, for example, AVX2
with SSE2, or eight lanes with four. So give `--cmake` and `--tune` to both sides with `*=`, unless
the difference is what you want to test. The report names the SIMD variant that each library ran.

## What the tool measures

The tool builds each version twice: as configured by default, and as a "split" library. The setups
of the split library cut arrays of more than 1 KiB into blocks (the tuning `split=1k`). So the
code for long transforms also runs at short lengths. Then `bench_fft --accuracy` runs all four
libraries.

The inputs are random numbers in [-1, 1). The lengths are the powers of two from 16 to 2^22, 3, 5, 9
and 15 times powers of two, and some more. Each length gets as many inputs as make 16384 points.

| Value | Meaning |
|---|---|
| `fwd` | relative RMS error of the ordered forward transform, over all inputs: sqrt(Σ\|y − ref\|² / Σ\|ref\|²) |
| `bwd` | the same for the backward transform of a random spectrum |
| `rt` | the round trip: backward(forward(x)) / n against x |

`rt` is shown but not judged. The backward transform uses the same twiddles, conjugated, so their
errors largely cancel.

## When the check fails

Within one library:

- A transform in place gives other bits than the same transform out of place.
- The ordered transform gives other bits than `pffft_transform` and `pffft_zreorder`.
- The error of one input is larger than 2e-6 (float) or 5e-15 (double). That is about ten times the
  usual error.
- A result is NaN or infinite, or the call did not write it.
- A length is valid for `pffft_is_valid_size()`, but there is no setup for it.
- The library ran another SIMD variant than `--tune` asked for.

Between the libraries:

- The split library gives other bits than the default library of the same version.
- The error of B is more than 1.05 times the error of A at one length (`--case-tol`), or more than
  1.01 times on average over the lengths of a precision and kind (`--class-tol`).
- With `--bits`: B gives other bits than A. The tool measures no errors then.
- One side did not measure a case that the other side measured. `--common` allows this, for versions
  that take different lengths.

## SIMD variants

A build with runtime dispatch has several SIMD variants, and `--tune` selects one of them. Such a
build needs `TARGET_C_ARCH=none`, because the tool builds for this computer's CPU otherwise.

```sh
# One variant K, against the same variant of master: the same bits, or the same accuracy
python3 benchmarks/accuracy.py master . --bits --cmake '*=-DTARGET_C_ARCH=none' --tune '*=variant=1'
python3 benchmarks/accuracy.py master . --cmake '*=-DTARGET_C_ARCH=none' --tune '*=variant=1'

# Variant 2 (x86-64-v3) against a build for x86-64-v3 only
python3 benchmarks/accuracy.py master . --bits --no-split --cmake A=-DTARGET_C_ARCH=x86-64-v3 \
    --cmake B=-DTARGET_C_ARCH=none --tune B=variant=2

# Variant 3 (x86-64-v4, double only) against a build for x86-64-v4 only
python3 benchmarks/accuracy.py master . --bits --no-split --prec f64 --cmake A=-DTARGET_C_ARCH=x86-64-v4 \
    --cmake B=-DTARGET_C_ARCH=none --tune B=variant=3
```

On an Apple Mac, add `--target rosetta` for variants 1 and 2 of x86-64.

Variant 1 is the baseline. Variants 2 and 3 can use eight lanes, so their checks need `--no-split`
([Eight lanes](#eight-lanes)). Variant 3 needs `--prec f64` and a CPU with AVX-512 VBMI2, which
Rosetta does not emulate. The names for clang-cl are `-DTARGET_C_ARCH=AVX2` and
`-DTARGET_C_ARCH=AVX512`. `bench_fft --list` prints the variants of a library and their numbers.

A variant is compiled with the flags of a build for that CPU alone. So the last two comparisons have
to give the same bits.

## Eight lanes

On x86-64 and on RISC-V with 256-bit registers, some transforms use eight lanes: complex ones, and in
single precision also real ones ([tuning.md](tuning.md) has the conditions). They compute in another
order than four lanes, so their bits differ. Split transforms always use four lanes, except complex
ones in f32 on x86-64. So the split library gives other bits than the default library at these
lengths, and the comparison between the two fails. Check the two kinds of code separately:

```sh
# The four-lane code, split transforms included
python3 benchmarks/accuracy.py master . --bits --tune '*=eight=0,radix8=never'
# The eight-lane code. split=never keeps the number of lanes the same if the split limits differ
python3 benchmarks/accuracy.py master . --bits --no-split --tune '*=split=never'
# The split transforms with eight lanes (complex f32 on x86-64) give the bits of the ones that are not split
python3 benchmarks/accuracy.py . . --bits --prec f32 --xform cplx --tune '*=split=never,radix8=never'
# The accuracy of eight lanes against four lanes, in one version
python3 benchmarks/accuracy.py . . --no-split --tune A=eight=0
```

In double precision, `--xform cplx` saves time in the last two: no real transform has eight lanes
there.

Eight lanes are as accurate as four. Over 95 complex lengths up to 2^22, the error was 0.996 times
(float) and 0.997 to 1.000 times (double) that of four lanes on average, and at most 1.029 times at
one length (Xeon 6975P-C and Xeon Platinum 8573C). Over 80 real float lengths up to 2^20 on RISC-V,
it was 0.999 to 1.000 times on average, and at most 1.039 times (GCC 14 and Clang 19, under QEMU).
Of these lengths, 60 have eight lanes. Over 90 real float lengths on x86-64, of which 50 have eight
lanes, it was 0.999 to 1.003 times on average, and at most 1.051 times (Clang, under Rosetta). Three
choices in the code keep it so:

- The 8x8 blocks fuse the products by 1/√2 into the additions (`cplx_block8.hpp`). Without this,
  some lengths were 3 to 5% less accurate than with four lanes.
- The radix-8 pass does the same with eight lanes (`CplxPass<L, 8>::fused`). At the powers of 4,
  eight lanes have this pass and four lanes do not.
- If the factors have a 3 and a 4 but no 2, one 4 becomes two 2s, so that the last pass has radix 6
  (`factorize_complex()` in `factors.hpp`). Without this, such lengths were up to 6% less accurate
  (f64, 1920 points).

## Split transforms with a radix 8

On x86-64 with AVX2, split complex transforms can begin with radix 8
(`split_radix8_min_complex`, [tuning.md](tuning.md#radix-8-in-split-transforms-split_radix8_min_complex)).
Then they have other factors than without the split, and other bits. So the split library fails its
check against the default library, unless `radix8=never` is in `--tune`. The accuracy is a check of
its own:

```sh
# The accuracy with radix 8 against the same split without it, in one version
python3 benchmarks/accuracy.py . . --no-split --xform cplx --tune A=split=256k,radix8=never \
    --tune B=split=256k,radix8=0
```

Radix 8 is as accurate as the other radices. Over 95 complex lengths up to 2^22, split above 256 KiB,
the error was 1.001 to 1.003 times (float) and 0.998 to 1.000 times (double) that without it on
average. At one length it was at most 1.020 times (float) and 1.044 times (double) that (Clang, under
Rosetta). With blocks of 1 KiB, which no CPU uses, up to half of the passes have radix 8. Then two
lengths in double precision fail this check (7680 and 4194304 points): their error is 4 to 6% larger
in one direction, and up to 12% larger forward and backward.

## Contraction

A compiler may fuse a multiplication and an addition into one FMA instruction. If it does so across
statements, it can fuse the same function differently in two places. Then a transform in place gives
other bits than out of place. Both results are equally accurate, but the checks within one library
fail.

pffft's CMake build allows contraction only within one expression: `-ffp-contract=on` for GCC, the
default for Clang. Inlining cannot change what this fuses. GCC before 14 takes `on` as `off` and
fuses nothing, so its bits differ from those of newer versions.

- **Exception:** for 64-bit RISC-V with GCC, CMake sets `-ffp-contract=fast`. The checks held on
  every case measured there (GCC 14, scalar code, under QEMU).
- **Other build systems:** GCC compiles C++ with `-ffp-contract=fast` unless told otherwise. With
  this option or `-ffast-math`, the checks can fail. With GCC 14 for AArch64, those of the scalar
  complex transforms did. The [shortest transforms](tuning.md#the-shortest-transforms) then have
  other bits than the general code at some lengths, such as real 64 (GCC 14 for x86-64, GCC 15 for
  AArch64).

## The twiddles

`Roots` in `src/fft/twiddles.hpp` reduces each angle exactly, with integers, to one of at most pi/4,
before it computes the cosine and the sine. Up to eight angles have the same reduced one, so most
values are computed once for all of them. The shorter form `cos(m*(2*pi/n))` has errors of several
ulps, and they add up over the passes. The error of an f64 complex transform of 98304 points was
7.0e-16 with that form, and is 2.7e-16 with the exact one.

## The reference

The reference is a mixed-radix FFT in double-double arithmetic, with about 106 bits
(`benchmarks/accuracy.c`). Its error is about 1e-32, measured against a DFT with 60 digits in
mpmath.

Another FFT library in double precision is no reference. Its error is as large as pffft's, and can
be similar to it: PocketFFT and pffft both descend from FFTPACK. Such a comparison would reward
being similar, not being accurate.

## The tolerances

An arithmetic change with no real effect on the accuracy moved the ratio by at most 0.7%, although
it changed the bits of half the cases. Real changes were larger: one made a length 5% less accurate,
and another order of the radices made some lengths up to 34% less accurate. The limits of 1.05 for
one length and 1.01 for the average lie between the two.

To test the tool itself, compare a version with itself: `accuracy.py . . --bits` has to pass.

## Without a second version

`bench_fft --accuracy` checks the pffft built into it, or the libraries given with `--lib`. `--seeds
K` sets the number of inputs (at least K · 4096 points per length), `--bits-only` skips the errors,
and `--csv` prints a row per library and case:

```
engine,prec,xform,n,inputs,fwd,bwd,rt,fwd_max,bwd_max,rt_max,checks,hash_fwd,hash_bwd,hash_un,simd
pffft,f32,real,128,128,8.5787e-08,8.3491e-08,1.2082e-07,1.0910e-07,1.0135e-07,1.4905e-07,,0f1d75158843c1df,5d6170b2a50bfe1d,7e2e36ab01847efa,NEON
```

`_max` is the largest error of one input, and `checks` lists the checks that failed. The hashes
cover the results of all inputs: ordered forward, ordered backward and unordered forward.

`ctest` runs the same measures as `test_accuracy` and `test_accuracy_split`, at lengths up to 4096,
in under a second. CI does so on every platform.
