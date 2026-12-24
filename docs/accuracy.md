# Accuracy checks

How pffft's accuracy is checked during development: the tool, what it
measures, and how its tolerances were set. Which check a change needs, and on
which platform, is in AGENTS.md (Accuracy checks).

A change that alters the arithmetic (FMA placement, another radix order, other
twiddles) need not give master's bits, but it must not be less accurate; a
change that only moves data must give master's bits. `accuracy.py` checks
either:

```sh
python3 benchmarks/accuracy.py master .                  # this computer
python3 benchmarks/accuracy.py master . --bits           # the same bits as master (fast)
python3 benchmarks/accuracy.py master . --target rosetta # x86 SSE/AVX/FMA under Rosetta (Apple arm64)
python3 benchmarks/accuracy.py master . -v               # every length, not only the flagged ones
```

`--tune B=variant=K` checks one SIMD variant of a build with runtime dispatch
(see "SIMD variants" below).

It builds each revision twice as a shared library, as configured by default
and as a split library whose setups split every array of more than 1 KiB into
blocks (the tuning `split=1k`, see `bench_fft --tune`; revisions from before
the tuning are built with `PFFFT_SPLIT_MAX=1024`), and runs
`bench_fft --accuracy` on all four with the same random
inputs (uniform in [-1, 1), rounded to the precision): by default the powers
of two and 3, 5, 9 and 15 times them from 16 to 2^22, and the picked lengths,
with as many inputs per length as make 16384 points (one from n = 16384 up).
Per library and case it measures, against an exact transform,

- `fwd`: the relative RMS error of `pffft_transform_ordered` forward on a
  random signal, pooled over the inputs: sqrt(Σ|y − ref|² / Σ|ref|²);
- `bwd`: the same backward, on a random spectrum (any values in the ordered
  layout are a valid one), against the unscaled inverse transform;
- `rt`: the round trip, backward(forward(x)) / n against x, shown but not
  judged: the backward pass uses the forward pass's twiddles conjugated, so
  their errors largely cancel in it;

and it checks bit for bit, within each build, the ordered transform in place
against out of place (both directions; also the unordered transform, both
directions), and the ordered transform against `pffft_transform` +
`pffft_zreorder` (both directions). It fails if

- one of those checks fails, or an error of one input exceeds 2e-6 (f32) or
  5e-15 (f64), about ten times what pffft gives;
- a result holds a NaN or an infinity, or a value that the call did not write
  (the arrays hold NaN before each call), or an error is missing or not finite;
- a library makes no setup for a length that its `pffft_is_valid_size()` takes;
- the split build of a revision differs from its default build in one bit;
- B's error over A's exceeds 1.05 at one case (`--case-tol`), or its
  geometric mean over the lengths of a precision and kind exceeds 1.01
  (`--class-tol`), for `fwd` or `bwd`;
- with `--bits`, B differs from A in one bit (then no errors are measured);
- a case (precision, kind, length) is missing on one side: A and B, and each
  split library and its default one, must have measured the same cases.
  `--common` judges the cases that both sides have and only prints the
  others, for revisions that take different lengths or were built with
  different precisions;
- a library measured no case, or A and B have no case in common.

**Contraction.** The bitwise checks within a build (in place against out of
place, ordered against reordered) hold where the compiler does not fuse a
multiply and an add across statements. pffft's CMake builds the kernels
(C++) with contraction within one expression only: GCC with
`-ffp-contract=on`, Clang and clang-cl by their default. Inlining cannot
change what that fuses (Clang 18 for aarch64, scalar and NEON, kept every bit
on the cases below; GCC 14 for aarch64 and x86-64, with its x86-64-v3
variant, kept them on test_accuracy's lengths). GCC 14 and later fuse
`a*b+c` written in one expression, as Clang does, and give Clang's bits
(GCC 14 and Clang 18 for aarch64: every case of test_accuracy); earlier GCC
takes `on` as `off` and fuses nothing, as GCC did for pffft's C sources
(`-std=c99`). Of the transforms, that changes the last bits of the real ones
(the scalar edge terms of their pre- and postprocessing), at an error 0.05%
lower on average. The exception is
GCC for 64-bit RISC-V, where CMake adds `-ffp-contract=fast` (for the RVV
code): there the checks held on every case measured (GCC 14 for rv64gc
under qemu, without V, so the four-lane scalar code: the default lengths,
and complex and real lengths 2048 to 1310720 split at every threshold from
1 KiB to 64 KiB). A build that contracts across statements, such as
`-ffp-contract=fast`, `-ffast-math`, or GCC in a GNU C mode (`-std=gnu99`,
GCC's default) outside pffft's CMake, may compute the same transform with
other bits in place than out of place, as the compiler may fuse a function
inlined in one path differently from the other. Measured: GCC 14 for
aarch64 with `-DPFFFT_USE_SIMD=OFF -ffp-contract=fast` differs in the
complex forward transform in place (single precision at 4 of the 23
lengths, double at 6 or 7 by GCC 14 release), and in the split complex backward transform in
place in single precision at every length that splits, at every threshold; Apple clang with the same
flags differs at most cases. The NEON code with `-ffp-contract=fast` kept
every bit. The errors stay those of the build; only the two paths' bits
part.

## SIMD variants

A build with runtime dispatch carries several SIMD variants of the code and
picks the best one the CPU runs; `--tune B=variant=K` makes B's setups run
variant K instead (`bench_fft --tune`), and bench_fft refuses to start if
B's library does not have K or this CPU cannot run it. The report gives the
variant each library ran per precision, and the gate fails if one ran
another than it was forced to.
Every variant is checked on its own:

```sh
# variant 1, the baseline: the bits of master's default build
python3 benchmarks/accuracy.py master . --bits --cmake "*=-DTARGET_C_ARCH=none" --tune B=variant=1
# variant 2 (x86-64-v3): the bits of master built for x86-64-v3
python3 benchmarks/accuracy.py master . --bits --no-split --cmake A=-DTARGET_C_ARCH=x86-64-v3 \
    --cmake B=-DTARGET_C_ARCH=none --tune B=variant=2
# variant 3 (x86-64-v4, double only, on a CPU with AVX512-VBMI2)
python3 benchmarks/accuracy.py master . --bits --no-split --prec f64 --cmake A=-DTARGET_C_ARCH=x86-64-v4 \
    --cmake B=-DTARGET_C_ARCH=none --tune B=variant=3
# the whole gate, once per variant K, against master's default build (for 2 and 3: --no-split; for 3: --prec f64)
python3 benchmarks/accuracy.py master . --cmake "*=-DTARGET_C_ARCH=none" --tune B=variant=K
```

Variants 2 and 3 run complex transforms with eight lanes (float and double),
so their checks need `--no-split` ([Eight lanes](#eight-lanes)).

A variant is compiled with the flags of a non-dispatch build (the baseline
with the compiler's default ones), so against master built with the same
flags it only moves data: `--bits`. Against master's default build, a
variant with other instructions (FMA) can change the bits, and the full gate
judges its accuracy. `TARGET_C_ARCH=none` is needed for B because a build
for one architecture has no variants, and this computer's target builds for
its own CPU (`native`; under Rosetta `haswell`): the `--cmake` arguments come
last and win. With clang-cl the x86-64-v3 build of master is
`-DTARGET_C_ARCH=AVX2`, the x86-64-v4 one `-DTARGET_C_ARCH=AVX512`; under
Rosetta add `--target rosetta` (variant 2 only: Rosetta has no AVX-512).

## Eight lanes

On x86-64, complex setups whose length is a multiple of 64 run with eight
lanes, in single precision with AVX2 and FMA and in double precision with
AVX-512, up to the tuning's `eight_lanes_max_complex` bytes and never in a
split transform (README, "Thresholds chosen for the CPU"). They compute in
another order (a radix-8 step across the lanes where four lanes have a
radix-4 one, and another plan of the passes), so their bits differ from
four lanes'. The split library's setups (`split=1k`) run eight lanes only up
to 1 KiB, so for longer lengths its bits differ from the default build's;
check a build with eight lanes with `--no-split`, and the four-lane code
(`eight=0`) bit for bit, split included:

```sh
python3 benchmarks/accuracy.py master . --no-split --xform cplx   # eight lanes against master's four
python3 benchmarks/accuracy.py master . --bits --tune B=eight=0   # four lanes: master's bits
```

Measured this way on 95 complex lengths up to 2^22, on a Xeon 6975P-C (gcc)
and a Xeon Platinum 8573C (MSVC, AVX-512): the geometric mean of eight
lanes' error over four lanes' was 0.996 in single precision and 0.997 and
1.000 in double precision, the largest of a length 1.018 (single) and
1.029 (double); with `eight=0` both gave master's bits.

Within one lane count the bitwise checks hold as before: in place or not,
ordered or reordered. A build for a CPU without them (any build for Arm,
32-bit x86, an x86-64 baseline) computes as before.

## The reference

The exact transform is a mixed-radix FFT in double-double arithmetic (about
106 bits; accuracy.c), with twiddles from an exact integer reduction of the
angle and sine and cosine from their series. Against a DFT computed with
mpmath at 60 digits its error is about 1e-32, far below pffft's in both
precisions. Another FFT library in double precision would not do as the
reference for f64: its error is the size of pffft's and correlated with it
(PocketFFT and pffft both descend from FFTPACK), so the distance between the
two rewards resembling it rather than being accurate.

## Calibration

Pooled over this many points the ratios are stable. On the M2, 3c480ca
(explicit FMA in the radix-3/5 codelets) against its parent changed the bits
of half the cases, but no ratio by more than 0.7% (and all class means were
slightly better). #128 (complex radix-8 last pass) left f64 complex 2.9% more
accurate on average, and f32 complex 2400 5.4% less accurate. #133 (real
radix-8 and complex radix-6 last passes) cost no accuracy in real transforms
but made complex ones with a radix-6 pass (3 · 2^k and 9 · 2^k) up to 34%
less accurate (f64) and 21% (f32), through the error of the twiddles, which
the new factor order exposed. The gate flags both. `accuracy.py X X` must pass
with every case bit for bit equal. A full run took 1 minute 50 on the M2 and
3 minutes 30 under Rosetta, builds included, a `--bits` run 30 seconds.

## bench_fft --accuracy

`bench_fft --accuracy` alone checks the pffft built into it (or `--lib`
libraries): `--seeds K` (at least K · 4096 points per case), `--bits-only`
(no errors, only the checks and the hashes), `--sizes`, `--prec`, `--xform`
as for timing, and `--csv` for one row per library and case:

```
engine,prec,xform,n,inputs,fwd,bwd,rt,fwd_max,bwd_max,rt_max,checks,hash_fwd,hash_bwd,hash_un,simd
pffft,f32,real,128,128,8.5787e-08,8.3491e-08,1.2082e-07,1.0910e-07,1.0135e-07,1.4905e-07,,0f1d75158843c1df,5d6170b2a50bfe1d,7e2e36ab01847efa,NEON
```

`_max` is the largest error of one input; `checks` lists the failed checks;
the hashes cover the ordered forward, the ordered backward and the unordered
forward results of all inputs; `simd` is the SIMD variant the setups ran.
The header lines `# simd LABEL PREC:` list each library's variants by
number and the one it runs by default (`bench_fft --list` prints them too).


`ctest` runs `test_accuracy` and `test_accuracy_split` (tests/test_accuracy.c:
the same measures with accuracy.c, built with the tests rather than the
benchmarks, the second as `test_accuracy --split`, whose setups split every
array of more than 1 KiB) on lengths of every kind of pass up to 4096, in under a second.
CI runs them on every backend it builds, emulators included.
