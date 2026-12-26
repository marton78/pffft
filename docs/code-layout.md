# Code layout

How the speed of pffft depends on where its code lies in memory, how to tell
that from the effect of a change, and what is known about it per CPU. Which
check a loss needs is in AGENTS.md (Thresholds that depend on the CPU, "Code
layout").

## Why

The same instructions can run at different speeds at different addresses.
The decoders and op caches of a CPU work on 32- and 64-byte blocks of code,
so where a loop starts in such a block decides how many cycles each of its
iterations takes to fetch. The branch predictors index their tables by
address bits. A change to pffft moves all the code after it, so a comparison
of two revisions mixes two things: what the change does, and where it put the
code.

For short transforms the second part can dominate. pffft's master, built
eight times with its code moved by a pad (below), and nothing else changed:

| machine | compiler | band: max over the cases (case) | median over the cases |
|---|---|---|---|
| AMD EPYC 7763 (Zen 3) | MSVC 19.52 | 16% (f64 real 64) | 1.4% |
| AMD EPYC 7763 (Zen 3) | GCC 15.2 | 12% (f32 real 128) | 0.5% |
| Arm Neoverse N2 | GCC 15.2 | 6% (f32 real 64) | 0.2% |
| Intel Core i7-8700B | Clang 21 | 5% (f32 complex 32) | 0.5% |
| AMD EPYC 9V45 (Zen 4) | GCC 15.2 | 4% (f64 real 256) | 0.4% |
| Microsoft Cobalt 100 | MSVC 19.52 | 4% (f32 real 64) | 0.2% |
| Raspberry Pi 2 (Cortex-A7) | GCC 8 | 2% (f64 complex 2400) | 0.3% |
| AMD EPYC 9V74 | GCC 15.2 | 2% (f64 complex 96) | 0.2% |
| Apple M2 | Clang 21 | 2% (f64 real 64) | 0.0% |
| Intel Xeon 6975P-C | GCC 15.2 | 1% (f64 real 512) | 0.2% |
| Intel Xeon Platinum 8573C | MSVC 19.52 | 1% (f64 real 128) | 0.2% |
| iPhone 11 Pro (A13) | Clang 21 | 0.2% (f32 complex 512) | 0.0% |

The band of a case is how far the speed of the same code moves over eight
layouts (max - min, counting at each layout only what two copies of the
library agree on), for n = 32 to 2400, both precisions, real and complex
(November 2026, `build_bench_cache/layout/table.md`). Longer transforms,
which spend their time on memory, move far less.

So on the EPYC 7763, the N2 and the i7, a comparison of two builds says little
about a short transform below 5 to 15%: a loss of #140 on the 7763 of 9.4% at
f64 real 128 lies inside master's own band of 7%, and the "-19.6% at f32 real
64" of #135 inside 8%. On the recent Intel and Apple cores a single comparison
is fine. And the other way round: a loss that one calls layout without
evidence may be real: one of #140's was, and is fixed in PR #141 (below).

## The tool

```sh
python3 benchmarks/compare_many.py master . --pads spread --sizes 32,64,96,128,160,256,480,512,1024 -o cmp.csv
python3 benchmarks/compare_many.py master m2=master --pads spread ...    # the noise at matched layouts
python3 benchmarks/compare_many.py --report cmp.csv                      # the report of a saved run
python3 benchmarks/layout.py diff cmp.csv.libs/master+0.dylib cmp.csv.libs/.+0.dylib   # what the change changed
```

`compare_many.py --pads LIST` builds every revision once per pad and loads
them all into one bench_fft, which measures them batch by batch in random
order (as compare.py does for two). `--pads spread` is 0, 176, 400, 720, 928,
1264, 1600 and 1888 bytes: every multiple of 16 modulo 128 once, and the
bits above (128 to 1024) varied too. Pads of 4096 or more would add nothing,
as the loader puts a library at an address that is a multiple of the page.
Two revisions times eight pads are the 16 libraries that bench_fft loads at
most.

**The pad** comes from `benchmarks/layout_pad.cmake`, which compare_many.py
gives to the revision's own CMake as its project include, so that it works on
any revision without touching its sources:

- GCC and Clang: a header forced into the first C or C++ file of the library
  (`src/pffft.cpp` since the kernels are C++), whose top-level asm puts the
  pad's bytes at the start of its code section.
  Everything after it, in this object and those linked after it, moves by the
  pad. With `-ffunction-sections` (as the Android NDK builds), the object's
  `.text` would hold only the pad, which `--gc-sections` drops: there the pad
  gets a section of its own, first in its object, marked to be retained.
- MSVC: one more object, first in the library, with a function of that many
  bytes of no-ops in section `.text$a`, which the linker puts in front of all
  objects' code (`.text$mn`). x64 functions start with a 2-byte instruction
  (66 90), so that the function is pad - 3 one-byte no-ops and a return.
- clang-cl (`-T ClangCL`): the same object, but its function stays in
  `.text`, where clang-cl puts all code. `.text` sorts before any
  `.text$...`, so a pad in `.text$a` would land after the code and move
  nothing; in `.text` the linker (lld-link) keeps the order of the objects,
  and the pad's object is the first. Visual Studio gives lld-link no `/MAP`
  from the project's map settings, so the map is asked for in lower case
  (`/map:`), which CMake passes on as it is; `layout.py` takes every symbol
  in a section of code from lld-link's map, which marks no functions.

Both had to be code inside the code section. A pad of data went to a section
of its own with MSVC, and nothing moved; a pad as an object of its own was
rounded by GCC to the alignment of the next object's code section (32 or 64
bytes), so that the kernels never moved within the 64-byte blocks.

With a pad of 0 the library is the plain build. The objects of pffft are the
same at every pad: `layout.py diff` finds the functions equal, but for the
addresses in the jump tables that MSVC keeps in the code section after some
functions, which it cannot tell from code.
The run reads where the functions went (nm, or the map that MSVC's linker
writes; on macOS the linker writes a map too, for the object of each static
function, which a Mach-O library does not keep) and prints how far each pad
moved them, warns if a pad moved nothing, moved nothing of one copy of the
code (below) or repeated another pad's layout. After the run it says per
revision and precision how many offsets modulo 64 the kernels of the short
transforms took over the pads, in the copy of the code that ran, and whether
the two revisions' kernels took the same ones.

**What the pads sample** depends on the compiler:

- MSVC, clang-cl and Clang move every function by the pad: each kernel takes
  four offsets modulo 64.
- GCC aligns functions and loops to 32 or 64 bytes for many CPUs where that
  skips few bytes (`.p2align 5,,15`), and so takes up part of each pad. On the
  N2 most kernels took two offsets, with GCC 15.2 on x86 three quarters of
  them only one: there the pads hardly sample the layouts. (These counts
  left out the kernels that GCC compiles as clones, `rfftf1_ps.isra.0` and
  the like: rfftf1_ps, rfftb1_ps, cfftf1_ps, passf6 and passf8,
  which the tool did not match until it learnt the clones' suffixes. Read
  again from the saved runs, they took one offset as well with GCC 15.2 on
  the EPYC 7763 and 9V45 (46 and 45 of 52 kernels, where it said 36 and 35
  of 42) and on the Xeon 6975 (39 of 52, where it said 35 of 48), and four
  on the Raspberry Pi 2 with GCC 14, as all its other kernels did.)
  `--cmake '*=-DPFFFT_LAYOUT_ALIGN=16'` builds every label with functions and
  loops aligned to 16 bytes exactly, where the pads move all kernels on the
  N2; on x86 GCC 15.2 still aligns some loops to 64 bytes that way. It is a
  build of its own, so give it to every label.
- Two different revisions cannot be put at the same layout: the code that
  changed moves the kernels after it by other amounts (on Arm by multiples of
  4 bytes, which pads of 16 do not undo). The pads sample each revision's
  layouts, and the band says how much layout moves each one.

**The report** gives per case each revision's speed-up over the first one at
the same pad (median over the trials), the range over the pads, the verdict,
and each revision's band:

- `slower` / `faster`: at every pad;
- `slower*` / `faster*`: at every pad, and by more than both bands;
- `layout`: the sign depends on the pad.

Call a loss **real** if it is `slower*`, larger than the noise of the A/A run
at that case (the largest difference between two copies of master at the same
pad), and the kernels were sampled: on the machine's compiler they took two or
more offsets modulo 64 over the pads, in the copy that ran (the run's
"layout:" lines; where they say that the copy that ran is unknown, the
kernels were not shown to be sampled). Call it **layout** if the
verdict says so. Anything else is undetermined: more pads, more launches, or
another compiler (MSVC or Clang on x86).

**Copies of the code.** The implementation is in the files of `src/fft/`,
which `src/pffft_priv_impl.hpp` includes in a fixed order. The kernels are
templates there (`radix_complex_2_to_5.hpp` and the others of a radix). The
code around them is in class templates too, most with a file of their own:
`passes.hpp` has `Passes`, the drivers that call the kernels, and `split.hpp`
has `Split`, the drivers of the long transforms.
pffft compiles all of it once per precision: `pffft.cpp` is
the copy f32, `pffft_double.cpp` the copy f64, and the same kernel
(`radf4<0>`) is in both. The two files differ only in their names and
precision; what they share, from the compiler macros to the names of the
copy's functions, is `pffft_precision_impl.h`. A build with SIMD variants has
one copy per variant and precision; every copy's external functions have the
prefix `pffft_TAG_` or `pffftd_TAG_`, where TAG is the variant's id
(`x86_64_v3`: `pffft_x86_64_v3_`, the copy `f32 x86_64_v3`; the baseline's is
`baseline`). A copy for x86-64 can have complex kernels for four and for eight
lanes. The name of a function for eight lanes ends in `/8` (`passf8<0>/8`), as
the names are otherwise the same. `layout.py copies LIB` lists a library's
copies, the object each came from and how many functions it has. Older
revisions compiled the functions for eight lanes in files of their own, so a
copy has two objects there (`pffft, pffft_eight`). The object of each function
comes from the map with MSVC and clang-cl, from the symbol table with ELF
(each object's static functions follow the name of its source there), and on
macOS from the map that the pads make the linker write. A Mach-O library
without one (the saved libraries of runs before that) gives no objects: its
static kernels are of an unknown copy.

The "layout:" lines judge the copy that ran, per precision measured: in a
library with one copy of that precision that copy, else the copy of the
variant that the CSV's column `simd` names. Where neither tells (no map, or
no such copy, or the pads or the setups ran different variants), the line
says that the copy that ran is unknown, and gives no counts. The two
revisions' kernels are paired by precision and kernel between the copies
each ran, so that a build with variants running its x86-64-v3 copy compares
with master built for x86-64-v3. A kernel is matched by its name without the
suffixes of GCC's clones (`.isra.0`, `.constprop.1`, `.part.0`), and not by
its `.cold` part. A pad that moved one copy of a library but not another
gets a warning: `copy X did not move with the pad`; one that moved some of
a copy's functions but left most of them where they were (GCC 15, which
aligns functions to 32 or 64 bytes, with a pad of 16) gets one with the
numbers: `copy X: N of M functions did not move with the pad`.

`FILE.layout.json` has `"format": 2` in every label's entry, with the
functions (address, name, object, copy, base), the copies and the copy each
precision ran; it keeps `"symbols"` (the f64 copy of a static function as
`NAME#2`) for older readers. `--report` on a run saved before that gives the
lines as they were, over every copy, but now with GCC's clones counted.

A third kind is **relative placement**. The pads move the whole library; a
change also moves its functions relative to each other, which the pads do
not vary. Where that matters, code that the change did not touch can be
slower at every pad: on a Raspberry Pi 2 with GCC 8 the setup code that
#140 put between the kernels gave f64 real 64 ten more instruction-cache
refills per transform (`--events l1i_cache_refill`) with the same
instructions, and on the EPYC 7763 with GCC a change to the real backward
driver alone moved f64 complex 96 by -6% and f64 real 128 by +4%, both in
code it did not change. Tell it by `layout.py diff` (the code that lost is
the same) and by the counters (the same instructions, more cache refills).
Moving code around only draws again: on the Pi, putting the setup code
elsewhere won with GCC 8 and lost with GCC 14 (below). `--orders` varies it
(below, "Function order").

**Noise beyond the address.** On an EPYC 9V45, a virtual machine, the
library file that the build wrote ran 14% slower than its byte-identical copy
at the same pad in every trial of three launches, and in another run another
one 40%, also with the load order shuffled. With every library loaded from a
new copy of its file in each launch, which `--pads` now does (`--shuffle`),
no library was slow throughout and the A/A noise there fell to 3%. Why is
open; on such a machine, look at the A/A copies before trusting a
difference.

**Counters.** On Linux, `--events LIST` (`bench_fft --events`) counts up to
four more hardware events per transform with the cycles, and the report
prints them per pad next to the instructions: perf's generic names
(`branch-misses`, `L1-icache-load-misses`, ...), a PMU's own events
(`stall_frontend` on Arm), the fields of an event from the CPU vendor's list
(`cpu/event=0x79,umask=0x08/`: IDQ.DSB_UOPS on Intel), or raw codes. A layout
case keeps its instruction count.

`-o FILE` also saves the functions' addresses (`FILE.layout.json`) and the
libraries (`FILE.libs/`, with the linker's map), so that `layout.py loops
LIB` (the loop heads modulo 64 and 32), `layout.py diff A B` (which functions two
builds differ in, with the addresses taken out) and `layout.py copies LIB`
(the copies of `pffft_priv_impl.hpp` in a library) also work on another
computer, e.g. on the runners' artifacts.

## What it found

The first round (November 2026) checked the losses of #133 to #140 that had
been put down to layout:

| case | single comparison | matched layouts | verdict |
|---|---|---|---|
| #140, N2, f32 real 64 | -4.7%, same instructions | -4.3 to +4.4% (band 5.6%) | layout |
| #140, EPYC 7763 MSVC, f64 real 128 | -9.4% | -13.1 to +4.8% | layout |
| #135, EPYC 7763 MSVC, f32 real 64 | -19.6% | master's band there: 8% | layout |
| #139, EPYC 7763 MSVC, f32 real 96 | -8.9% | -13.7 to +5.0% | layout |
| #140, i7-8700B, f32 real 96 / 128 / 160 | -7.5 / -8.7 / -5.7% | -7.4..-9.0 / -5.5..-9.1 / -4.4..-6.0% | **real** |
| #140, i7-8700B, f64 real 96 / 128 / 160 | -7.4 / -6.4 / -5.5% | -2.7 to -7.9% (64 to 160) | **real** |
| #140, Raspberry Pi 2 (GCC 8), f64 real 32 / 64 / 128 | | -1.7..-2.5 / -2.4..-4.4 / -1.8..-3.3%, same instructions | relative placement |
| #133, Apple M2, f32 real 15360 | -2.9% | -2.9 to -3.8% at 16 layouts, bands 0.3% | **real** |
| #140, EPYC 7763 MSVC, f64 complex 160 | -2.9% | -2.5 to -4.1%, replicated | real or placement inside the driver |

What came of them (PR #141):

- **i7, fixed.** Bisected to the commit of #140 that took the prefetch flags
  from the setup (620190b): `rfftb1_ps` chose its first pass's prefetching
  per pass in one loop, and Clang stopped peeling the first pass, as it had
  while the choice came from the length. With the first pass before the loop
  again where the build prefetches (x86; elsewhere the code is master's),
  f32 and f64 real 64 to 160 are 3 to 9% faster than master on the i7 at
  every pad.
- **Raspberry Pi 2, not changed: relative placement.** Bisected to two
  commits of #140 that add setup code; with GCC 8 the instruction count was
  the same, the instruction-cache refills were not (f64 real 64: 1 to 2 per
  transform before, 12 after): the setup code that #140 put between the
  kernels moved hot code into the same sets of the Cortex-A7's instruction
  cache. Putting the setup-only functions in `.text.unlikely`, away from
  the kernels, made f64 real 32 to 512 1 to 6% faster with GCC 8, and 1 to
  2% slower with GCC 14 (Raspberry Pi OS 13): which functions share a cache
  set is a matter of where they fall, and moving code around only draws
  again. Not adopted: with GCC 14, master is not slower than before #140 on
  the Pi at all (f32 real within 0.5% at every pad, f64 real 64 to 128 3 to
  12% faster), so the loss was GCC 8's draw. (`__attribute__((cold))` would
  also have optimized them for size: the setup was 1.3 to 1.7 times slower
  on an M2.)
- **M2, nothing to fix.** #133 lost 3.2% at f32 real 15360 (bisected to the
  commit that let the radix-3 and radix-5 passes take an even ido, which
  15360 does not use; with their old code in today's master, nothing
  changes: the cause is open). #135 then made it 9% faster (one sweep fewer,
  the fused reordering): master is 6.8% faster there than before #133.
- **EPYC 7763 MSVC f64 complex 160, not changed.** From the same commit of
  #140 as the i7's loss, which made f64 complex 96 and 128 5 to 10% faster
  on that machine; its complex driver changed in a few instructions only.
  Placement inside the driver is the hypothesis; pinning the alignment
  (below) could not test it: MSVC cannot align functions, and pinning
  turned out to pick a layout, not the fast one.

**What decides the band.** With MSVC and Clang, the pads 0/1600, 176/1264,
400/720 and 928/1888 put every function at the same offset modulo 64. On the
EPYC 7763 the speed agrees within those pairs (f32 real 64: band 9%, within
the pairs 0.6%; f32 real 96: 16% and 3%), on the i7 too: there the offset
modulo 64 decides, which is the op cache's line. On the N2 and the Cobalt it
does not (N2 f32 real 64: band 6%, within the pairs 4%): bits above 64 bytes
matter, the branch predictors perhaps. The N2's counters show the same
instructions at every pad, no branch mispredictions, and no wasted
speculation; the slow layouts issue fewer instructions per cycle without the
front-end stalls that the PMU counts. On the Xeon 6975P-C, Intel's events
(IDQ.DSB_UOPS against IDQ.MITE_UOPS) show the short transforms delivered from
the decoded-uop cache at every pad, which is why its band is 1%.

## Function order

```sh
python3 benchmarks/compare_many.py base=master head=. aa=master --orders spread --sizes 64,96,128,160,256 -o cmp.csv
```

`--orders LIST` builds every revision once per order of its functions and
compares the revisions order by order, with the report of `--pads` (orders
for pads; `aa` is the A/A, the same libraries loaded as copies). The orders
are `plain` (the ordinary build), `identity`, `reverse`, `seed:N` and
`file:PATH`; `spread` is plain and four seeds. A seed sorts the functions by
a hash of the seed and each function's name, so that the functions two
revisions share keep the same order relative to each other in both. A kernel
that was renamed counts by its new name (`.github/codegen-renames`). The
functions for eight lanes come after all others, as in older revisions, which
compiled them in a file of their own. A line with `/8` (`passf8<0>/8`) in an
order from a file puts one elsewhere. Without such lines they take the order of
the lines for four lanes.

`benchmarks/function_order.py` does it as the compiler launcher of C and C++,
for GCC and Clang: each source is compiled to assembly, its functions are
put in the order asked for, each with its constants, its cold part and the
section it starts in, and the file is assembled. The instructions of every function
stay the same. Only the alignment no-ops inside a function can change where
GCC aligns its loops by skipping a few bytes (arm64), and the address words
in the code (armv7). It then reads the order back from the object. Checked
with gcc 15.2 (x86-64, arm64, armv7), clang 21 (x86-64, arm64), Apple clang
(arm64, x86-64; macOS and iOS) and the Android NDK: the outputs of every
order are bit-identical to the plain build's. `identity` is the plain build
byte for byte, except with clang on x86-64, which writes the alignment
no-ops of assembly text with other encodings, so `plain` stays a label of
its own. MSVC is out: its linker cannot order static functions (`/ORDER`),
and assembling its assembly listings again was not tried. Ordering at link
time instead (`-ffunction-sections` with an ordering file) is no alternative
with GCC: the sections alone move 16 to 33 of 95 functions per copy to other
offsets modulo 64 than the plain build has.

Moving functions in the source can change the code as well: with six
functions moved to the end of the file, gcc 15.2 compiled one of the real
split's functions to 379 instead of 520 instructions.
That function runs only in split transforms, so that probe still compared
the same code at short lengths, but only `layout.py diff` tells.

**What it found** (December 2026, gcc 15.2 on Linux, real transforms, two
rounds per machine with the labels in another order,
`build_bench_cache/function-order/ci/round1` and `round2`): function order
alone moves the same code by up to 8% on an EPYC 9V45 (f32 real 320: 7.8 and
7.4% in the two rounds; f32 real 160 and 768: 5%) and up to 17% on an EPYC
7763 (f32 real 96: 16 and 17%; f64 real 96: 14%; f32 real 160 and f64 real
128: 9 to 10%), with two copies of one library mostly within 1.6% of each
other (4% once, at 9V45 f32 real 320). Each order is a fixed layout: the
same order gave the same speed in both rounds, within half a percent on the
7763. On the 7763 the orders move the code more than the pads did with GCC
(12%).

What a loss is over the orders: the real split's commit lost 5.0% at f32
real 256 on the 9V45, `slower*` at every pad. Over the orders it is 4.1 and
5.2% slower in the plain build, 2.7 and 2.9% at one seed and within 0.3% at
the other three (`layout`): 1.3 and 1.7% on average over the five orders,
where its parent moves by 0.3% from order to order. The change made that
length sensitive to where the code lies, rather than slower everywhere. On
the 7763, f32 real 384 is slower at every order in both rounds (by 0.2 to
5.5%, within the bands); the other short lengths are `layout` in both rounds
or in one of them. Five orders are a small sample: moving six functions to
the end of the file by hand made f64 real 128 and 160 8% slower on the 9V45,
where the orders moved them by at most 5.5 and 2.2%.

No order is the fast one. With the short real transforms' code first, in the
order it is called (`--orders file:benchmarks/orders/hot-real.order`), the
real split's commit lost nothing at f32 real 128, 192 and 256 on both
machines (it had lost 2 to 8%), but its parent lost up to 5% at other
lengths (EPYC 7763 f32 real 160), and the commit itself lost 6 to 7.5% at
f64 real 160 (both machines) and 480 (EPYC 9V45). Placing the setup code
last (`setup-last.order`) did not help either.

## What to do with it

- **Losses lists** (pr-policy): on the machines with a wide band (EPYC 7763,
  N2, i7, 9V45), give each loss of a short transform the matched-layout
  verdict, measured with MSVC or Clang where possible; on the others a single
  comparison does.
- **A loss in code the change did not touch**, or one that is `slower*` at
  every pad on a Zen: run `--orders spread` next to the pads. `layout` over
  the orders is placement; `slower*` over them is the code (GCC and Clang
  only).
- **Pinning the alignment does not help.** On the EPYC 7763 with MSVC (at
  the master of the measurements above), one of the four offsets modulo 64
  was the fastest or within 2% of it at every length, and the idea was to
  pin the hot code there. Measured with clang-cl and Clang, which can align
  functions (`-falign-functions=64`, `-falign-loops=32` or `=64`, or single
  groups of kernels with `__attribute__((aligned(64)))`), on the 7763
  (Windows and Linux), the i7 and the Cobalt (the 8573C's host was too
  noisy to tell):
  - **A pinned build is one more layout.** Its band shrinks because the pads
    then vary only the address bits above 64 bytes, but its speed is a draw:
    on the 7763 no pinned build came within 1% of the unpinned build at its
    best layout on average while staying within 3% at every short length.
    Aligning the loops too did not help consistently: with clang-cl it was
    worse (up to 21% at f64 real 128), with Clang on Linux the closest on
    average but still up to 6% from the best layout.
  - **Aligning a function pins everything after it.** The code that follows
    keeps its distance, so pinning one kernel shifts the whole rest of the
    library: which kernel carries the effect stays open.
  - **The best offset moves with the code.** At the next master no offset
    class of MSVC's was the best or within 2% everywhere (the best on average,
    48, was up to 9% from it), and clang-cl has none either: a shift tuned
    for one revision does not survive the next change.

  So the band stays a property of the machine, to be measured with the pads,
  not removed. On Windows the larger lever is the compiler: clang-cl is
  faster than MSVC at every code layout in most short cases, by more than both
  compilers' bands in most of them (EPYC 7763: 48 to 49 of 56, 41 to 42
  beyond the bands, in three jobs; Cobalt 100: 56 of 56, all beyond) (README, "On
  Windows, build with clang-cl").
