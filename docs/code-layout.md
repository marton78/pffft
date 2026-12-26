# The place of the machine code

The speed of a short transform depends on where the linker puts its code. This page is for someone
who compares two versions of pffft, and wants to know whether a difference comes from the change or
from the place of the code. For the structure of the source see [architecture.md](architecture.md).

- [Why the place matters](#why-the-place-matters)
- [How to test a loss](#how-to-test-a-loss)
- [How the pads work](#how-the-pads-work)
- [How the orders work](#how-the-orders-work)
- [The tool layout.py](#the-tool-layoutpy)
- [What does not help](#what-does-not-help)

## Why the place matters

A CPU fetches and decodes instructions in blocks of 32 or 64 bytes. Where a loop starts in such a
block decides how many cycles each iteration takes to fetch. Branch predictors use bits of the
address too. A change to pffft moves all code after it. So a comparison of two versions measures the
change and the new places together.

This table shows the second part alone. The same source was built eight times, each time with its
code moved by some bytes. The band is the difference between the fastest and the slowest of the
eight, for lengths from 32 to 2400 (November 2026).

| Machine | Compiler | Largest band | Median |
|---|---|---|---|
| AMD EPYC 7763 (Zen 3) | GCC 15.2 | 12% (f32 real 128) | 0.5% |
| Arm Neoverse N2 | GCC 15.2 | 6% (f32 real 64) | 0.2% |
| Intel Core i7-8700B | Clang 21 | 5% (f32 complex 32) | 0.5% |
| AMD EPYC 9V45 (Zen 5) | GCC 15.2 | 4% (f64 real 256) | 0.4% |
| Raspberry Pi 2 (Cortex-A7) | GCC 8 | 2% (f64 complex 2400) | 0.3% |
| AMD EPYC 9V74 (Zen 4) | GCC 15.2 | 2% (f64 complex 96) | 0.2% |
| Apple M2 | Clang 21 | 2% (f64 real 64) | 0.0% |
| Intel Xeon 6975P-C | GCC 15.2 | 1% (f64 real 512) | 0.2% |
| iPhone 11 Pro (A13) | Clang 21 | 0.2% (f32 complex 512) | 0.0% |

Longer transforms spend their time on memory, and move far less. On the Xeon and on Apple's chips, a
simple comparison is enough. On the first four machines, it says little about a short transform if
the difference is smaller than the band.

The order of the functions matters more than a shift of all of them. With GCC 15.2, another order
alone changed the speed by up to 17% on the EPYC 7763 (f32 real 96) and 8% on the EPYC 9V45 (f32
real 320). Two copies of the same library differed by less than 1.6% in most cases (December 2026).

## How to test a loss

Measure on the machine that shows the loss. Build with Clang if you can: GCC aligns loops to 32 or
64 bytes on x86, so shifting the code moves few of them.

```sh
# 1. The two versions at eight places each
python3 benchmarks/compare_many.py master . --pads spread --sizes 64,96,128,256 -o pads.csv
# 2. The noise: master against itself
python3 benchmarks/compare_many.py master m2=master --pads spread --sizes 64,96,128,256 -o noise.csv
# 3. The functions whose code differs
python3 benchmarks/layout.py diff pads.csv.libs/master+0.so pads.csv.libs/.+0.so
# 4. The two versions, with their functions in five orders
python3 benchmarks/compare_many.py base=master head=. aa=master --orders spread --sizes 64,96,128,256 -o orders.csv
```

(On macOS the libraries end in `.dylib`.)

The report compares the versions pad by pad, or order by order:

| Verdict | Meaning |
|---|---|
| `slower`, `faster` | at every pad |
| `slower*`, `faster*` | at every pad, and by more than both bands |
| `layout` | it depends on the pad |

- **The loss is real** if all of these are true: the verdict is `slower*`; the loss is larger than
  the noise of that case in step 2; and the pads did move the kernels. The lines "layout:" of the
  run tell the last one: the kernels started at two or more offsets modulo 64, in the copy that ran.
- **It comes from the place** if the verdict is `layout`.
- **Otherwise it is open.** Use more pads, more launches or another compiler.

**A loss in code that did not change.** The pads move the whole library. They do not vary where one
function lies in relation to another. So a function that the change did not touch can lose at every
pad, for example because it now shares a set of the instruction cache with another one. Step 3 shows
such a case: the function has the same instructions. Step 4 varies the order. The verdict `layout`
there means that the place is the reason, `slower*` that the code is.

**More evidence.** On Linux, `--events` counts hardware events per transform, such as
`branch-misses`, `L1-icache-load-misses`, or `l1i_cache_refill` on Arm.

**Noise that is neither.** On a virtual machine with an EPYC 9V45, one library file ran 14% slower
than an identical copy in every trial. So `--pads` loads each library from a new copy of its file in
each launch. If a run looks strange, look at the noise run first.

## How the pads work

`--pads LIST` builds each version once per pad, and measures all of them in one process, in random
order. One run loads up to 16 libraries. `spread` stands for 0, 176, 400, 720, 928, 1264, 1600 and
1888 bytes: each multiple of 16 modulo 128 once, with different higher bits. Pads of 4096 bytes or
more add nothing, because a library starts at a multiple of the page size.

The pad is a piece of code at the start of the library. `benchmarks/layout_pad.cmake` puts it there.
CMake gets this file as an include from outside, so it works for each version.

- With GCC and Clang it is an assembler statement at the start of the first source. With
  `-ffunction-sections`, which Android uses, it has a section of its own that the linker has to
  keep.
- With clang-cl it is an object of its own, the first in the library.

The run reads the addresses of the functions afterwards. It warns if a pad did not move the code, or
not one of the copies in the library.

What the pads reach:

- With Clang, all functions move by the pad, so each kernel starts at four offsets modulo 64.
- GCC fills up a part of the pad when it aligns functions. On x86 most kernels stay at one offset,
  on the Neoverse N2 they get two. `--cmake '*=-DPFFFT_LAYOUT_ALIGN=16'` aligns to 16 bytes instead.
  That is a different build, so give it to all labels.
- Two different versions never have the same layout, because the changed code moves the kernels
  after it by other amounts.

## How the orders work

`--orders LIST` builds each version once per order of its functions. `plain` is the normal build,
`seed:N` a random order, `file:PATH` the order in a file, `reverse` and `identity` what they say.
`spread` is `plain` and four seeds. Functions that two versions share are in the same order relative
to each other. A kernel with a new name counts as the old one if `.github/codegen-renames` says so.
The functions for eight lanes come last, unless the order in a file names them (`passf8<0>/8`).

`benchmarks/function_order.py` does this. It runs in front of the compiler, compiles each source to
assembly, and puts the functions in another order. Their instructions stay the same, but for the
no-ops of an alignment. It works with GCC and Clang, and not with clang-cl.

Moving functions in the source is not the same: the compiler can inline differently then.

## The tool layout.py

| Command | Prints |
|---|---|
| `layout.py LIB` | the functions with their addresses, and the offsets modulo 64 |
| `layout.py loops LIB` | where the loops start |
| `layout.py diff A B` | the functions whose instructions differ, without counting addresses. `-v NAME` shows the difference |
| `layout.py copies LIB` | the copies of the kernels in a library |

A library has a copy of each kernel per precision and SIMD variant, so the tools name the copy too:
`radf4<0> [f32 x86_64_v3]`. The name of a function for eight lanes ends in `/8`. Older versions
compiled these functions in files of their own, so a copy has two objects there (`pffft,
pffft_eight`). The lines "layout:" of a run judge the copy that ran. If the tool cannot find out
which one ran, the line says so, and the kernels were not shown to be sampled.

`-o FILE` saves the libraries in `FILE.libs/` and the addresses in `FILE.layout.json`. So you can
look at the results of another machine, and print the report again with `compare_many.py --report
FILE`.

## What does not help

- **Pinning the hot code to an offset.** One offset modulo 64 was the best on the EPYC 7763 in one
  version (built with cl.exe). But aligning functions and loops to 64 bytes gave just another
  layout: no such build came close to the best place at all lengths (Clang and clang-cl; EPYC 7763,
  i7-8700B, Cobalt 100). In the next version, no offset was the best at all lengths.
- **An order that puts the hot code first,** or the code of the setups last. Each order wins at some
  lengths and loses at others.

So treat the band as a property of the machine, and measure it.
