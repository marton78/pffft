#!/usr/bin/env python3
"""Time many pffft revisions side by side in one bench_fft process.

    python3 benchmarks/compare_many.py --report FILE
    python3 benchmarks/compare_many.py REV [REV ...] [--tune LABEL=SPEC ...] [--sizes LIST]
                                  [--prec LIST] [--xform LIST] [--launches 3] [--trials 2]
                                  [--pads LIST] [--pad-offset LABEL=BYTES] [--orders LIST]
                                  [--events LIST]
                                  [--in-place] [--no-work] [--workload W] [--target T] [-o FILE]
                                  [--kinds LIST] [--directions LIST] [--order-offset LABEL=N]
                                  [--rounds R] [--batch-us U] [--case-seconds S] [--cpu N]

A REV is a git revision, optionally LABEL=REV. Each distinct commit is built once
as a shared library; a revision given twice is loaded twice (as a copy), which
measures the noise floor inside the run. The engines are pffft@LABEL (LABEL
defaults to the revision as given). Prints, per case, each revision's speed-up
over the first one (median and range over launches x trials).

--tune LABEL=SPEC makes the setups of pffft@LABEL with the library's default
tuning changed by SPEC (bench_fft --help: e.g. split=8m,prefetch=never). A
label with a --tune loads the library of its commit itself, not a copy, so
that tunings of one commit compare the same code: e.g.
"base=HEAD s8m=HEAD --tune s8m=split=8m". --tune "*=SPEC" tunes every
label; the SPECs of one label are joined, the last value of a key wins.
variant=K forces SIMD variant K (bench_fft refuses a library that cannot run
it). The report starts with the variant each revision ran per precision,
from bench_fft's simd column, and warns if one ran another variant than it
was forced to, or more than one.

--in-place times each revision in place too, as pffft-ip@LABEL next to
pffft@LABEL (one array of n and the work array, instead of three and the
work array): where a speed depends on how much data the transforms keep in
cache, it moves between the two.

--no-work times each revision without a work array too, as pffft-nw@LABEL
next to pffft@LABEL (NULL for the work array, so that the transform makes
one of its own, on the stack): what a caller pays who passes none. Up to
arrays of 256 KiB (n = 32768 f64 complex), for the stacks of Windows and
iOS.

--workload unordered times pffft_transform() instead, the spectrum in
pffft's internal order, as pffft-un@LABEL; --workload convolve one block of
a fast convolution, as pffft-cv@LABEL: pffft_transform() forward,
pffft_zconvolve() with a filter's spectrum and pffft_transform() backward
(revisions without pffft_zconvolve() have no row). The default is ordered
(pffft@LABEL). Not with --in-place, --no-work, --pads or --orders.

--kinds LIST times several calls of the same libraries, one after the other,
also with --pads and --orders: ordered, in-place, no-work, unordered,
unordered-in-place, convolve, zreorder, zconvolve, zconvolve-accumulate and
setup (bench_fft --help). --directions LIST times each direction by itself:
forward, backward or both (forward and backward in turns, the default); it
has no effect on convolve, zconvolve, zconvolve-accumulate and setup. Every
kind and direction has its own launches. The CSV has a column direction, and
the report a part per kind and direction.

--cmake LABEL="ARGS" builds the library of LABEL with these CMake arguments
added, e.g. --cmake out="-DPFFFT_DISABLE_PREFETCH=ON"; --cmake "*=ARGS" adds
them to every label (e.g. -DTARGET_C_ARCH=x86-64-v3 for a generic build).
Labels with the same commit and arguments share one build.

--pads LIST compares the revisions at matched code layouts. Every revision is
built once per pad: that many bytes come before the code of the library
(layout_pad.cmake, which works on any revision), so that the same objects lie
at other addresses. The engines are pffft@LABEL+PAD. The report gives, per
case, each revision's speed-up over the first one at the same pad, the range
over the pads, and whether it is slower at every pad, faster at every pad or
depends on the pad (a layout case); and the band: how much the first
revision's own speed moves with the pad. Use multiples of 16 bytes (the
alignment of functions). --pads spread is 0,176,400,720,928,1264,1600,1888:
each pad modulo 128 once (16 apart), and the bits above it (128 to 1024)
varied too, for the predictors and caches that index by them; a pad of 4096
or more would add nothing, as the loader puts a library at an address that
is a multiple of the page. How far the code really moves depends on the
compiler (layout_pad.cmake): the run prints it, and per revision and
precision how many offsets modulo 64 the kernels of the short transforms
took over the pads, in the copy of pffft_priv_impl.hpp that ran (one per
precision, or in a build with SIMD variants the one of the variant in the
column simd; layout.py copies). The libraries' function addresses, which
show that each pad moved the code, are printed and, with -o FILE, saved to
FILE.layout.json, and the libraries to FILE.libs/ (layout.py loops and diff
read them).
bench_fft loads at most 16 libraries: revisions x pads <= 16.

--pad-offset LABEL=BYTES builds LABEL with BYTES more at every pad; its
engines keep the pad's name (pffft@LABEL+PAD), so that they pair with the
other revisions' at that pad. For two revisions whose code lies apart by
a fixed amount for a reason the pads cannot see, e.g. dynamic symbols
that an ELF linker puts in front of the code: with the offset the same
code lies at the same address in both.

--orders LIST compares the revisions at other orders of their functions,
which the pads cannot vary: they move the whole library, so every function
keeps its distance to every other one. Every revision is built once per
order, with function_order.py as the compiler launcher (GCC and Clang, not
clang-cl): each source is compiled to assembly, its functions are put in that
order and it is assembled, so that every function keeps its instructions
(but for alignment no-ops that GCC puts inside functions). An order is
plain (the ordinary build), identity (the compiler's order, through the
same assembly step), reverse, seed:N (sorted by a hash of N and each
function's name, so that the functions two revisions share keep the same
relative order in both) or file:PATH (the names in PATH first, in that
order). --orders spread is plain,seed:1,seed:2,seed:3,seed:4. The engines
are pffft@LABEL+TAG (TAG: plain, id, rev, s1, ..., f-NAME); the report is
that of --pads, with the orders for the pads: the speed-up at the same order,
the range over the orders, the verdict and each revision's band over its
orders. A revision given twice (LABEL=REV) is the A/A: the same libraries,
loaded as copies. Not with --pads.

--order-offset LABEL=N builds LABEL with seed:S+N in place of each seed:S,
and seed:N in place of plain; the engines keep the names of the orders. With
it, a revision given twice shows how much other orders of the functions
alone change.

--rounds, --batch-us, --case-seconds and --cpu go to bench_fft.

--shuffle (always on with --pads and --orders) loads the libraries in another order in
each launch, each from a new copy of its file. One library file can be slower
than a byte-identical copy in every trial (docs/code-layout.md). With new
copies per launch, no revision keeps such a file.
"""
from __future__ import annotations

import argparse
import hashlib
import shlex
import shutil
import statistics
import sys
from pathlib import Path

import json
import random

import layout
import results
import symbols
import targets

DEFAULT_SIZES = "1024,2048,4000,4096,8192,15360,16384,32768,48000,65536,100000,131072,262144"
MAX_LIBS = 16  # bench_fft's MAX_LIBS
# --workload: the engine of each
WORKLOADS = {"ordered": "pffft", "unordered": "pffft-un", "convolve": "pffft-cv"}
# --kinds: the engine of each, and whether it has a direction
KINDS = {"ordered": ("pffft", True), "in-place": ("pffft-ip", True), "no-work": ("pffft-nw", True),
         "unordered": ("pffft-un", True), "unordered-in-place": ("pffft-iu", True), "convolve": ("pffft-cv", False),
         "zreorder": ("pffft-zr", True), "zconvolve": ("pffft-zc", False),
         "zconvolve-accumulate": ("pffft-za", False), "setup": ("pffft-su", False)}
PAD_CMAKE = targets.REPO / "benchmarks" / "layout_pad.cmake"
SPREAD = "0,176,400,720,928,1264,1600,1888"  # --pads spread: every 16 bytes modulo 128, bits 7-10 varied
ORDER_SPREAD = "plain,seed:1,seed:2,seed:3,seed:4"  # --orders spread
ORDER_PY = targets.REPO / "benchmarks" / "function_order.py"
NOUN = "pad"  # what the layouts of a run differ in: "pad" (--pads) or "order" (--orders)


def order_tag(spec: str) -> str:
    """The short name of an order in the engines' names: pffft@LABEL+TAG."""
    kind, _, arg = spec.partition(":")
    if kind in ("plain", "identity", "reverse") and not arg:
        return {"plain": "plain", "identity": "id", "reverse": "rev"}[kind]
    if kind == "seed" and arg.isdigit():
        return f"s{arg}"
    if kind == "file" and arg:
        return f"f-{Path(arg).stem}"[:12]
    raise ValueError(spec)


def offset_order(spec: str, offset: int) -> str:
    """The order that --order-offset LABEL=offset builds in place of spec."""
    if offset and spec == "plain":
        return f"seed:{offset}"
    if offset and spec.startswith("seed:"):
        return f"seed:{int(spec[5:]) + offset}"
    return spec


def order_args(spec: str) -> list:
    """CMake arguments that build any revision with its functions in order
    spec; with layout_pad.cmake at pad 0 (no pad) for the linker's map, which
    layout.py reads on Apple's platforms."""
    if spec == "plain":
        return pad_args(0)
    if spec.startswith("file:"):
        spec = "file:" + str(Path(spec[5:]).resolve())
    launcher = f"{sys.executable};{ORDER_PY.as_posix()};cc;{spec};--"
    # the C sources and the kernels compiled as C++ alike
    return pad_args(0) + [f"-DCMAKE_C_COMPILER_LAUNCHER={launcher}", f"-DCMAKE_CXX_COMPILER_LAUNCHER={launcher}"]


def check_ordered(lib: Path, spec: str) -> None:
    """Raise if the build of lib did not go through function_order.py (a
    generator that ignores the compiler launchers: Xcode, Visual Studio)."""
    build = next((d for d in [lib.parent, *lib.parents] if (d / "CMakeCache.txt").is_file()), lib.parent)
    if spec != "plain" and not any(build.rglob("*.o.order")) and not any(build.rglob("*.obj.order")):
        raise targets.Error(f"{lib}: built without function_order.py (order {spec}); "
                            "the generator must take CMAKE_C_COMPILER_LAUNCHER and CMAKE_CXX_COMPILER_LAUNCHER (Ninja, Makefiles)")


def pad_args(pad: int) -> list:
    """CMake arguments that build any revision with pad bytes before its code."""
    return [f"-DCMAKE_PROJECT_PRETTY_FAST_FFT_INCLUDE={PAD_CMAKE.as_posix()}", f"-DPFFFT_LAYOUT_PAD={pad}"]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("revs", nargs="*", metavar="REV")
    ap.add_argument("--report", metavar="FILE", type=Path,
                    help="print the report of a CSV that compare_many.py -o saved, instead of measuring")
    ap.add_argument("--tune", action="append", default=[], metavar="LABEL=SPEC",
                    help="tuning of the setups of pffft@LABEL (repeatable)")
    ap.add_argument("--cmake", action="append", default=[], metavar="LABEL=ARGS",
                    help="CMake arguments for the library of LABEL, or of every label with * (repeatable)")
    ap.add_argument("--pads", metavar="LIST", help="build every revision at each of these pads, "
                    "in bytes, and compare the revisions pad by pad (e.g. 0,16,32,48, or spread)")
    ap.add_argument("--pad-offset", action="append", default=[], metavar="LABEL=BYTES",
                    help="with --pads: build LABEL with BYTES more at every pad, named by the pad (repeatable)")
    ap.add_argument("--orders", metavar="LIST", help="build every revision with its functions in each "
                    "of these orders (plain, identity, reverse, seed:N, file:PATH, or spread) and compare "
                    "the revisions order by order")
    ap.add_argument("--events", metavar="LIST", help="bench_fft --events: hardware events to count too (Linux)")
    ap.add_argument("--in-place", action="store_true",
                    help="time each revision in place too (pffft-ip@LABEL), not with --pads")
    ap.add_argument("--no-work", action="store_true",
                    help="time each revision without a work array too (pffft-nw@LABEL), not with --pads")
    ap.add_argument("--workload", choices=WORKLOADS, default="ordered",
                    help="ordered (pffft@LABEL), unordered (pffft-un@LABEL: pffft_transform) or convolve "
                    "(pffft-cv@LABEL: forward, zconvolve, backward)")
    ap.add_argument("--kinds", metavar="LIST", help=f"time these calls one after the other: {', '.join(KINDS)}; "
                    "also with --pads and --orders")
    ap.add_argument("--directions", metavar="LIST", default="both",
                    help="with --kinds: both (forward and backward in turns), forward, backward")
    ap.add_argument("--order-offset", action="append", default=[], metavar="LABEL=N",
                    help="with --orders: build LABEL with seed:S+N in place of seed:S, and seed:N in place of plain "
                    "(repeatable)")
    for name in ("rounds", "batch-us", "case-seconds", "cpu"):
        ap.add_argument(f"--{name}", metavar="N", help=f"bench_fft --{name}")
    ap.add_argument("--shuffle", action="store_true",
                    help="load the libraries in another order, each from a new copy, in each launch "
                    "(always with --pads and --orders)")
    ap.add_argument("--sizes", default=DEFAULT_SIZES)
    ap.add_argument("--prec")
    ap.add_argument("--xform", default="real")
    ap.add_argument("--launches", type=int, default=3)
    ap.add_argument("--trials", type=int, default=2)
    ap.add_argument("-o", metavar="FILE", type=Path)
    ap.add_argument("--no-save-libs", action="store_true", help="with -o, --pads and --orders: do not keep FILE.libs/")
    ap.add_argument("--target", default="local", help="local, android[:serial][/abi] or ios[:udid] (default: local)")
    ap.add_argument("--selftest", action="store_true", help="check the comparison of the layouts on an example")
    args = ap.parse_args()
    if args.selftest:
        sys.exit(selftest())
    if args.report:
        print(saved_report(args.report))
        return
    if not args.revs:
        ap.error("give at least one REV, or --report FILE")

    bases, revs = [], []  # the labels and their revisions
    for spec in args.revs:
        base, _, rev = spec.rpartition("=")
        base = base or rev
        if base in bases:
            base += "-copy"
        bases.append(base)
        revs.append(rev)
    try:  # before anything is built
        tune = targets.tune_options(args.tune, bases)
    except targets.Error as e:
        ap.error(str(e))
    tuned = {label for label, spec in tune.items() if spec}
    cmake = {}
    for c in args.cmake:
        label, sep, extra = c.partition("=")
        if not sep:
            ap.error(f"--cmake: expected LABEL=ARGS, got '{c}'")
        cmake.setdefault(label, []).extend(shlex.split(extra))
    pads = [None]
    if args.pads:
        try:
            pads = sorted({int(p) for p in (SPREAD if args.pads == "spread" else args.pads).split(",")})
        except ValueError:
            ap.error(f"--pads: expected numbers of bytes, got '{args.pads}'")
        if min(pads) < 0:
            ap.error("--pads: a pad cannot be negative")
    offsets = {}
    for o in args.pad_offset:
        label, sep, value = o.partition("=")
        if not args.pads or not sep or label not in bases or not value.isdigit():
            ap.error(f"--pad-offset: expected LABEL=BYTES with LABEL one of {', '.join(bases)}, and --pads; got '{o}'")
        offsets[label] = int(value)
    specs = {}  # tag -> order, with --orders
    if args.orders:
        global NOUN
        NOUN = "order"
        if args.pads:
            ap.error("--orders and --pads cannot be combined")
        if args.target == "local" and sys.platform == "win32":
            ap.error("--orders: function_order.py takes GCC and Clang, not clang-cl")
        for spec in (ORDER_SPREAD if args.orders == "spread" else args.orders).split(","):
            try:
                tag = order_tag(spec)
            except ValueError:
                ap.error(f"--orders: expected plain, identity, reverse, seed:N or file:PATH, got '{spec}'")
            if spec.startswith("file:") and not Path(spec[5:]).is_file():
                ap.error(f"--orders: no file {spec[5:]}")
            if tag in specs:
                ap.error(f"--orders: '{spec}' twice")
            specs[tag] = spec
        pads = list(specs)
    order_offsets = {}
    for o in args.order_offset:
        label, sep, value = o.partition("=")
        if not args.orders or not sep or label not in bases or not value.isdigit():
            ap.error(f"--order-offset: expected LABEL=N with LABEL one of {', '.join(bases)}, and --orders; got '{o}'")
        order_offsets[label] = int(value)
    layouts = bool(args.pads or args.orders)
    kinds = args.kinds.split(",") if args.kinds else []
    directions = args.directions.split(",")
    if any(k not in KINDS for k in kinds) or any(d not in ("both", "forward", "backward") for d in directions):
        ap.error("--kinds or --directions: unknown name (see --help)")
    if directions != ["both"] and not kinds:
        ap.error("--directions needs --kinds")
    if kinds and (args.in_place or args.no_work or args.workload != "ordered"):
        ap.error("--kinds cannot be combined with --in-place, --no-work or --workload")
    if args.in_place and layouts:
        ap.error("--in-place cannot be combined with --pads or --orders")
    if args.no_work and layouts:
        ap.error("--no-work cannot be combined with --pads or --orders")
    if args.workload != "ordered" and (layouts or args.in_place or args.no_work):
        ap.error("--workload cannot be combined with --in-place, --no-work, --pads or --orders")
    if len(args.revs) * len(pads) > MAX_LIBS:
        ap.error(f"{len(args.revs)} revisions x {len(pads)} {NOUN}s: bench_fft loads at most {MAX_LIBS} libraries")
    target = targets.make_target(args.target)
    harness = target.build_harness(targets.REPO)
    libs, commits, seen, built = {}, {}, {}, {}
    for base, rev in zip(bases, revs):
        commit, src = targets.export_rev(rev)
        for pad in pads:
            label = base if pad is None else f"{base}+{pad}"
            if specs:
                place = order_args(offset_order(specs[pad], order_offsets.get(base, 0)))
            else:
                place = [] if pad is None else pad_args(pad + offsets.get(base, 0))
            extra = cmake.get("*", []) + cmake.get(base, []) + place
            # a build directory per set of arguments; the variant names it
            variant = hashlib.sha1(" ".join(extra).encode()).hexdigest()[:10] if extra else ""
            path = target.build_lib(src, label.replace("/", "_"), extra, variant)
            if specs:
                check_ordered(path, offset_order(specs[pad], order_offsets.get(base, 0)))
            built[label] = path
            if path in seen.values() and base not in tuned:  # same library: load a copy, as for another revision
                copy = path.with_name(f"copy-{label.replace('/', '_')}-{path.name}")
                shutil.copy2(path, copy)
                path = copy
            seen[label] = path
            libs[label] = path
            commits[label] = commit
    tunes = [f"{b}+{p}={spec}" if p is not None else f"{b}={spec}" for b, spec in tune.items() if spec for p in pads]
    places = layout_report(built, bases, pads, commits) if layouts else None
    engines = [f"{WORKLOADS[args.workload]}@{label}" for label in libs]
    if args.in_place:
        engines += [f"pffft-ip@{label}" for label in libs]
    if args.no_work:
        engines += [f"pffft-nw@{label}" for label in libs]
    bench_args = ["--sizes", args.sizes, "--trials", str(args.trials)]
    for t in tunes:
        bench_args += ["--tune", t]
    for option in ("prec", "xform", "events", "rounds", "batch_us", "case_seconds", "cpu"):
        if getattr(args, option):
            bench_args += [f"--{option.replace('_', '-')}", getattr(args, option)]
    parts = [(engines, "both")]  # what the launches time: engines, direction
    if kinds:
        parts = [([f"{engine}@{label}" for label in libs], d) for engine, directed in (KINDS[k] for k in kinds)
                 for d in (directions if directed else ["both"])]
        engines = list(dict.fromkeys(e for part, _ in parts for e in part))
    rows, meta = [], {}
    for launch in range(args.launches):  # the parts within a launch: a slow phase of the machine hits all of them
        order = list(libs.items())
        if layouts or args.shuffle:  # see --shuffle
            random.Random(launch).shuffle(order)
            order = fresh_copies(order, launch)
        for part, direction in parts:
            part_args = ["--engines", ",".join(part)] + (["--direction", direction] if direction != "both" else [])
            meta, launch_rows = results.read_csv(target.run(harness, bench_args + part_args, dict(order)))
            for r in launch_rows:
                r["trial"] += launch * args.trials
                if kinds:
                    r["direction"] = direction
            rows += launch_rows
    meta.update(trials=args.launches * args.trials, launches=args.launches,
                revisions=" ".join(f"{l}={c[:10]}" for l, c in commits.items()))
    if args.tune:
        meta.update(tunes=" ".join(args.tune))
    if args.cmake:
        meta.update(cmake=" ; ".join(args.cmake))
    if args.pads:
        meta.update(pads=args.pads)
    if specs:
        meta.update(orders=" ".join(f"{t}={s}" for t, s in specs.items()))
    if order_offsets:
        meta.update(order_offsets=" ".join(f"{l}={n}" for l, n in order_offsets.items()))
    if kinds:
        meta.pop("direction", None)  # of the last launch
        meta.update(kinds=args.kinds, directions=args.directions)
    if args.in_place:
        meta.update(in_place="pffft-ip@LABEL: each revision in place too")
    if args.no_work:
        meta.update(no_work="pffft-nw@LABEL: each revision without a work array too")
    if args.workload != "ordered":
        meta.update(workload=f"{args.workload} ({WORKLOADS[args.workload]}@LABEL)")
    if offsets:
        meta.update(pad_offsets=" ".join(f"{l}={b}" for l, b in offsets.items()))
    if layouts or args.shuffle:
        meta.update(load_order="shuffled per launch, each library from a new copy")
    parts = split_kinds(rows)
    # layout_lines() also notes the copy each label ran
    lines = layout_lines(places, next(iter(parts.values()), []), bases, pads) if places else []
    if args.o:
        results.write_csv(args.o, meta, rows)
        if places:
            Path(str(args.o) + ".layout.json").write_text(json.dumps(places, indent=1) + "\n")
            if not args.no_save_libs:
                save_libs(built, Path(str(args.o) + ".libs"))
    print(f"{meta.get('cpu')}, {meta.get('os')}, counter: {meta.get('counter')}")
    print("".join(f"{line}\n" for line in simd_lines(meta, rows, engines)), end="")
    for line in lines:
        print(line)
    for title, part in parts.items():
        if title:
            print(f"\n== {title}")
        print(report_pads(part, bases, pads) if layouts else
              report(part, [f"pffft@{label}" for label in libs] if kinds else engines))
    if layouts and rows and not kinds:
        counted = [c for c in rows[0] if c.startswith("ev:")]
        if any(r["instructions"] is not None for r in rows):
            counted.insert(0, "instructions")
        for field in counted:
            print(report_counts(rows, bases, pads, field))


def split_kinds(rows) -> dict:
    """{"kind, direction": its rows} of a run with --kinds, the engines called
    pffft@LABEL as in a run of one kind; {"": rows} of a run without."""
    if not any("direction" in r for r in rows):
        return {"": rows}
    names = {engine: kind for kind, (engine, _) in KINDS.items()}
    out = {}
    for r in rows:
        engine, _, label = r["engine"].partition("@")
        title = names[engine] + ("" if r["direction"] == "both" else f", {r['direction']}")
        out.setdefault(title, []).append({**r, "engine": f"pffft@{label}"})
    return out


def saved_report(path: Path) -> str:
    """The report of a saved run: the revisions and pads from its header,
    the layout lines from FILE.layout.json if it is there. The revisions
    come in the order given, the first one the base, as in the run: the
    rows come in another order per case (bench_fft shuffles the engines)."""
    meta, rows = results.read_csv(path)
    labels = [x.partition("=")[0] for x in meta.get("revisions", "").split()]
    out = [f"{meta.get('cpu')}, {meta.get('os')}, counter: {meta.get('counter')}"]
    kind = WORKLOADS[meta.get("workload", "ordered").partition(" ")[0]]
    out += simd_lines(meta, rows, [f"{kind}@{l}" for l in labels])
    global NOUN

    if meta.get("kinds"):
        parts = split_kinds(rows)
        out = out[:1] + simd_lines(meta, next(iter(parts.values()), []), [f"pffft@{l}" for l in labels])
        tag = "orders" if meta.get("orders") else "pads"
        bases = list(dict.fromkeys(l.rpartition("+")[0] for l in labels))
        NOUN = tag[:-1]
        for title, part in parts.items():
            out.append(f"\n== {title}")
            if meta.get(tag):
                pads = list(dict.fromkeys(l.rpartition("+")[2] for l in labels))
                out.append(report_pads(part, bases, pads if tag == "orders" else [int(p) for p in pads]))
            else:
                out.append(report(part, [f"pffft@{l}" for l in labels]))
        return "\n".join(out)
    if not meta.get("pads") and not meta.get("orders"):
        present = list(dict.fromkeys(r["engine"] for r in rows))
        engines = [e for e in (f"{k}@{l}" for k in ("pffft", "pffft-ip", "pffft-nw", "pffft-un", "pffft-cv")
                               for l in labels) if e in present]
        engines += [e for e in present if e not in engines]
        return "\n".join(out) + "\n" + report(rows, engines)
    bases = list(dict.fromkeys(l.rpartition("+")[0] for l in labels))
    if meta.get("orders"):
        NOUN = "order"
        pads = [x.partition("=")[0] for x in meta["orders"].split()]
    else:
        pads = sorted({int(l.rpartition("+")[2]) for l in labels})
    lay = Path(str(path) + ".layout.json")
    if lay.is_file():
        out += layout_lines(json.loads(lay.read_text()), rows, bases, pads)
    out.append(report_pads(rows, bases, pads))
    counted = [c for c in rows[0] if c.startswith("ev:")] if rows else []
    if any(r["instructions"] is not None for r in rows):
        counted.insert(0, "instructions")
    out += [report_counts(rows, bases, pads, f) for f in counted]
    return "\n".join(out)


def simd_lines(meta, rows, engines) -> list:
    """What SIMD variant each revision ran, then the warnings
    (results.simd_summary); nothing for files from before the simd column.
    In a run with --pads the engines pffft@LABEL+PAD are the pads of the
    revision pffft@LABEL; without, each engine is a revision."""
    revisions = {e: e.rpartition("+")[0] for e in engines} if meta.get("pads") or meta.get("orders") else None
    return results.simd_report(meta, rows, engines=engines, revisions=revisions)


def fresh_copies(order, launch):
    """[(label, path)] with each library copied to a new file for this launch
    (see --shuffle)."""
    out = []
    for label, path in order:
        d = path.parent / f"launch-{launch}"
        d.mkdir(exist_ok=True)
        copy = d / path.name
        copy.unlink(missing_ok=True)  # a new file, with new pages in memory
        shutil.copy2(path, copy)
        out.append((label, copy))
    return out


def save_libs(built, where: Path) -> None:
    """Copies of the libraries as LABEL.<suffix>, and their maps (MSVC,
    lld-link, Apple's linker) as LABEL.map, for layout.py (loops, diff,
    copies) on another computer."""
    where.mkdir(parents=True, exist_ok=True)
    for label, path in built.items():
        name = label.replace("/", "_")
        shutil.copy2(path, where / f"{name}{path.suffix}")
        try:
            shutil.copy2(layout.find_map(path), where / f"{name}.map")
        except layout.Error:
            pass


def layout_report(built, bases, pads, commits) -> dict:
    """Read the functions of every library (layout.functions(): addresses,
    objects, copies), say how far each pad moved the code against the
    smallest pad of the same revision (the groups of functions that moved by
    one amount, the largest first), warn if a pad moved nothing, moved
    nothing or not most of a copy of pffft_priv_impl.hpp, or gave the layout
    of another pad, and return {label: {format, commit, pad, shift, symbols,
    functions, copies, source}} for the layout file. symbols ({name:
    address}, the f64 copy of a static function as NAME#2) is for the
    readers of format 1."""
    places = {}
    for base in bases:
        ref, seen = None, {}
        for pad in pads:
            label = f"{base}+{pad}"
            entry = {"format": 2, "commit": commits[label], "pad": pad, "shift": None, "symbols": {},
                     "functions": [], "copies": {}, "source": None}
            places[label] = entry
            try:
                fns, source = layout.attribute(built[label])
            except layout.Error as e:
                targets.log(f"layout: {label}: no addresses ({e})")
                continue
            syms = layout.numbered(fns)
            if ref is None:
                ref = (pad, syms, fns)
            moved = layout.shift(ref[1], syms)
            groups = ", ".join(f"{d:+} ({k})" for d, k in moved["groups"].items())
            note = ""
            if pad != ref[0] and not any(moved["groups"]):
                note = f"; WARNING: the {NOUN} moved nothing"
            elif pad != ref[0]:
                for copy, d in copy_shifts(ref[2], fns).items():
                    still = d["groups"].get(0, 0)
                    if d["of"] and still == d["of"]:
                        note += f"; WARNING: copy {copy} did not move with the {NOUN}"
                    elif d["shift"] == 0:  # most of it stayed, some moved
                        note += f"; WARNING: copy {copy}: {still} of {d['of']} functions did not move with the {NOUN}"
            key = tuple(sorted(moved["groups"].items()))
            if pad != ref[0] and key in seen:
                note += f"; WARNING: the same layout as {base}+{seen[key]}"
            seen.setdefault(key, pad)
            if NOUN == "order":  # each function by its own amount: count them, and their offsets modulo 64
                same = sum(1 for d, k in moved["groups"].items() if d % 64 == 0 for _ in range(k))
                groups = (f"{moved['of'] - moved['groups'].get(0, 0)} of {moved['of']} functions moved, "
                          f"{same} kept their offset modulo 64")
            targets.log(f"layout: {label}: against {base}+{ref[0]}: {groups}{note}")
            fns.sort(key=lambda f: (f.addr, f.name))
            entry.update(shift=moved, symbols=syms, functions=[list(f) for f in fns],
                         copies=layout.copies(fns), source=source)
    return places


def copy_shifts(ref, fns) -> dict:
    """{copy: how far its functions moved (layout.shift())} from the
    functions ref to the functions fns (layout.functions() of two pads),
    for each copy of pffft_priv_impl.hpp in both."""
    def by_copy(fs):
        out, twice = {}, set()
        for f in fs:
            if f.copy not in (None, layout.UNKNOWN):
                # the base has the lanes, which a name of C lacks
                name = f"{f.name} {f.base}"
                if name in out.setdefault(f.copy, {}):
                    twice.add((f.copy, name))
                out[f.copy][name] = f.addr
        for copy, name in twice:  # a name that a copy has twice cannot be paired
            del out[copy][name]
        return out
    a, b = by_copy(ref), by_copy(fns)
    return {c: layout.shift(a[c], b[c]) for c in a if c in b}


def layout_lines(places, rows, bases, pads) -> list:
    """The layout lines of the report: per revision how many offsets modulo
    64 the kernels took over the pads, and for how many of them the
    revision took the same offsets as the first one. From a layout file of
    format 2, per precision measured and on the copy of pffft_priv_impl.hpp
    that the revision ran (ran()), which each label's entry in places
    records; from an older one, over every copy (NAME, NAME#2) as it was
    written."""
    out, ran_copy = [], {}
    for b in bases:
        entries = [places.get(f"{b}+{p}", {}) for p in pads]
        if not all(e.get("format") == 2 for e in entries):
            out.append(f"layout: {b}: {coverage(places, b, pads)}")
            if b != bases[0]:
                out.append(f"layout: {b}: {overlap(places, bases[0], b, pads)}")
            continue
        engines = {f"pffft@{b}+{p}" for p in pads}
        for prec in dict.fromkeys(r["prec"] for r in rows if r["engine"] in engines):
            copy, why = ran(places, rows, b, pads, prec)
            for e in entries:
                e.setdefault("ran", {})[prec] = copy
            ran_copy[b, prec] = copy
            if copy is None:
                out.append(f"layout: {b} {prec}: the copy that ran is unknown ({why}): "
                           "no verdict on the kernels sampled")
                continue
            kernels = [copy_kernels(e, copy) for e in entries]
            out.append(f"layout: {b} {prec} (copy {copy}): {coverage_of(kernels)}")
            first = ran_copy.get((bases[0], prec))
            if b != bases[0] and first is not None:
                other = [copy_kernels(places.get(f"{bases[0]}+{p}", {}), first) for p in pads]
                out.append(f"layout: {b} {prec}: {overlap_of(other, kernels, f'{bases[0]} (copy {first})')}")
    return out


def ran(places, rows, base, pads, prec):
    """(copy, None): the copy of pffft_priv_impl.hpp that the setups of
    precision prec ran on every pad of revision base, or (None, why it is
    not known). A library with one copy of prec ran that one. With more than
    one (a build with SIMD variants), the rows' column simd names the
    variant that ran, whose copy has one of the tags layout.variant_tags()
    of that name."""
    found = set()
    for p in pads:
        e = places.get(f"{base}+{p}", {})
        if not e.get("functions"):
            return None, f"no addresses for {base}+{p}"
        known = {f[0] for f in e["functions"] if f[3] not in (None, layout.UNKNOWN)}
        # a kernel that Apple's linker folded into another of the same code has no
        # object of its own: it is that function, whose copy is known
        if any(f[3] == layout.UNKNOWN and is_kernel(f) and f[0] not in known for f in e["functions"]):
            return None, f"kernels of {base}+{p} of an unknown copy: {e.get('source')}"
        if any(f[3] is None and is_kernel(f) for f in e["functions"]):
            return None, f"kernels of {base}+{p} in no copy (their object holds no *_transform_internal)"
        copies = [c for c, v in e["copies"].items() if v["prec"] == prec]
        if not copies:
            return None, f"{base}+{p} has no copy of {prec}"
        if any(e["copies"][c]["obj"] is None for c in copies):
            return None, f"{base}+{p}: no objects for the copies of {prec} ({e.get('source')})"
        if len(copies) == 1:
            found.add(copies[0])
            continue
        names = {r.get("simd") or None for r in rows if r["engine"] == f"pffft@{base}+{p}" and r["prec"] == prec}
        if len(names) != 1 or None in names:
            return None, (f"{base}+{p} has the copies {', '.join(copies)}, and its setups ran "
                          + (", ".join(sorted(n for n in names if n)) if len(names) > 1 else "no named variant"))
        name = names.pop()
        cands = [layout.copy_name(prec, t) for t in layout.variant_tags(name)]
        copy = next((c for c in cands if c in copies), None)
        if copy is None:
            return None, f"{base}+{p} ran {name}, but has no copy {cands[0]}, only {', '.join(copies)}"
        found.add(copy)
    if len(found) != 1:
        return None, f"the {NOUN}s of {base} ran other copies: {', '.join(sorted(found))}"
    return found.pop(), None


def copy_kernels(entry, copy) -> dict:
    """{kernel: address} of the kernels (KERNELS, by layout.kernel_base())
    of copy in a layout entry of format 2, in the order of the addresses; a
    kernel by its base, as it is called now (symbols.current_name(): a pass
    of C and the template instance since are one kernel), or by its name
    where the copy has its base twice (GCC's clones: .constprop.0 and .1).
    Not GCC's .cold parts: they lie away from the kernel."""
    fns = [f for f in entry.get("functions", []) if f[3] == copy and is_kernel(f)]
    count = {}
    for f in fns:
        count[f[4]] = count.get(f[4], 0) + 1
    return {(symbols.current_name(f[4]) if count[f[4]] == 1 else f[1]): f[0]
            for f in sorted(fns, key=lambda f: (f[0], f[1]))}


def is_kernel(f) -> bool:
    """A function [address, name, object, copy, base] of a layout entry is
    a kernel (by its base), not GCC's .cold part of one."""
    return symbols.current_name(f[4]) in KERNELS and not layout.is_cold(f[1])


def overlap(places, a, b, pads) -> str:
    """For how many kernels revision b took the same offsets modulo 64 over
    the pads as revision a, from a layout file of format 1 (every copy, by
    its name in "symbols")."""
    sa = [old_kernels(places.get(f"{a}+{p}", {}).get("symbols")) for p in pads]
    sb = [old_kernels(places.get(f"{b}+{p}", {}).get("symbols")) for p in pads]
    if not all(s is not None for s in sa + sb):
        return "no kernel offsets"
    return overlap_of(sa, sb, a)


def overlap_of(sa, sb, a) -> str:
    """For how many kernels the pads put the addresses sb at the same
    offsets modulo 64 as the addresses sa (of revision a; [{kernel:
    address}] per pad). Only then do the pads compare the two at the same
    layouts; with other offsets, "slower at every pad" can still be layout
    (code before the kernel that changed size moves it by other amounts)."""
    names = [n for n in sa[0] if all(n in s for s in sa + sb)] if sa else []
    # those that cannot be compared: without them a count of all common ones
    # would look complete
    lone = [n for n in dict.fromkeys(n for s in sa + sb for n in s) if n not in names]
    lone = f"; not compared, on one side only: {some(lone)}" if lone else ""
    if not names:
        return f"no common kernels with {a}{lone}"
    same = [n for n in names if sorted(s[n] % 64 for s in sa) == sorted(s[n] % 64 for s in sb)]
    differ = [n for n in names if n not in same]
    return (f"kernels at the same offsets modulo 64 over the {NOUN}s as {a}: {len(same)} of {len(names)}"
            + (f"; others: {some(differ)}" if differ else "") + lone)


def some(names) -> str:
    return " ".join(names[:12]) + (" ..." if len(names) > 12 else "")


# the kernels of the short transforms by their base (layout.kernel_base(), the
# C functions of fft/api.hpp without the copy's prefix): drivers, passes, reorderings; each
# as it is called now (symbols.current_name() of its name in an older revision)
KERNELS = ("transform_internal", "rfftf1_ps", "rfftb1_ps", "cfftf1_ps",
           "radf2", "radf3<0>", "radf4<0>", "radf5<0>", "radf6", "radf8",
           "radb2", "radb3<0>", "radb4<0>", "radb5<0>", "radb6<0>", "radb8<0>",
           "passf2", "passf3<0>", "passf4<0>", "passf5", "passf6<0>", "passf8<0>",
           "real_finalize_reorder", "real_reorder_preprocess", "cplx_finalize_reorder", "cplx_reorder_preprocess")


def old_kernels(syms):
    """{name: address} of the kernels among the symbols of a layout file of
    format 1 ({name: address}: the f64 copy of a static function as NAME#2,
    GCC's clones as NAME.isra.0), or None if there are none. A renamed
    kernel gets its new name. What follows the name stays."""
    if not syms:
        return None
    out = {}
    for name, addr in syms.items():
        plain = name.split("#")[0]
        base = layout.kernel_base(plain)
        if base in ("pffft_transform_internal", "pffftd_transform_internal"):
            base = "transform_internal"
        now = symbols.current_name(base)
        if now in KERNELS and not layout.is_cold(plain):
            out[now + name[len(base):] if name.startswith(base) else name] = addr
    return out


def selftest() -> int:
    """The report compares a kernel of C with the template instance that
    replaced the kernel, and names a kernel that only one side has."""
    names = [("pffft_transform_internal", "transform_internal", "pffft_transform_internal", "transform_internal"),
             ("rfftf1_ps", "rfftf1_ps", "rfftf1_ps", "rfftf1_ps"),
             ("radf4_ps", "radf4_ps", "_ZN12_GLOBAL__N_15Real4I2F4E5radf4ILi0EEEvv", "radf4<0>"),
             ("radf8_ps", "radf8_ps", "_ZN12_GLOBAL__N_15Real8I2F4E5radf8Evv", "radf8")]

    def places(k, offsets, more=()):
        """{kernel: address} per pad of revision k (0: C, 1: C++), as the
        two formats of the layout file have it."""
        fns = [[a, n[2 * k], "pffft", "f32", n[2 * k + 1]] for a, n in zip(offsets, names)] + list(more)
        return (copy_kernels({"functions": fns}, "f32"),
                old_kernels({f[1] if f[4] == "transform_internal" else f[4]: f[0] for f in fns}))
    failed = 0
    for form in (0, 1):
        a = [places(0, o)[form] for o in ((0, 128, 256, 512), (16, 144, 272, 528))]
        b = [places(1, o)[form] for o in ((0, 128, 304, 512), (16, 144, 320, 528))]
        lone = [places(1, (0, 128, 256, 512), [[640, "passf5", "pffft", "f32", "passf5"]])[form]] * 2
        for what, sb, want in (
                ("the same offsets", a, "4 of 4"),
                ("a pass at other offsets", b, "3 of 4; others: radf4<0>"),
                ("a kernel on one side only", lone, "not compared, on one side only: passf5")):
            text = overlap_of(a, sb, "A")
            ok = want in text
            failed += not ok
            print(f"{'ok' if ok else 'FAILED'}: layout file of format {2 - form}: {what}: {text}")
    # a revision of C with a file for eight lanes: its copy has each pass for both
    a, b = ([layout.Fn(at, "passf8_ps", "pffft", "f32", "passf8_ps"),
             layout.Fn(at + 512, "passf8_ps", "pffft_eight", "f32", "passf8_ps/8")] for at in (0, 64))
    moved, kernels = copy_shifts(a, b), copy_kernels({"functions": [list(f) for f in a]}, "f32")
    ok = moved["f32"]["same"] == moved["f32"]["of"] == 2 and kernels == {"passf8<0>": 0}
    failed += not ok
    print(f"{'ok' if ok else 'FAILED'}: a copy with four and eight lanes: {moved}, {kernels}")
    return 1 if failed else 0


def coverage(places, base, pads) -> str:
    """How many offsets modulo 64 the kernels took over the pads, from a
    layout file of format 1 (every copy, by its name in "symbols")."""
    syms = [old_kernels(places.get(f"{base}+{p}", {}).get("symbols")) for p in pads]
    if not all(s is not None for s in syms):
        return "no kernel offsets"
    return coverage_of(syms)


def coverage_of(syms) -> str:
    """How many offsets modulo 64 the kernels took over the pads ([{kernel:
    address}] per pad): a pad that moves a kernel only by multiples of 64
    does not vary where its loops lie in the 64-byte blocks."""
    count = {}
    for name in syms[0] if syms else {}:
        if all(name in s for s in syms):
            count[name] = len({s[name] % 64 for s in syms})
    if not count:
        return "no kernels found"
    hist = {}
    for k in count.values():
        hist[k] = hist.get(k, 0) + 1
    fixed = [n for n, k in count.items() if k == 1]
    return (f"kernels by number of offsets modulo 64 over the {NOUN}s: "
            + ", ".join(f"{k}: {hist[k]}" for k in sorted(hist, reverse=True))
            + (f"; the same at every {NOUN}: {' '.join(fixed)}" if fixed else ""))


def report(rows, engines) -> str:
    """Per (prec, xform, n): each engine's speed-up over the first, in % (median [min, max])."""
    out = []
    base = engines[0]
    for prec, xform in dict.fromkeys((r["prec"], r["xform"]) for r in rows):
        out.append(f"\n{prec} {xform}: speed-up over {base}, % (median, range); >0: faster")
        out.append("n".rjust(8) + "".join(e.removeprefix("pffft@").rjust(22) for e in engines[1:]))
        for n in sorted({r["n"] for r in rows if (r["prec"], r["xform"]) == (prec, xform)}):
            same = [r for r in rows if (r["prec"], r["xform"], r["n"]) == (prec, xform, n)]
            field = "cycles" if all(r["cycles"] is not None for r in same) else "ns"
            by = {}
            for r in same:
                by.setdefault(r["engine"], {})[r["trial"]] = r[field]
            line = str(n).rjust(8)
            for e in engines[1:]:
                d = [(by[base][t] / by[e][t] - 1) * 100 for t in by.get(base, {}) if t in by.get(e, {})]
                line += (f"{statistics.median(d):+.2f} [{min(d):+.1f},{max(d):+.1f}]" if d else "-").rjust(22)
            out.append(line + ("" if field == "cycles" else "  (ns)"))
    return "\n".join(out)


def report_pads(rows, bases, pads) -> str:
    """Per (prec, xform, n): the speed-up of each revision over the first one
    at the same pad, in % (median over trials), the range over the pads and
    the verdict; and the band, each revision's speed at each pad over its
    speed at the first pad."""
    out = []
    base = bases[0]
    for prec, xform in dict.fromkeys((r["prec"], r["xform"]) for r in rows):
        out.append(f"\n{prec} {xform}: speed-up over {base} at the same {NOUN}, % (median over trials); >0: faster")
        out.append(f"  band: each revision at each {NOUN} over itself at +{pads[0]}, max - min;"
                   f" slower*/faster*: at every {NOUN}, and by more than both bands")
        w = max(7, max(len(f"+{p}") + 1 for p in pads))  # long order tags: f-NAME
        head = "n".rjust(7) + "  " + "revision".ljust(14) + "".join(f"+{p}".rjust(w) for p in pads)
        out.append(head + "     min     max  verdict" + "       band")
        for n in sorted({r["n"] for r in rows if (r["prec"], r["xform"]) == (prec, xform)}):
            same = [r for r in rows if (r["prec"], r["xform"], r["n"]) == (prec, xform, n)]
            field = "cycles" if all(r["cycles"] is not None for r in same) else "ns"
            by = {}
            for r in same:
                by.setdefault(r["engine"], {})[r["trial"]] = r[field]

            def gain(a, b):  # speed-up of engine b over engine a, median over the trials of both
                ta, tb = by.get(f"pffft@{a}", {}), by.get(f"pffft@{b}", {})
                d = [(ta[t] / tb[t] - 1) * 100 for t in ta if t in tb]
                return statistics.median(d) if d else None

            base_band = [gain(f"{base}+{pads[0]}", f"{base}+{p}") for p in pads]
            for i, rev in enumerate(bases):
                band = [gain(f"{rev}+{pads[0]}", f"{rev}+{p}") for p in pads]
                band_txt = rng(band)
                if i == 0:
                    vals, verdict, tail = band, "(band)", ""
                else:
                    vals = [gain(f"{base}+{p}", f"{rev}+{p}") for p in pads]
                    verdict = judge(vals, max(spread(base_band), spread(band)))
                    tail = band_txt
                cells = "".join(("-" if v is None else f"{v:+.1f}").rjust(w) for v in vals)
                known = [v for v in vals if v is not None]
                span = (f"{min(known):+.2f}".rjust(8) + f"{max(known):+.2f}".rjust(8)) if known else " " * 16
                out.append(str(n).rjust(7) + "  " + rev[:14].ljust(14) + cells + span + "  " + verdict.ljust(10)
                           + tail.rjust(11) + ("" if field == "cycles" else "  (ns)"))
    return "\n".join(out)


def report_counts(rows, bases, pads, field) -> str:
    """Per (prec, xform, n) and revision: field (instructions or an event)
    per transform at each pad, the median over trials."""
    out = []
    for prec, xform in dict.fromkeys((r["prec"], r["xform"]) for r in rows):
        out.append(f"\n{prec} {xform}: {field.removeprefix('ev:')} per transform (median over trials)")
        w = max(10, max(len(f"+{p}") + 1 for p in pads))
        out.append("n".rjust(7) + "  " + "revision".ljust(14) + "".join(f"+{p}".rjust(w) for p in pads))
        for n in sorted({r["n"] for r in rows if (r["prec"], r["xform"]) == (prec, xform)}):
            for rev in bases:
                cells = ""
                for p in pads:
                    v = [r[field] for r in rows if (r["prec"], r["xform"], r["n"], r["engine"]) ==
                         (prec, xform, n, f"pffft@{rev}+{p}") and r[field] is not None]
                    cells += (f"{statistics.median(v):.1f}" if v else "-").rjust(w)
                out.append(str(n).rjust(7) + "  " + rev[:14].ljust(14) + cells)
    return "\n".join(out)


def spread(vals) -> float:
    known = [v for v in vals if v is not None]
    return max(known) - min(known) if known else 0.0


def rng(vals) -> str:
    known = [v for v in vals if v is not None]
    return f"{spread(known):.2f}" if known else "-"


def judge(vals, band=None) -> str:
    """slower: at every pad; faster: at every pad; layout: the sign depends on
    the pad. A * when the effect at every pad is larger than band, the wider
    of the two revisions' bands: the pads sample the layouts of each revision
    (a changed revision moves its kernels by other amounts than the pads do,
    so that no pad puts both at the same offsets), and the band says how much
    layout moves each one's speed; an effect beyond it is not layout."""
    known = [v for v in vals if v is not None]
    if not known:
        return "-"
    if max(known) < 0:
        return "slower" + ("*" if band is not None and max(known) < -band else "")
    if min(known) > 0:
        return "faster" + ("*" if band is not None and min(known) > band else "")
    return "layout"


if __name__ == "__main__":
    try:
        main()
    except targets.Error as e:
        sys.exit(f"compare_many.py: {e}")
