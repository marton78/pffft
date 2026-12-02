#!/usr/bin/env python3
"""Compare the speed of pffft at two revisions, measured side by side.

    python3 benchmarks/compare.py REV_A REV_B [--target T] [--sizes LIST] [--prec LIST]
                             [--xform LIST] [--launches 3] [--trials 2] [--fftw] [--loss 2]
                             [--cmake A|B|*=ARGS ...] [--tune A|B|*=SPEC ...] [-o FILE]
    python3 benchmarks/compare.py REV_A REV_B --bench mixers [--funcs LIST] [--sizes LIST] ...
    python3 benchmarks/compare.py --report FILE [--loss 2]

A revision is anything git rev-parse understands, or '.' for the working tree.
Each is built as a shared library with its own CMake; bench_fft from the working
tree loads both and times them batch by batch, in random order, in one process.
That process is launched several times, because at small n one launch can
favour one library in all its trials (code placement, which trials do not
vary); the range then shows it. "B vs A" is B's speed-up over A, cost of A
over cost of B: positive means B is faster. "B-A" is the difference of the
medians per transform, in the table's unit: a constant one over n is a cost
per call, one that grows with n a cost per point. "instr B-A" is the same for
the retired instructions, where they were counted (Linux): a cycle difference
without one is layout or a stall. Under the tables come the losses: the
cases where B is slower by --loss percent or more (default 2), as a PR's
Losses section lists them. -o saves the measurements of all launches as one
CSV, for plot.py; --report FILE prints the tables of such a CSV again.
--cmake A="ARGS" builds A's library with these CMake arguments added (B, or
* for both, likewise): e.g. two compilers, --cmake B="-T ClangCL" for
clang-cl against MSVC on Windows.
--tune A=SPEC makes A's setups with its library's default tuning changed by
SPEC (bench_fft --help; B, or * for both, likewise; the SPECs of a side are
joined, the last value of a key wins): e.g. --tune B=variant=2 times B's SIMD
variant 2, and bench_fft refuses to start if B's library cannot run it on
this CPU. Two tunings of one build load the same library file. The report
says which SIMD variant each side ran per precision (bench_fft's simd
column) and warns if a side ran another variant than it was forced to.
--bench mixers compares pfdsp instead (the mixers, carrier generators and
CIC decimators): bench_pfdsp times the two revisions' libpfdsp, a table per
function, per call; --funcs picks functions, --sizes the block lengths.
--fftw, --tune, --prec and --xform are for the FFT only.
"""
from __future__ import annotations

import argparse
import os
import shutil
import statistics
import sys
from pathlib import Path

import results
import targets

# powers of two 32 to 2^20, and from bench_fft's picked sizes one with each of
# the odd parts 3, 5, 15, 9 (the radix-3 ido == 3 path), 45, 75, 125, 375 and
# 3125 (five radix-5 passes)
DEFAULT_SIZES = "pow2,96,160,480,1152,1440,2400,4000,15360,48000,100000"
# block lengths of --bench mixers: in L1 and L2, and 1048576 for the outer
# caches (it still fits a large L2 or L3)
MIXER_SIZES = "64,256,1024,8192,1048576"

FFT_ENGINES = ["pffft@A", "pffft@B"]
MIXER_ENGINES = ["pfdsp@A", "pfdsp@B"]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("rev_a", metavar="REV_A", nargs="?", help="a git revision, or . for the working tree")
    ap.add_argument("rev_b", metavar="REV_B", nargs="?", help="the same; B vs A > 0 means B is faster")
    ap.add_argument("--report", metavar="FILE", type=Path,
                    help="print the tables of a CSV that compare.py -o saved, instead of measuring")
    ap.add_argument("--cmake", action="append", default=[], metavar="A|B|*=ARGS",
                    help="CMake arguments for the library of A, of B, or of both with * (repeatable)")
    ap.add_argument("--tune", action="append", default=[], metavar="A|B|*=SPEC",
                    help="tuning of the setups of A, of B, or of both with *, e.g. B=variant=2 (repeatable)")
    ap.add_argument("--loss", type=float, default=2.0, metavar="PCT",
                    help="list the cases where B is slower by PCT %% or more, under the tables (default: 2)")
    ap.add_argument("--target", default="local", help="local, android[:serial] or ios[:udid] (default: local)")
    ap.add_argument("--bench", choices=("fft", "mixers"), default="fft",
                    help="fft: pffft with bench_fft (default); mixers: pfdsp with bench_pfdsp")
    ap.add_argument("--sizes", help=f"bench_fft --sizes (default: {DEFAULT_SIZES}); with --bench mixers "
                                    f"bench_pfdsp --sizes (default: {MIXER_SIZES})")
    ap.add_argument("--funcs", help="with --bench mixers: bench_pfdsp --funcs, the functions to time (default: all)")
    ap.add_argument("--prec", help="f32, f64 or f32,f64 (default: all built)")
    ap.add_argument("--xform", help="real, cplx or real,cplx (default: both)")
    ap.add_argument("--launches", type=int, default=3, help="separate runs of bench_fft (default: 3)")
    ap.add_argument("--trials", type=int, default=2, help="trials per launch (default: 2)")
    ap.add_argument("--fftw", action="store_true", help="also measure FFTW (FFTW_MEASURE plans, n <= 65536), for reference")
    ap.add_argument("-o", metavar="FILE", type=Path, help="save the CSV of all launches to FILE")
    args = ap.parse_args()
    if args.report:
        print(saved_report(args.report, args.loss), end="")
        return
    if not args.rev_b:
        ap.error("give two revisions, or --report FILE")
    mixers = args.bench == "mixers"
    if mixers:
        fft_only = [f"--{o}" for o in ("fftw", "tune", "prec", "xform") if getattr(args, o)]
        if fft_only:
            ap.error(f"{', '.join(fft_only)}: for the FFT only, not with --bench mixers")
    elif args.funcs:
        ap.error("--funcs: only with --bench mixers")
    sizes = args.sizes or (MIXER_SIZES if mixers else DEFAULT_SIZES)
    try:  # before anything is built
        cmake = targets.cmake_options(args.cmake, ["A", "B"])
        tune = targets.tune_options(args.tune, ["A", "B"])
    except targets.Error as e:
        ap.error(str(e))
    if args.launches < 1:
        ap.error("--launches must be at least 1")
    if args.o and not os.access(args.o.parent, os.W_OK):  # fail now, not after measuring
        ap.error(f"cannot write to {args.o.parent}")

    target = targets.make_target(args.target)
    (commit_a, src_a), (commit_b, src_b) = targets.export_rev(args.rev_a), targets.export_rev(args.rev_b)
    if mixers:
        harness = target.build_harness(targets.REPO, cmake_target="bench_pfdsp")
        lib_kind = {"cmake_target": "PFDSP", "names": targets.PFDSP_LIB_NAMES}
    else:
        harness = target.build_harness(targets.REPO, fftw=args.fftw)
        lib_kind = {}
    libs = {"A": target.build_lib(src_a, "A", cmake["A"], targets.variant_name(cmake["A"]), **lib_kind),
            "B": target.build_lib(src_b, "B", cmake["B"], targets.variant_name(cmake["B"]), **lib_kind)}
    if libs["B"] == libs["A"] and tune["A"] == tune["B"]:
        # a copy, so that the process loads the code twice, as for two revisions;
        # two tunings of one build load the same file, so that they run the same code
        libs["B"] = libs["A"].with_name("copy-" + libs["A"].name)
        shutil.copy2(libs["A"], libs["B"])

    if mixers:
        engines = MIXER_ENGINES
        bench_args = ["--sizes", sizes, "--trials", str(args.trials)] + (["--funcs", args.funcs] if args.funcs else [])
    else:
        engines = FFT_ENGINES + (["fftw-meas"] if args.fftw else [])
        bench_args = ["--sizes", sizes, "--trials", str(args.trials), "--engines", ",".join(engines)]
    for label in "AB":
        if tune[label]:
            bench_args += ["--tune", f"{label}={tune[label]}"]
    for option in ("prec", "xform"):
        if getattr(args, option):
            bench_args += [f"--{option}", getattr(args, option)]
    rows = []
    for launch in range(args.launches):
        meta, launch_rows = results.read_csv(target.run(harness, bench_args, libs))
        for r in launch_rows:
            r["trial"] += launch * args.trials
        rows += launch_rows
    if args.o:
        meta.update(trials=args.launches * args.trials, launches=args.launches,
                    A=f"{args.rev_a} ({commit_a[:10]})", B=f"{args.rev_b} ({commit_b[:10]})")
        if args.cmake:
            meta.update(cmake=" ; ".join(args.cmake))
        if args.tune:
            meta.update(tune=" ; ".join(args.tune))
        results.write_csv(args.o, meta, rows)

    for label, rev, commit in (("A", args.rev_a, commit_a), ("B", args.rev_b, commit_b)):
        extra = f", CMake {' '.join(cmake[label])}" if cmake[label] else ""
        extra += f", tune {tune[label]}" if tune[label] else ""
        print(f"{label} = {rev} ({'working tree' if commit == '.' else commit}{extra})")
    if commit_a == commit_b and cmake["A"] == cmake["B"] and tune["A"] == tune["B"]:
        print("A and B are the same code: the differences show the noise floor")
    print(f"{meta.get('cpu')}, {meta.get('os')}, counter: {meta.get('counter')}")
    print(simd_lines(meta, rows, engines[:2]), end="")
    print(f"{'pfdsp' if mixers else 'pffft_transform_ordered'}, B vs A: median and range over {args.launches} "
          f"launches x {args.trials} trials; positive: B is faster\n")
    print(compare_tables(rows, engines, args.loss, per="call" if mixers else "transform"), end="")


def saved_report(path: Path, loss: float) -> str:
    """The header and tables of a CSV that compare.py -o saved."""
    meta, rows = results.read_csv(path)
    present = list(dict.fromkeys(r["engine"] for r in rows))
    # bench_pfdsp's CSV says so in its header; the engines tell files without the line
    mixers = meta.get("bench") == "pfdsp" or all(e in present for e in MIXER_ENGINES)
    pair = MIXER_ENGINES if mixers else FFT_ENGINES
    if not all(e in present for e in pair):
        raise targets.Error(f"{path}: not a CSV of compare.py (engines {', '.join(present)}); "
                            "compare_many.py --report reads those of compare_many.py")
    engines = pair + [e for e in present if e not in pair]
    trials = meta.get("trials", "?")
    launches = meta.get("launches", "?")
    cmake = f", CMake: {meta['cmake']}" if meta.get("cmake") else ""
    tune = {label: f", tune {meta[f'tune {label}']}" if meta.get(f"tune {label}") else "" for label in "AB"}
    head = [f"A = {meta.get('A', '?')}{tune['A']}", f"B = {meta.get('B', '?')}{tune['B']}{cmake}",
            f"{meta.get('cpu')}, {meta.get('os')}, counter: {meta.get('counter')}",
            simd_lines(meta, rows, pair) + f"{'pfdsp' if mixers else 'pffft_transform_ordered'}, B vs A: median "
            f"and range over {trials} trials ({launches} launches); positive: B is faster", ""]
    return "\n".join(head) + "\n" + compare_tables(rows, engines, loss, per="call" if mixers else "transform")


def simd_lines(meta, rows, engines=FFT_ENGINES) -> str:
    """What SIMD variant A and B (engines) ran, then the warnings
    (results.simd_summary), a line each; '' for files from before the simd
    column, and for libraries that do not say (pfdsp before its runtime
    dispatch)."""
    lines, warnings = results.simd_summary(meta, rows, engines=engines)
    return "".join(f"{line}\n" for line in lines + [f"WARNING: {w}" for w in warnings])


def signed(x) -> str:
    return "-" if x is None else f"{x:+.2f}" if abs(x) < 100 else f"{x:+.1f}"


def compare_tables(rows, engines, loss: float = 2.0, per: str = "transform") -> str:
    """One table per (precision, transform kind), or per function of
    bench_pfdsp: cost of A and B, B vs A with its range, B-A (the difference
    of the medians per transform, or per call: per) and, where counted, the
    difference in instructions; then the cases where B is slower by loss
    percent or more. Cycles where A and B have them in every trial, else
    nanoseconds."""
    cases = {f: results.by_case(rows, f) for f in ("cycles", "ns", "instructions")}
    blocks, notes, losses = [], set(), []
    for prec, xform in dict.fromkeys((r["prec"], r["xform"]) for r in rows):
        lines = []
        for n in sorted({r["n"] for r in rows if (r["prec"], r["xform"]) == (prec, xform)}):
            field = "cycles" if all(r["cycles"] is not None for r in rows if r["engine"] in engines[:2]
                                    and (r["prec"], r["xform"], r["n"]) == (prec, xform, n)) else "ns"
            a, b, *ref = (cases[field].get((e, prec, xform, n)) for e in engines)
            ia, ib = (cases["instructions"].get((e, prec, xform, n)) for e in engines[:2])
            cells = [results.fmt(v and statistics.median(v)) for v in (a, b)]
            delta = statistics.median(b) - statistics.median(a) if a and b else None
            instr = statistics.median(ib) - statistics.median(ia) if ia and ib else None
            if a and b and len(a) == len(b):
                diff, lo, hi = results.summary([(x / y - 1) * 100 for x, y in zip(a, b)])  # speed-up
                cells += [f"{diff:+.2f}%", f"{lo:+.2f} .. {hi:+.2f}"]
                if diff <= -loss:
                    losses.append((prec, xform, n, field, diff, lo, hi, delta, instr))
            else:
                cells += ["-", "-"]
            cells.append(signed(delta))
            lines.append((n, field, cells, instr, [results.fmt(v and statistics.median(v)) for v in ref]))
        unit = "cycles" if any(field == "cycles" for _, field, *_ in lines) else "ns"
        counted = any(instr is not None for *_, instr, _ in lines)
        body = []
        for n, field, cells, instr, ref in lines:
            mark = ("" if results.is_pow2(n) else "*") + ("" if field == unit else " ns")
            notes.update(mark.split())
            body.append([f"{n}{mark}"] + cells + ([signed(instr)] if counted else []) + ref)
        title = f"{prec} {xform}: {results.UNITS[unit].replace('per transform', f'per {per}')}, fastest batch"
        header = ["n", "A", "B", "B vs A", "range", "B-A"] + (["instr B-A"] if counted else []) + engines[2:]
        blocks.append(results.table(title, header, body))
    texts = {"*": "* not a power of two", "ns": "ns: in nanoseconds, as cycles were not counted in every trial"}
    out = "\n".join(blocks) + "".join(f"\n{t}" for m, t in texts.items() if m in notes) + "\n"
    out += f"\nlosses: B slower by {loss:g}% or more (median over trials)"
    if not losses:
        return out + ": none\n"
    out += (f", with the range, B-A per {per}"
            + (" and in instructions" if any(x[-1] is not None for x in losses) else "") + "\n")
    for prec, xform, n, field, diff, lo, hi, delta, instr in losses:
        out += (f"  {prec} {xform} {n}: {diff:+.2f}% ({lo:+.2f} .. {hi:+.2f}), {signed(delta)} {field}"
                + (f", {signed(instr)} instructions" if instr is not None else "") + "\n")
    return out


if __name__ == "__main__":
    try:
        main()
    except targets.Error as e:
        sys.exit(f"compare.py: {e}")
