#!/usr/bin/env python3
"""The accuracy gate: pffft at two revisions against an exact FFT, on the same inputs.

    python3 benchmarks/accuracy.py REV_A REV_B [--bits] [--target T] [--sizes LIST] [--max N]
                              [--seeds 4] [--prec LIST] [--xform LIST] [--common]
                              [--cmake A|B|*=ARGS ...] [--tune A|B|*=SPEC ...]
                              [-o FILE]

A revision is anything git rev-parse understands, or '.' for the working tree.
Each is built twice as a shared library: as configured by default, and as the
split library, whose setups split every array of more than 1 KiB into blocks:
with the tuning split=1k (bench_fft --tune), or in a revision from before the
tuning, built with PFFFT_SPLIT_MAX=1024 (one from before the split transforms
builds the same library twice).
bench_fft --accuracy from the working tree loads all four and gives them the
same random inputs (benchmarks/accuracy.c). The gate fails if

  - a check within one build fails: in place against out of place, ordered
    against pffft_transform + pffft_zreorder (bit for bit), or an error of one
    input above the absolute limit (2e-6 in f32, 5e-15 in f64), or a result
    or an error that is not a finite number;
  - the split build of a revision differs from its default build in one bit;
  - B is measurably less accurate than A: at one case (precision, kind,
    length) B's error over A's exceeds 1 + --case-tol, or the geometric mean
    of that ratio over the lengths of a precision and kind exceeds
    1 + --class-tol; for the forward and for the backward transform alike.

B need not give A's bits: whether it does is reported, not judged, but with
--bits, for changes that move data and compute nothing new, B must give A's
bits in every case, and no errors are measured (many times faster). The error
is relative RMS, pooled over at least 4 * 4096 points per case, against a
double-double FFT (error about 1e-31), forward on a random signal and
backward on a random spectrum. The round trip is shown, not judged: errors of
the twiddles largely cancel in it. docs/accuracy.md has the calibration
of the tolerances.

On x86-64 with AVX2, and on RISC-V with 256-bit registers, some transforms run
with eight lanes (real ones in f32 only). Split ones run with four, except
complex ones in f32 on x86-64. Four lanes give other bits, so the check of the
split library fails. Check in two runs: the four lanes with
--tune '*=eight=0,radix8=never', the eight lanes with
--no-split --tune '*=split=never' (docs/accuracy.md, "Eight lanes"). A radix 8
at the top of split complex transforms (x86-64 with AVX2) also gives other bits
than no split. "Split transforms with a radix 8" there has its check.

--cmake A="ARGS" builds A's libraries with these CMake arguments added (B,
or * for both, likewise): e.g. --cmake B="-DPFFFT_DISABLE_PREFETCH=ON" checks a
build without the prefetches. On Windows both are built with clang-cl
(-T ClangCL) unless the arguments name another toolset.

--tune A=SPEC makes the setups of A's libraries with the default tuning
changed by SPEC (bench_fft --help; B, or * for both, likewise; the SPECs
of a side are joined, the last value of a key wins); the split library
gets SPEC,split=1k. --tune B=variant=K checks B's SIMD variant K: bench_fft
refuses to start if B's library cannot run it on this CPU (docs/accuracy.md
has the checks per variant). The report says which variant each library
ran per precision. Besides the checks above, the gate fails if a library ran
another variant than it was forced to.

A case that only one side measured fails the gate too: A and B, and each split
library and its default one, must have measured the same cases (precision,
kind, length). --common judges the cases that both sides have and only prints
the others, for revisions that take different lengths or were built with
different precisions. Without a case in common, or if a library measured
nothing, the gate fails with --common as well.
"""
from __future__ import annotations

import argparse
import math
import os
import statistics
import sys
from pathlib import Path

import results
import targets

# the docs' lengths: powers of two to 2^22 (split under every default
# split threshold but the Neoverse's for real transforms), 3, 5, 9 and 15 times powers of two (radix 3, 5, 6 and the
# twiddle-free radix-8 and radix-6 last passes), and bench_fft's picked lengths
# (up to six radix-5 passes)
DEFAULT_SIZES = "all,picked"
DEFAULT_MAX = 4194304
# The tolerances: docs/accuracy.md says why these
CASE_TOL = 0.05
CLASS_TOL = 0.01


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("rev_a", metavar="REV_A", help="the baseline: a git revision, or . for the working tree")
    ap.add_argument("rev_b", metavar="REV_B", help="the revision to check against it")
    ap.add_argument("--target", default="local",
                    help="local, rosetta[:arch] (x86-64 under Rosetta on an Apple Mac, -march=arch, default "
                         "haswell), android[:serial] or ios[:udid] (default: local)")
    ap.add_argument("--sizes", default=DEFAULT_SIZES, help=f"bench_fft --sizes (default: {DEFAULT_SIZES})")
    ap.add_argument("--max", type=int, default=DEFAULT_MAX, help=f"bench_fft --max (default: {DEFAULT_MAX})")
    ap.add_argument("--seeds", type=int, default=4,
                    help="inputs for at least SEEDS * 4096 points per case, at least one (default: 4)")
    ap.add_argument("--prec", help="f32, f64 or f32,f64 (default: all built)")
    ap.add_argument("--xform", help="real, cplx or real,cplx (default: both)")
    ap.add_argument("--case-tol", type=float, default=CASE_TOL,
                    help=f"largest error ratio B/A of one case (default: {CASE_TOL})")
    ap.add_argument("--class-tol", type=float, default=CLASS_TOL,
                    help=f"largest mean error ratio B/A of a precision and kind (default: {CLASS_TOL})")
    ap.add_argument("--no-split", action="store_true", help="do not build and check the split libraries")
    ap.add_argument("--bits", action="store_true",
                    help="B must give A's bits in every case; no errors against the exact FFT (fast)")
    ap.add_argument("--common", action="store_true",
                    help="judge only the cases that both sides measured (default: a case that one side lacks fails)")
    ap.add_argument("-v", "--verbose", action="store_true", help="print every case, not only the flagged ones")
    ap.add_argument("--cmake", action="append", default=[], metavar="A|B|*=ARGS",
                    help="CMake arguments for the libraries of A, of B, or of both with * (repeatable)")
    ap.add_argument("--tune", action="append", default=[], metavar="A|B|*=SPEC",
                    help="tuning of the setups of A, of B, or of both with *, e.g. B=variant=1 (repeatable)")
    ap.add_argument("-o", metavar="FILE", type=Path, help="save the CSV of bench_fft --accuracy to FILE")
    args = ap.parse_args()
    if args.o and not os.access(args.o.parent, os.W_OK):
        ap.error(f"cannot write to {args.o.parent}")

    try:  # before anything is built
        cmake = targets.cmake_options(args.cmake, ["A", "B"])
        tune = targets.tune_options(args.tune, ["A", "B"])
    except targets.Error as e:
        ap.error(str(e))
    target = targets.make_target(args.target)
    revs = {"A": targets.export_rev(args.rev_a), "B": targets.export_rev(args.rev_b)}
    harness = target.build_harness(targets.REPO)
    libs, tunes = {}, {}
    for label, (commit, src) in revs.items():
        extra = cmake[label]
        libs[label] = target.build_lib(src, label, extra, targets.variant_name(extra))
        tunes[label] = tune[label]
        if not args.no_split:
            split = extra + ["-DPFFFT_SPLIT_MAX=1024"]
            libs[f"{label}-split"] = target.build_lib(src, f"{label}-split", split, "split" if not extra else targets.variant_name(split, "split"))
            # one --tune per label (bench_fft); split last, so that no split= of SPEC undoes it
            tunes[f"{label}-split"] = ",".join(x for x in (tune[label], "split=1k") if x)
    bench_args = ["--accuracy", "--seeds", str(args.seeds), "--sizes", args.sizes, "--min", "16",
                  "--max", str(args.max)]
    for label, spec in tunes.items():
        if spec:
            bench_args += ["--tune", f"{label}={spec}"]
    if args.bits:
        bench_args.append("--bits-only")
    for option in ("prec", "xform"):
        if getattr(args, option):
            bench_args += [f"--{option}", getattr(args, option)]
    text = target.run(harness, bench_args, libs)
    if args.o:
        extra = "".join(f"# cmake {label}: {' '.join(cmake[label])}\n" for label in "AB" if cmake[label])
        first, _, rest = text.partition("\n")  # after the format line, among the header's
        args.o.write_text(first + "\n" + extra + rest if extra else text)
    meta, rows = read(text)

    for label, rev in (("A", args.rev_a), ("B", args.rev_b)):
        commit = revs[label][0]
        more = f", CMake {' '.join(cmake[label])}" if cmake[label] else ""
        more += f", tune {tune[label]}" if tune[label] else ""
        print(f"{label} = {rev} ({'working tree' if commit == '.' else commit}{more})")
    print(f"{meta.get('cpu')}, {meta.get('os')}, {meta.get('compiler')}; "
          f"at least {meta.get('seeds')} x 4096 points per case")
    failures = gate(meta, rows, args, tunes)
    if target.status and not failures:  # no row shows a length that all libraries refuse, or missing memory
        failures = "bench_fft --accuracy failed; see its messages above"
    print("\nPASSED" if not failures else f"\nFAILED: {failures}")
    sys.exit(1 if failures else 0)


def gate(meta, rows, args, tunes) -> str:
    """Prints the SIMD variant each library ran and the tables; returns what
    failed, or '' if all passed. tunes maps each label (A, A-split, ...) to
    its tuning SPEC."""
    ran, wrong = results.simd_summary(meta, rows, tunes, list(tunes))
    print("".join(f"{line}\n" for line in ran + [f"WARNING: {w}" for w in wrong]))
    return "; ".join(x for x in [report(rows, args, list(tunes))] + wrong if x)


def read(text: str):
    """(meta, rows) of the CSV of bench_fft --accuracy."""
    meta, rows, columns = {}, [], None
    for line in text.splitlines():
        line = line.strip()
        if line.startswith("#"):
            key, sep, value = line[1:].partition(":")
            if sep:
                meta[key.strip()] = value.strip()
        elif line and columns is None:
            columns = line.split(",")
        elif line:
            r = dict(zip(columns, line.split(",")))
            r["n"], r["inputs"] = int(r["n"]), int(r["inputs"])
            for m in ("fwd", "bwd", "rt", "fwd_max", "bwd_max", "rt_max"):
                r[m] = number(r[m]) if r[m] else None  # fwd, bwd empty with --bits-only
            rows.append(r)
    if columns is None or columns[:2] != ["engine", "prec"] or "bwd_max" not in columns:
        raise targets.Error("bench_fft --accuracy wrote no CSV of this format")
    return meta, rows


def number(text: str) -> float:
    """float(text); NaN for what it does not take, as the NaN of some C
    libraries ('-nan(ind)')."""
    try:
        return float(text)
    except ValueError:
        return math.nan


HASHES = ("hash_fwd", "hash_bwd", "hash_un")
MEASURES = ("fwd", "bwd", "rt")
GATED = ("fwd", "bwd")


def same_cases(cases, one: str, other: str, common: bool) -> str:
    """Prints the cases that only one of two libraries measured; returns what
    failed, or '' if there are none or common is set."""
    only = {label: sorted(cases[label] - cases[against]) for label, against in ((one, other), (other, one))}
    if not any(only.values()):
        return ""
    print(f"{one} and {other} measured different cases: "
          + "; ".join(f"only {label}: {len(c)} ({', '.join(f'{p} {x} n={n}' for p, x, n in c[:8])}"
                      f"{' ...' if len(c) > 8 else ''})" for label, c in only.items() if c))
    return "" if common else f"{one} and {other} measured different cases"


def report(rows, args, labels=("A", "B")) -> str:
    """Prints the tables; returns what failed, or '' if all passed. labels
    are the libraries that must have measured something."""
    by = {(r["engine"], r["prec"], r["xform"], r["n"]): r for r in rows}
    failed = []

    for label in labels:  # bench_fft leaves out the cases a library made no setup for
        if not any(k[0] == label for k in by):
            print(f"{label} measured no case")
            failed.append(f"{label} measured no case")
    cases = {label: {k[1:] for k in by if k[0] == label} for label in ("A", "B", *labels)}
    pairs = [("A", "B")] + [(label, f"{label}-split") for label in ("A", "B") if f"{label}-split" in labels]
    failed += filter(None, (same_cases(cases, one, other, args.common) for one, other in pairs))

    bad = [r for r in rows if r["checks"]]
    for r in bad:
        print(f"check failed: {r['engine']} {r['prec']} {r['xform']} n={r['n']}: {r['checks']}")
    if bad:
        failed.append(f"{len(bad)} cases fail checks within a build")
    # an error that is missing or not finite could pass the comparisons below
    needed = ("rt", "rt_max") if getattr(args, "bits", False) else [x for m in MEASURES for x in (m, m + "_max")]
    bad = {}
    for r in rows:
        missing = [m for m in needed if r[m] is None or not math.isfinite(r[m])]
        if missing:
            bad[r["engine"], r["prec"], r["xform"], r["n"]] = missing
    for (engine, prec, xform, n), missing in bad.items():
        print(f"no finite error: {engine} {prec} {xform} n={n}: {', '.join(missing)}")
    if bad:
        failed.append(f"{len(bad)} cases have no finite error")

    for label in ("A", "B"):
        split = f"{label}-split"
        pairs = [(r, by[(split, *k[1:])]) for k, r in by.items() if k[0] == label and (split, *k[1:]) in by]
        differ = [r for r, s in pairs if any(r[h] != s[h] for h in HASHES)]
        if pairs:
            print(f"{split} = {label} bit for bit: {len(pairs) - len(differ)} of {len(pairs)} cases")
        for r in differ[:20]:
            print(f"  differs: {r['prec']} {r['xform']} n={r['n']}")
        if differ:
            failed.append(f"{split} differs from {label} in {len(differ)} cases")

    same = [k for k in by if k[0] == "A" and ("B", *k[1:]) in by]
    identical = sum(all(by[k][h] == by[("B", *k[1:])][h] for h in HASHES) for k in same)
    print(f"B = A bit for bit: {identical} of {len(same)} cases\n")
    if not same:
        failed.append("no case that both A and B measured")
    if getattr(args, "bits", False):
        for k in same:
            if any(by[k][h] != by[("B", *k[1:])][h] for h in HASHES):
                print(f"  differs: {k[1]} {k[2]} n={k[3]}")
        if identical < len(same):
            failed.append(f"B differs from A in {len(same) - identical} cases (--bits)")
        return "; ".join(failed)

    for prec, xform in dict.fromkeys((r["prec"], r["xform"]) for r in rows):
        keys = sorted((k for k in same if k[1:3] == (prec, xform) and k not in bad and ("B", *k[1:]) not in bad),
                      key=lambda k: k[3])
        if not keys:
            continue
        body, ratios = [], {m: [] for m in MEASURES}
        for k in keys:
            a, b = by[k], by[("B", *k[1:])]
            n = k[3]
            cells, flag = [f"{n}{'' if results.is_pow2(n) else '*'}"], ""
            for m in MEASURES:
                ratio = error_ratio(a[m], b[m])
                ratios[m].append(ratio)
                cells += [f"{a[m]:.3g}", f"{b[m]:.3g}", f"{ratio:.3f}"]
                if m in GATED and ratio > 1 + args.case_tol:
                    flag = " <-- B less accurate"
            if flag:
                failed.append(f"{prec} {xform} n={n}: B less accurate")
            if args.verbose or flag:
                body.append(cells + [flag])
        means = {m: gmean(v) for m, v in ratios.items()}
        worst = {m: max(v) for m, v in ratios.items()}
        largest = {m: max(by[("B", *k[1:])][m + "_max"] for k in keys) for m in MEASURES}
        print(f"{prec} {xform}: {len(keys)} lengths; error ratio B/A, geometric mean (largest): "
              + ", ".join(f"{m} {means[m]:.4f} ({worst[m]:.3f})" for m in MEASURES)
              + "; B's largest error of one input: " + ", ".join(f"{m} {largest[m]:.3g}" for m in MEASURES))
        for m in GATED:
            if means[m] > 1 + args.class_tol:
                failed.append(f"{prec} {xform}: B less accurate on average ({m} {means[m]:.4f})")
        if body:
            header = ["n"]
            for m in MEASURES:
                header += [f"A {m}", f"B {m}", "B/A"]
            print(results.table("  relative RMS error over all inputs (rt: not judged)", header + [""], body), end="")
    return "; ".join(failed)


def error_ratio(a: float, b: float) -> float:
    """B's error over A's. If A is exact: 1 if B is too, else infinite."""
    if a == 0:
        return 1.0 if b == 0 else math.inf
    return b / a


def gmean(values) -> float:
    """The geometric mean. A ratio of 0 (B is exact) has no logarithm and is
    left out, so that it does not hide the other ratios."""
    logs = [math.log(v) for v in values if v > 0]
    return math.exp(statistics.fmean(logs)) if logs else 0.0


if __name__ == "__main__":
    try:
        main()
    except targets.Error as e:
        sys.exit(f"accuracy.py: {e}")
