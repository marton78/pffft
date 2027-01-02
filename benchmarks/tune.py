#!/usr/bin/env python3
"""Measure the thresholds of pffft's tuning on this CPU, and print the row of
src/pffft_tuning.h that they make.

    python3 benchmarks/tune.py [REV] [--only LIST] [--target T] [--cmake ARGS] [--max N]
                           [--launches 2] [--trials 2] [--quick] [-o DIR]
    python3 benchmarks/tune.py --selftest

REV is the revision to measure (default: the working tree), built once as a
shared library. Each of these thresholds of pffft_tuning_t is swept on its own,
every value a --tune of that one library (bench_fft --tune), so that all values run
the same code side by side in one process. The library is built with
PFFFT_ALL_KERNELS: a default library lacks most of the kernels that no row of the
table chooses in it (src/fft/chosen_kernels.hpp), so their thresholds would have no
effect.

  split     split_max_real and split_max_complex: 128 KiB to 16 MiB and never,
            at the lengths from 65536 to 4194304 points;
  prefetch  prefetch_min_real and prefetch_min_complex (x86 only): 8 to 64 KiB
            and never, at 1024 to 262144;
  radix6    radix6_max: never (0) to 64 KiB, at the real lengths with a
            factor 3 from 1536 to 98304;
  whole_lines
            whole_lines_min_real and whole_lines_min_complex: 32 KiB to 16 MiB
            and never, at 8192 to 4194304;
  level_sweeps
            split_level_sweeps_min_real and split_level_sweeps_min_complex:
            0 (a sweep per split level always) to 256 leaf blocks and never
            (one sweep over all the levels always), at those of the lengths
            from 262144 to 4194304 that this CPU's split threshold splits
            (complex: about twice, as one level has nothing to compose); a
            kind with none keeps its default;
  rows_min, rows_max
            wide_rows_min_real/_complex (0 to 16 KiB and never, at 64 to
            16384 points) and wide_rows_max_real/_complex (8 KiB to 128 KiB
            and no limit, at 2048 to 262144), single precision only: the
            256-bit row kernels of x86-64 builds with AVX2 and FMA. They
            are for four lanes, so these two sweeps run without eight lanes
            (eight_lanes_max_complex 0), also for the default. A default
            library has no row kernels: see docs/tuning.md;
  ri_min, ri4_max, ri6_max, ri8_max
            wide_ri_min_complex (0 to 4 KiB and never, at complex 32 to
            2048 points) and wide_ri4_max_complex, wide_ri6_max_complex,
            wide_ri8_max_complex (16 KiB to 1 MiB and no limit, at the
            complex lengths from 2048 to 4194304 whose last pass has that
            radix), single precision only: the [re | im] kernels of those
            builds.

eight_lanes_max_complex and split_radix8_min_complex are not swept: the row keeps
the default. On RISC-V, eight_lanes_max_complex is a limit for real transforms too,
together with split_max_real. So the sweep of split_max_real also changes which of them
run with eight lanes there.

Per threshold, kind (real, complex) and precision it prints the speed of each
value against the default this CPU gets now (geometric mean over the lengths,
median over launches x trials), the best value, and then the table row. A
value within half a point of the default is not better: the row keeps the
default where nothing beats it clearly. Run it twice; a row should rest on
both runs. -o DIR keeps the CSVs.

The prefetch thresholds are swept on x86 only, in a build for generic
x86-64 (x86-64-v3, or -v2 without AVX2; clang-cl: as for this CPU): a build for
an AMD Zen CPU, as -march=native gives with gcc and clang, leaves the
prefetching code out, and the row must also serve builds that have it.

--quick: one launch, one trial, every other length (a few minutes).
--cmake="ARGS": CMake arguments for the library, e.g.
--cmake="-DTARGET_C_ARCH=armv7-a -DTARGET_C_EXTRA=neon_vfpv4" for NEON on a
32-bit Raspberry Pi, whose gcc does not enable it with the default (native).
--max N: no lengths above N (for a machine with little memory: the
4194304-point complex transforms of all the values take about 1.5 GB in
double precision).
--selftest: check that the row has every threshold of the struct, in its order.
"""
from __future__ import annotations

import argparse
import hashlib
import os
import platform
import re
import shlex
import statistics
import sys
from pathlib import Path
from typing import NamedTuple

import results
import targets
from results import KIB, MIB, NEVER, format_size, geomean_pct, parse_size


class Threshold(NamedTuple):
    field: str  # of pffft_tuning_t, and of a row of src/pffft_tuning.h
    key: str    # of bench_fft --tune
    knob: str   # what --only names
    xform: str


# in the order of the fields: table_row() writes the row from this list
THRESHOLDS = (
    Threshold("split_max_real", "split_real", "split", "real"),
    Threshold("split_max_complex", "split_complex", "split", "cplx"),
    Threshold("prefetch_min_real", "prefetch_real", "prefetch", "real"),
    Threshold("prefetch_min_complex", "prefetch_complex", "prefetch", "cplx"),
    Threshold("radix6_max", "radix6", "radix6", "real"),
    Threshold("whole_lines_min_real", "whole_lines_real", "whole_lines", "real"),
    Threshold("whole_lines_min_complex", "whole_lines_complex", "whole_lines", "cplx"),
    Threshold("split_level_sweeps_min_real", "level_sweeps_real", "level_sweeps", "real"),
    Threshold("split_level_sweeps_min_complex", "level_sweeps_complex", "level_sweeps", "cplx"),
    Threshold("wide_rows_min_real", "rows_min_real", "rows_min", "real"),
    Threshold("wide_rows_min_complex", "rows_min_complex", "rows_min", "cplx"),
    Threshold("wide_rows_max_real", "rows_max_real", "rows_max", "real"),
    Threshold("wide_rows_max_complex", "rows_max_complex", "rows_max", "cplx"),
    Threshold("wide_ri_min_complex", "ri_min", "ri_min", "cplx"),
    Threshold("wide_ri4_max_complex", "ri4_max", "ri4_max", "cplx"),
    Threshold("wide_ri6_max_complex", "ri6_max", "ri6_max", "cplx"),
    Threshold("wide_ri8_max_complex", "ri8_max", "ri8_max", "cplx"),
    Threshold("eight_lanes_max_complex", "eight", "eight", "cplx"),
    Threshold("split_radix8_min_complex", "radix8", "radix8", "cplx"),
)

# the values of the sweeps; 0 for radix6 is "no radix-6 pass"
SPLIT_VALUES = [128 * KIB, 256 * KIB, 512 * KIB, MIB, 2 * MIB, 4 * MIB, 8 * MIB, 16 * MIB, NEVER]
PREFETCH_VALUES = [8 * KIB, 12 * KIB, 16 * KIB, 24 * KIB, 32 * KIB, 48 * KIB, 64 * KIB, NEVER]
RADIX6_VALUES = [0, 8 * KIB, 16 * KIB, 32 * KIB, 64 * KIB]
WHOLE_LINES_VALUES = [32 * KIB, 64 * KIB, 128 * KIB, 256 * KIB, 512 * KIB, MIB, 4 * MIB, 16 * MIB, NEVER]
LEVEL_SWEEPS_VALUES = [0, 8, 16, 32, 64, 128, 256, NEVER]  # leaf blocks, not bytes
ROWS_MIN_VALUES = [0, 1 * KIB, 2 * KIB, 4 * KIB, 8 * KIB, 16 * KIB, NEVER]
ROWS_MAX_VALUES = [8 * KIB, 16 * KIB, 32 * KIB, 64 * KIB, 128 * KIB, NEVER]
RI_MIN_VALUES = [0, 384, 640, 1 * KIB, 2 * KIB, 4 * KIB, NEVER]
RI_MAX_VALUES = [16 * KIB, 32 * KIB, 64 * KIB, 256 * KIB, MIB, NEVER]
RI_KNOBS = ("ri_min", "ri4_max", "ri6_max", "ri8_max")


def lengths(lo: int, hi: int, odd=(1, 3, 5, 9, 15)) -> list:
    """N = odd * 2^k in [lo, hi], valid for every transform (multiples of 32)."""
    out = set()
    for o in odd:
        n = o * 32
        while n <= hi:
            if n >= lo:
                out.add(n)
            n *= 2
    return sorted(out)


def last_radix(n: int) -> int:
    """The radix of the last pass of a complex transform of n points (factorize_complex): the lone factor 2
    of n/4, if there is one, goes into a radix-6 pass where n/4 has a 3, else into the last radix-4 one (radix 8)."""
    m, e = n // 4, 0
    while m % 2 == 0:
        m //= 2
        e += 1
    return (6 if m % 3 == 0 else 8) if e % 2 else 4


def cplx_lengths(lo: int, hi: int, radix: int) -> list:
    """The complex lengths of lengths(lo, hi) whose last pass has that radix (0: any)."""
    return [n for n in lengths(lo, hi) if not radix or last_radix(n) == radix]


def c_value(v: int, blocks=False) -> str:
    """a threshold as src/pffft_tuning.h writes it: NEVER, BYTES(8 * MIB), BYTES(24 * KIB); BLOCKS(64)"""
    if v == NEVER:
        return "NEVER"
    if blocks:
        return f"BLOCKS({v})"
    for unit, shift in (("MIB", 20), ("KIB", 10)):
        if v >= 1 << shift and v % (1 << shift) == 0:
            return f"BYTES({v >> shift} * {unit})"
    return f"BYTES({v})"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("rev", nargs="?", default=".", help="git revision, or . for the working tree (default)")
    ap.add_argument("--only", default="split,prefetch,radix6,whole_lines,level_sweeps,rows_min,rows_max,"
                    + ",".join(RI_KNOBS), help="thresholds to sweep (default: all)")
    ap.add_argument("--target", default="local", help="local, android[:serial] or ios[:udid] (default: local)")
    ap.add_argument("--launches", type=int, default=2)
    ap.add_argument("--trials", type=int, default=2)
    ap.add_argument("--prec", help="f32, f64 or f32,f64 (default: all built)")
    ap.add_argument("--quick", action="store_true", help="one launch, one trial, every other length")
    ap.add_argument("--cmake", default="", metavar='"ARGS"',
                    help='CMake arguments for the library, as one value: --cmake="-DTARGET_C_ARCH=..."')
    ap.add_argument("--max", type=int, default=0, help="no lengths above this")
    ap.add_argument("-o", metavar="DIR", type=Path, help="write the CSV of each sweep to DIR")
    ap.add_argument("--selftest", action="store_true", help="check that the row has every threshold")
    args = ap.parse_args()
    if args.selftest:
        sys.exit(selftest())
    if args.quick:
        args.launches = args.trials = 1
    knobs = [k.strip() for k in args.only.split(",") if k.strip()]
    for k in knobs:
        if k not in ("split", "prefetch", "radix6", "whole_lines", "level_sweeps", "rows_min", "rows_max") + RI_KNOBS:
            ap.error(f"--only: unknown threshold '{k}'")

    target = targets.make_target(args.target)
    commit, src = targets.export_rev(args.rev)
    extra = ["-DPFFFT_ALL_KERNELS=ON"] + shlex.split(args.cmake)
    # the harness as always: the CMake cache of its shared build directory
    # would keep the arguments for later runs of the other scripts
    harness = target.build_harness(targets.REPO)
    lib = build(target, src, extra)
    if "prefetch" in knobs and not (args.target == "local" and x86_host()):
        print("prefetch: not an x86 CPU, which has no prefetching code: skipped\n")
        knobs.remove("prefetch")
    if "prefetch" in knobs and any(re.match(r"-DPFFFT_(DISABLE_PREFETCH=(ON|1|TRUE)|USE_SIMD=(OFF|0|FALSE))", a, re.I)
                                   for a in extra):
        print("prefetch: --cmake leaves the prefetching code out: skipped\n")
        knobs.remove("prefetch")
    if any(re.match(r"-DPFFFT_DISABLE_LONG_TRANSFORMS=(ON|1|TRUE)", a, re.I) for a in extra):
        for knob in ("split", "prefetch", "whole_lines", "level_sweeps"):
            if knob in knobs:
                print(f"{knob}: --cmake leaves the code for long transforms out: skipped\n")
                knobs.remove(knob)
    if args.o:
        args.o.mkdir(parents=True, exist_ok=True)

    meta, best = {}, {}
    for knob in knobs:
        if knob == "split":
            sweep = dict(values=SPLIT_VALUES, sizes=lengths(65536, 4194304), xforms="real,cplx")
        elif knob == "prefetch":
            sweep = dict(values=PREFETCH_VALUES, sizes=lengths(1024, 262144), xforms="real,cplx")
        elif knob == "whole_lines":
            sweep = dict(values=WHOLE_LINES_VALUES, sizes=lengths(8192, 4194304), xforms="real,cplx")
        elif knob in ("rows_min", "rows_max"):
            lo, hi, values = (64, 16384, ROWS_MIN_VALUES) if knob == "rows_min" else (2048, 262144, ROWS_MAX_VALUES)
            sweep = dict(values=values, sizes=lengths(lo, hi), xforms="real,cplx", prec="f32")
        elif knob in RI_KNOBS:
            values, sizes = ((RI_MIN_VALUES, cplx_lengths(32, 2048, 0)) if knob == "ri_min" else
                             (RI_MAX_VALUES, cplx_lengths(2048, 4194304, int(knob[2]))))
            sweep = dict(values=values, sizes=sizes, xforms="cplx", prec="f32")
        elif knob == "level_sweeps":
            sweep = dict(values=LEVEL_SWEEPS_VALUES, sizes=lengths(262144, 4194304), xforms="real,cplx")
        else:
            sweep = dict(values=RADIX6_VALUES, sizes=lengths(1536, 98304, odd=(3, 9, 15)), xforms="real")
        sizes = [n for n in sweep["sizes"] if not args.max or n <= args.max]
        sizes = sizes[::2] if args.quick else sizes
        knob_lib = build(target, src, extra + generic_x86_args()) if knob == "prefetch" else lib
        meta, rows = run_sweep(target, harness, knob_lib, knob, sweep, sizes, args)
        if args.o:
            results.write_csv(args.o / f"tune-{knob}.csv", meta, rows)
        best[knob] = report(knob, sweep, meta, rows)

    print(f"\npffft sees: {meta.get('pffft_cpu') or 'nothing (a revision from before the tuning?)'}")
    print(f"machine: {meta.get('cpu')}, {meta.get('os')}, {meta.get('compiler')}")
    print("row for src/pffft_tuning.h (above the row that matches now; ids as found, widen them\n"
          "to the family or the core type if you know it):\n")
    print(table_row(meta, best))


def build(target, src, extra):
    """The library of src with the CMake arguments extra, in a directory of its own per set of arguments."""
    variant = "tune-" + hashlib.sha1(" ".join(extra).encode()).hexdigest()[:10] if extra else ""
    return target.build_lib(src, "tune", extra, variant)


def x86_host() -> bool:
    return platform.machine().lower() in ("x86_64", "amd64", "i386", "i686", "x86")


def generic_x86_args() -> list:
    """TARGET_C_ARCH for a build with the prefetching code on this x86 CPU: x86-64-v3 where it has AVX2,
    else -v2; nothing on Windows, where clang-cl's TARGET_C_ARCH takes /arch values."""
    if os.name == "nt":
        return []
    flags = ""
    try:
        if sys.platform == "darwin":
            import subprocess
            flags = subprocess.run(["sysctl", "-n", "machdep.cpu.leaf7_features"], capture_output=True,
                                   text=True).stdout.lower()
        else:
            flags = Path("/proc/cpuinfo").read_text().lower()
    except OSError:
        pass
    return [f"-DTARGET_C_ARCH={'x86-64-v3' if 'avx2' in flags else 'x86-64-v2'}"]


def run_sweep(target, harness, lib, knob, sweep, sizes, args):
    """One library under a label per value, plus the default; returns (meta, rows)."""
    libs = {"default": lib}
    common = ""  # settings of all values and of the default
    if knob in ("rows_min", "rows_max"):  # with eight lanes, no pass can use the row kernels
        common = "eight=0"
    bench_args = ["--sizes", ",".join(map(str, sizes)), "--xform", sweep["xforms"], "--trials", str(args.trials)]
    if sweep.get("prec"):  # a knob of one precision (rows_*: f32) measures that one, whatever --prec says
        bench_args += ["--prec", sweep["prec"]]
    elif args.prec:
        bench_args += ["--prec", args.prec]
    if common:
        bench_args += ["--tune", f"default={common}"]
    for v in sweep["values"]:
        label = f"{knob}-{format_size(v)}"
        libs[label] = lib
        settings = ",".join([f"{t.key}={format_size(v)}" for t in THRESHOLDS if t.knob == knob] + [common] * bool(common))
        bench_args += ["--tune", f"{label}={settings}"]
    rows, meta = [], {}
    for launch in range(args.launches):
        print(f"{knob}: launch {launch + 1} of {args.launches}", file=sys.stderr)
        meta, launch_rows = results.read_csv(target.run(harness, bench_args, libs))
        for r in launch_rows:
            r["trial"] += launch * args.trials
        rows += launch_rows
    meta.update(trials=args.launches * args.trials, launches=args.launches)
    return meta, rows


def default_value(meta, knob, xform) -> int | None:
    """The default this CPU gets now, from the CSV header's "tuning default"."""
    key = next(t.key for t in THRESHOLDS if (t.knob, t.xform) == (knob, xform))
    m = re.search(rf"\b{key}=(\w+)", meta.get("tuning default", ""))
    if not m:
        return None
    return parse_size(m.group(1))


def gains(rows, base: str, engine: str, prec: str, xform: str) -> list:
    """Per length, the median over trials of time(base) / time(engine) - 1, in %."""
    out = []
    for n in sorted({r["n"] for r in rows if (r["prec"], r["xform"]) == (prec, xform)}):
        same = [r for r in rows if (r["prec"], r["xform"], r["n"]) == (prec, xform, n)]
        field = "cycles" if all(r["cycles"] is not None for r in same) else "ns"
        by = {}
        for r in same:
            by.setdefault(r["engine"], {})[r["trial"]] = r[field]
        d = [by[base][t] / by[engine][t] for t in by.get(base, {}) if t in by.get(engine, {})]
        if d:
            out.append(statistics.median(d))
    return out


def splits(meta, xform, prec, n) -> bool:
    """Whether this CPU's split threshold splits length n of a kind and precision: once (real), or about twice
    (complex, n/4 points still over it), so that split_level_sweeps_min_* can tell its values apart."""
    thr = default_value(meta, "split", xform)
    if thr is None:
        return True
    elem = (4 if prec == "f32" else 8) * (1 if xform == "real" else 2)
    return thr != NEVER and n * elem // (1 if xform == "real" else 4) > thr


def report(knob, sweep, meta, rows) -> dict:
    """Prints the table of a sweep; returns xform -> best value (pooled over the precisions)."""
    base = "pffft@default"
    best = {}
    if knob == "level_sweeps":
        kept = [r for r in rows if splits(meta, r["xform"], r["prec"], r["n"])]
        for xform in sorted({r["xform"] for r in rows} - {r["xform"] for r in kept}):
            print(f"\n{knob}, {xform}: no length splits at this CPU's threshold: the default stays")
            best[xform] = default_value(meta, knob, xform)
        rows = kept
    for xform in sorted({r["xform"] for r in rows}):
        precs = sorted({r["prec"] for r in rows if r["xform"] == xform})
        default = default_value(meta, knob, xform)
        print(f"\n{knob}, {xform}: speed against the default ({format_size(default) if default is not None else '?'})"
              f", geometric mean over the lengths, %; >0: faster")
        print("value".rjust(10) + "".join(p.rjust(10) for p in precs) + "all".rjust(10))
        scores = {}
        for v in sweep["values"]:
            engine = f"pffft@{knob}-{format_size(v)}"
            per = [gains(rows, base, engine, p, xform) for p in precs]
            pooled = geomean_pct([g for gs in per for g in gs])
            scores[v] = pooled
            mark = "  (default)" if v == default else ""
            print(format_size(v).rjust(10) + "".join(f"{geomean_pct(g):+10.2f}" for g in per) + f"{pooled:+10.2f}{mark}")
        best[xform] = choose(scores, default)
    return best


def choose(scores: dict, default) -> int:
    """The best value; the default unless another is better by more than half a point."""
    top = max(scores, key=lambda v: scores[v])
    pick = top if default is None or scores[top] > scores.get(default, 0.0) + 0.5 else default
    print(f"best: {format_size(top)} ({scores[top]:+.2f}%); for the table: {format_size(pick)}")
    return pick


def table_row(meta, best) -> str:
    """The row for src/pffft_tuning.h: the best values, and the default where nothing was swept."""
    cpu = meta.get("pffft_cpu", "")
    m_x86 = re.match(r"x86 (.+?) family 0x([0-9a-f]+) model 0x([0-9a-f]+)", cpu)
    m_arm = re.match(r"Arm implementer 0x([0-9a-f]+) part 0x([0-9a-f]+)", cpu)
    m_rv = re.match(r"RISC-V vendor 0x([0-9a-f]+) arch 0x([0-9a-f]+)", cpu)
    if m_x86:
        vendor = {"GenuineIntel": "X86_INTEL", "AuthenticAMD": "X86_AMD", "HygonGenuine": "X86_HYGON"}.get(
            m_x86.group(1).strip(), "0")
        ident = f"0x{int(m_x86.group(2), 16):02x}{int(m_x86.group(3), 16):02x}"
        head = f'PFFFT_CPU_X86, {vendor}, {ident}, {ident}'
    elif m_arm:
        part = f"0x{int(m_arm.group(2), 16):03x}"
        head = f'PFFFT_CPU_ARM, 0x{int(m_arm.group(1), 16):02x}, {part}, {part}'
    elif m_rv and int(m_rv.group(1), 16):
        ident = f"0x{int(m_rv.group(2), 16):x}"
        head = f'PFFFT_CPU_RISCV, 0x{int(m_rv.group(1), 16):x}, {ident}, {ident}'
    elif m_rv:  # /proc/cpuinfo does not tell the vendor: a row for every RISC-V CPU
        head = "PFFFT_CPU_RISCV, 0, 0, 0xFFFFFFFF"
    else:
        head = "PFFFT_CPU_OTHER, 0, 0, 0xFFFFFFFF"
    values = []
    for t in THRESHOLDS:
        v = best.get(t.knob, {}).get(t.xform)
        if v is None:
            v = default_value(meta, t.knob, t.xform)
        values.append(c_value(v, t.knob == "level_sweeps") if v is not None else "?")
    return f'  {{"{meta.get("cpu", "?")}", {head},\n   {", ".join(values)}}},'


def c_body(path: str, start: str, end: str) -> str:
    """The C code of a file from start (a regular expression) to end, without comments."""
    text = re.sub(r"/\*.*?\*/", "", (targets.REPO / path).read_text(), flags=re.S)
    return re.split(start, text, maxsplit=1)[1].split(end, 1)[0]


def selftest() -> int:
    """Compares THRESHOLDS and a row with the C sources: the struct, the table, the names of the keys."""
    failed = 0

    def check(ok, what):
        nonlocal failed
        failed += not ok
        print(f"{'ok' if ok else 'FAILED'}: {what}")

    struct = re.findall(r"\bsize_t (\w+);", c_body("include/pffft/pffft_types.h", r"struct pffft_tuning_t \{", "}"))
    fields = [f for f in struct if f != "size"]
    columns = re.findall(r"\w+", c_body("src/pffft_tuning.h", r"\btuning_rule (?=split_)", ";"))
    check(fields == columns, f"the table has a column for each of the {len(fields)} thresholds of the struct")
    check(fields == [t.field for t in THRESHOLDS], "THRESHOLDS has the fields of the struct, in their order")
    names = re.findall(r'"(\w+)"', c_body("benchmarks/accuracy.c", r"\bnames\[\d+\] = \{", "}"))
    values = re.findall(r"t->(\w+)", c_body("benchmarks/accuracy.c", r"\bvalues\[\d+\] = \{", "}"))
    check([(t.key, t.field) for t in THRESHOLDS] == list(zip(names, values)),
          "bench_fft writes each threshold under the key that THRESHOLDS has")

    # defaults from bench_fft, a different one for each field, and the row made of them
    default = {f: 100 + i for i, f in enumerate(fields)}
    header = ",".join(f"{name}={default.get(f)}" for name, f in zip(names, values))
    row = table_row({"cpu": "a CPU", "pffft_cpu": "", "tuning default": header}, {})
    printed = [int(v) for v in re.findall(r"(?:BYTES|BLOCKS)\((\d+)\)", row)]
    check(printed == [default[f] for f in columns], "a row has the value of each threshold in its column")
    row = table_row({"tuning default": header}, {"split": {"real": MIB, "cplx": NEVER}})
    check("BYTES(1 * MIB), NEVER, BYTES(102)," in row, "a row has the values that a sweep found")
    for cpu, head in (
        ("x86 AuthenticAMD family 0x19 model 0x1, L1d 32 KiB", "PFFFT_CPU_X86, X86_AMD, 0x1901, 0x1901"),
        ("Arm implementer 0x41 part 0xd49, L1d 64 KiB", "PFFFT_CPU_ARM, 0x41, 0xd49, 0xd49"),
        ("RISC-V vendor 0x710 arch 0x58000001, L1d 32 KiB", "PFFFT_CPU_RISCV, 0x710, 0x58000001, 0x58000001"),
        ("RISC-V vendor 0x0 arch 0x0, L1d unknown", "PFFFT_CPU_RISCV, 0, 0, 0xFFFFFFFF"),
        ("unknown CPU, L1d unknown", "PFFFT_CPU_OTHER, 0, 0, 0xFFFFFFFF"),
    ):
        row = table_row({"cpu": "a CPU", "pffft_cpu": cpu, "tuning default": header}, {})
        check(f'{{"a CPU", {head},' in row, f"a row matches '{cpu.partition(',')[0]}'")
    return 1 if failed else 0


if __name__ == "__main__":
    try:
        main()
    except targets.Error as e:
        sys.exit(f"tune.py: {e}")
