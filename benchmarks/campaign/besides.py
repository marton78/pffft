#!/usr/bin/env python3
"""What the port changes besides the speed: size of the library, build time, memory of the compiler, use of the stack.

    besides.py [--clone DIR] [--cc NAME] [--repeat N] [--small] [-o DIR]

--cc: "" (the default compiler), gcc14, clang21, clang18, as in campaign.py. Run it on a quiet machine, once per compiler.
In the container: inbox.sh python3 $PWD/besides.py --clone $PWD/clone-linux --cc gcc14
Writes DIR/besides-<os>-<compiler>.md (default: results/besides) and prints it.

Builds: the default Release build of the target PFFFT (both precisions, on x86-64 with all variants for run-time dispatch),
each version in its own folder, taking turns.
"""
import argparse
import csv
import io
import json
import os
import platform
import re
import shlex
import shutil
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import campaign

MAC = platform.system() == "Darwin"


def run(cmd, **kw):
    p = subprocess.run(cmd, capture_output=True, text=True, stdin=subprocess.DEVNULL, **kw)
    if p.returncode:
        sys.exit(f"besides.py: {cmd if isinstance(cmd, str) else shlex.join(map(str, cmd))}\n{p.stdout[-2000:]}{p.stderr[-3000:]}")
    return p


def export(clone, rev, to):
    to.mkdir(parents=True)
    run(f"git -C {shlex.quote(str(clone))} archive {rev} | tar x -C {shlex.quote(str(to))}", shell=True)


def configure(src, build, cc, shared):
    run(["cmake", "-S", src, "-B", build, "-DCMAKE_BUILD_TYPE=Release", "-DCMAKE_EXPORT_COMPILE_COMMANDS=ON",
         f"-DBUILD_SHARED_LIBS={'ON' if shared else 'OFF'}", "-DPFFFT_BUILD_TESTS=OFF", "-DPFFFT_BUILD_BENCHMARKS=OFF",
         "-DPFFFT_BUILD_EXAMPLES=OFF", *shlex.split(campaign.DEFAULT), *shlex.split(campaign.COMPILERS[cc]),
         *(shlex.split(campaign.X86) if not MAC and platform.machine() == "x86_64" else [])])


def peak(cmd, cwd):
    """(seconds, MiB) of a compiler run: the peak of its largest process. A driver starts its compiler as a child."""
    code = ("import resource,subprocess,sys,time;t=time.perf_counter();r=subprocess.run(sys.argv[1:],stdin=subprocess.DEVNULL).returncode;"
            "t=time.perf_counter()-t;print(t,resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,r)")
    p = run([sys.executable, "-c", code, *cmd], cwd=cwd)
    seconds, rss, status = p.stdout.split()[-3:]
    if status != "0":
        sys.exit(f"besides.py: {shlex.join(cmd)}: {p.stderr[-2000:]}")
    return float(seconds), int(rss) / (1 << 20 if MAC else 1 << 10)


def library(build):
    found = [p for p in build.rglob("libpffft.*") if not p.is_symlink() and p.suffix != ".pc" and "lib" in p.name and re.search(r"\.(so|dylib|a)", p.name)]
    if len(found) != 1:
        sys.exit(f"besides.py: libraries in {build}: {found}")
    return found[0]


def sizes(lib, tmp):
    """{name: bytes} of a shared library"""
    stripped = tmp / "stripped"
    shutil.copy(lib, stripped)
    run(["strip", *(["-x"] if MAC else ["--strip-unneeded"]), stripped])
    out = {"file, stripped": stripped.stat().st_size}
    if MAC:
        for m in re.finditer(r"Section (__text|__const|__eh_frame|__unwind_info|__gcc_except_tab): (\d+)", run(["size", "-m", lib]).stdout):
            out[m[1]] = out.get(m[1], 0) + int(m[2])
    else:
        for m in re.finditer(r"^(\.text|\.rodata|\.eh_frame|\.eh_frame_hdr|\.gcc_except_table|\.data\.rel\.ro)\s+(\d+)", run(["size", "-A", lib]).stdout, re.M):
            out[m[1]] = int(m[2])
    stripped.unlink()
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0], epilog=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--clone", type=Path, default=campaign.BENCH / "clone")
    ap.add_argument("--cc", default="", choices=list(campaign.COMPILERS))
    ap.add_argument("--repeat", type=int, default=7)
    ap.add_argument("--small", action="store_true", help="a trial: build twice")
    ap.add_argument("-o", type=Path, default=campaign.BENCH / "results" / "besides")
    args = ap.parse_args()
    repeat = 2 if args.small else args.repeat
    revs = {"A": campaign.MASTER, "B": campaign.PORT}
    out = [f"# Besides the speed: {platform.system()} {platform.machine()}, {args.cc or 'default compiler'}", "",
           f"A = {revs['A'][:10]} (C), B = {revs['B'][:10]} (C++17). Release, shared library, median of {repeat} builds.", ""]
    lines = lambda head, rows: ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)] + ["| " + " | ".join(map(str, r)) + " |" for r in rows] + [""]
    pc = lambda a, b: f"{(b / a - 1) * 100:+.1f} %" if a else "new" if b else "-"
    with tempfile.TemporaryDirectory(prefix="besides-") as tmp:
        tmp = Path(tmp)
        for label, rev in revs.items():
            export(args.clone, rev, tmp / label)
            configure(tmp / label, tmp / f"{label}-shared", args.cc, True)
            configure(tmp / label, tmp / f"{label}-static", args.cc, False)
        # clean builds in turns, with one process and with all cores
        wall = {(label, j): [] for label in revs for j in (1, os.cpu_count())}
        for i in range(repeat):
            for (label, j), times in wall.items():
                build = tmp / f"{label}-shared"
                run(["cmake", "--build", build, "--target", "clean"])
                begin = time.perf_counter()
                run(["cmake", "--build", build, "--target", "PFFFT", "-j", str(j)])
                times.append(time.perf_counter() - begin)
        # one file after another, by its compile command
        files = {label: {} for label in revs}
        for i in range(repeat):
            for label in revs:
                build = tmp / f"{label}-shared"
                for entry in json.loads((build / "compile_commands.json").read_text()):
                    if "/PFFFT" not in entry["command"] and "PFFFT" not in entry.get("output", ""):
                        continue
                    target = re.search(r"CMakeFiles/(\S+?)\.dir", entry["command"])[1]
                    if not target.startswith("PFFFT") and "pffft" not in target.lower():
                        continue
                    cmd = shlex.split(entry["command"])
                    files[label].setdefault((target, Path(entry["file"]).name), []).append(peak(cmd, entry["directory"]))
        run(["cmake", "--build", tmp / "A-static", "--target", "PFFFT", "-j", "4"])
        run(["cmake", "--build", tmp / "B-static", "--target", "PFFFT", "-j", "4"])
        size = {label: sizes(library(tmp / f"{label}-shared"), tmp) for label in revs}
        for label in revs:
            size[label]["static library, not stripped"] = library(tmp / f"{label}-static").stat().st_size
        out += ["## Size in bytes", ""] + lines(["section", "A", "B", "change"], [
            [k, size["A"].get(k, 0), size["B"].get(k, 0), pc(size["A"].get(k, 0), size["B"].get(k, 0))] for k in dict.fromkeys([*size["A"], *size["B"]])])
        med = {k: statistics.median(v) for k, v in wall.items()}
        out += ["## Clean build of the library, seconds", ""] + lines(["processes", "A", "B", "change"], [
            [j, f"{med['A', j]:.2f}", f"{med['B', j]:.2f}", pc(med["A", j], med["B", j])] for j in dict.fromkeys(j for _, j in wall)])
        one = {label: {k: (statistics.median(t for t, _ in v), max(m for _, m in v)) for k, v in f.items()} for label, f in files.items()}
        out += ["## One file: seconds and peak memory of the compiler", ""] + lines(["version", "target", "file", "s", "MiB"], [
            [label, *k, f"{t:.2f}", f"{m:.0f}"] for label in revs for k, (t, m) in one[label].items()]
            + [[label, "", "slowest file / largest memory", f"{max(t for t, _ in one[label].values()):.2f}", f"{max(m for _, m in one[label].values()):.0f}"] for label in revs])
        # the stack
        cc = re.search(r"CMAKE_C_COMPILER=(\S+)", campaign.COMPILERS[args.cc])
        run([cc[1] if cc else "cc", "-O1", campaign.BENCH / "stackuse.c", "-o", tmp / "stackuse", "-lpthread", *([] if MAC else ["-ldl"])])
        use = {}
        for label in revs:
            for prefix, prec in (("pffft", "f32"), ("pffftd", "f64")):
                for name, xform, n, b in csv.reader(io.StringIO(run([tmp / "stackuse", library(tmp / f"{label}-shared"), prefix]).stdout)):
                    use.setdefault((name, prec, xform), {}).setdefault(int(n), {})[label] = int(b)
        rows = []
        for (name, prec, xform), by_n in use.items():
            worst = max(by_n, key=lambda n: by_n[n]["B"] - by_n[n]["A"])
            top = {label: max(v[label] for v in by_n.values()) for label in revs}
            rows.append([name, f"{prec} {xform}", top["A"], top["B"], pc(top["A"], top["B"]), f"{by_n[worst]['A']} to {by_n[worst]['B']} (n = {worst})"])
        out += ["## Stack in bytes", "", f"The deepest use over n = {', '.join(map(str, sorted({n for v in use.values() for n in v})))}. "
                "The last column is the length with the largest growth.", ""]
        out += lines(["function", "kind", "A", "B", "change", "largest growth"], rows)
    args.o.mkdir(parents=True, exist_ok=True)
    text = "\n".join(out)
    path = args.o / f"besides-{platform.system().lower()}-{args.cc or 'default'}.md"
    path.write_text(text)
    print(text)
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
