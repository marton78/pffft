#!/usr/bin/env python3
"""A short check of pffastconv with the old and the new pffft: one program per version, their processes take turns.

    fastconv.py [--clone DIR] [--cc NAME] [--runs 9] [-o DIR]

In the container: inbox.sh python3 $PWD/fastconv.py --clone $PWD/clone-linux --cc gcc14
A2 is the program of A again: the noise. The kernels are the ones that the campaign measures, so 3 % is the limit here,
and only if the noise is less than half of the loss. Takes about a minute.
"""
import argparse
import platform
import re
import shlex
import statistics
import tempfile
from pathlib import Path

import besides
import campaign


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0], epilog=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--clone", type=Path, default=campaign.BENCH / "clone")
    ap.add_argument("--cc", default="", choices=list(campaign.COMPILERS))
    ap.add_argument("--runs", type=int, default=9)
    ap.add_argument("-o", type=Path, default=campaign.BENCH / "results" / "besides")
    args = ap.parse_args()
    times = {}
    with tempfile.TemporaryDirectory(prefix="fastconv-") as tmp:
        tmp = Path(tmp)
        cc = re.search(r"CMAKE_C_COMPILER=(\S+)", campaign.COMPILERS[args.cc])
        for label, rev in (("A", campaign.MASTER), ("B", campaign.PORT)):
            besides.export(args.clone, rev, tmp / label)
            besides.configure(tmp / label, tmp / f"{label}-static", args.cc, False)
            besides.run(["cmake", "--build", tmp / f"{label}-static", "--target", "PFFASTCONV", "-j", "4"])
            libs = [next((tmp / f"{label}-static").rglob(f"lib{n}.a")) for n in ("pffastconv", "pffft")]
            besides.run([cc[1] if cc else "cc", "-O2", "-DPFFASTCONV_STATIC_DEFINE", "-DPFFFT_STATIC_DEFINE", f"-I{tmp / label}/include",
                         campaign.BENCH / "fastconv.c", *libs, "-lm", "-o", tmp / f"fastconv-{label}"])
        labels = ["A", "B", "A2"]
        for i in range(args.runs):
            for label in labels[i % 3:] + labels[:i % 3]:
                for line in besides.run([tmp / f"fastconv-{label[0]}"]).stdout.splitlines():
                    f, kind, ns = line.split(",")
                    times.setdefault((int(f), kind), {}).setdefault(label, []).append(float(ns))
    out = [f"# pffastconv: {platform.system()} {platform.machine()}, {args.cc or 'default compiler'}", "",
           "Speed of B (C++17) against A (C) in percent, positive is faster. Median of the runs, taken from runs next to each other.", "",
           "| filter length | kind | B vs A | A2 vs A | verdict |", "|---|---|---|---|---|"]
    for (f, kind), t in times.items():
        change, noise = (100 * (statistics.median(a / b for a, b in zip(t["A"], t[label])) - 1) for label in ("B", "A2"))
        verdict = "ok" if change > -3 else "noise" if -change < 2 * abs(noise) else "LOOK"
        out.append(f"| {f} | {kind} | {change:+.1f} | {noise:+.1f} | {verdict} |")
    args.o.mkdir(parents=True, exist_ok=True)
    path = args.o / f"fastconv-{platform.system().lower()}-{args.cc or 'default'}.md"
    path.write_text("\n".join(out) + "\n")
    print("\n".join(out))
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
