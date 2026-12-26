#!/usr/bin/env python3
"""The benchmark campaign: the C kernels (A) against the C++17 port (B). What is measured, in one place.

    campaign.py tables             writes ci/table-*.json for benchmarks/ci_dispatch.py
    campaign.py show MACHINE       the commands of a machine
    campaign.py estimate MACHINE   its expected time (without the builds)
    campaign.py repeat             after evaluate.py: writes ci/table-*-repeat.json, only with the lengths of
                                   report/repeat.json, those that lost

local.py runs the machines here, ci.sh those of GitHub. evaluate.py reads the results of both.
A round is one run of compare_many.py. All libraries of a round are in one process and take turns.
BENCH_PORT, BENCH_MASTER, BENCH_NEON (environment) name other commits.
"""
import json
import os
import re
import shlex
import sys
from pathlib import Path

BENCH = Path(__file__).resolve().parent
MASTER = os.environ.get("BENCH_MASTER", "c136dfb36314058c8e2fcbca5cd5a113b083ea26")
PORT = os.environ.get("BENCH_PORT", "40629cfd353c67e903c2b4fd27f7b44e096e6762")
NEON = os.environ.get("BENCH_NEON", "8f1443c35eb468fea6e57d3eae27cbd8dfe11ed6")  # the port with NEON shuffles without macros

# --- the lengths, by class (evaluate.py has the same limits)
SMOOTH = [m for m in range(1, 65) if not [p for p in (7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61) if m % p == 0]]
SHORT = [16 * m for m in SMOOTH]  # every valid length to 1024 (real: those that are multiples of 32)
MEDIUM = sorted(o << k for o in (1, 3, 5, 9, 15) for k in range(17) if 1024 < o << k <= 65536)
# Powers of two and 3 * 2^k: every threshold of the split (256 KiB to 10 MiB) has a length below and one above it, less
# than a factor of 2 away. 5, 9 and 15 * 2^k: the other first passes of a split transform
LONG = sorted([1 << k for k in range(17, 23)] + [3 << k for k in range(15, 21)] + [163840, 655360, 294912, 245760, 983040])
FUNCTIONS = [32, 48, 64, 96, 128, 160, 240, 256, 480, 512, 1024, 1920, 4096, 8192, 16384, 65536]
SPLIT5 = [81920, 163840, 327680, 655360]  # split_top<5, 0>, for the baseline variant

CALLS = "ordered,unordered,in-place"
ROUND = {  # name: (lengths, calls, launches, trials, options of bench_fft, orders or pads)
    "short": (SHORT, CALLS + ",no-work,unordered-in-place", 3, 2, "--rounds 40 --batch-us 200", 4),
    "medium": (MEDIUM, CALLS, 3, 1, "--rounds 40 --batch-us 200 --case-seconds 0.6", 4),
    "long": (LONG, CALLS, 2, 1, "--rounds 30 --batch-us 200 --case-seconds 0.6", 2),
    "functions": (FUNCTIONS, "zreorder,zconvolve,zconvolve-accumulate,convolve,setup", 3, 1, "--rounds 40 --batch-us 200 --case-seconds 0.6", 4),
    "base-short": (SHORT, "ordered,unordered", 3, 1, "--rounds 40 --batch-us 200", 4),
    "base-split": (SPLIT5, "ordered", 3, 1, "--rounds 30 --batch-us 200 --case-seconds 0.6", 2),
    "neon-short": (SHORT, "ordered,unordered", 3, 2, "--rounds 40 --batch-us 200", 5),
}
ORDERS = ["plain", "seed:1", "seed:2", "seed:3", "seed:4"]
PADS = [0, 176, 400, 928, 1600]  # all four offsets modulo 64 that a pad can give, and other bits above
PAD_OFFSET = 1056  # of A2: again other offsets modulo 64

DEFAULT = "-DTARGET_C_ARCH=none -DTARGET_CXX_ARCH=none"  # the default build, not the one for this CPU
NOFL = "-DPFFFT_CXX_HAS_NO_FINITE_LOOPS=OFF"  # the answer of the check in cmake/kernel_cxx.cmake
X86 = """-DCMAKE_C_FLAGS="-march=x86-64 -mtune=generic" -DCMAKE_CXX_FLAGS="-march=x86-64 -mtune=generic\""""  # Ubuntu's GCC targets v3


def compiler(cc, cxx):
    return f"-DCMAKE_C_COMPILER={cc} -DCMAKE_CXX_COMPILER={cxx}"


COMPILERS = {"": "", "gcc14": compiler("gcc-14", "g++-14"), "clang21": compiler("clang-21", "clang++-21"),
             "clang18": compiler("clang-18", "clang++-18")}


def many(name, cc="", x86=False, nofl=True, layouts="orders", sizes=None, extra="", small=False, more=0):
    """(revisions, options) of compare_many.py for a round. nofl: B-nofl too (Clang only; clang-cl has no such flag).
    more: launches of the short lengths in addition."""
    lengths, calls, launches, trials, options, count = ROUND[name]
    if name.startswith("neon"):
        revs = [f"B={PORT}", f"B2={PORT}", f"B-neon={NEON}"]
        nofl = False
    else:
        revs = [f"A={MASTER}", f"A2={MASTER}", f"B={PORT}"] + ([f"B-nofl={PORT}"] if nofl else [])
    launches += more if name == "short" else 0
    if small:
        lengths, launches, trials, count = [n for n in lengths][:: max(1, len(lengths) // 2)][:2], 2, 1, min(count, 2)
    cmake = " ".join(x for x in (DEFAULT, COMPILERS[cc], X86 if x86 else "") if x)
    control = revs[1].partition("=")[0]
    if layouts == "orders":
        place = ["--orders", ",".join(ORDERS[:count]), "--order-offset", f"{control}=100"]
    else:
        count = min(16 // len(revs), len(PADS)) if count >= 4 and not small else count
        place = ["--pads", ",".join(map(str, PADS[:count])), "--pad-offset", f"{control}={PAD_OFFSET}"]
    args = [*place, "--cmake", f"*={cmake}"] + (["--cmake", f"B-nofl={NOFL}"] if nofl else [])
    if name.startswith("base"):
        args += ["--tune", "*=variant=1"]
    args += ["--sizes", ",".join(map(str, sizes or lengths)), "--xform", "real,cplx", "--kinds", calls,
             "--directions", "forward,backward", "--launches", str(launches), "--trials", str(trials), *options.split()]
    if name.startswith("neon"):
        args += ["--prec", "f32"]
    if name not in ("short", "long"):
        args.append("--no-save-libs")
    return revs, args + shlex.split(extra)


def rounds(names, **kw):
    """The rounds for the table of ci_dispatch.py: the most important lengths and compilers come first."""
    out = []
    for name, cc in names:
        revs, args = many(name, cc, **{**kw, "nofl": kw.get("nofl", True) and not cc.startswith("gcc")},
                          more=2)  # the runners are noisy, and have the time
        out.append({"name": "-".join(x for x in (name, cc) if x), "many": " ".join(revs), "args": shlex.join(args)})
    return out


MIXERS = {"revs": f"{MASTER} {PORT}", "name": "mixers",
          "args": f"--bench mixers --sizes 64,1024,8192 --trials 1 --cmake '*={DEFAULT}'"}
MAIN = ("short", "medium", "long", "functions")
LINUX = [(r, c) for r in MAIN for c in ("gcc14", "clang21")]
BASE = [(r, c) for r in ("base-short", "base-split") for c in ("gcc14", "clang21")]


def linux(cpu, base=False, mixers=False):
    job = {"rounds": rounds(LINUX + (BASE if base else []), x86=True)}
    if mixers:  # one Intel and one AMD: the short checks, and what is besides the speed
        job.update(compares=[MIXERS], besides=["gcc14", "clang21"])
    return {"runner": "ubuntu-26.04", "cpu": cpu, "job": job}


def arm(cpu):
    return {"runner": "ubuntu-26.04-arm", "cpu": cpu,
            "job": {"rounds": rounds(LINUX + [("neon-short", "clang21")]), "compares": [MIXERS]}}


def windows(cpu, runner="windows-2025", mixers=False):
    job = {"rounds": rounds([(r, "") for r in MAIN], nofl=False, layouts="pads")}
    if mixers:
        job["compares"] = [MIXERS]
    return {"runner": runner, "cpu": cpu, "job": job}


TABLES = {
    "linux-x86": {"xeon6975": linux("6975P", base=True, mixers=True), "xeon8573": linux("8573C"), "xeon8370": linux("8370C"),
                  "epyc7763": linux("7763", base=True, mixers=True), "epyc9v74": linux("9V74"), "epyc9v45": linux("9V45")},
    "linux-arm": {"n2": arm("Neoverse-N2"), "v3": arm("Neoverse-V3")},
    "windows-x86": {"epyc7763w": windows("7763", mixers=True), "epyc9v74w": windows("9V74"), "epyc9v45w": windows("9V45"),
                    "xeon8573w": windows("8573C"), "xeon8370w": windows("8370C"), "xeon6973w": windows("697[35]P")},
    "windows-arm": {"cobalt100": windows("Cobalt 100", "windows-11-arm", mixers=True)},
    "macos-x86": {"i7": {"runner": "macos-26-intel", "cpu": "8700B",
                         "job": {"rounds": rounds([(r, "") for r in MAIN]), "compares": [MIXERS]}}},
}

# --- the machines here (local.py). A chunk is a round for one precision and one kind of transform
MACHINES = {  # name: rounds, compiler, options of compare_many.py, whether B-nofl takes part
    "m2": ([*MAIN, "neon-short"], "", True),
    "m2-gcc14": (list(MAIN), "gcc14", False),
    "phone-a78": ([*MAIN, "neon-short"], "", True),
    "phone-a55": (["short", "medium", "functions"], "", False),
    "phone32-a78": (["short", "medium", "functions"], "", False),
    "phone32-a55": (["short", "medium", "functions"], "", False),
}
RATE = {"phone-a78": 2e9, "phone-a55": 0.6e9, "phone32-a78": 1.5e9, "phone32-a55": 0.4e9}  # guesses, on the low side
PHONE_LONG = [n for n in LONG if n <= 1 << 20]


def chunks(machine, small=False, extra=""):
    """[(name, revisions, options)] of a machine, the most important first."""
    names, cc, nofl = MACHINES[machine]
    out = []
    for name in names:
        for prec, xform in (("f32", "cplx"), ("f32", "real"), ("f64", "cplx"), ("f64", "real")):
            if name.startswith("neon") and prec == "f64":
                continue
            sizes = PHONE_LONG if name == "long" and machine.startswith("phone") and not small else None
            revs, args = many(name, cc, nofl=nofl, sizes=sizes, extra=extra, small=small)
            args[args.index("--xform") + 1] = xform
            if "--prec" not in args:
                args += ["--prec", prec]
            out.append((f"{name}-{prec}-{xform}", revs, args))
    return out


OS = {"linux-x86": "Linux", "linux-arm": "Linux", "windows-x86": "Windows", "windows-arm": "Windows", "macos-x86": "macOS"}


def only_sizes(args, again):
    """The options with those of their lengths that are in again, or None if there is none."""
    at = args.index("--sizes") + 1
    real = args[args.index("--xform") + 1] == "real"  # needs a multiple of 32
    left = [n for n in args[at].split(",") if int(n) in again and not (real and int(n) % 32)]
    return [*args[:at], ",".join(left), *args[at + 1:]] if left else None


def repeat_tables():
    """{table: entries} of the machines of GitHub that have something in report/repeat.json"""
    lost, out = json.loads((BENCH / "report" / "repeat.json").read_text()), {}
    for table, entries in TABLES.items():
        for key, entry in entries.items():
            left = []
            for r in entry["job"]["rounds"]:
                cc = re.search(r"CMAKE_C_COMPILER=(\S+)", r["args"])
                build = "variant 1" if "variant=1" in r["args"] else "default"
                again = set()
                for x in lost:
                    if (re.search(entry["cpu"], x["machine"]) and x["machine"].endswith(OS[table]) and x["build"] == build
                            and x["compiler"] == (cc[1].strip("'") if cc else {"Windows": "clang-cl", "macOS": "Apple Clang"}[OS[table]])):
                        again |= set(x["sizes"])
                args = only_sizes(shlex.split(r["args"]), again)
                if args and not r["name"].startswith("neon"):
                    left.append({**r, "args": shlex.join(args)})
            if left:
                out.setdefault(table, {})[key] = {**entry, "job": {"rounds": left}}
    return out


def write_table(name, entries):
    path = BENCH / "ci" / f"table-{name}.json"
    path.write_text(json.dumps({"entries": entries}, indent=1) + "\n")
    by_cpu = json.dumps({e["cpu"]: e["job"] for e in entries.values()})
    (BENCH / "ci" / f"by_cpu-{name}.json").write_text(by_cpu + "\n")
    print(f"{path}: {len(by_cpu)} characters as input by_cpu (GitHub allows 65535)")
    for key, e in entries.items():
        t = [(r["name"], seconds(r["many"].split(), shlex.split(r["args"]))) for r in e["job"]["rounds"]]
        print(f"  {key:10} {sum(s for _, s in t) / 60:4.0f} min measuring: " + ", ".join(f"{n} {s / 60:.0f}" for n, s in t))


def seconds(revs, args, rate=3e9):
    """The time that a run of compare_many.py measures. rate: flops per second outside the caches, in double precision."""
    get = lambda o: args[args.index("--" + o) + 1]
    libs = len(revs) * len((get("orders") if "--orders" in args else get("pads")).split(","))
    directed = {"ordered", "unordered", "in-place", "no-work", "unordered-in-place", "zreorder"}
    parts = sum(2 if k in directed else 1 for k in get("kinds").split(","))
    batch, limit = float(get("batch-us")) * 1e-6, float(get("case-seconds")) if "--case-seconds" in args else 1.0
    precs = get("prec").split(",") if "--prec" in args else ["f32", "f64"]
    total = 0.0
    for prec in precs:
        for xform in get("xform").split(","):
            for n in map(int, get("sizes").split(",")):
                if xform == "real" and n % 32:
                    continue
                pair = 2 * (5 if xform == "cplx" else 2.5) * n * max(1, n).bit_length() / rate * (1 if prec == "f64" else 0.6)
                turn = libs * max(batch, pair)
                total += 0.03 + 8 * libs * max(batch / 4, pair) + min(turn * int(get("rounds")), max(limit, 10 * turn))
    return total * parts * int(get("launches")) * int(get("trials"))


def main():
    what = sys.argv[1] if len(sys.argv) > 1 else ""
    if what in ("tables", "repeat"):
        (BENCH / "ci").mkdir(exist_ok=True)
        for name, entries in TABLES.items() if what == "tables" else repeat_tables().items():
            write_table(name if what == "tables" else f"{name}-repeat", entries)
        # one table for ci_dispatch.py, as two of them at a time would mix up their runs
        every = {k: e for t in (TABLES if what == "tables" else repeat_tables()).values() for k, e in t.items()}
        path = BENCH / "ci" / ("table-all.json" if what == "tables" else "table-all-repeat.json")
        path.write_text(json.dumps({"entries": every}, indent=1) + "\n")
        print(f"{path}: {len(every)} machines")
    elif what in ("show", "estimate") and len(sys.argv) > 2:
        total = 0.0
        for name, revs, args in chunks(sys.argv[2]):
            took = seconds(revs, args, RATE.get(sys.argv[2], 3e9))
            total += took
            print(f"{took / 60:5.1f} min  {name}" if what == "estimate" else shlex.join([name, *revs, *args]))
        print(f"{total / 60:5.0f} min in all, without the builds")
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
