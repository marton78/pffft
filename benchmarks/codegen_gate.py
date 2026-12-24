#!/usr/bin/env python3
"""The codegen gate: build revisions of pffft for a list of targets and
compare their code function by function (codegen.py), their floating-point
contraction, and the bits of their results.

    python3 benchmarks/codegen_gate.py targets
    python3 benchmarks/codegen_gate.py build OUT --rev NAME=REV [--rev ...] --targets T,T,...
                                             [--accuracy] [--src DIR] [--work DIR]
    python3 benchmarks/codegen_gate.py report OUT --pairs ref:head,base:head [--targets T,...]
                                              [--renames FILE]
    python3 benchmarks/codegen_gate.py hashes A.csv B.csv
    python3 benchmarks/codegen_gate.py selftest

build checks out each revision (a commit, or . for the working tree with its
changes) into the same directory (--src/source) and builds it for each
target in the same build directory (--work/build), so that no path differs
between two revisions. It creates both directories, fails if one exists, and
deletes them at the end; it deletes nothing else outside OUT. It keeps in OUT/NAME/TARGET the static libraries, the
compilation database, the configure log and the build time. Revisions that
are the same commit are built once. With --accuracy it also builds
test_accuracy and runs it, natively or under qemu-user, for the targets
that have a command for it (not Clang's cross targets, which would need a
linker for them, nor bare metal), into OUT/NAME/TARGET/accuracy.csv; its
progress messages go into accuracy.log.

report compares, for each pair A:B and each target (A's functions renamed as
--renames says, .github/codegen-renames by default: a function that became
a template instance is compared with that instance, and its callers' calls
stay the same):

  code     codegen.py diff of each library; level 1 targets must be
           identical (no-ops inside a function, the padding, aside), level 2
           targets may differ where the loops and the
           stack accesses are the same (codegen.py --level 2). Other
           data (a constant, a pointer in a table, an alignment), a global
           function or data object or an object that one side lacks, a
           global name with another binding or visibility, or another name of
           a function (an alias) that one side lacks fail;
           other code, other data only near a function's own, and a local
           function or data object on one side are for review;
  policy   whether the compiler, with the flags of each of pffft's copies
           (src/pffft.cpp, each SIMD variant), fuses a multiply and an add
           within one expression and across statements (probed by build, in
           OUT/NAME/TARGET/contraction): a change fails;
  bits     with accuracy.csv on both sides, the hashes of every case of
           test_accuracy (hashes below): a difference fails.

and, for each ELF target, of its libraries:

  exports  the functions that the public headers declare with an export
           macro and the library defines (OUT/NAME/TARGET/include, copied
           by build): one that B lacks fails, one that B adds is for review;
  text     the bytes of code (the executable sections of all objects): B
           larger by more than 5% is for review;
  build    the build time of the libraries (build_seconds): B longer by more
           than 25% and 2 s is for review (both built on the same runner, one
           after the other);
  order    the order of the functions within each object, of those both
           sides have: another order (which moves the code, and can change
           its timing) is for review.

It writes OUT/report.md (also to $GITHUB_STEP_SUMMARY in a workflow) and
exits 1 if the data, the policy or the bits changed, a global function,
data object or export was removed (or, but an export, added), a build,
test_accuracy or a comparison failed, or nothing was compared; other code and the other findings for review are reported, and
fail only with --strict.

build exits 1 if a target that --targets names cannot be built here (its
compiler missing), a build failed, or test_accuracy failed (the libraries
are kept and report compares them); with --targets all, a target whose
compiler is missing is skipped.

hashes compares two CSVs of test_accuracy: the same cases (engine,
precision, transform, length), each with the same SIMD variant, the same
checks and the same three hashes of its results. A CSV must be complete: a
broken row, a missing column, or a file without test_accuracy's last line
("all checks passed" or "FAILED") fails.

selftest checks the gate itself on small examples.

The targets (targets lists them): level 1 on Clang (identical code),
level 2 on GCC (the same loops and stack accesses); each with the cmake
options of its toolchain.
"""
from __future__ import annotations

import argparse
import io
import json
import os
import platform
import re
import shlex
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import codegen  # noqa: E402

COMMON = ["-G", "Ninja", "-DCMAKE_BUILD_TYPE=Release", "-DCMAKE_EXPORT_COMPILE_COMMANDS=ON",
          "-DPFFFT_BUILD_BENCHMARKS=OFF", "-DPFFFT_BUILD_EXAMPLES=OFF",
          "-DPFFFT_USE_BENCH_GREEN=OFF", "-DPFFFT_USE_BENCH_KISS=OFF", "-DPFFFT_USE_BENCH_POCKET=OFF",
          "-DPFFFT_USE_BENCH_OOURA=OFF"]


def clang_cross(triple: str, proc: str) -> list:
    return [f"-DCMAKE_SYSTEM_NAME=Linux", f"-DCMAKE_SYSTEM_PROCESSOR={proc}",
            "-DCMAKE_C_COMPILER=clang", "-DCMAKE_CXX_COMPILER=clang++",
            f"-DCMAKE_C_COMPILER_TARGET={triple}", f"-DCMAKE_CXX_COMPILER_TARGET={triple}",
            f"-DCMAKE_FIND_ROOT_PATH=/usr/{triple}", "-DCMAKE_TRY_COMPILE_TARGET_TYPE=STATIC_LIBRARY",
            # Clang given a target reports no library architecture, so that
            # find_library() would not look in /usr/lib/<triple>, where the
            # host's own libraries are (libm, for x86-64 on x86-64)
            f"-DCMAKE_LIBRARY_ARCHITECTURE={triple}"]


def gcc_cross(triple: str, proc: str, version: str = "-14") -> list:
    return [f"-DCMAKE_SYSTEM_NAME=Linux", f"-DCMAKE_SYSTEM_PROCESSOR={proc}",
            f"-DCMAKE_C_COMPILER={triple}-gcc{version}", f"-DCMAKE_CXX_COMPILER={triple}-g++{version}",
            f"-DCMAKE_FIND_ROOT_PATH=/usr/{triple}"]


def arch(a: str) -> list:
    return [f"-DTARGET_C_ARCH={a}", f"-DTARGET_CXX_ARCH={a}"]


# name: dict(level; cc: the C compiler, for the self-test and to tell whether
# the target can be built here; cmake: its options; arch: where its code runs
# natively (uname -m); qemu: qemu-user's command for it elsewhere, None: the
# target's test_accuracy is not run (Clang's cross targets, which would need
# a linker for them; bare metal);
# objdump_args: options of llvm-objdump)
TARGETS = {
    # level 1: Clang. x86-64's default build dispatches: its library holds
    # the baseline (SSE/SSE2) and the x86-64-v3 and v4 variants; the v3 and
    # v4 builds have one target each, as a build for the CPU has
    "clang-x86_64": dict(level=1, cc="clang", cmake=clang_cross("x86_64-linux-gnu", "x86_64"), arch="x86_64",
                         qemu="qemu-x86_64 -L /usr/x86_64-linux-gnu"),
    "clang-x86_64-v3": dict(level=1, cc="clang", cmake=clang_cross("x86_64-linux-gnu", "x86_64") + arch("x86-64-v3")),
    "clang-x86_64-v4": dict(level=1, cc="clang", cmake=clang_cross("x86_64-linux-gnu", "x86_64") + arch("x86-64-v4")),
    "clang-arm64": dict(level=1, cc="clang", cmake=clang_cross("aarch64-linux-gnu", "aarch64")),
    "clang-wasm": dict(level=1, cc="emcc", cmake=[], emcmake=True),
    "clang-cl-x64": dict(level=1, cc="clang-cl", cmake=["-DCMAKE_C_COMPILER=clang-cl", "-DCMAKE_CXX_COMPILER=clang-cl"],
                         windows=True),
    # level 2: GCC
    "gcc-x86_64": dict(level=2, cc="x86_64-linux-gnu-gcc-14", cmake=gcc_cross("x86_64-linux-gnu", "x86_64"),
                       arch="x86_64", qemu="qemu-x86_64 -L /usr/x86_64-linux-gnu"),
    "gcc-x86_64-v3": dict(level=2, cc="x86_64-linux-gnu-gcc-14",
                          cmake=gcc_cross("x86_64-linux-gnu", "x86_64") + arch("x86-64-v3")),
    "gcc-aarch64": dict(level=2, cc="aarch64-linux-gnu-gcc-14", cmake=gcc_cross("aarch64-linux-gnu", "aarch64"),
                        arch="aarch64", qemu="qemu-aarch64 -L /usr/aarch64-linux-gnu"),
    "gcc-armhf": dict(level=2, cc="arm-linux-gnueabihf-gcc-14", cmake=gcc_cross("arm-linux-gnueabihf", "arm"),
                      arch="armv7l", qemu="qemu-arm -L /usr/arm-linux-gnueabihf -cpu cortex-a7"),
    # little-endian: big-endian ELFv1 calls through function descriptors
    # (.opd), which this comparison does not follow; c-cpp.yml runs the
    # big-endian builds' tests under qemu. Ubuntu's compiler and C library
    # for ppc64le are built for POWER9
    "gcc-ppc64le": dict(level=2, cc="powerpc64le-linux-gnu-gcc-14",
                        cmake=gcc_cross("powerpc64le-linux-gnu", "ppc64le"),
                        arch="ppc64le", qemu="qemu-ppc64le -L /usr/powerpc64le-linux-gnu -cpu power9",
                        objdump_args=["--mcpu=pwr9"]),
    "gcc-rv64gcv": dict(level=2, cc="riscv64-linux-gnu-gcc-14",
                        cmake=gcc_cross("riscv64-linux-gnu", "riscv64") + arch("rv64gcv"),
                        arch="riscv64", qemu="qemu-riscv64 -L /usr/riscv64-linux-gnu -cpu rv64,v=true,vlen=128"),
    # llvm-objdump decodes Armv8.1-M's FP64 only when told the CPU
    "gcc-arm-none-eabi": dict(level=2, cc="arm-none-eabi-gcc",
                              cmake=["-DCMAKE_TOOLCHAIN_FILE={src}/tests/cortex-m55/toolchain.cmake",
                                     "-DPFFFT_USE_HELIUM=ON"], objdump_args=["--mcpu=cortex-m55"]),
}


class Error(Exception):
    pass


def run(cmd, **kw) -> subprocess.CompletedProcess:
    return subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, **kw)


def available(t: dict) -> str:
    """'' if the target can be built here, else why not."""
    if bool(t.get("windows")) != (os.name == "nt"):
        return "Windows only" if t.get("windows") else "not on Windows"
    if not shutil.which(t["cc"].split()[0]):
        return f"no {t['cc'].split()[0]}"
    return ""


def runner(t: dict):
    """The command prefix that runs the target's programs here ([] natively),
    or None if they are not run."""
    if t.get("arch") and t["arch"] == platform.machine().lower().replace("amd64", "x86_64"):
        return []
    if t.get("qemu") and shutil.which(t["qemu"].split()[0]):
        return shlex.split(t["qemu"])
    return None


# ---- build ----

def commit_of(rev: str, repo: Path) -> str:
    """The commit id of a revision; '' for the working tree (.)."""
    if rev == ".":
        return ""
    p = run(["git", "rev-parse", "--verify", f"{rev}^{{commit}}"], cwd=repo)
    sha = p.stdout.strip()
    if p.returncode or not re.fullmatch(r"[0-9a-f]{40}", sha):
        raise Error(f"{rev}: not a commit ({sha})")
    return sha


def checkout(sha: str, src: Path, repo: Path) -> str:
    """Put a commit ('': the working tree) into the new directory src; its
    id, or worktree- and a hash of the files."""
    src.mkdir()
    if not sha:
        import hashlib
        files = subprocess.run(["git", "ls-files", "-co", "--exclude-standard", "-z"], cwd=repo,
                               stdout=subprocess.PIPE, check=True).stdout.decode().split("\0")
        digest = hashlib.sha1()
        for f in sorted(set(files)):
            if f and (repo / f).is_file() and src not in (repo / f).parents:
                (src / f).parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(repo / f, src / f)
                digest.update(f.encode() + b"\0" + hashlib.sha1((src / f).read_bytes()).digest())
        return "worktree-" + digest.hexdigest()[:12]
    p = subprocess.run(["git", "archive", "--format=tar", sha], cwd=repo, stdout=subprocess.PIPE, check=True)
    with tarfile.open(fileobj=io.BytesIO(p.stdout)) as tf:
        tf.extractall(src)
    return sha


def build_target(name: str, t: dict, src: Path, work: Path, out: Path, accuracy: bool) -> str:
    """Build target name of the tree in src, its results into out; '' or the
    reason it failed."""
    bdir = work / name
    if bdir.exists():  # the revision before
        shutil.rmtree(bdir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "accuracy_failed").unlink(missing_ok=True)
    emu = runner(t) if accuracy else None
    tests = emu is not None
    opts = [o.replace("{src}", str(src)) for o in t["cmake"]]
    cfg = ["cmake", "-S", str(src), "-B", str(bdir), *COMMON, *opts,
           f"-DPFFFT_BUILD_TESTS={'ON' if tests else 'OFF'}"]
    if t.get("emcmake"):
        cfg = ["emcmake", *cfg]
    p = run(cfg)
    (out / "configure.log").write_text(p.stdout)
    if p.returncode:
        return "configure failed (configure.log)"
    t0 = time.monotonic()
    p = run(["cmake", "--build", str(bdir), "--target", "PFFFT", "PFDSP", "PFFASTCONV"]
            + (["--target", "test_accuracy"] if tests else []))
    elapsed = time.monotonic() - t0
    (out / "build.log").write_text(p.stdout)
    if p.returncode:
        return "build failed (build.log)"
    (out / "build_seconds").write_text(f"{elapsed:.1f}\n")
    for lib in list(bdir.glob("*.a")) + list(bdir.glob("*.lib")):
        shutil.copy2(lib, out / lib.name)
    cc = bdir / "compile_commands.json"
    if cc.exists():
        shutil.copy2(cc, out / "compile_commands.json")
    # the public headers, which tell the exports
    (out / "include").mkdir(exist_ok=True)
    for h in (src / "include" / "pffft").glob("*.h"):
        shutil.copy2(h, out / "include" / h.name)
    # the contraction of the compiler with the flags of each copy, probed
    # while the build directory is there (the compilation database runs
    # its commands in it)
    try:
        (out / "contraction").write_text(policy(bdir, work / "probe") + "\n")
    except (codegen.Error, OSError) as e:
        (out / "contraction").write_text(f"not probed ({e})\n")
    if tests:
        exe = next((p for p in (bdir / "tests").glob("test_accuracy*") if p.suffix in ("", ".exe", ".js")), None)
        if exe is None:
            return "no test_accuracy"
        why = run_accuracy([*emu, str(exe)], out)
        if why:
            # the libraries are there: report still compares their code
            (out / "accuracy_failed").write_text(why + "\n")
    return ""


def run_accuracy(cmd: list, out: Path) -> str:
    """Run test_accuracy: its results into OUT/accuracy.csv, its messages into
    OUT/accuracy.log. '' or the reason it failed. The two streams are kept
    apart: the results are written in blocks, and a message between two
    blocks would break a row."""
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    (out / "accuracy.csv").write_text(p.stdout)
    (out / "accuracy.log").write_text(p.stderr)
    if p.returncode:
        return f"test_accuracy failed (exit {p.returncode}, accuracy.csv, accuracy.log)"
    try:
        read_cases(out / "accuracy.csv")
    except Error as e:
        return str(e)
    return ""


LABEL = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.+-]*")


def revisions_arg(revs: list) -> dict:
    """{NAME: REV} of the --rev options. A name is one directory in OUT."""
    out = {}
    for r in revs:
        name, sep, rev = r.partition("=")
        if not sep or not rev or not LABEL.fullmatch(name):
            raise Error(f"--rev {r}: not NAME=REV with a name of letters, digits and _ . + -")
        if name in out:
            raise Error(f"--rev {r}: a second revision {name}")
        out[name] = rev
    return out


def cmd_build(args) -> int:
    # everything that can be wrong with the arguments, before the first
    # directory is made or deleted
    out, repo = Path(args.out).resolve(), Path(args.repo).resolve()
    src, work = Path(args.src).resolve() / "source", Path(args.work).resolve() / "build"
    names = targets_arg(args.targets)
    revs = revisions_arg(args.rev)
    shas = {rname: commit_of(rev, repo) for rname, rev in revs.items()}
    for a, b in ((src, work), (work, src), (src, out), (work, out)):
        if a == b or a in b.parents:
            raise Error(f"{b} is inside {a}, which is deleted at the end")
    for d in (src, work):
        if d.exists():
            raise Error(f"{d} exists: of another build that runs, or of one that was killed (then delete it)")
    for rname in revs:
        if (out / rname).exists() and not (out / rname / "commit").exists():
            raise Error(f"{out / rname} exists, and is no result of this script")
    work.mkdir(parents=True)
    src.parent.mkdir(parents=True, exist_ok=True)
    try:
        return build_revisions(revs, shas, names, src, work, out, repo, args)
    finally:
        for d in (src, work):
            shutil.rmtree(d, ignore_errors=True)


def build_revisions(revs: dict, shas: dict, names: list, src: Path, work: Path, out: Path, repo: Path, args) -> int:
    explicit = args.targets not in ("", "all")  # a target asked for by name must be built
    failed = 0
    built = {}  # commit -> the name its trees were built under
    for rname, rev in revs.items():
        sha, dst = shas[rname], out / rname
        if sha and sha in built:
            print(f"{rname}: {rev} is {built[sha]}'s commit: its trees are shared")
            if dst.exists():
                shutil.rmtree(dst)
            shutil.copytree(out / built[sha], dst)
            continue
        if src.exists():  # the revision before
            shutil.rmtree(src)
        got = checkout(sha, src, repo)
        dst.mkdir(parents=True, exist_ok=True)
        (dst / "commit").write_text(got + "\n")
        if sha:
            built[sha] = rname
        for name in names:
            t = TARGETS[name]
            why = available(t)
            if why:
                print(f"{rname} {name}: {'not built' if explicit else 'skipped'} ({why})")
                failed |= explicit
                continue
            res = build_target(name, t, src, work, dst / name, args.accuracy)
            acc = dst / name / "accuracy_failed"
            print(f"{rname} {name}: {res or 'built'}" + (f"; {acc.read_text().strip()}" if acc.exists() else ""),
                  flush=True)
            if res:
                (dst / name / "failed").write_text(res + "\n")
            failed |= bool(res) or acc.exists()
    return failed


def targets_arg(text: str) -> list:
    names = [n for n in text.split(",") if n] if text and text != "all" else list(TARGETS)
    bad = [n for n in names if n not in TARGETS]
    if bad:
        raise Error(f"unknown targets {', '.join(bad)}: {', '.join(TARGETS)}")
    return names


# ---- floating-point policy ----

PROBE = """\
#ifdef __cplusplus
extern "C" {
#endif
float pf_probe_expression(float a, float b, float c) { return a * b + c; }
float pf_probe_statements(float a, float b, float c) { float t = a * b; return t + c; }
#ifdef __cplusplus
}
#endif
"""
FUSED = re.compile(r"\b(v?fn?m(add|sub|la|ls|acc|sac)[\w.]*|xsn?m(add|sub)\w*|xvn?m(add|sub)\w*|v?fma[\w.]*|"
                   r"f32x4\.relaxed_madd|vfnma\w*|vfms\w*)\b", re.I)


def policy(tree: Path, obj_dir: Path) -> str:
    """Whether the compiler fuses a multiply and an add within an expression
    and across statements (e: and s:, fused or separate), with the flags of
    each of pffft's copies in tree's compilation database: src/pffft.c or
    src/pffft.cpp (the baseline, or the one copy) and each SIMD variant's
    sources (src/variants/), those with the same flags together, compiled
    as their sources are (C, or C++)."""
    db = tree / "compile_commands.json"
    if not db.exists():
        return "not probed (no compilation database)"
    entries = json.loads(db.read_text())
    # the library's objects (CMakeFiles/PFFFT_objects.dir, which
    # CMakeLists.txt stages for PFFFT; CMakeFiles/PFFFT.dir in older
    # revisions), not the tests' own builds of the same sources
    chosen = [x for x in entries if re.search(r"[/\\]src[/\\](pffft|variants[/\\]\w+)\.(c|cpp)$", x["file"])
              and re.search(r"PFFFT(_objects)?\.dir[/\\]", x.get("output", "") or x.get("command", "")
                            + " ".join(x.get("arguments", [])))]
    if not chosen:
        return "not probed (src/pffft.cpp not compiled)"
    groups = {}  # flags -> [source stems]
    for e in sorted(chosen, key=lambda x: (not re.search(r"[/\\]pffft\.(c|cpp)$", x["file"]), x["file"])):
        cmd = e.get("arguments") or shlex.split(e["command"], posix=os.name != "nt")
        # Windows' split keeps the quotes ("C:\Program Files\...\clang-cl.exe")
        cmd = [a[1:-1] if len(a) > 1 and a[0] == a[-1] == '"' else a for a in cmd]
        flags = tuple(a for a in cmd if e["file"] not in a and not a.startswith(("/Fo", "-Fo", "/Fd", "-Fd"))
                      and not a.endswith((".o", ".obj", ".d")))
        groups.setdefault(flags, (e, cmd, []))[2].append(Path(e["file"]).stem)
    out = []
    for k, (e, cmd, stems) in enumerate(groups.values()):
        res = probe_one(e, cmd, obj_dir / str(k))
        label = stems[0] if len(stems) == 1 else f"{stems[0]} (+{len(stems) - 1})"
        out.append(f"{label}: {res}")
    return "; ".join(out)


def probe_one(e: dict, cmd: list, obj_dir: Path) -> str:
    obj_dir.mkdir(parents=True, exist_ok=True)
    probe_c, probe_o = obj_dir / ("probe" + Path(e["file"]).suffix), obj_dir / "probe.o"
    probe_c.write_text(PROBE)
    out, skip = [], 0
    for a in cmd:
        if skip:
            skip -= 1
            continue
        if a in ("-o", "-MF", "-MT", "-MQ"):
            skip = 1
            if a == "-o":
                out += ["-o", str(probe_o)]
            continue
        if a in ("-MD", "-MMD", "/showIncludes") or a.startswith(("/Fo", "-Fo", "/Fd", "-Fd")):
            if a.startswith(("/Fo", "-Fo")):
                out.append(f"/Fo{probe_o}")
            continue
        out.append(str(probe_c) if a == e["file"] or Path(a).name == Path(e["file"]).name else a)
    try:
        p = run(out, cwd=e.get("directory"))
    except OSError as err:
        return f"not probed ({out[0]}: {err})"
    if p.returncode:
        return f"not probed ({p.stdout.strip()[:120]})"
    code = codegen.normalised(codegen.read_code(probe_o, codegen.objdump_tool()), True)
    res = []
    for kind in ("expression", "statements"):
        fn = next((v for k, v in code.items() if k.lstrip("_").startswith(f"pf_probe_{kind}")), None)
        if fn is None:
            return f"not probed (no pf_probe_{kind})"
        res.append(f"{kind[0]}:{'fused' if any(FUSED.search(l) for l in fn) else 'separate'}")
    return " ".join(res)


# ---- bits ----

KEY = ("engine", "prec", "xform", "n")
SAME = ("simd", "checks", "hash_fwd", "hash_bwd", "hash_un")
ENDS = ("all checks passed", "FAILED")  # test_accuracy's last line


def read_cases(path: Path) -> dict:
    """{(engine, prec, xform, n): row} of the CSV that test_accuracy prints:
    messages, a header line, one row per case, and a line that says how the
    checks ended. A file that is not complete is an error: two files that
    lack the same rows would compare as the same."""
    lines = path.read_text().splitlines()
    first = next((i for i, l in enumerate(lines) if l.startswith("engine,prec,xform,n,")), None)
    if first is None:
        raise Error(f"{path}: no CSV of test_accuracy")
    header = lines[first].split(",")
    lacking = [c for c in KEY + SAME if c not in header]
    if lacking:
        raise Error(f"{path}: no column {', '.join(lacking)}")
    if lines[-1] not in ENDS:
        raise Error(f"{path}: cut short: the last line is not one of {', '.join(map(repr, ENDS))}")
    cases = {}
    for n, line in enumerate(lines[first + 1:-1], first + 2):
        row = dict(zip(header, line.split(",")))
        if line.count(",") != len(header) - 1 or not row["n"].isdigit() \
                or not all(re.fullmatch(r"[0-9a-f]{16}", row[c]) for c in SAME if c.startswith("hash_")):
            raise Error(f"{path}:{n}: not a row of test_accuracy: {line[:200]}")
        key = tuple(row[c] for c in KEY)
        if key in cases:
            raise Error(f"{path}:{n}: {' '.join(key)} a second time")
        cases[key] = row
    if not cases:
        raise Error(f"{path}: no cases")
    return cases


def compare_hashes(a: Path, b: Path) -> list:
    """The differences of two CSVs of test_accuracy (empty: the same bits)."""
    ca, cb = read_cases(a), read_cases(b)
    out = []
    for k in sorted(set(ca) | set(cb)):
        if k not in ca or k not in cb:
            out.append(f"{' '.join(k)}: only in {'B' if k in cb else 'A'}")
            continue
        diff = [c for c in SAME if ca[k].get(c) != cb[k].get(c)]
        if diff:
            out.append(f"{' '.join(k)}: " + ", ".join(f"{c} {ca[k].get(c)} -> {cb[k].get(c)}" for c in diff))
    return out


def cmd_hashes(args) -> int:
    d = compare_hashes(Path(args.a), Path(args.b))
    for line in d:
        print("FAIL " + line)
    print(f"{len(read_cases(Path(args.a)))} cases: " + ("the same bits" if not d else f"{len(d)} differ"))
    return 1 if d else 0


# ---- report ----

TEXT_REVIEW = 0.05   # text larger by more than this: for review
BUILD_REVIEW = 0.25  # build time longer by more than this: for review,
BUILD_REVIEW_SECONDS = 2.0  # and by more than this (a short build's timing is noise)


EXPORT_DECL = re.compile(r"\b[A-Z]+_EXPORT\b[^;(]*?\b([A-Za-z_]\w*)\s*\(")


def public_names(include: Path) -> set:
    """The functions that the public headers declare with an export macro
    (PFFFT_EXPORT, PFDSP_EXPORT, PFFASTCONV_EXPORT)."""
    names = set()
    for h in include.glob("*.h"):
        text = re.sub(r"/\*.*?\*/|//[^\n]*", " ", h.read_text(errors="replace"), flags=re.S)
        text = re.sub(r"^\s*#[^\n]*", " ", text, flags=re.M)
        names |= set(EXPORT_DECL.findall(text))
    return names


def read_renames(path: Path) -> list:
    """[(OLD, NEW)] of a file of renames (.github/codegen-renames): a line
    OLD=NEW per function, OLD a regular expression for its name in an older
    revision (symbols.py), NEW its name since; # starts a comment. Two
    lines with one NEW fail: their functions would pair with each other's."""
    out, seen = [], {}
    if not path.exists():
        return out
    for n, line in enumerate(path.read_text().splitlines(), 1):
        line = line.split("#", 1)[0].strip()
        if not line:
            continue
        old, sep, new = line.partition("=")
        if not sep or not old.strip() or not new.strip():
            raise Error(f"{path}:{n}: not OLD=NEW: {line}")
        re.compile(old.strip())
        if new.strip() in seen:
            raise Error(f"{path}:{n}: {new.strip()} already at line {seen[new.strip()]}")
        seen[new.strip()] = n
        out.append((old.strip(), new.strip()))
    return out


def library_facts(lib: Path, tmp: Path, public: set, rename=()) -> dict | None:
    """exports (the public names that the library defines as global
    symbols; a static library's are hidden, the build's visibility preset),
    text bytes and the order of the functions per object of a static
    library of ELF objects; None for another format."""
    exports, text, order = set(), 0, {}
    for stem, obj in codegen.objects(lib, tmp).items():
        data = obj.read_bytes()
        if codegen.object_format(data) != "ELF":
            return None
        elf = codegen.Elf(data)
        for i, sec in enumerate(elf.sections):
            if sec["flags"] & 4 and sec["type"] == 1:  # SHF_EXECINSTR, SHT_PROGBITS
                text += sec["size"]
        funcs = []
        alias = codegen.aliases(elf, rename)  # a function with two names: one entry
        for sym in elf.symbols:
            defined = 0 < sym["shndx"] < len(elf.sections)
            if defined and sym["bind"] in (1, 2) and sym["name"] in public:
                exports.add(sym["name"])
            if defined and sym["type"] == 2 and sym["name"] and alias.get(sym["name"], sym["name"]) == sym["name"]:
                funcs.append((sym["shndx"], sym["value"], sym["name"]))
        names = {sym: key for key, sym in codegen.keys([f[2] for f in funcs], rename).items()}
        order[stem] = [names[f[2]] for f in sorted(funcs)]
    return dict(exports=exports, text=text, order=order)


def compare_facts(fa: dict, fb: dict) -> tuple:
    """(cells, hard, review, details) of two libraries' facts."""
    cells, hard, review, details = [], 0, 0, []
    gone, new = sorted(fa["exports"] - fb["exports"]), sorted(fb["exports"] - fa["exports"])
    if gone:
        hard = 1
        cells.append(f"❌ {len(gone)} exports removed")
        details.append("exports removed: " + ", ".join(gone))
    if new:
        review = 1
        cells.append(f"⚠️ {len(new)} exports added")
        details.append("exports added: " + ", ".join(new))
    if not gone and not new:
        cells.append(f"✅ {len(fa['exports'])} exports")
    ta, tb = fa["text"], fb["text"]
    grow = (tb - ta) / ta if ta else 0.0
    if grow > TEXT_REVIEW:
        review = 1
    cells.append(f"{'⚠️ ' if grow > TEXT_REVIEW else ''}text {ta} → {tb} ({grow:+.1%})")
    moved = []
    for stem in sorted(set(fa["order"]) & set(fb["order"])):
        both = set(fa["order"][stem]) & set(fb["order"][stem])
        oa = [f for f in fa["order"][stem] if f in both]
        ob = [f for f in fb["order"][stem] if f in both]
        if oa != ob:
            moved.append(stem)
    if moved:
        review = 1
        cells.append(f"⚠️ function order changed in {', '.join(moved)}")
        details.append("function order changed in: " + ", ".join(moved))
    return cells, hard, review, details


def cmd_report(args) -> int:
    out = Path(args.out).resolve()
    pairs = [p.split(":") for p in args.pairs.split(",")]
    names = targets_arg(args.targets)
    rename = read_renames(Path(args.renames))
    lines = ["# Codegen gate", ""]
    for rname in sorted({r for p in pairs for r in p}):
        c = out / rname / "commit"
        lines.append(f"- {rname}: {c.read_text().strip() if c.exists() else 'not built'}")
    lines += ["", "| target | level | pair | code | contraction | bits |", "|---|---|---|---|---|---|"]
    hard, review, details = 0, 0, []
    compared = 0  # libraries compared
    facts = ["", "| target | pair | exports, text, function order | build time |", "|---|---|---|---|"]
    commit = {r: ((out / r / "commit").read_text().strip() if (out / r / "commit").exists() else r)
              for p in pairs for r in p}
    seen, todo = {}, []
    for a, b in pairs:
        key = (commit[a], commit[b])
        if key in seen:
            lines.insert(2 + len(commit), f"- {a}→{b} is {seen[key]}: the same commits")
        else:
            seen[key] = f"{a}→{b}"
            todo.append((a, b))
    pairs = todo
    for name in names:
        t = TARGETS[name]
        for a, b in pairs:
            da, db = out / a / name, out / b / name
            if not da.exists() or not db.exists():
                continue
            if (da / "failed").exists() or (db / "failed").exists():
                why = ((da / "failed").read_text().strip() if (da / "failed").exists() else "") + " " + \
                      ((db / "failed").read_text().strip() if (db / "failed").exists() else "")
                lines.append(f"| {name} | {t['level']} | {a}→{b} | ❌ not built: {why.strip()} | | |")
                hard = 1
                continue
            # code: every library both sides have
            code_cells, text = [], []
            libs = sorted({p.name for p in da.glob("*.a")} | {p.name for p in da.glob("*.lib")}
                          | {p.name for p in db.glob("*.a")} | {p.name for p in db.glob("*.lib")})
            if not libs:
                code_cells.append("❌ no library")
                hard = 1
            for lib in libs:
                if not (da / lib).exists() or not (db / lib).exists():
                    code_cells.append(f"❌ {lib} only in {'B' if (db / lib).exists() else 'A'}")
                    hard = 1
                    continue
                buf = io.StringIO()
                try:
                    rc = codegen.compare(da / lib, db / lib, level=t["level"], out=buf,
                                         rename=rename,
                                         objdump_args=t.get("objdump_args", ()))
                except (codegen.Error, subprocess.CalledProcessError, OSError) as e:
                    code_cells.append(f"❌ {lib}: {e}")
                    hard = 1
                    continue
                res = buf.getvalue()
                summary = res.strip().splitlines()[-1] if res.strip() else ""
                compared += 1
                n = codegen.SUMMARY.search(summary)
                if n is None:
                    code_cells.append(f"❌ {lib}: {summary}")
                    hard = 1
                    details.append(f"### {name} {a}→{b} {lib}\n\n```\n{res}```\n")
                    continue
                ident, lvl2, code, near, data, missing, local, objs, nam = (int(x) for x in n.groups())
                # other data, a global function or data object that one side
                # lacks, nothing compared: fail; other code, other data only
                # near a function's own, a local function or data object on
                # one side: for review
                bad = data or missing or objs or nam or "FAIL no function compared" in res \
                    or re.search(r"^FAIL object ", res, re.M)
                if bad:
                    hard = 1
                elif rc:
                    review = 1
                if rc:
                    details.append(f"### {name} {a}→{b} {lib}\n\n```\n{res}```\n")
                pad = re.search(r"(\d+) of them the same but for padding", summary)
                cell = (f"{lib}: {ident} identical" + (f" ({pad.group(1)} but for padding)" if pad else "")
                        + (f", {lvl2} level 2" if lvl2 else "")
                        + (f", **{code} code**" if code else "")
                        + (f", **{near} data nearby**" if near else "")
                        + (f", **{local} local on one side**" if local else "")
                        + (f", **{data} data**" if data else "")
                        + (f", **{missing} on one side**" if missing else "")
                        + (f", **{objs} data objects**" if objs else "")
                        + (f", **{nam} names**" if nam else ""))
                if "no function compared" in res:
                    cell += ", **nothing compared**"
                code_cells.append(("❌ " if bad else "⚠️ " if rc else "✅ ") + cell)
            # contraction
            pa, pb = [(d / "contraction").read_text().strip() if (d / "contraction").exists() else "not probed"
                      for d in (da, db)]
            if pa == pb:
                pol = pa
            else:
                pol = f"❌ {pa} → {pb}"
                if not pa.startswith("not probed") and not pb.startswith("not probed"):
                    hard = 1
            # bits
            ba, bb = da / "accuracy.csv", db / "accuracy.csv"
            accfail = [f"{r}: {(d / 'accuracy_failed').read_text().strip()}" for r, d in ((a, da), (b, db))
                       if (d / "accuracy_failed").exists()]
            if accfail:
                bits = "❌ " + "; ".join(accfail)
                hard = 1
            elif ba.exists() and bb.exists():
                try:
                    d = compare_hashes(ba, bb)
                except Error as e:
                    d = [str(e)]
                bits = f"✅ the same ({len(read_cases(ba))} cases)" if not d else f"❌ {len(d)} cases differ"
                if d:
                    hard = 1
                    details.append(f"### {name} {a}→{b} bits\n\n```\n" + "\n".join(d[:50]) + "\n```\n")
            else:
                bits = "not run"
            lines.append(f"| {name} | {t['level']} | {a}→{b} | {'<br>'.join(code_cells)} | {pol} | {bits} |")
            # exports, text size, build time, function order (ELF)
            cells = []
            for lib in libs:
                if not (da / lib).exists() or not (db / lib).exists():
                    continue
                try:
                    with tempfile.TemporaryDirectory() as tmp:
                        fa = library_facts(da / lib, Path(tmp) / "a", public_names(da / "include"), rename)
                        fb = library_facts(db / lib, Path(tmp) / "b", public_names(db / "include"))
                except (codegen.Error, subprocess.CalledProcessError, OSError) as e:
                    cells.append(f"❌ {lib}: {e}")
                    hard = 1
                    continue
                if fa is None or fb is None:
                    continue
                if not public_names(da / "include") or not public_names(db / "include"):
                    cells.append(f"❌ {lib}: no public header (OUT/NAME/TARGET/include)")
                    hard = 1
                    continue
                if not fa["exports"] or not fb["exports"]:
                    cells.append(f"❌ {lib}: no export found")
                    hard = 1
                    continue
                c, h, r, d = compare_facts(fa, fb)
                hard, review = hard or h, review or r
                cells.append(f"{lib}: " + ", ".join(c))
                if d:
                    details.append(f"### {name} {a}→{b} {lib}: interface and size\n\n" + "\n\n".join(d) + "\n")
            sa, sb = [(d / "build_seconds").read_text().strip() if (d / "build_seconds").exists() else ""
                      for d in (da, db)]
            if sa and sb:
                grow = (float(sb) - float(sa)) / float(sa) if float(sa) else 0.0
                slow = grow > BUILD_REVIEW and float(sb) - float(sa) > BUILD_REVIEW_SECONDS
                if slow:
                    review = 1
                build = f"{'⚠️ ' if slow else ''}{sa} s → {sb} s ({grow:+.0%})"
            else:
                build = "not timed"
            facts.append(f"| {name} | {a}→{b} | {'<br>'.join(cells) if cells else 'not ELF'} | {build} |")
    if compared == 0:
        lines.append("| | | | ❌ no library compared | | |")
        hard = 1
    lines += ["", "Level 1: identical code (Clang); level 2: the same loops and stack accesses (GCC). "
              "Identical but for padding: the same instructions and data but for the no-ops inside a function, "
              "and so its branches' offsets. "
              "Contraction: whether the compiler fuses a multiply and an add within one expression (e) and "
              "across statements (s) with the flags of each copy. Other code, other data only near the "
              "data a function loads (another order of functions, a constant changed elsewhere in its section) "
              "and a local function or data object on one side are for review; other data (constants, tables, "
              "alignment), a global function or data object on one side, a change of contraction or of result "
              "bits fails.", ""]
    lines += facts + ["", "Exports: the functions of the public headers that the library defines; one removed fails, one added is for review. "
                      f"Text larger by more than {TEXT_REVIEW:.0%}, a build longer by more than {BUILD_REVIEW:.0%} "
                      f"(and {BUILD_REVIEW_SECONDS:.0f} s) "
                      "and another order of the functions within an object are for review.", ""]
    report = "\n".join(lines + details)
    (out / "report.md").write_text(report, encoding="utf-8")
    if os.environ.get("GITHUB_STEP_SUMMARY"):
        with open(os.environ["GITHUB_STEP_SUMMARY"], "a", encoding="utf-8") as f:
            f.write(report + "\n")
    print(report)
    return 1 if hard or (args.strict and review) else 0


def cmd_targets(args) -> int:
    for name, t in TARGETS.items():
        why = available(t)
        print(f"{name:20} level {t['level']}  "
              f"{'(' + why + ')' if why else ''}")
    return 0


# ---- self-test ----

# test_accuracy as a program in Python: results in blocks of 4096 bytes, as
# the C library writes them to a pipe, and a message before each case
FAKE_ACCURACY = """\
import sys
out = open(1, "wb", buffering=4096, closefd=False)
def put(line):
    out.write(line.encode() + b"\\n")
put("engine,prec,xform,n,inputs,fwd,checks,hash_fwd,hash_bwd,hash_un,simd")
for prec in "f32", "f64":
    for xform in "real", "cplx":
        for n in range(32, 32 * 23, 32):
            print(prec, xform, "n=%d" % n, file=sys.stderr, flush=True)
            last = sys.argv[1] if (prec, xform, n) == ("f64", "cplx", 32 * 22) else "0"
            put("pffft,%s,%s,%d,3,1.5e-07,,%016x,%016x,%016x,SSE" % (prec, xform, n, n, n + 1, int(last)))
put("all checks passed")
out.flush()
"""


def check(ok, what: str) -> bool:
    print(f"{'ok' if ok else 'FAILED'}: {what}")
    return bool(ok)


def error_of(f, *args) -> str:
    """What f(*args) fails with ('': it does not)."""
    try:
        f(*args)
    except Error as e:
        return str(e)
    return ""


def selftest_accuracy(tmp: Path) -> bool:
    """The results of test_accuracy are read to the last row, or not at all."""
    prog = tmp / "accuracy.py"
    prog.write_text(FAKE_ACCURACY)
    a, b, c = tmp / "a", tmp / "b", tmp / "c"
    for d, last in ((a, "1"), (b, "2"), (c, "1")):
        d.mkdir()
        if run_accuracy([sys.executable, str(prog), last], d):
            return check(False, "accuracy: the program runs")
    good = (a / "accuracy.csv").read_text()
    ok = check(len(good) > 4096 and len(read_cases(a / "accuracy.csv")) == 88, "accuracy: all of 88 cases read")
    d = compare_hashes(a / "accuracy.csv", b / "accuracy.csv")
    ok &= check(len(d) == 1 and "f64 cplx 704: hash_un" in d[0], "accuracy: a difference in the last case")
    ok &= check(not compare_hashes(a / "accuracy.csv", c / "accuracy.csv"), "accuracy: the same bits")
    lines = good.splitlines(keepends=True)
    head = lines[0]
    for what, text, want in (
            ("cut at the end of a row", "".join(lines[:40]), "cut short"),
            ("cut inside a row", good[:4096], "cut short"),
            ("a message inside a row", good[:4096] + "f32 real n=64\n" + good[4096:], "not a row"),
            ("a message between two rows", "".join(lines[:40]) + "f32 real n=64\n" + "".join(lines[40:]), "not a row"),
            ("a case twice", "".join(lines[:40] + lines[39:]), "a second time"),
            ("a column less", good.replace(",hash_un", "", 1), "no column hash_un"),
            ("no cases", head + "all checks passed\n", "no cases"),
            ("no header", "all checks passed\n", "no CSV")):
        (tmp / "bad.csv").write_text(text)
        ok &= check(want in error_of(compare_hashes, tmp / "bad.csv", tmp / "bad.csv"), f"accuracy: {what}")
    (tmp / "cut.py").write_text(FAKE_ACCURACY.replace('put("all checks passed")', ""))
    ok &= check("cut short" in run_accuracy([sys.executable, str(tmp / "cut.py"), "1"], c),
                "accuracy: a program that ends early without an error")
    return ok


def tree(d: Path) -> dict:
    return {str(p.relative_to(d)): p.read_bytes() for p in d.rglob("*") if p.is_file()}


def example_repo(d: Path, files: dict) -> Path:
    """A git repository with one commit of files (name -> text)."""
    d.mkdir()
    git = ["git", "-c", "user.name=t", "-c", "user.email=t@example.org", "-c", "commit.gpgsign=false"]
    for name, text in files.items():
        (d / name).parent.mkdir(parents=True, exist_ok=True)
        (d / name).write_text(text)
    subprocess.run([*git, "init", "-q"], cwd=d, check=True)
    subprocess.run([*git, "add", "-A"], cwd=d, check=True)
    subprocess.run([*git, "commit", "-q", "-m", "example"], cwd=d, check=True)
    return d


def selftest_directories(tmp: Path) -> bool:
    """build deletes only what it made itself."""
    example_repo(tmp / "repo", {"README": "example\n"})
    precious = tmp / "precious"
    for f in ("a.txt", "sub/b.txt"):
        (precious / f).parent.mkdir(parents=True, exist_ok=True)
        (precious / f).write_text("mine\n")
    (tmp / "gate" / "mine").mkdir(parents=True)
    (tmp / "gate" / "mine" / "a.txt").write_text("mine\n")
    before = tree(tmp)

    def build(revs, out="gate", src="precious", work="precious"):
        args = argparse.Namespace(out=str(tmp / out), repo=str(tmp / "repo"), src=str(tmp / src),
                                  work=str(tmp / work), targets=next(iter(TARGETS)), rev=revs, accuracy=False)
        return error_of(cmd_build, args)
    ok = True
    for what, want, kw in (
            ("a revision that does not exist", "not a commit", dict(revs=["a=nonsense"])),
            ("the name of a revision with ..", "not NAME=REV", dict(revs=["../precious=HEAD"])),
            ("an empty name", "not NAME=REV", dict(revs=["=HEAD"])),
            ("no name", "not NAME=REV", dict(revs=["HEAD"])),
            ("one name twice", "a second revision", dict(revs=["a=HEAD", "a=."])),
            ("a name whose directory is not a result", "no result of this script", dict(revs=["mine=HEAD"])),
            ("results inside the sources", "is inside", dict(revs=["a=HEAD"], out="precious/source/gate"))):
        ok &= check(want in build(**kw) and tree(tmp) == before, f"directories: {what}")
    (precious / "source").mkdir()
    (precious / "source" / "c.txt").write_text("mine\n")
    before = tree(tmp)
    ok &= check("exists" in build(["a=HEAD"]) and tree(tmp) == before, "directories: the source directory exists")
    shutil.rmtree(precious / "source")
    before = tree(tmp)
    global available, build_target
    real = available, build_target
    available, build_target = lambda t: "", lambda *_: ""
    try:
        failed = build(["a=HEAD", "b=."])
    finally:
        available, build_target = real
    after = {k: v for k, v in tree(tmp).items() if k not in ("gate/a/commit", "gate/b/commit")}
    ok &= check(not failed and after == before and not (precious / "source").exists()
                and not (precious / "build").exists() and (tmp / "gate/b/commit").read_text().startswith("worktree-"),
                "directories: a build in a directory with other files")
    return ok


def cmd_selftest(args) -> int:
    ok = True
    for part in (selftest_accuracy, selftest_directories):
        with tempfile.TemporaryDirectory() as tmp:
            ok &= part(Path(tmp))
    return 0 if ok else 1


def main() -> None:
    # the report has arrows and marks that Windows' console code page lacks
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(encoding="utf-8")
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("targets")
    b = sub.add_parser("build")
    b.add_argument("out")
    b.add_argument("--rev", action="append", required=True, metavar="NAME=REV")
    b.add_argument("--targets", default="all")
    b.add_argument("--accuracy", action="store_true")
    b.add_argument("--repo", default=str(HERE.parent))
    temp = Path(os.environ.get("RUNNER_TEMP", "/tmp"))
    b.add_argument("--src", default=str(temp / "pffft-gate-src"), help="the revisions are checked out into SRC/source")
    b.add_argument("--work", default=str(temp / "pffft-gate-build"), help="they are built in WORK/build")
    r = sub.add_parser("report")
    r.add_argument("out")
    r.add_argument("--pairs", default="ref:head,base:head")
    r.add_argument("--targets", default="all")
    r.add_argument("--strict", action="store_true", help="fail on level 1 and 2 differences too")
    r.add_argument("--renames", default=str(HERE.parent / ".github" / "codegen-renames"),
                   help="the functions renamed since an older revision (A of each pair), OLD=NEW per line")
    h = sub.add_parser("hashes")
    h.add_argument("a")
    h.add_argument("b")
    sub.add_parser("selftest")
    args = ap.parse_args()
    try:
        sys.exit(dict(targets=cmd_targets, build=cmd_build, report=cmd_report, hashes=cmd_hashes,
                      selftest=cmd_selftest)[args.cmd](args))
    except (Error, codegen.Error, OSError, subprocess.CalledProcessError) as e:
        print(f"codegen_gate.py: {e}", file=sys.stderr)
        sys.exit(2)


if __name__ == "__main__":
    main()
