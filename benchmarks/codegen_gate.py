#!/usr/bin/env python3
"""The codegen gate: build revisions of pffft for a list of targets and
compare their code function by function (codegen.py), their floating-point
contraction, and the bits of their results. codegen_commits.py does so for each
commit of a branch, with the changes that its message names; the CI runs that.

    python3 benchmarks/codegen_gate.py targets
    python3 benchmarks/codegen_gate.py build OUT --rev NAME=REV [--rev ...] --targets T,T,...
                                             [--accuracy] [--src DIR] [--work DIR]
    python3 benchmarks/codegen_gate.py report OUT --pairs base:head[,...] [--targets T,...]
                                              [--renames FILE]
    python3 benchmarks/codegen_gate.py hashes A.csv B.csv
    python3 benchmarks/codegen_gate.py selftest [--cc CC]

build checks out each revision (a commit, or . for the working tree with its
changes) into the same directory (--src/source) and builds it for each target
in the same build directory (--work/build), so that no path differs between two
revisions. It creates both directories, fails if one exists, and deletes them
at the end; it deletes nothing else outside OUT. In OUT, it deletes only a
directory NAME that it made (a file .codegen-gate says so) and that has only
directories of targets. It deletes those with all that is in them. It keeps in
OUT/NAME/TARGET the static libraries, the compilation database, the logs, the
build time and result.json, which says what was asked for and how it ended. A
target that is built again starts from nothing, and another commit under the
same NAME deletes the results of the one before. Revisions that are the same
commit are built once. With --accuracy it also builds test_accuracy and runs
it, natively or under qemu-user, for the targets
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
  policy   whether the compiler, with the flags of each source of the
           libraries, fuses a multiply and an add within one expression and
           across statements, in float and in double (probed by build, in
           OUT/NAME/TARGET/contraction, a line per source): a change fails,
           and so does a source that could not be probed; a source that one
           side lacks is for review (but a file for eight lanes that B lacks
           is compared with the file that has its functions now);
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
test_accuracy or a comparison failed, or nothing was compared; other code
and the other findings for review are reported, and fail only with --strict.
Every pair must be there, for every target that --targets names (all: that a
build was asked for): a revision or a target that was not built, a build that
did not end, and results of test_accuracy on one side only fail. Only a target
that build skipped on both sides passes, and only with --targets all.

build exits 1 if a target that --targets names cannot be built here (its
compiler missing), a build failed, or test_accuracy failed (the libraries
are kept and report compares them); with --targets all, a target whose
compiler is missing is skipped. With --accuracy, a target that --targets
names and whose qemu-user is missing counts as failed too.

hashes compares two CSVs of test_accuracy: the same cases (engine,
precision, transform, length), each with the same SIMD variant, the same
checks and the same three hashes of its results. A CSV must be complete: a
broken row, a missing column, or a file without test_accuracy's last line
("all checks passed" or "FAILED") fails.

selftest checks the gate itself on small examples, compiled with --cc.

The targets (targets lists them): level 1 on Clang (identical code),
level 2 on GCC (the same loops and stack accesses); each with the cmake
options of its toolchain.
"""
from __future__ import annotations

import argparse
import contextlib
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
import symbols  # noqa: E402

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


# test_accuracy on x86-64: the variant for x86-64-v3, in both precisions. The
# default is the best one for the CPU, and GitHub's runners have different CPUs
V3 = ["--variant=2"]

# name: dict(level; cc: the C compiler, for the self-test and to tell whether
# the target can be built here; cmake: its options; arch: where its code runs
# natively (uname -m); qemu: qemu-user's command for it elsewhere, None: the
# target's test_accuracy is not run (Clang's cross targets, which would need
# a linker for them; bare metal); accuracy_args: options of test_accuracy;
# objdump_args: options of llvm-objdump)
TARGETS = {
    # level 1: Clang. x86-64's default build dispatches: its library holds
    # the baseline (SSE/SSE2) and the x86-64-v3 and v4 variants; the v3 and
    # v4 builds have one target each, as a build for the CPU has
    "clang-x86_64": dict(level=1, cc="clang", cmake=clang_cross("x86_64-linux-gnu", "x86_64"), arch="x86_64",
                         qemu="qemu-x86_64 -L /usr/x86_64-linux-gnu", accuracy_args=V3),
    "clang-x86_64-v3": dict(level=1, cc="clang", cmake=clang_cross("x86_64-linux-gnu", "x86_64") + arch("x86-64-v3")),
    "clang-x86_64-v4": dict(level=1, cc="clang", cmake=clang_cross("x86_64-linux-gnu", "x86_64") + arch("x86-64-v4")),
    "clang-arm64": dict(level=1, cc="clang", cmake=clang_cross("aarch64-linux-gnu", "aarch64")),
    "clang-wasm": dict(level=1, cc="emcc", cmake=[], emcmake=True),
    "clang-cl-x64": dict(level=1, cc="clang-cl", cmake=["-DCMAKE_C_COMPILER=clang-cl", "-DCMAKE_CXX_COMPILER=clang-cl"],
                         windows=True),
    # level 2: GCC
    "gcc-x86_64": dict(level=2, cc="x86_64-linux-gnu-gcc-14", cmake=gcc_cross("x86_64-linux-gnu", "x86_64"),
                       arch="x86_64", qemu="qemu-x86_64 -L /usr/x86_64-linux-gnu", accuracy_args=V3),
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
    if sys.platform == "darwin" and "-DCMAKE_SYSTEM_NAME=Linux" in t["cmake"]:
        return "needs Linux"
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


def accuracy_command(t: dict, program: Path) -> list:
    """The command that runs test_accuracy for a target that has a runner."""
    return [*runner(t), str(program), *t.get("accuracy_args", ())]


LIBRARIES = ("pffft", "pfdsp", "pffastconv")  # what each target builds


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


def checkout(sha: str, src: Path, repo: Path, own: set, paths=()) -> str:
    """Put a commit ('': the working tree) into the new directory src; its
    id, or worktree- and a hash of the files. The untracked files in the
    directories own, those of this script, are not part of the tree: a build
    into the repository would else change what the next one builds. paths: only
    these files and directories of the commit."""
    src.mkdir()
    if not sha:
        import hashlib

        def listed(*which) -> set:
            return set(subprocess.run(["git", "ls-files", *which, "-z"], cwd=repo, stdout=subprocess.PIPE,
                                      check=True).stdout.decode().split("\0"))
        files = listed("-c") | {f for f in listed("-o", "--exclude-standard") if not own & set((repo / f).parents)}
        digest = hashlib.sha1()
        for f in sorted(files):
            if f and (repo / f).is_file():
                (src / f).parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(repo / f, src / f)
                digest.update(f.encode() + b"\0" + hashlib.sha1((src / f).read_bytes()).digest())
        return "worktree-" + digest.hexdigest()[:12]
    p = subprocess.run(["git", "archive", "--format=tar", sha, "--", *paths], cwd=repo, stdout=subprocess.PIPE,
                       check=True)
    with tarfile.open(fileobj=io.BytesIO(p.stdout)) as tf:
        tf.extractall(src)
    return sha


def build_target(name: str, t: dict, src: Path, work: Path, out: Path, accuracy: bool) -> str:
    """Build target name of the tree in src, its results into out; '' or the
    reason it failed."""
    bdir = work / name
    if bdir.exists():  # the revision before
        shutil.rmtree(bdir)
    tests = accuracy and runner(t) is not None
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
        found = policy(bdir, work / "probe", t.get("objdump_args", ()))
    except (Error, codegen.Error, OSError) as e:
        found = {"all": f"not probed ({e})"}
    (out / "contraction").write_text("".join(f"{k}: {v}\n" for k, v in found.items()))
    if tests:
        exe = next((p for p in (bdir / "tests").glob("test_accuracy*") if p.suffix in ("", ".exe", ".js")), None)
        if exe is None:
            return "no test_accuracy"
        why = run_accuracy(accuracy_command(t, exe), out)
        # if it failed, the libraries are there: report still compares their code
        write_result(out, accuracy=why or "run")
    return ""


def without_accuracy(accuracy: str, explicit: bool) -> bool:
    """Whether a target may lack results of test_accuracy for the reason that
    its result.json gives (no_accuracy). A missing qemu-user is no good
    reason for a target that --targets names."""
    return accuracy in NO_ACCURACY or accuracy.startswith("no qemu-") and not explicit


NO_ACCURACY = ("not asked for", "not run for this target")


def write_result(out: Path, **facts) -> None:
    """Add to OUT/NAME/TARGET/result.json: state (started, built, skipped,
    failed), why (not built), accuracy (run, or why there are no results)."""
    (out / "result.json").write_text(json.dumps({**(read_result(out) or {}), **facts}) + "\n")


def read_result(out: Path) -> dict | None:
    f = out / "result.json"
    return json.loads(f.read_text()) if f.exists() else None


def no_accuracy(t: dict, asked: bool) -> str:
    """Why test_accuracy is not run for a target ('': it is)."""
    if not asked:
        return NO_ACCURACY[0]
    if runner(t) is not None:
        return ""
    return f"no {t['qemu'].split()[0]}" if t.get("qemu") else NO_ACCURACY[1]


def run_accuracy(cmd: list, out: Path) -> str:
    """Run test_accuracy: its results into OUT/accuracy.csv, its messages into
    OUT/accuracy.log. '' or the reason it failed. The two streams are kept
    apart: the results are written in blocks, and a message between two
    blocks would break a row. A precision that is left out, because this CPU
    cannot run the variant that was asked for, is a failure."""
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    (out / "accuracy.csv").write_text(p.stdout)
    (out / "accuracy.log").write_text(p.stderr)
    left_out = [l for l in p.stdout.splitlines() if l.endswith(": not tested")]
    if left_out:
        return "test_accuracy: " + "; ".join(left_out)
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
        if name.lower() in map(str.lower, out):  # one directory on macOS and Windows
            raise Error(f"--rev {r}: a second revision {name}")
        out[name] = rev
    return out


# the file that build puts into each OUT/NAME that it makes, and its text: it
# deletes no other directory there
MARKER = ".codegen-gate"
MARKER_TEXT = "The results of a revision. codegen_gate.py build made this directory and may delete it.\n"


def not_a_result(d: Path) -> str:
    """Why a directory OUT/NAME may not be deleted: it was not made by build,
    or it has files that build did not put there ('': it may)."""
    mark = d / MARKER
    if d.is_symlink() or not mark.is_file() or mark.read_text(encoding="utf-8", errors="replace") != MARKER_TEXT:
        return f"no result of this script (no {MARKER} of its own)"
    other = sorted(p.name for p in d.iterdir() if p.name not in (MARKER, "commit", *TARGETS))
    return f"other files among the results: {', '.join(other)}" if other else ""


@contextlib.contextmanager
def own_directories(*dirs):
    """The directories dirs, made here and deleted at the end. It fails if one
    exists: another build may use it."""
    for d in dirs:
        if d.exists():
            raise Error(f"{d} exists: of another build that runs, or of one that was killed (then delete it)")
    made = []
    try:
        for d in dirs:
            d.mkdir(parents=True)  # fails if another build made it since
            made.append(d)
        yield
    finally:
        for d in made:
            shutil.rmtree(d, ignore_errors=True)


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
    for what, d in (("the repository", repo), ("the directory of the sources", src), ("the build directory", work)):
        if out == d or out in d.parents:
            raise Error(f"{what} {d} is inside {out}: the results need a directory of their own")
    for rname in revs:
        why = not_a_result(out / rname) if os.path.lexists(out / rname) else ""
        if why:
            raise Error(f"{out / rname} exists: {why}")
    with own_directories(src, work):
        return build_revisions(revs, shas, names, src, work, out, repo, args)


def build_revisions(revs: dict, shas: dict, names: list, src: Path, work: Path, out: Path, repo: Path, args) -> int:
    explicit = args.targets not in ("", "all")  # a target asked for by name must be built
    failed = 0
    built = {}  # commit -> the name its trees were built under
    for rname, rev in revs.items():
        sha, dst = shas[rname], out / rname
        if sha in built:
            got = sha
        else:
            shutil.rmtree(src)  # the revision before
            got = checkout(sha, src, repo, {src, work, out})
        # what an earlier build left under this name: of another commit all
        # of it, of this one the targets that are built now
        if (dst / "commit").exists() and (dst / "commit").read_text().strip() != got:
            shutil.rmtree(dst)
        for name in names:
            if (dst / name).exists():
                shutil.rmtree(dst / name)
        if not dst.exists():
            dst.mkdir(parents=True)
            (dst / MARKER).write_text(MARKER_TEXT, encoding="utf-8")
        (dst / "commit").write_text(got + "\n")
        if sha in built:
            print(f"{rname}: {rev} is {built[sha]}'s commit: its trees are shared")
            for name in names:
                shutil.copytree(out / built[sha] / name, dst / name)
            continue
        for name in names:
            (dst / name).mkdir()
            write_result(dst / name, state="started", accuracy=no_accuracy(TARGETS[name], args.accuracy) or "started")
        if sha:
            built[sha] = rname
        for name in names:
            t = TARGETS[name]
            why = available(t)
            if why:
                print(f"{rname} {name}: {'not built' if explicit else 'skipped'} ({why})")
                write_result(dst / name, state="skipped", why=why)
                failed |= explicit
                continue
            res = build_target(name, t, src, work, dst / name, args.accuracy)
            write_result(dst / name, state="failed" if res else "built", why=res)
            acc = read_result(dst / name)["accuracy"]
            lost = not res and acc != "run" and not without_accuracy(acc, explicit)
            print(f"{rname} {name}: {res or 'built'}" + (f"; test_accuracy: {acc}" if lost else ""), flush=True)
            failed |= bool(res) or lost
    return int(bool(failed))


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
double pf_probe_double_expression(double a, double b, double c) { return a * b + c; }
double pf_probe_double_statements(double a, double b, double c) { double t = a * b; return t + c; }
#ifdef __cplusplus
}
#endif
"""
FUSED = re.compile(r"\b(v?fn?m(add|sub|la|ls|acc|sac)[\w.]*|xsn?m(add|sub)\w*|xvn?m(add|sub)\w*|v?fma[\w.]*|"
                   r"f32x4\.relaxed_madd|vfnma\w*|vfms\w*)\b", re.I)


def policy(tree: Path, obj_dir: Path, objdump_args=()) -> dict:
    """{source: whether the compiler fuses a multiply and an add within an
    expression (e:) and across statements (s:), fused or separate}, for every
    source of the libraries in tree's compilation database, each compiled as
    its source is (C or C++, with its flags). objdump_args: the target's."""
    db = tree / "compile_commands.json"
    if not db.exists():
        raise Error("no compilation database")
    # the libraries' own objects (CMakeFiles/PFFFT_objects.dir, which
    # CMakeLists.txt stages for PFFFT, or CMakeFiles/PFFFT.dir), not the
    # tests' builds of the same sources
    chosen = [x for x in json.loads(db.read_text())
              if re.search(r"[/\\]src[/\\]((variants|dispatch|selftest|dsp)[/\\])?[^/\\]+\.(c|cpp)$", x["file"])
              and re.search(r"(?<!tests/)CMakeFiles[/\\](PFFFT|PFDSP|PFFASTCONV)(_\w+)?\.dir[/\\]",
                            x.get("output", "") or x.get("command", "") + " ".join(x.get("arguments", [])))]
    if not chosen:
        raise Error("no source of the libraries in the compilation database")
    groups = {}  # flags, language -> [source stems]
    for e in sorted(chosen, key=lambda x: x["file"]):
        cmd = e.get("arguments") or shlex.split(e["command"], posix=os.name != "nt")
        # Windows' split keeps the quotes ("C:\Program Files\...\clang-cl.exe")
        cmd = [a[1:-1] if len(a) > 1 and a[0] == a[-1] == '"' else a for a in cmd]
        flags = tuple(a for a in cmd if e["file"] not in a and not a.startswith(("/Fo", "-Fo", "/Fd", "-Fd"))
                      and not a.endswith((".o", ".obj", ".d")))
        groups.setdefault((flags, Path(e["file"]).suffix), (e, cmd, []))[2].append(Path(e["file"]).stem)
    out = {}
    for k, (e, cmd, stems) in enumerate(groups.values()):
        res = probe_one(e, cmd, obj_dir / str(k), objdump_args)
        out.update({stem: res for stem in stems})
    return out


def read_policy(out: Path) -> dict:
    """What policy() found, from OUT/NAME/TARGET/contraction."""
    f = out / "contraction"
    return dict(l.split(": ", 1) for l in f.read_text().splitlines()) if f.exists() else {}


def policy_text(p: dict) -> str:
    """The sources by what was found, those with the most common result
    counted: "pffft_common: e:separate s:separate; 11 others: e:fused s:separate"."""
    by = {}
    for stem, res in sorted(p.items()):
        by.setdefault(res, []).append(stem)
    groups = sorted(by.items(), key=lambda g: len(g[1]))
    few = [f"{', '.join(stems)}: {res}" for res, stems in groups[:-1]]
    res, stems = groups[-1]
    return "; ".join(few + [f"{len(stems)} {'others' if few else 'sources'}: {res}"])


def paired_policy(a: dict, b: dict) -> tuple:
    """(A, B, {source: (A's result, B's)} of the sources that both have). The
    sources go by their present names (symbols.current_object()). A source for
    eight lanes that B lacks is compared with the source that has its functions
    now (symbols.whole_object())."""
    a, b = ({symbols.current_object(k): v for k, v in p.items()} for p in (a, b))
    now = {k: k if k in b else symbols.whole_object(k)[0] for k in a}
    return a, b, {k: (a[k], b[now[k]]) for k in sorted(a) if now[k] in b}


def compare_policy(a: dict, b: dict) -> tuple:
    """(the report's cell, whether it fails, whether it is for review)."""
    a, b, both = paired_policy(a, b)
    failed = [f"{k}: {x}" + (f" → {y}" if x != y else "") for k, (x, y) in both.items()
              if x != y or "not probed" in x + y]
    failed += [f"{k}: {v}" for k, v in sorted({**a, **b}.items()) if k not in both and "not probed" in v]
    if failed or not both:
        return "❌ " + ("; ".join(failed) or "no source on both sides"), True, False
    one = [f"{k} only in {'B' if k in b else 'A'}" for k in sorted((set(a) - set(both)) | (set(b) - set(a)))]
    return policy_text(b) + (f"; ⚠️ {', '.join(one)}" if one else ""), False, bool(one)


def probe_one(e: dict, cmd: list, obj_dir: Path, objdump_args=()) -> str:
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
    code = codegen.normalised(codegen.read_code(probe_o, codegen.objdump_tool(), None, objdump_args), True)
    res = []
    for double in ("", "double_"):
        for kind in ("expression", "statements"):
            fn = next((v for k, v in code.items() if k.lstrip("_").startswith(f"pf_probe_{double}{kind}")), None)
            if fn is None:
                return f"not probed (no pf_probe_{double}{kind})"
            res.append(f"{kind[0]}:{'fused' if any(FUSED.search(l) for l in fn) else 'separate'}")
    return " ".join(res[:2]) if res[:2] == res[2:] else f"float {' '.join(res[:2])}, double {' '.join(res[2:])}"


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


def library_facts(lib: Path, tmp: Path, public: set, rename=()) -> dict | None:
    """exports (the public names that the library defines as global
    symbols; a static library's are hidden, the build's visibility preset),
    text bytes and the order of the functions per object of a static
    library of ELF objects; None for another format."""
    exports, text, order = set(), 0, {}
    objects = codegen.parts(codegen.objects(lib, tmp))
    for stem, obj, eight in ((s, *part) for s, files in objects.items() for part in files):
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
        names = {sym: key for key, sym in codegen.keys([f[2] for f in funcs], rename, eight).items()}
        order.setdefault(stem, []).extend(names[f[2]] for f in sorted(funcs))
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
    for p in pairs:
        if len(p) != 2 or not all(LABEL.fullmatch(r) for r in p):
            raise Error(f"--pairs {args.pairs}: not A:B,...")
    explicit = args.targets not in ("", "all")
    names = targets_arg(args.targets)
    if not explicit:  # those that a build was asked for
        names = [n for n in names if any(read_result(out / r / n) for p in pairs for r in p)]
    rename = symbols.read_renames(args.renames)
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
        if key in seen and all(read_result(out / r / n) for r in (a, b) for n in names):
            lines.insert(2 + len(commit), f"- {a}→{b} is {seen[key]}: the same commits")
        else:
            seen.setdefault(key, f"{a}→{b}")
            todo.append((a, b))
    pairs = todo
    for name in names:
        t = TARGETS[name]
        for a, b in pairs:
            da, db = out / a / name, out / b / name
            ra, rb = read_result(da), read_result(db)
            if ra and rb and ra["state"] == rb["state"] == "skipped" and not explicit:
                lines.append(f"| {name} | {t['level']} | {a}→{b} | skipped: {ra['why']} | | |")
                continue
            why = []
            for r, res in ((a, ra), (b, rb)):
                if res is None:
                    why.append(f"{r}: no result, build it first")
                elif res["state"] == "started":
                    why.append(f"{r}: its build did not end")
                elif res["state"] != "built":
                    why.append(f"{r}: {res['why']}")
            if why:
                lines.append(f"| {name} | {t['level']} | {a}→{b} | ❌ not built: {'; '.join(why)} | | |")
                hard = 1
                continue
            # code: every library both sides have
            code_cells, level2 = [], 0
            libs = sorted({p.name for p in da.glob("*.a")} | {p.name for p in da.glob("*.lib")}
                          | {p.name for p in db.glob("*.a")} | {p.name for p in db.glob("*.lib")})
            # one that is on neither side
            gone = [n for n in LIBRARIES if n not in {re.sub("^lib", "", Path(lib).stem) for lib in libs}]
            if gone:
                code_cells.append(f"❌ no library {', '.join(gone)}")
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
                level2 += lvl2
                if rc or lvl2:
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
            pol, h, r = compare_policy(read_policy(da), read_policy(db))
            hard, review = hard or h, review or r
            # bits
            ba, bb = da / "accuracy.csv", db / "accuracy.csv"
            if ra["accuracy"] == rb["accuracy"] and without_accuracy(ra["accuracy"], explicit):
                bits = f"not run ({ra['accuracy']})"
                if level2:
                    bits += f": **nothing tells whether the {level2} at level 2 compute the same**"
            elif not ra["accuracy"] == rb["accuracy"] == "run":
                bits = "❌ " + "; ".join(f"{r}: {res['accuracy']}" for r, res in ((a, ra), (b, rb)))
                hard = 1
            else:
                try:
                    d = compare_hashes(ba, bb)
                    cases = read_cases(ba)
                    simd = ", ".join(sorted({c["simd"] for c in cases.values()}))
                    bits = f"✅ the same ({len(cases)} cases of {simd})" if not d else f"❌ {len(d)} cases differ"
                except (Error, OSError) as e:
                    d, bits = [], f"❌ {e}"
                    hard = 1
                if d:
                    hard = 1
                    details.append(f"### {name} {a}→{b} bits\n\n```\n" + "\n".join(d[:50]) + "\n```\n")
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
              "At level 2, another operation or another number inside an instruction passes. Only the bits tell it, "
              "and they are those of the SIMD variants named there: read the code of the others (AVX-512). "
              "Contraction: whether the compiler fuses a multiply and an add within one expression (e) and "
              "across statements (s) with the flags of each source, in float and double. Other code, other data only "
              "near the data a function loads (another order of functions, a constant changed elsewhere in its "
              "section) and a local function or data object on one side are for review; other data (constants, "
              "tables, alignment), a global function or data object on one side, a change of contraction or of "
              "result bits fails. Other data can be a false alarm where two functions share a constant and the "
              "instruction does not tell how much of it is loaded (codegen.py lists the cases).", ""]
    lines += facts + ["", "Exports: the functions of the public headers that the library defines; "
                      "one removed fails, one added is for review. "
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

# S: without a symbol table. Apple's ar cannot make one for ELF objects, and
# leaves such objects out of the archive
AR = (os.environ.get("AR", "ar"), "rcS")
# Apple's compiler makes ELF objects if it is given a target. That is enough, as
# the self-test links nothing
SELFTEST_CC = os.environ.get("CC", "cc --target=aarch64-linux-gnu" if sys.platform == "darwin" else "cc")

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
    (tmp / "less.py").write_text(FAKE_ACCURACY.replace('put("engine', 'put("f64: no variant 2: not tested")\nput("engine'))
    ok &= check("f64: no variant 2" in run_accuracy([sys.executable, str(tmp / "less.py"), "1"], c),
                "accuracy: a precision that the CPU cannot run")
    # the same SIMD variant on each x86-64 CPU: the two sides may come from different ones
    x86 = [n for n, t in TARGETS.items() if "qemu-x86_64" in (t.get("qemu") or "")]
    with stubs(runner=lambda t: ["emulator"]):
        commands = [accuracy_command(TARGETS[n], Path("program")) for n in x86]
    ok &= check(x86 and all(c == ["emulator", "program", "--variant=2"] for c in commands),
                f"test_accuracy: one SIMD variant for {', '.join(x86)}")
    return ok


def selftest_facts(tmp: Path, cc: str) -> bool:
    """The objects of two files for four and eight lanes are one, with the
    lanes in the names of their functions."""
    ar = [*AR, str(tmp / "libpffft.a")]
    for stem in ("pffft", "pffft_eight"):
        (tmp / f"{stem}.c").write_text(f"__attribute__((noinline, used)) static int passf8_ps(int x) {{ return x * 3; }}\n"
                                       f"int {stem}_f(int x) {{ return passf8_ps(x) + 1; }}\n")
        subprocess.run([*shlex.split(cc), "-O2", "-c", f"{stem}.c", "-o", f"{stem}.c.o"], cwd=tmp, check=True)
        subprocess.run([*ar, str(tmp / f"{stem}.c.o")], check=True)
    facts = library_facts(tmp / "libpffft.a", tmp / "x", set(), (("^passf8_ps$", "passf8<0>"),))
    order = facts["order"]
    return check(order == {"pffft_f32": ["passf8<0>", "pffft_f", "passf8<0>/8", "pffft_eight_f/8"]},
                 f"facts: two objects are one ({order})")


def tree(d: Path) -> dict:
    return {str(p.relative_to(d)): p.read_bytes() for p in d.rglob("*") if p.is_file()}


@contextlib.contextmanager
def stubs(**names):
    """Functions of this script replaced for a test."""
    real = {k: globals()[k] for k in names}
    globals().update(names)
    try:
        yield
    finally:
        globals().update(real)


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
    # a file commit does not make a directory a result, and a result with a
    # file of somebody else is not deleted
    (tmp / "gate" / "thesis").mkdir()
    (tmp / "gate" / "thesis" / "commit").write_text("mine\n")
    (tmp / "gate" / "notes").mkdir()
    (tmp / "gate" / "notes" / MARKER).write_text(MARKER_TEXT)
    (tmp / "gate" / "notes" / "a.txt").write_text("mine\n")
    before = tree(tmp)
    one, two = list(TARGETS)[:2]

    def build(revs, out="gate", src="precious", work="precious", target=one):
        args = argparse.Namespace(out=str(tmp / out), repo=str(tmp / "repo"), src=str(tmp / src),
                                  work=str(tmp / work), targets=target, rev=revs, accuracy=False)
        with contextlib.redirect_stdout(io.StringIO()):
            return error_of(cmd_build, args)
    ok = True
    for what, want, kw in (
            ("a revision that does not exist", "not a commit", dict(revs=["a=nonsense"])),
            ("the name of a revision with ..", "not NAME=REV", dict(revs=["../precious=HEAD"])),
            ("an empty name", "not NAME=REV", dict(revs=["=HEAD"])),
            ("no name", "not NAME=REV", dict(revs=["HEAD"])),
            ("one name twice", "a second revision", dict(revs=["a=HEAD", "a=."])),
            ("two names that differ in case alone", "a second revision", dict(revs=["a=HEAD", "A=."])),
            ("a name whose directory is not a result", "no result of this script", dict(revs=["mine=HEAD"])),
            ("the same with a file commit", "no result of this script", dict(revs=["a=HEAD", "thesis=HEAD"])),
            ("a result with other files", "a.txt", dict(revs=["notes=HEAD"])),
            ("the sources among the results", "is inside", dict(revs=["source=HEAD"], src="gate")),
            ("the build among the results", "is inside", dict(revs=["build=HEAD"], work="gate")),
            ("the repository among the results", "is inside", dict(revs=["repo=HEAD"], out=".")),
            ("the repository as the results", "is inside", dict(revs=["a=HEAD"], out="repo")),
            ("results inside the sources", "is inside", dict(revs=["a=HEAD"], out="precious/source/gate"))):
        ok &= check(want in build(**kw) and tree(tmp) == before, f"directories: {what}")
    (precious / "source").mkdir()
    (precious / "source" / "c.txt").write_text("mine\n")
    before = tree(tmp)
    ok &= check("exists" in build(["a=HEAD"]) and tree(tmp) == before, "directories: the source directory exists")
    shutil.rmtree(precious / "source")
    before = tree(tmp)
    with stubs(available=lambda t: "", build_target=lambda *_: ""):
        failed = build(["a=HEAD", "b=."])
    after = {k: v for k, v in tree(tmp).items() if Path(k).parts[:2] not in (("gate", "a"), ("gate", "b"))}
    ok &= check(not failed and after == before and not (precious / "source").exists()
                and not (precious / "build").exists() and (tmp / "gate/b/commit").read_text().startswith("worktree-"),
                "directories: a build in a directory with other files")
    # results inside the repository, as in README.md: untracked files, which
    # are no part of the tree that the next build takes
    gate = tmp / "repo" / "gate"
    with stubs(available=lambda t: "", build_target=lambda *_: ""):
        failed = build(["a=."], "repo/gate")
        state = (gate / "a/commit").read_text()
        failed = failed or build(["a=."], "repo/gate", target=two)
        ok &= check(not failed and (gate / "a/commit").read_text() == state and (gate / "a" / one).is_dir()
                    and (gate / "a" / two).is_dir(), "directories: a second target, results in the repository")
        (tmp / "repo" / "new.c").write_text("int new;\n")
        failed = build(["a=."], "repo/gate", target=two)
        ok &= check(not failed and (gate / "a/commit").read_text() != state and not (gate / "a" / one).exists(),
                    "directories: a new file in the repository")
    return ok


def selftest_policy(tmp: Path, cc: str) -> bool:
    """The contraction is probed with the flags of every source."""
    # flags that make each compiler fuse, or not, whatever the target's default is
    p = run([*shlex.split(cc), "-dM", "-E", "-x", "c", os.devnull])
    fma = ["-mfma"] if "__x86_64__" in p.stdout else []
    sources = ["pffft_f32.cpp", "pffft_f64.cpp", "variants/x86_64_v3_f32.cpp", "variants/x86_64_v4_f64.cpp",
               "pffft_common.c", "dsp/pf_mixer.cpp", "pffastconv.c"]

    def database(off: str, more=()) -> dict:
        """The policy with every source fused but one, and what else is in
        the compilation database."""
        lib = lambda s: "PFDSP" if s.startswith("dsp/") else "PFFASTCONV" if "conv" in s else "PFFFT_objects"  # noqa: E731
        entries = [(s, f"CMakeFiles/{lib(s)}.dir/src/{s}.o", "off" if s == off else "fast") for s in sources]
        (tmp / "compile_commands.json").write_text(json.dumps([
            dict(directory=str(tmp), file=f"/x/src/{s}", output=o,
                 arguments=[*shlex.split(cc), *fma, "-O2", f"-ffp-contract={c}", "-o", o, "-c", f"/x/src/{s}"])
            for s, o, c in entries + list(more)]))
        return policy(tmp, tmp / "probe")
    ok, all_on = True, database("")
    ok &= check(len(all_on) == len(sources) and set(all_on.values()) == {"e:fused s:fused"},
                f"policy: every source of the libraries is probed ({policy_text(all_on)})")
    for s in sources:
        found = database(s)
        stem = Path(s).stem
        cell, failed, _ = compare_policy(all_on, found)
        ok &= check(failed and f"{stem}: e:fused s:fused → e:separate s:separate" in cell and cell.count("→") == 1,
                    f"policy: other flags of {s}")
    same = database("", [("pffft_f32.cpp", "tests/CMakeFiles/test_x.dir/__/src/pffft_f32.cpp.o", "off")])
    ok &= check(same == all_on, "policy: a test's build of a source is not the library's")
    try:
        policy(tmp, tmp / "probe", ["--no-such-option"])
        ok &= check(False, "policy: the target's options of llvm-objdump are passed on")
    except codegen.Error as e:
        ok &= check("no-such-option" in str(e), f"policy: the target's options of llvm-objdump are passed on ({e})")
    lost = {**all_on, "pffft": "not probed (no compiler)"}
    ok &= check(compare_policy(lost, lost)[1] and compare_policy({}, {})[1], "policy: a source that was not probed")
    less = {k: v for k, v in all_on.items() if k != "pffft_f32"}
    ok &= check(compare_policy(all_on, less)[1:] == (False, True), "policy: a source on one side only")
    # a file for eight lanes that one file for four and eight replaced
    two = {**all_on, "pffft_eight": all_on["pffft_f32"]}
    ok &= check(compare_policy(two, all_on)[1:] == (False, False), "policy: one source for two")
    two["pffft_eight"] = "e:separate s:separate"
    cell, failed, _ = compare_policy(two, all_on)
    ok &= check(failed and "pffft_f32_eight: e:separate s:separate → e:fused s:fused" in cell,
                "policy: one source for two, with other flags than one of them")
    old = {**{k: v for k, v in all_on.items() if k not in ("pffft_f32", "pffft_f64")},
           "pffft": all_on["pffft_f32"], "pffft_double": all_on["pffft_f64"]}
    ok &= check(compare_policy(old, all_on)[1:] == (False, False), "policy: the older names of the sources")
    return ok


def selftest_report(tmp: Path, cc: str) -> bool:
    """report misses no pair, no target and no result that a build was asked
    for, and build leaves nothing of an earlier one."""
    example_repo(tmp / "repo", {"include/pffft/f.h": "PFFFT_EXPORT int f(int x);\n",
                                "f.c": "int f(int x) { return x * 3 + 1; }\n"})
    (tmp / "accuracy.py").write_text(FAKE_ACCURACY)
    here = {"one": "", "two": "", "three": "no compiler"}  # target -> why it cannot be built
    lose = set()  # what a build does wrong: fails, dies, has no libraries

    def fake_build(name, t, src, work, out, accuracy):
        if "dies" in lose:
            raise KeyboardInterrupt
        if "fails" in lose:
            return "build failed (build.log)"
        shutil.copytree(src / "include" / "pffft", out / "include")
        (out / "contraction").write_text("f: e:separate s:separate\n")
        obj = src / "f.o"
        subprocess.run([*shlex.split(cc), "-O2", "-c", str(src / "f.c"), "-o", str(obj)], check=True)
        if not (tmp / "libpffft.a").exists():
            subprocess.run([*AR, str(tmp / "libpffft.a"), str(obj)], check=True)
        if "library" not in lose:
            shutil.copy2(tmp / "libpffft.a", out)
        if accuracy and runner(t) is not None:
            write_result(out, accuracy=run_accuracy([sys.executable, str(tmp / "accuracy.py"), "1"], out) or "run")
        return ""

    def build(revs, targets="one,two", accuracy=False):
        args = argparse.Namespace(out=str(tmp / "gate"), repo=str(tmp / "repo"), src=str(tmp / "s"),
                                  work=str(tmp / "w"), targets=targets, rev=revs, accuracy=accuracy)
        with contextlib.redirect_stdout(io.StringIO()):
            return cmd_build(args)

    def report(pairs="a:b", targets="one,two"):
        """(the exit status, the report)"""
        args = argparse.Namespace(out=str(tmp / "gate"), pairs=pairs, targets=targets, strict=False,
                                  renames=str(tmp / "none"))
        with contextlib.redirect_stdout(io.StringIO()) as text:
            return cmd_report(args), text.getvalue()

    def case(what, status, want, built=None, **kw):
        rc, text = report(**kw)
        good = rc == status and want in text and (built is None or not built)
        if not good:
            print(text)
        return check(good, f"report: {what}")
    targets = {n: dict(level=1, cc="cc", cmake=[], arch="this") for n in here}
    targets["two"]["qemu"], targets["two"]["arch"] = "qemu-none -L /", "other"
    with stubs(TARGETS=targets, LIBRARIES=("pffft",),
               available=lambda t: next(why for n, why in here.items() if targets[n] is t),
               build_target=fake_build, runner=lambda t: [] if t["arch"] == "this" else None):
        rc = build(["a=HEAD", "b=."])
        ok = case("two targets of a pair", 0, "| two | 1 | a→b | ✅", rc)
        ok &= case("a revision that was not built", 1, "c: no result", pairs="a:b,a:c")
        ok &= case("a target that was not built", 1, "| three | 1 | a→b | ❌ not built: a: no result",
                   targets="one,three")
        ok &= case("no target of the pair at all", 1, "no library compared", pairs="c:d", targets="all")
        ok &= case("all that was asked for", 0, "| two |", targets="all")
        rc = build(["a=HEAD"], "one,three")
        ok &= check(rc == 1, "report: a build of a named target without its compiler fails")
        rc = build(["a=HEAD", "b=."], "all")
        ok &= case("a target skipped on both sides", 0, "| three | 1 | a→b | skipped", rc, targets="all")
        ok &= case("a skipped target that is asked for", 1, "| three | 1 | a→b | ❌", targets="three,one")
        shutil.rmtree(tmp / "gate" / "b" / "two")
        ok &= case("a target on one side only", 1, "| two | 1 | a→b | ❌ not built: b: no result", targets="all")
        # results of test_accuracy
        rc = build(["a=HEAD", "b=."], "one", accuracy=True)
        ok &= case("the same bits", 0, "the same (88 cases of SSE)", rc, targets="one")
        build(["b=."], "one")
        ok &= case("test_accuracy on one side only", 1, "❌ a: run; b: not asked for", targets="one")
        ok &= check(not (tmp / "gate/b/one/accuracy.csv").exists(), "report: no results of the build before")
        rc = build(["a=HEAD", "b=."], "one,two", accuracy=True)
        ok &= check(rc == 1, "report: a build of a named target without its qemu fails")
        ok &= case("test_accuracy that could not run", 1, "❌ a: no qemu-none")
        rc = build(["a=HEAD", "b=."], "all", accuracy=True)
        ok &= case("the same with --targets all", 0, "not run (no qemu-none)", rc, targets="all")
        (tmp / "gate/b/one/accuracy.csv").write_text("")
        ok &= case("an empty result of test_accuracy", 1, "no CSV of test_accuracy", targets="one")
        # builds that fail over one that did not
        for how, want in (("fails", "b: build failed"), ("library", "libpffft.a only in A")):
            build(["b=."], "one")
            lose.add(how)
            build(["b=."], "one")
            lose.clear()
            ok &= case(f"a build that {'fails' if how == 'fails' else 'has no library'}, after a good one", 1, want,
                       targets="one")
        lose.add("dies")
        try:
            build(["b=."], "one")
        except KeyboardInterrupt:
            pass
        lose.clear()
        ok &= case("a build that was stopped", 1, "b: its build did not end", targets="one")
        build(["b=."], "one,two")
        (tmp / "repo" / "f.c").write_text("int f(int x) { return x * 3 + 1; } /* */\n")
        build(["b=."], "one")
        ok &= case("the results of another state of the tree", 1, "| two | 1 | a→b | ❌ not built: b: no result")
        # another number in an instruction, which level 2 accepts
        targets["one"]["level"] = 2
        (tmp / "libpffft.a").unlink()
        (tmp / "repo" / "f.c").write_text("int f(int x) { return x * 3 + 2; }\n")
        build(["b=."], "one")
        write_result(tmp / "gate/a/one", accuracy="not asked for")
        ok &= case("a function accepted at level 2 without bits", 0, "nothing tells whether the 1 at level 2",
                   targets="one")
        for r in "ab":
            (tmp / "gate" / r / "one" / "libpffft.a").unlink()
        ok &= case("a library that both sides lack", 1, "no library pffft", targets="one")
    return ok


def cmd_selftest(args) -> int:
    with tempfile.TemporaryDirectory() as tmp:
        (Path(tmp) / "f.c").write_text("int f;\n")
        subprocess.run([*shlex.split(args.cc), "-c", "f.c", "-o", "f.o"], cwd=tmp, check=True)
        if codegen.object_format((Path(tmp) / "f.o").read_bytes()) != "ELF":
            raise Error(f"{args.cc} makes no ELF objects, but the self-test needs them. Apple's compiler makes "
                        "them with --cc 'cc --target=aarch64-linux-gnu'")
    ok = True
    for part in (selftest_accuracy, selftest_directories, lambda tmp: selftest_policy(tmp, args.cc),
                 lambda tmp: selftest_facts(tmp, args.cc), lambda tmp: selftest_report(tmp, args.cc)):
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
    r.add_argument("--pairs", default="base:head")
    r.add_argument("--targets", default="all")
    r.add_argument("--strict", action="store_true", help="fail on level 1 and 2 differences too")
    r.add_argument("--renames", default=str(HERE.parent / ".github" / "codegen-renames"),
                   help="the functions renamed since an older revision (A of each pair), OLD=NEW per line")
    h = sub.add_parser("hashes")
    h.add_argument("a")
    h.add_argument("b")
    t = sub.add_parser("selftest")
    t.add_argument("--cc", default=SELFTEST_CC, help="a compiler that makes ELF objects")
    args = ap.parse_args()
    try:
        sys.exit(dict(targets=cmd_targets, build=cmd_build, report=cmd_report, hashes=cmd_hashes,
                      selftest=cmd_selftest)[args.cmd](args))
    except (Error, codegen.Error, ValueError, OSError, subprocess.CalledProcessError) as e:
        print(f"codegen_gate.py: {e}", file=sys.stderr)
        sys.exit(2)


if __name__ == "__main__":
    main()
