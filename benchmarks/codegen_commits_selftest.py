"""The self-test of codegen_commits.py: the lines of a message, the verdict, the
choice of the commits, the store and the cache, with small git repositories. The
libraries are of small C files, which --cc compiles for three targets that exist
only here."""
from __future__ import annotations

import argparse
import contextlib
import io
import json
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import codegen_commits as cc
import codegen_gate as gate

check = gate.check


@contextlib.contextmanager
def stubs(module, **names):
    """Values of a module replaced for a test."""
    real = {k: getattr(module, k) for k in names}
    try:
        for k, v in names.items():
            setattr(module, k, v)
        cc.word_targets.cache_clear()
        cc.compilers.cache_clear()
        yield
    finally:
        for k, v in real.items():
            setattr(module, k, v)
        cc.word_targets.cache_clear()
        cc.compilers.cache_clear()


# ---- the lines of a message ----

REAL_JOBS = cc.JOBS
OBJECTS = {"pffft_f32", "pffft_f64", "pf_mixer"}


def selftest_parser() -> bool:
    ok = check(sorted(t for g in cc.WORDS.values() for t in g) == sorted(gate.TARGETS),
               "parser: each target is in one group")
    ok &= check(sorted(t for ts, _ in cc.JOBS.values() for t in ts) == sorted(gate.TARGETS),
                "parser: each target has one job")
    for what, line, words, places, names in (
            ("a group and a precision", "Codegen: x86 f32: radf3<1>, radb3<1>", ["x86"], ["f32"], ["radf3<1>", "radb3<1>"]),
            ("a target", "Codegen: gcc-armhf f64: radf5<0>", ["gcc-armhf"], ["f64"], ["radf5<0>"]),
            ("all", "Codegen: *: *", ["*"], [], ["*"]),
            ("a comma inside a name", "Codegen: wasm: split_top<3, 0>, f<g(1, 2), h>/8", ["wasm"], [],
             ["split_top<3, 0>", "f<g(1, 2), h>/8"]),
            ("a colon inside a name", "Codegen: wasm: Api<8>::transform", ["wasm"], [], ["Api<8>::transform"]),
            ("two groups and an object", "Codegen: x86, arm64 pf_mixer: +f, -g, [bits]", ["x86", "arm64"], ["pf_mixer"],
             ["+f", "-g", "[bits]"]),
            ("a wildcard for targets", "  Codegen: gcc-*: a", ["gcc-*"], [], ["a"]),
            ("an object that is new", "Codegen: x86: +[pf_mixer], [.init_array]", ["x86"], [],
             ["+[pf_mixer]", "[.init_array]"])):
        m = cc.parse_message(f"Subject\n\nText.\n{line}\n", OBJECTS)
        got = [(x.words, x.places, x.names) for x in m.lines]
        ok &= check(not m.errors and got == [(words, places, names)], f"parser: {what}")
    two = cc.parse_message("S\n\nCodegen: x86: a\nCodegen: x86: b\nCodegen-Rename: f<*, 0> -> g<*,0>\n", OBJECTS)
    ok &= check(len(two.lines) == 2 and two.renames == [("f<*, 0>", "g<*, 0>")] and not two.errors,
                "parser: several lines, and a rename")
    for what, line, want in (
            ("a target that does not exist", "Codegen: amr64: f", "amr64: no target"),
            ("a wildcard without a target", "Codegen: icc-*: f", "icc-*: no target"),
            ("an object that does not exist", "Codegen: x86 pf_mixre: f", "pf_mixre: no target"),
            ("no target", "Codegen: f32: f", "no target"),
            ("no names", "Codegen: x86: ", "an empty name"),
            ("no second colon", "Codegen: radf3<1>", "no second colon"),
            ("a comma at the end", "Codegen: x86: a,", "an empty name"),
            ("no comma between two names", "Codegen: x86: radf3<1> radb3<1>", "no comma"),
            ("half of a pair", "Codegen: x86: radf3<1, radb3", "without its other half"),
            ("the other half", "Codegen: x86: operator->", "without its other half"),
            ("an entry in brackets that does not exist", "Codegen: x86: [bit]", "[bit]: not one of"),
            ("a finding with a sign", "Codegen: x86: +[bits]", "+[bits]: not one of"),
            ("a lower-case keyword", "codegen: x86: f", "a line starts with"),
            ("a misspelled keyword", "Codgen: x86: f", "a line starts with"),
            ("another one", "Codegne: x86: f", "a line starts with"),
            ("a keyword with a space", "Code gen: x86: f", "a line starts with"),
            ("a keyword in a list", "- Codegen: x86: f", "a line starts with"),
            ("a keyword without its colon", "Codegen x86 f32: f", "a line starts with"),
            ("a misspelled rename", "Codegen-Renames: a -> b", "a line starts with"),
            ("another one", "Codegen-Rname: a -> b", "a line starts with"),
            ("a rename without an arrow", "Codegen-Rename: a b", "not Codegen-Rename"),
            ("a rename with lanes", "Codegen-Rename: a/8 -> b/8", "without /8"),
            ("a rename with another number of *", "Codegen-Rename: a<*> -> b", "another number of *"),
            ("two renames to one name", "Codegen-Rename: a -> b\nCodegen-Rename: c -> b", "a line already"),
            ("two renames of one name", "Codegen-Rename: a -> b\nCodegen-Rename: a -> c", "a line already")):
        m = cc.parse_message(f"Subject\n\n{line}\n", OBJECTS)
        ok &= check(len(m.errors) == 1 and want in m.errors[0], f"parser: {what} is an error ({m.errors})")
    prose = ("Codegen gate: pin the reference\n\nThe code: it moves.\ncodegen.py: faster.\nCodec: none.\nCoverage: all\n"
             "Codegen of the kernels stays.\nCo-Authored-By: C <a@example.org>\nRename: a -> b\n")
    m = cc.parse_message(prose, OBJECTS)
    ok &= check(m == cc.Message([], [], []), f"parser: other lines are no lines of the gate ({m.errors})")
    for pattern, name, want in (
            ("split_top<3,0>", "split_top<3, 0>", True), ("radf*", "radf3<1>", True), ("radf*", "+radf3<1>", False),
            ("*", "-f", True), ("*", "[bits]", False), ("*", "+[pf_mixer]", False), ("[bits]", "[bits]", True),
            ("radf3<?>", "radf3<1>", True), ("radf3", "radf3<1>", False), ("f[ab]", "fa", False),
            ("passf8<0>", "passf8<0>/8", False)):
        ok &= check(cc.matches(pattern, name) == want, f"parser: {pattern} {'means' if want else 'does not mean'} {name}")
    for name in ("split_top<3, 0>", '-Cobalt 100"', "-operator<", "a, b", "a) b"):
        line = cc.printable(name)
        ok &= check(cc.split_names(line) == [line] and cc.matches(line, name), f"parser: {name} can be written as {line}")
    return ok


# ---- the verdict ----

def result(changed=(), same=(), tolerated=(), errors=()) -> cc.Result:
    """Keys as 'pffft_f32 radf3<1>'; a name without a place is of the library."""
    key = lambda s: tuple(s.split(" ", 1)) if " " in s else ("", s)  # noqa: E731
    return cc.Result(list(errors), {key(s): f"{s}: text" for s in changed}, {key(s): "" for s in tolerated},
                     set(map(key, same)))


def verdict(lines: str, results: dict, **kw) -> cc.Verdict:
    return cc.judge(cc.parse_message(f"Subject\n\n{lines}\n", OBJECTS), results, **kw)


def selftest_verdict() -> bool:
    ok = True
    r3 = "pffft_f32 radf3<1>"
    every = ["pffft_f32 radf3<1>", "pffft_f64 radf3<1>", "pffft_f32 passf4", "pffft_f64 passf4"]
    # radf3<1> changes on x86 in single precision, but not on Arm
    here = {"clang-x86_64": result([r3], every[1:]), "gcc-x86_64": result([r3], every[1:]),
            "clang-arm64": result([], every), "gcc-aarch64": result([], every[2:], [r3])}
    for what, lines, good, want in (
            ("the right line", "Codegen: x86 f32: radf3<1>", True, ""),
            ("without the precision", "Codegen: x86: radf3<1>", True, ""),
            ("with the object", "Codegen: x86 pffft_f32: radf3<1>", True, ""),
            ("with the targets", "Codegen: clang-x86_64 gcc-x86_64: radf3<1>", True, ""),
            ("with wildcards", "Codegen: *: *", True, ""),
            ("in several lines", "Codegen: clang-x86_64: radf3<1>\nCodegen: gcc-*: radf3<?>", True, ""),
            ("no line", "", False, "unlisted radf3<1>"),
            ("a line for one target of two", "Codegen: clang-x86_64: radf3<1>", False, "unlisted radf3<1>"),
            ("one name too much", "Codegen: x86: radf3<1>, passf4", False, "`passf4` on x86: no change"),
            ("a name that does not exist", "Codegen: x86: radf3<1>, passf5", False,
             "`passf5` on x86: no function or data object"),
            ("a group too much", "Codegen: x86 arm64: radf3<1>", False,
             "`radf3<1>` on arm64: only differences that level 2 tolerates (gcc-aarch64)"),
            ("a target too much", "Codegen: x86 clang-arm64: radf3<1>", False, "it changed only on clang-x86_64 (pffft_f32)"),
            ("a precision too much", "Codegen: x86 f32 f64: radf3<1>", False, "`radf3<1>` on x86 f64: it changed only on"),
            ("another precision", "Codegen: x86 f64: radf3<1>", False, "unlisted radf3<1>"),
            ("another object", "Codegen: x86 pf_mixer: radf3<1>", False, "unlisted radf3<1>"),
            ("another platform", "Codegen: arm64: radf3<1>", False, "unlisted radf3<1>"),
            ("a wildcard without a match", "Codegen: x86: radf3<1>, passf*", False, "`passf*` on x86: no change"),
            ("a wildcard on a group without a change", "Codegen: *: *\nCodegen: arm64: *", False, "`*` on arm64"),
            ("another sign", "Codegen: x86: +radf3<1>", False, "write `radf3<1>`: the commit and its parent have it"),
            ("a line that is wrong", "Codegen: x86: radf3<1>\nCodegen: x68: f", False, "x68: no target")):
        v = verdict(lines, here)
        text = "; ".join([*v.errors, *v.missing, *(f"unlisted {n}" for n in v.unlisted)])
        ok &= check(v.ok == good and want in text, f"verdict: {what} ({text})")
        again = verdict("\n".join(v.lines), here)
        ok &= check(again.ok and again.lines == v.lines, f"verdict: {what}: the lines of the report are right ({v.lines})")
    v = verdict("Codegen: x86 f32: radf*, passf4", here)
    ok &= check(v.lines == ["Codegen: x86 f32: radf*"], f"verdict: the part of a line that is right stays ({v.lines})")
    v = verdict("Codegen: x86 f32: radf3<1>", {**here, "gcc-armhf": result(errors=["the commit: build failed"])})
    ok &= check(not v.ok and "gcc-armhf: the commit: build failed" in v.errors, "verdict: an error on another target")
    ok &= check(v.lines and not v.advise and verdict("Codegen: x86 f32: radf3<1>, passf4", here).advise,
                "verdict: a build that failed needs no other lines")
    v = verdict("Codegen: *: *, [bits]", {t: result(errors=["the commit: build failed"]) for t in here})
    ok &= check(not v.ok and len(v.errors) == 4 and not v.missing, "verdict: no line accepts an error")
    # what belongs to no function, and what one side has
    more = {"clang-x86_64": result(["f32 [bits]", "pffft_f32 +new", "pffft_f32 -old", "pf_mixer [contraction]"]),
            "gcc-x86_64": result([], ["f32 [bits]"])}
    v = verdict("Codegen: x86: *", more)
    ok &= check(sorted(v.unlisted) == ["[bits]", "[contraction]"], f"verdict: * does not accept the bits ({list(v.unlisted)})")
    v = verdict("Codegen: x86 f32: +new, -old, [bits]\nCodegen: x86 pf_mixer: [contraction]", more)
    ok &= check(not cc.within("pf_mixer", "mixer"), "verdict: an object is not a part of its name")
    ok &= check(v.ok, "verdict: the bits, the contraction and functions on one side")
    ok &= check(v.unchanged["[bits]"] == ["gcc-x86_64"] and v.unchanged["+new"] == ["gcc-x86_64"]
                and v.unchanged["[contraction]"] == [], f"verdict: the targets without the change ({v.unchanged})")
    v = verdict("Codegen: x86: new, -old, [bits], [contraction]", more)
    ok &= check(not v.ok and "write `+new`: only the commit has it" in v.missing[0], f"verdict: no sign ({v.missing})")
    v = verdict("Codegen: x86 f64: [bits]\nCodegen: x86: *, [contraction]", more)
    ok &= check(list(v.unlisted) == ["[bits]"], "verdict: bits in the other precision")
    # targets that are not here
    some = {"clang-x86_64": here["clang-x86_64"], "clang-arm64": here["clang-arm64"]}
    away = [t for t in gate.TARGETS if t not in some]
    v = verdict("Codegen: x86 wasm: radf3<1>\nCodegen: arm64: passf4", some, not_built=away)
    ok &= check(v.ok and len(v.unjudged) == 2, f"verdict: targets that were not built ({v.unjudged})")
    v = verdict("Codegen: x86 clang-arm64: radf3<1>", some, not_built=away)
    ok &= check(not v.ok, "verdict: a target that was built, among others")
    v = verdict("Codegen: x86 wasm: radf3<1>\nCodegen-Rename: a -> b", some)
    ok &= check(not v.ok and len(v.missing) == 2, "verdict: without them, if all must be there")
    ok &= check(verdict("", {}, no_input=True).ok, "verdict: no file of the build changes")
    v = verdict("Codegen: x86: f", {}, no_input=True)
    ok &= check(not v.ok and "no file of the build" in v.missing[0], "verdict: a line where no file of the build changes")
    # the lines of the report
    wide = [f"pffft_f32 split_top<{i}, 0>" for i in range(30)]
    for what, results, want in (
            ("all targets of a group that have the name", here, ["Codegen: x86 f32: radf3<1>"]),
            ("one target of two", {**here, "gcc-x86_64": result([], every)}, ["Codegen: clang-x86_64 f32: radf3<1>"]),
            ("a target without the name", {**here, "gcc-x86_64": result([], every[2:])}, ["Codegen: x86 f32: radf3<1>"]),
            ("both precisions", {"gcc-armhf": result(every[:2])}, ["Codegen: armhf: radf3<1>"]),
            ("two precisions on two targets", {"gcc-armhf": result(every[:1]), "clang-wasm": result(every[1:2])},
             ["Codegen: armhf f32: radf3<1>", "Codegen: wasm f64: radf3<1>"]),
            ("all targets", {t: result(["pffft_f32 f"]) for t in gate.TARGETS}, ["Codegen: * f32: f"]),
            ("a new function on one target of two", {"clang-x86_64": result([], every), "gcc-x86_64": result(["pffft_f32 +g"])},
             ["Codegen: gcc-x86_64 f32: +g"]),
            ("a name that a line cannot have", {"clang-wasm": result(["pf_mixer operator<"])}, ["Codegen: wasm: operator?"]),
            ("a long list", {"clang-wasm": result(wide)}, None)):
        lines = verdict("", results).lines
        ok &= check((lines == want if want else len(lines) > 3 and max(map(len, lines)) < 73)
                    and verdict("\n".join(lines), results).ok, f"lines: {what} ({lines[:2]})")
    return ok


# ---- the commits ----

class Repo:
    """A small git repository. Its first commit has the gate."""

    def __init__(self, path: Path, files: dict):
        self.path = gate.example_repo(path, {"src/pffft_f32.c": "", "README.md": "", **files})
        self.start = self.git("rev-parse", "HEAD")

    def git(self, *args) -> str:
        return cc.git(self.path, "-c", "user.name=t", "-c", "user.email=t@example.org", "-c", "commit.gpgsign=false",
                      *args).strip()

    def write(self, files: dict) -> None:
        for name, text in files.items():
            (self.path / name).parent.mkdir(parents=True, exist_ok=True)
            (self.path / name).write_text(text)

    def commit(self, message: str, files: dict | None = None) -> str:
        self.write(files or {})
        self.git("add", "-A")
        self.git("commit", "-q", "--allow-empty", "-m", message)
        return self.git("rev-parse", "HEAD")


def selftest_commits(tmp: Path) -> bool:
    r = Repo(tmp / "repo", {})
    main = r.git("branch", "--show-current")
    old = r.commit("old", {"src/pffft_f32.c": "int a;\n"})
    r.commit("add the gate", {cc.MARK: "\n"})
    one = r.commit("one\n\nCodegen: x86: f", {"src/pffft_f32.c": "int b;\n"})
    docs = r.commit("docs", {"README.md": "text\n"})
    found = cc.find_commits(r.path, r.start, "HEAD")
    ok = check([bool(c.skip) for c in found] == [True, True, False, False] and found[0].sha == old,
               "commits: a parent without the gate")
    ok &= check([c.compared for c in found[2:]] == [True, False] and found[3].before == found[3].after == found[2].after,
                "commits: only a change of the build's files makes a version")
    ok &= check(list(cc.versions(found).values()) == [found[2].parent, one], "commits: each version once")
    ok &= check(found[2].message.lines[0].names == ["f"], "commits: the message of the commit")
    ok &= check(cc.versions(cc.find_commits(r.path, one, docs)) == {}, "commits: nothing to build")
    base = found[2].before
    back = r.commit("back", {"src/pffft_f32.c": "int a;\n"})
    todo = cc.versions(cc.find_commits(r.path, found[2].parent, back))
    ok &= check(list(todo) == [base, found[2].after], "commits: the version of an older commit again")
    # a branch that was rebased, merged with a merge commit
    r.git("checkout", "-q", "-b", "side")
    r.commit("side\n\nCodegen: nonsense", {"src/pffft_f32.c": "int c;\n"})
    r.git("checkout", "-q", main)
    r.git("merge", "-q", "--no-ff", "-m", "merge side", "side")
    found = cc.find_commits(r.path, back, "HEAD")
    ok &= check(len(found) == 1 and "merges a branch" in found[0].skip and not found[0].error,
                "commits: a merge with the tree of the branch")
    # the base merged into a branch halfway: the commits before stay
    r.git("checkout", "-q", "-b", "branch")
    first = r.commit("first", {"src/pffft_f32.c": "int d;\n"})
    r.git("checkout", "-q", main)
    r.commit("main goes on", {"src/pf_mixer.c": "int m;\n"})
    r.git("checkout", "-q", "branch")
    r.git("merge", "-q", "-m", "merge main", main)
    last = r.commit("last", {"src/pffft_f32.c": "int e;\n"})
    found = cc.find_commits(r.path, main, "HEAD")
    ok &= check([c.sha for c in found] == [first, found[1].sha, last] and "Rebase" in found[1].error
                and not found[0].error and not found[2].error and not found[1].skip,
                f"commits: another merge fails, and hides no commit ({[c.subject for c in found]})")
    failed, text = cc.report(found, {first: cc.Verdict(), last: cc.Verdict()}, {}, {})
    ok &= check(failed and "1 of 3 commits fail" in text and "Rebase the branch" in text, "commits: the merge in the report")
    ok &= check(cc.object_names(r.path, "HEAD") == {"pffft_f32", "pf_mixer"}, "commits: the names of the objects")
    return ok


# ---- the store, from the build to the report ----

F = "__attribute__((noinline)) %s int %s(int x) { return x * 3 + %d; }\n"
SOURCE = (F % ("", "f", 1) + F % ("", "g", 2) + F % ("static", "h", 3)
          + "static const double table[4] = {1, 2, 3, 4};\ndouble t(int i) { return table[i & 3]; }\n"
          + "double c(double x) { return x * 1.2345678; }\n"
          + "int pffft_a(int x) { return f(x) + g(x) + h(x); }\n")
HEADER = "PFFFT_EXPORT int pffft_a(int x);\n"


class World:
    """A repository, a store, and three targets: one (group x86, level 1, runs
    test_accuracy), two (x86, level 1) and three (arm64, level 2). The macros ONE,
    TWO and THREE tell them apart in the sources."""

    def __init__(self, tmp: Path, compiler: str):
        self.tmp, self.compiler, self.built, self.fail = tmp, compiler, [], ""
        self.repo = Repo(tmp / "repo", {cc.MARK: "\n", "src/pffft_f32.c": SOURCE, "include/pffft/a.h": HEADER,
                                        "src/bits.txt": "1", "src/policy.txt": "pffft_f32: e:separate s:separate\n"})
        (tmp / "accuracy.py").write_text(gate.FAKE_ACCURACY)
        targets = {n: dict(level=2 if n == "three" else 1, cc=shlex.split(compiler)[0], cmake=[])
                   for n in ("one", "two", "three")}
        self.stubs = [
            stubs(gate, TARGETS=targets, LIBRARIES=("pffft",), build_target=self.build, available=lambda t: "",
                  runner=lambda t: [] if t is targets["one"] else None),
            stubs(cc, WORDS={"x86": ("one", "two"), "arm64": ("three",)}, JOBS={"linux": (tuple(targets), 2)})]

    def __enter__(self):
        for s in self.stubs:
            s.__enter__()
        return self

    def __exit__(self, *exc):
        for s in reversed(self.stubs):
            s.__exit__(*exc)

    def build(self, name, t, src, work, out, accuracy) -> str:
        self.built.append(name)
        if self.fail == "dies":
            raise KeyboardInterrupt
        text = (src / "src" / "pffft_f32.c").read_text()
        if "#error" in text:
            (out / "build.log").write_text("cc: working\npffft_f32.c:1: error: broken\n")
            return "build failed (build.log)"
        shutil.copytree(src / "include" / "pffft", out / "include")
        shutil.copy(src / "src" / "policy.txt", out / "contraction")
        for f in sorted((src / "src").glob("*.c")):
            # -O1: with -O2, GCC changes a caller if its function uses other registers
            subprocess.run([*shlex.split(self.compiler), "-O1", f"-D{name.upper()}", "-c", str(f), "-o", f"{f.name}.o"],
                           cwd=src, check=True)
        subprocess.run([*gate.AR, str(out / "libpffft.a"), *(f"{f.name}.o" for f in sorted((src / "src").glob("*.c")))],
                       cwd=src, check=True)
        if gate.runner(t) is not None:
            bits = (src / "src" / "bits.txt").read_text()
            gate.write_result(out, accuracy=gate.run_accuracy([sys.executable, str(self.tmp / "accuracy.py"), bits], out)
                              or "run")
        return ""

    def args(self, **kw) -> argparse.Namespace:
        t = self.tmp
        return argparse.Namespace(**{**dict(repo=str(t / "repo"), store=str(t / "store"), src=str(t / "s"),
                                            work=str(t / "w"), base="HEAD~", head="HEAD", targets="all", jobs=1,
                                            no_build=False, job="linux", compilers=""), **kw})

    def run(self, command=None, **kw) -> tuple:
        """(exit status, what is printed, the targets built) of a command."""
        self.built = []
        with contextlib.redirect_stdout(io.StringIO()) as text:
            status = (command or cc.cmd_check)(self.args(**kw))
        return status, text.getvalue(), self.built

    def change(self, message: str, old: str, new: str, file="src/pffft_f32.c") -> str:
        """A commit on the first one that replaces old by new."""
        self.repo.git("reset", "-q", "--hard", self.repo.start)
        text = (self.repo.path / file).read_text()
        assert old in text
        return self.repo.commit(message, {file: text.replace(old, new)})


def selftest_check(tmp: Path, compiler: str) -> bool:
    """Real libraries, from the build to the report."""
    ok = True
    with World(tmp, compiler) as w:
        # a change of f that three (level 2) tolerates, as only a number is another
        for what, message, status, want in (
                ("a change without a line", "S", 1, "Codegen: x86 f32: f"),
                ("the right line", "S\n\nCodegen: x86: f", 0, "changed as listed: f"),
                ("one that level 2 tolerates", "S\n\nCodegen: x86 arm64: f", 1, "level 2 tolerates (three)")):
            w.change(message, "+ 1", "+ 9")
            got, text, built = w.run()
            ok &= check(got == status and want in text, f"check: {what}")
            ok &= check(len(built) == (6 if message == "S" else 0), f"check: {what}: {len(built)} builds")

        def case(what, message, status, want, *change) -> bool:
            w.change(message, *change)
            got, text, _ = w.run()
            if not check(got == status and want in text, f"check: {what}"):
                print(text)
                return False
            return True
        three = ("int g(int x) {", "int g(int x) {\n#ifdef THREE\nfor (int i = 0; i < x; i++) x += f(i) * i;\n#endif\n")
        ok &= case("a change on one target", "S\n\nCodegen: arm64: g", 0, "as listed: g", *three)
        ok &= case("the same with a line for another", "S\n\nCodegen: x86: g", 1, "`g` on x86: it changed only on three", *three)
        new = ("int pffft_a", F % ("", "k", 7) + "int pffft_a")
        ok &= case("a new function", "S\n\nCodegen: *: +k", 0, "as listed: +k", *new)
        ok &= case("a new function without its sign", "S\n\nCodegen: *: k", 1, "write `+k`", *new)
        static = ("static int h", " int h")
        ok &= case("a function that is no longer local", "S", 1, "Codegen: * f32: h", *static)
        name = ("int g(int x) { return x * 3 + 2; }\n", "int k(int x) { return x * 3 + 2; }\n#define g k\n")
        ok &= case("a new name without a line", "S", 1, "+k", *name)
        ok &= case("a new name", "S\n\nCodegen-Rename: g -> k", 0, "| the same code |", *name)
        ok &= case("a rename without the new name", "S\n\nCodegen-Rename: g -> kk\nCodegen: *: pffft_a, +k, -g", 1,
                   "no target has the old and the new name", *name)
        ok &= case("another number in a table", "S", 1, "**other data** pffft_f32: t: same code", "3, 4}", "3, 5}")
        ok &= case("another constant", "S", 1, "**other data** pffft_f32: c: same code", "1.2345678", "1.2345679")
        ok &= case("the same, listed", "S\n\nCodegen: *: c", 0, "**other data** pffft_f32: c: same code", "1.2345678",
                   "1.2345679")
        some = ("int g(int x) {", "int g(int x) {\n#ifdef TWO\nx = x * x;\n#endif\n")
        ok &= case("a change on one target of a group", "S\n\nCodegen: x86: g", 0, "`g` on two<br>", *some)
        ok &= case("the same: the other target", "S\n\nCodegen: x86: g", 0, "<br>not on one\n", *some)
        order = (SOURCE, F % ("", "g", 2) + F % ("", "f", 1) + SOURCE.split("\n", 2)[2])
        ok &= case("another order of the functions is only reported", "S", 0,
                   "another order of the functions in pffft_f32 (one, two, three)", *order)
        ok &= case("other bits without a line", "S", 1, "Codegen: x86 f64: [bits]", "1", "2", "src/bits.txt")
        ok &= case("other bits", "S\n\nCodegen: x86 f64: [bits]", 0, "as listed: [bits]", "1", "2", "src/bits.txt")
        policy = ("s:separate", "s:fused", "src/policy.txt")
        ok &= case("another contraction without a line", "S\n\nCodegen: *: *", 1, "Codegen: * f32: [contraction]", *policy)
        ok &= case("another contraction", "S\n\nCodegen: *: [contraction]", 0, "as listed: [contraction]", *policy)
        ok &= case("a contraction that was not probed", "S\n\nCodegen: *: [contraction]", 1, "contraction: not probed",
                   "e:separate s:separate", "not probed (no compiler)", "src/policy.txt")
        export = (HEADER, HEADER + "PFFFT_EXPORT int f(int x);\n", "include/pffft/a.h")
        ok &= case("another export", "S", 1, "Codegen: *: [exports]", *export)
        moved = ("int pffft_a(", "int pffft_b(")
        w.repo.git("reset", "-q", "--hard", w.repo.start)
        w.repo.commit("S\n\nCodegen-Rename: pffft_a -> pffft_b",
                      {"src/pffft_f32.c": SOURCE.replace(*moved), "include/pffft/a.h": HEADER.replace(*moved)})
        ok &= check("1 change not listed" in (text := w.run()[1]) and "Codegen: *: [exports]" in text,
                    "check: a new name of an exported function is another export")
        ok &= case("more code is only reported", "S\n\nCodegen: *: +k", 0, "the code of pffft is more than 5% larger",
                   "int pffft_a", F % ("", "k", 7) + "int pffft_a")
        ok &= case("no export", "S\n\nCodegen: *: *, [exports]", 1, "pffft: no export found", HEADER, "", "include/pffft/a.h")
        ok &= case("a file of the build without any effect", "S", 0, "| the same code |", "f(x) + g(x)", "f(x)  +  g(x)")
        ok &= case("a change of the documents", "S", 0, "no file of the build changes", "", "text", "README.md")
        ok &= case("a listed change where only documents change", "S\n\nCodegen: x86: *", 1,
                   "the commit changes no file of the build", "", "text", "README.md")
        ok &= case("a build that fails", "S\n\nCodegen: *: *", 1,
                   "one: the commit: build failed (build.log): pffft_f32.c:1: error: broken", "int pffft_a", "#error\nint pffft_a")
        empty = (SOURCE, "")
        ok &= case("no function at all", "S\n\nCodegen: *: *, [exports]", 1, "no function compared", *empty)
        everything = ("S\n\nCodegen: *: *", "+ 1", "+ 9")
        with stubs(gate, LIBRARIES=("pffft", "pfdsp")):
            ok &= case("a library that is missing", everything[0], 1, "no library pfdsp of the parent", *everything[1:])

        def fails(*args, **kw):
            raise cc.codegen.Error("no such thing")
        with stubs(cc.codegen, compare=fails):
            ok &= case("a comparison that fails", everything[0], 1, "one: the comparison failed: no such thing", *everything[1:])
        w.repo.git("reset", "-q", "--hard", w.repo.start)
        w.repo.commit("S\n\nCodegen: *: +[pf_mixer]", {"src/pf_mixer.c": "int m(int x) { return x; }\n"})
        status, text, _ = w.run()
        ok &= check(status == 0, "check: a new object")
        w.change("S\n\nCodegen: x86 arm64: g", *three)
        status, text, _ = w.run(targets="one")
        ok &= check(status == 0 and "Not judged here" in text and "two, three (not asked for)" in text
                    and "`g` on arm64: not all of its targets have results" in text, "check: a part of the targets")
    return ok


def selftest_store(tmp: Path, compiler: str) -> bool:
    """A result counts only if it is complete and was made in the same way."""
    ok = True
    with World(tmp, compiler) as w:
        w.change("S\n\nCodegen: x86: f", "+ 1", "+ 9")
        w.run()
        parent, commit = cc.versions(cc.find_commits(w.repo.path, "HEAD~", "HEAD"))
        one = tmp / "store" / commit / "one"
        good = gate.tree(one)

        def restore():
            shutil.rmtree(one, ignore_errors=True)
            for f, data in good.items():
                (one / f).parent.mkdir(parents=True, exist_ok=True)
                (one / f).write_bytes(data)
        made = json.loads(good["made.json"])
        other = {k: json.dumps({**made, "how": {**made["how"], k: "other"}}) for k in made["how"]}
        ok &= check(set(other) == {"tools", "options", "directories", "compilers"}, "store: how a result is made")
        for what, change, want in (
                ("no result", lambda: shutil.rmtree(one), "no result"),
                ("a file less", lambda: (one / "libpffft.a").unlink(), "damaged"),
                ("a file more", lambda: (one / "libpfdsp.a").write_text(""), "damaged"),
                ("a file cut short", lambda: (one / "accuracy.csv").write_bytes(good["accuracy.csv"][:3000]), "damaged"),
                ("no made.json", lambda: (one / "made.json").unlink(), "did not end"),
                ("half of made.json", lambda: (one / "made.json").write_bytes(good["made.json"][:90]), "damaged"),
                ("an empty made.json", lambda: (one / "made.json").write_text("{}"), "damaged"),
                ("a list of no files", lambda: (one / "made.json").write_text(json.dumps({**made, "files": {}})), "damaged"),
                *((f"other {k}", lambda text=text: (one / "made.json").write_text(text), f"built with other {k}")
                  for k, text in other.items())):
            restore()
            change()
            status, text, built = w.run(no_build=True)
            ok &= check(status == 1 and want in text and not built, f"store: {what} fails without a build")
            status, text, built = w.run()
            ok &= check(status == 0 and built == ["one"], f"store: {what} is built again ({built})")
        how = cc.recipe("one", tmp / "s", tmp / "w")
        ok &= check(how != cc.recipe("one", tmp / "other", tmp / "w") != cc.recipe("one", tmp / "other", tmp / "other"),
                    "store: the directories of a build")
        windows = {"one": dict(cc="cl-none", windows=True)}
        with stubs(cc, program_version=lambda p: f"{p} 1"), stubs(cc.os, environ={**cc.os.environ, "VCToolsVersion": "14.9"}), \
                stubs(gate, runner=lambda t: ["qemu-none", "-L"], TARGETS=windows):
            text = cc.compilers("one")
        ok &= check(all(s in text for s in ("cl-none 1", "objdump", "qemu-none 1", "14.9")), f"store: the programs ({text})")
        # a build that is killed
        shutil.rmtree(one)
        w.fail = "dies"
        with contextlib.suppress(KeyboardInterrupt):
            w.run()
        w.fail = ""
        status, text, _ = w.run(no_build=True)
        ok &= check(status == 1 and "its build did not end" in text, "store: a build that was killed")
        ok &= check(not (tmp / "s" / "source").exists() and not (tmp / "w" / "build").exists(), "store: no other directories stay")
        w.run()
        # without qemu-user, only a run for all targets goes on
        targets = gate.TARGETS
        targets["one"]["qemu"] = "qemu-none -L /"
        with stubs(gate, runner=lambda t: None):
            status, text, built = w.run(store=str(tmp / "store3"))
            ok &= check(status == 0 and "the bits were not compared: no qemu-none (one)" in text, "store: no qemu-user")
            status, text, built = w.run(store=str(tmp / "store4"), targets="one")
            ok &= check(status == 1 and "one: the parent: no qemu-none" in text, "store: no qemu-user for a named target")
        del targets["one"]["qemu"]
        # the commands of the CI
        shas = " ".join(cc.versions(cc.find_commits(w.repo.path, "HEAD~", "HEAD")).values())
        values = lambda **kw: dict(re.findall(r"^(\w+)=(.*)$", w.run(cc.cmd_cache, commits=shas, **kw)[1], re.M))  # noqa: E731
        v = values()
        ok &= check(v["complete"] == "true" and v["finished"] == v["key"] and v["key"].endswith(f"-{parent}-{commit}"),
                    "cache: a complete store")
        ok &= check(values(compilers="a")["key"] != values(compilers="b")["key"] != v["key"], "cache: the compilers in the key")
        restores = re.search(r"restore<<END_OF_VALUE\n(.*?)\nEND", w.run(cc.cmd_cache, commits=shas)[1], re.S).group(1)
        start = v["key"].removesuffix(f"-{parent}-{commit}")
        ok &= check(restores.split("\n") == [f"{start}-{parent}", start], "cache: what else fits: the same first version")
        with stubs(cc, version_of=lambda repo, sha: sha * 16):
            many = w.run(cc.cmd_cache, store=str(tmp / "store5"), commits=" ".join("a" * max(n for _, n in REAL_JOBS.values())))[1]
        keys = [line for line in re.sub(r"^\w+=", "", many, flags=re.M).splitlines() if line.startswith("codegen-")]
        ok &= check(2 <= len(keys) <= 10 and max(map(len, keys)) <= 512, f"cache: the limits of GitHub ({len(keys)} keys)")
        (one / "libpffft.a").write_text("")
        v = values(compilers="a")
        ok &= check(v["complete"] == "false" and v["finished"].endswith(f"-{parent}"), "cache: a damaged result")
        status, _, built = w.run(cc.cmd_build, commits=shas)
        ok &= check(status == 0 and built == ["one"] and values()["complete"] == "true", "cache: build makes what is missing")
        (tmp / "store" / "other").mkdir()
        values()
        ok &= check(sorted(p.name for p in (tmp / "store").iterdir() if p.is_dir()) == sorted([parent, commit]),
                    "cache: other versions go")
        with stubs(cc, INPUTS=("src",)):  # without include/
            try:
                w.run(store=str(tmp / "store2"))
                ok &= check(False, "store: the build gets only the files of the version")
            except FileNotFoundError:
                ok &= check(True, "store: the build gets only the files of the version")
        mine = tmp / "mine"
        mine.mkdir()
        (mine / "a.txt").write_text("mine\n")
        ok &= check("not a store" in gate.error_of(cc.open_store, mine), "store: the directory of somebody else")
        # the plan
        _, text, _ = w.run(cc.cmd_plan)
        jobs = json.loads(re.search(r"^linux=(.*)$", text, re.M).group(1))
        ok &= check(jobs == [dict(part=0, commits=shas)] and "\nbits=\n" in text, f"plan: one job ({jobs})")
        ok &= check([j["commits"] for j in cc.matrix(dict(zip("abcde", "vwxyz")), 2)] == ["v w", "x y", "z"]
                    and cc.matrix({}, 2) == [dict(part=0, commits="")], "plan: several jobs, and none")
        w.change("S\n\nCodegen: one f64: [bits]\nCodegen: arm64: *", "1", "2", "src/bits.txt")
        ok &= check("\nbits=x86\n" in w.run(cc.cmd_plan)[1], "plan: the groups that accept other bits")
        w.repo.git("branch", "-f", "side")
        w.repo.git("reset", "-q", "--hard", w.repo.start)
        w.repo.git("merge", "-q", "--no-ff", "-m", "merge side", "side")
        ok &= check("\nbits=x86\n" in w.run(cc.cmd_plan)[1], "plan: also in a branch that was merged")
        with stubs(cc, MAX_JOBS=0):
            ok &= check("too many" in gate.error_of(w.run, cc.cmd_plan), "plan: more jobs than GitHub takes")
        w.change("S\n\nCodegen: icc: f", "1", "2", "src/bits.txt")
        ok &= check("::error::" in w.run(cc.cmd_plan)[1], "plan: a line that is wrong")
    return ok


def selftest_records() -> bool:
    """What codegen.compare() tells becomes the names of the report."""
    res = cc.Result()
    cc.read_records([
        ("same", "o", "f", ""), ("added", "o", "f#2", "t"),        # one more clone
        ("same", "o", "g", ""), ("removed", "o", "g.cold", "t"),   # no cold part any more
        ("added", "o", "k", "t"), ("added", "o", "k.cold", "t"),   # a new function with a cold part
        ("changed", "o", "l", "t"), ("data", "o", "l#2", "t"),     # other data in one of two clones
        ("tolerated", "o", "m", "t"), ("same", "o", "m#2", ""),
        ("near", "p", "n", "t"), ("eight", "p", "", "eight lanes: only in A"), ("none", "", "", "no function compared")], res)
    ok = check(res.changed == {("o", "f"): "t", ("o", "g"): "t", ("o", "+k"): "t", ("o", "l"): cc.DATA + "t"},
               f"records: clones and cold parts ({res.changed})")
    ok &= check(set(res.tolerated) == {("o", "m")}, "records: a tolerated clone")
    ok &= check(("p", "n") in res.same and res.notes == ["eight lanes: only in A", "other data near that of functions in p"],
                "records: only for information")
    ok &= check(res.errors == ["no function compared"], "records: nothing compared")
    return ok


def selftest_bits(tmp: Path) -> bool:
    """The results of test_accuracy on both sides."""
    program = tmp / "accuracy.py"
    program.write_text(gate.FAKE_ACCURACY)
    a, b = tmp / "a", tmp / "b"
    for d in (a, b):
        d.mkdir()
        gate.write_result(d, accuracy=gate.run_accuracy([sys.executable, str(program), "1"], d) or "run")
    good = (b / "accuracy.csv").read_text()
    row = next(line for line in good.splitlines() if line.startswith("pffft,f32,real,64,"))
    ok = True

    def compare(text: str) -> cc.Result:
        (b / "accuracy.csv").write_text(text)
        res = cc.Result()
        cc.compare_bits(a, b, res)
        return res
    same = {(p, n) for p in cc.PRECISIONS for n in ("[bits]", "[cases]")}
    for what, text, want in (
            ("the same", good, set()),
            ("a case less", good.replace(row + "\n", ""), {("f32", "[cases]")}),
            ("another SIMD variant", good.replace(row, row.replace("SSE", "AVX")), {("f32", "[cases]")}),
            ("other bits", good.replace(row, row.replace("0,SSE", "2,SSE")), {("f32", "[bits]")})):
        assert text != good or not want
        res = compare(text)
        ok &= check(set(res.changed) == want and res.same == same - want and not res.errors, f"bits: {what} ({res.changed})")
    gate.write_result(b, accuracy="not run for this target")
    ok &= check("the parent: run; the commit: not run" in " ".join(compare(good).errors), "bits: on one side only")
    return ok


def selftest(compiler: str) -> int:
    ok = selftest_parser()
    ok &= selftest_verdict()
    ok &= selftest_records()
    for part in (selftest_commits, selftest_bits, lambda tmp: selftest_check(tmp, compiler),
                 lambda tmp: selftest_store(tmp, compiler)):
        with tempfile.TemporaryDirectory() as tmp:
            ok &= part(Path(tmp).resolve())
    print("all passed" if ok else "FAILED")
    return 0 if ok else 1
