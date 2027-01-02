#!/usr/bin/env python3
"""The codegen gate for the commits of a branch: each commit is compared with
its parent, and its message must say exactly which code changes.

    python3 benchmarks/codegen_commits.py check BASE [HEAD] [--targets T,T,...]
    python3 benchmarks/codegen_commits.py check HEAD~          # the last commit alone
    python3 benchmarks/codegen_commits.py selftest [--cc CC]

    python3 benchmarks/codegen_commits.py plan BASE [HEAD]     # these are for the CI
    python3 benchmarks/codegen_commits.py cache --job J --commits "SHA ..." [--compilers TEXT]
    python3 benchmarks/codegen_commits.py build --job J --commits "SHA ..."
    python3 benchmarks/codegen_commits.py check BASE [HEAD] --no-build

The lines of a message, any number of them:

    Codegen: TARGETS [PLACES]: NAME, NAME, ...
    Codegen-Rename: OLD -> NEW

TARGETS  one or more of: a group (WORDS below), the name of a target
         (codegen_gate.py targets), or a name with wildcards (gcc-*, *).
PLACES   none, or one or more of: f32, f64, the name of an object, which is that
         of its source (pf_mixer).
NAME     a function or a data object whose code or data changes, as the report
         prints it (radf3<1>, split_top<3, 0>, passf8<0>/8). Its clones and its
         .cold part belong to it.
         +NAME is only in the commit, -NAME only in its parent.
         * is any text and ? any character. [ and ] are no wildcards.
         [bits]         the bits of the results of test_accuracy
         [cases]        test_accuracy has other cases, or runs others
         [contraction]  the compiler fuses products and sums in other places
         [exports]      the list of the exported functions
         +[OBJECT]      an object that only the commit has; -[OBJECT] likewise
         Wildcards do not match the names in brackets.

Each NAME must change on at least one target of each of the TARGETS, in each
of the PLACES, and nothing else may change. "Change" is what codegen_gate.py
says for the level of the target: differences that level 2 tolerates are none.
The order of the functions, other data near that of a function and the size of
the code are only reported: they follow from the code, and nobody can foresee
what GCC makes of them. A failed build, a failed test and a missing result
cannot be accepted.

Which commits: those from the merge base to HEAD, along the first parent.
Skipped are commits whose parent does not have this file, and merges whose tree
is that of their second parent: the commits of that branch belong to its own
pull request. Any other merge fails.

check builds what is missing, then compares. Its results are in STORE (--store),
a directory per version and target. A version is what the build reads (INPUTS),
so two commits can have the same one. A result counts only with its made.json,
which has the hashes of all files and says how they were made: the tools,
the compilers, the options, the directories (paths can be in the code).
Everything else is built again. The verdict is never stored. HEAD is a
commit: check does not see changes that are not committed.

A target that cannot be built here is not judged. Then check cannot say that a
name in a message does not change. With --no-build every target must be there.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import contextlib
import dataclasses
import difflib
import functools
import hashlib
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import codegen  # noqa: E402
import codegen_gate as gate  # noqa: E402
import symbols  # noqa: E402

Error = gate.Error

# what the build of the libraries and of test_accuracy reads. The build gets
# only these files: one that is missing here makes it fail, so that no result
# can depend on a file which is not part of the version
INPUTS = ("CMakeLists.txt", "cmake", "include", "src", "tests",
          *(f"benchmarks/{f}" for f in ("accuracy.c", "bench.h", "double_double.h", "fftpack.c", "fftpack.h",
                                        "pf_conv.cmake", "pf_conv.cpp", "pf_conv.h", "pf_conv_dispatcher.cpp",
                                        "pf_conv_dispatcher.h")))
# the files whose change can change a stored result
TOOLS = ("codegen_commits.py", "codegen_gate.py", "codegen.py", "symbols.py")
MARK = "benchmarks/codegen_commits.py"  # a commit is checked if its parent has this file

# the words for groups of targets
WORDS = {"x86": ("clang-x86_64", "clang-x86_64-v3", "clang-x86_64-v4", "clang-cl-x64", "gcc-x86_64", "gcc-x86_64-v3"),
         "arm64": ("clang-arm64", "gcc-aarch64"),
         "armhf": ("gcc-armhf",),
         "cortex-m": ("gcc-arm-none-eabi",),
         "ppc64le": ("gcc-ppc64le",),
         "riscv": ("gcc-rv64gcv",),
         "wasm": ("clang-wasm",)}
PRECISIONS = ("f32", "f64")
FINDINGS = ("[bits]", "[cases]", "[contraction]", "[exports]")

# the jobs of the CI: their targets, and how many versions one job builds
JOBS = {"linux": (tuple(t for t in gate.TARGETS if t not in ("clang-wasm", "clang-cl-x64")), 3),
        "wasm": (("clang-wasm",), 20),
        "clang-cl": (("clang-cl-x64",), 10)}
MAX_JOBS = 256  # GitHub's limit for a matrix


# ---- the lines of a message ----

@dataclasses.dataclass
class Line:
    """A line Codegen:, with the names as they are written."""
    text: str
    words: list
    places: list
    names: list


@dataclasses.dataclass
class Message:
    lines: list
    renames: list  # [(OLD, NEW)] as they are written
    errors: list


def squash(name: str) -> str:
    return re.sub(r"\s+", "", name)


def split_names(text: str) -> list:
    """The names of a list. A comma inside < >, ( ) or [ ] is part of a name."""
    out, depth, start = [], 0, 0
    for i, c in enumerate(text):
        depth += (c in "<([") - (c in ">)]")
        if depth < 0:
            raise Error(f"a {c} without its other half (write ? for it)")
        if c == "," and not depth:
            out.append(text[start:i])
            start = i + 1
    if depth:
        raise Error("a <, ( or [ without its other half (write ? for it)")
    out = [n.strip() for n in out + [text[start:]]]
    if not all(out):
        raise Error("an empty name: a list goes on in another line Codegen:")
    for n in out:
        flat = n
        while flat != (flat := re.sub(r"<[^<>]*>|\([^()]*\)", "", flat)):
            pass
        if re.search(r"\s", flat):
            raise Error(f"no comma in {n}")
    return out


@functools.lru_cache(maxsize=None)
def word_targets(word: str) -> tuple:
    """The targets that a word means (none: it is no word for targets)."""
    if word in WORDS:
        return WORDS[word]
    return tuple(t for t in gate.TARGETS if matches(word, t))


def matches(pattern: str, name: str) -> bool:
    """Whether a name of a message means a name that was found. White space
    does not count. A name in brackets has no wildcards."""
    pattern, name = squash(pattern), squash(name)
    if re.match(r"[+-]?\[", name):
        return pattern == name
    return re.fullmatch(re.escape(pattern).replace(r"\*", ".*").replace(r"\?", "."), name) is not None


def keyword(line: str) -> str:
    """Codegen or Codegen-Rename if the line starts with it, '' if it is another
    line, and ? if it looks like a misspelled one."""
    m = re.match(r"\s*(Codegen(-Rename)?):", line)
    if m:
        return m.group(1)
    line = re.sub(r"^\W+", "", line)  # - Codegen: x86: radf3<1>
    letters = lambda text: re.sub(r"[\W_]+", "", text).lower()  # noqa: E731

    def like(word):  # but not codegen.py
        return re.fullmatch(r"[\w-]+", word) and any(
            difflib.SequenceMatcher(None, letters(word), k).ratio() >= 0.8 for k in ("codegen", "codegenrename"))
    head, colon, _ = line.partition(":")
    if colon and (letters(head) in ("codegen", "codegenrename", "codegenrenames") or like(head)):
        return "?"
    # without the colon, or with it elsewhere: Codegen x86 f32: radf3<1>
    words = re.sub(r"[,:]", " ", line).split()
    return "?" if len(words) > 1 and like(words[0]) and (word_targets(words[1]) or words[1] in PRECISIONS) else ""


def parse_message(message: str, objects) -> Message:
    """The lines of a commit message. objects: the names of the objects."""
    out = Message([], [], [])
    for text in message.splitlines():
        key = keyword(text)
        rest = text.partition(":")[2]
        try:
            if key == "?":
                raise Error("a line starts with 'Codegen:' or 'Codegen-Rename:'")
            if key == "Codegen":
                out.lines.append(parse_line(text.strip(), rest, objects))
            elif key:
                out.renames.append(parse_rename(rest, out.renames))
        except Error as e:
            out.errors.append(f"`{text.strip()}`: {e}")
    return out


def parse_line(text: str, rest: str, objects) -> Line:
    where, colon, names = rest.partition(":")
    if not colon:
        raise Error("no second colon: Codegen: TARGETS [f32 | f64 | OBJECT]: NAME, NAME")
    words, places = [], []
    for w in where.replace(",", " ").split():
        if word_targets(w):
            words.append(w)
        elif w in PRECISIONS or w in objects:
            places.append(w)
        else:
            raise Error(f"{w}: no target, precision or object. Groups: {', '.join(WORDS)}. "
                        f"Targets: {', '.join(gate.TARGETS)}")
    if not words:
        raise Error("no target")
    names = split_names(names)
    for n in names:
        m = re.fullmatch(r"([+-]?)\[(.*)\]", n)
        if m and not (n in FINDINGS or m.group(2).startswith(".") or m.group(2) == "init"
                      or m.group(1) and m.group(2) in objects):
            raise Error(f"{n}: not one of {', '.join(FINDINGS)}, +[OBJECT], -[OBJECT]")
    return Line(text, words, places, names)


def parse_rename(rest: str, before: list) -> tuple:
    old, arrow, new = (re.sub(r"\s*,\s*", ", ", x.strip()) for x in rest.partition("->"))
    if not arrow or not old or not new:
        raise Error("not Codegen-Rename: OLD -> NEW")
    if old.endswith(symbols.EIGHT) or new.endswith(symbols.EIGHT):
        raise Error(f"a rename is for any number of lanes: without {symbols.EIGHT}")
    if old.count("*") != new.count("*"):
        raise Error("OLD and NEW have another number of *")
    if old in (o for o, _ in before) or new in (n for _, n in before):
        raise Error("the name has a line already")
    return old, new


def rename_rule(old: str, new: str) -> tuple:
    """A rename as (regular expression, replacement) for symbols.renamed()."""
    count = iter(range(1, new.count("*") + 1))
    return ("^" + re.escape(old).replace(r"\*", "(.*)") + "$",
            re.sub(r"\*", lambda m: rf"\{next(count)}", new.replace("\\", r"\\")))


# ---- the commits ----

@dataclasses.dataclass
class Commit:
    sha: str
    parent: str = ""
    subject: str = ""
    message: Message = None
    skip: str = ""   # why it is not checked
    error: str = ""  # why it fails without a comparison
    before: str = ""  # the versions of its parent and of itself
    after: str = ""

    @property
    def compared(self) -> bool:
        return not self.skip and not self.error and self.before != self.after


def git(repo: Path, *args) -> str:
    p = subprocess.run(["git", *args], cwd=repo, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                       encoding="utf-8", errors="replace")
    if p.returncode:
        raise Error(f"git {' '.join(args)}: {p.stderr.strip()}")
    return p.stdout


def version_of(repo: Path, sha: str) -> str:
    """The version of a commit: a hash of the files that the build reads."""
    return hashlib.sha256(git(repo, "ls-tree", sha, "--", *INPUTS).encode()).hexdigest()[:16]


def object_names(repo: Path, *shas) -> set:
    """The objects that the sources of some commits make."""
    files = "\n".join(git(repo, "ls-tree", "-r", "--name-only", sha, "--", "src") for sha in shas)
    return {symbols.current_object(Path(f).stem) for f in files.splitlines() if f.endswith((".c", ".cpp"))}


def find_ends(repo: Path, base: str, head: str) -> tuple:
    """(the merge base of the branch or commit base with head, head)."""
    head = gate.commit_of(head, repo)
    try:
        base = gate.commit_of(base, repo)
    except Error:
        base = gate.commit_of(f"origin/{base}", repo)
    return git(repo, "merge-base", base, head).strip(), head


def find_commits(repo: Path, base: str, head: str) -> list:
    """The commits from the merge base with base to head, along the first
    parent, the oldest first."""
    start, head = find_ends(repo, base, head)
    out = []
    for sha in git(repo, "rev-list", "--first-parent", "--reverse", f"{start}..{head}").split():
        parents, subject = git(repo, "log", "-1", "--format=%P%n%s", sha).splitlines()[:2]
        parent, *others = parents.split()
        c = Commit(sha, parent, subject)
        out.append(c)
        if not git(repo, "ls-tree", parent, "--", MARK):
            c.skip = "its parent does not have this gate yet"
        elif others and git(repo, "rev-parse", f"{sha}^{{tree}}") == git(repo, "rev-parse", f"{others[0]}^{{tree}}"):
            c.skip = "it merges a branch without a change of its own; the commits of that branch are not checked here"
        elif others:
            c.error = ("A merge that is not checked: its tree is not that of the merged branch. Rebase the branch "
                       "instead of merging into it.")
        else:
            c.message = parse_message(git(repo, "log", "-1", "--format=%B", sha), object_names(repo, parent, sha))
            c.before, c.after = version_of(repo, parent), version_of(repo, sha)
    return out


def versions(commits: list) -> dict:
    """{version: a commit that has it} of all that must be built, in the
    order of the commits."""
    out = {}
    for c in commits:
        if c.compared:
            out.setdefault(c.before, c.parent)
            out.setdefault(c.after, c.sha)
    return out


# ---- the store ----

STORE_TEXT = "Results of codegen_commits.py. It may delete the directories here.\n"


def open_store(store: Path) -> Path:
    """The directory of the results, made if it is not there. It has a file that
    says whose it is: this script deletes nothing in other directories."""
    mark = store / "codegen_commits.txt"
    if store.exists() and any(store.iterdir()) and not mark.exists():
        raise Error(f"{store}: not a store of this script (no {mark.name})")
    store.mkdir(parents=True, exist_ok=True)
    mark.write_text(STORE_TEXT)
    return store


def program_version(program: str) -> str:
    """The first line of what --version prints that has a number."""
    p = subprocess.run([shutil.which(program), "--version"], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    return next((line.strip() for line in p.stdout.splitlines() if re.search(r"\d", line)), "")


@functools.lru_cache(maxsize=None)
def compilers(name: str) -> str:
    """The versions of the programs that make the results of a target."""
    t = gate.TARGETS[name]
    tools = [program_version(p) for p in (t["cc"], codegen.objdump_tool(), *(gate.runner(t) or [])[:1])]
    if t.get("windows"):  # the headers
        tools.append(os.environ.get("VCToolsVersion", ""))
    return "; ".join(tools)


def recipe(name: str, src: Path, work: Path, installed: bool = True) -> dict:
    """How the results of a target are made here. Without compilers, if these are
    not installed."""
    tools = hashlib.sha256(b"".join((HERE / f).read_bytes().replace(b"\r\n", b"\n") for f in TOOLS)).hexdigest()
    return dict(tools=tools, options=json.dumps([gate.COMMON, gate.TARGETS[name]]), directories=f"{src}, {work}",
                **(dict(compilers=compilers(name)) if installed else {}))


def hashes(d: Path) -> dict:
    return {p.relative_to(d).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(d.rglob("*")) if p.is_file() and p.name != "made.json"}


def seal(d: Path, how: dict) -> None:
    """Mark a result as complete."""
    (d / "made.json").write_text(json.dumps(dict(how=how, files=hashes(d)), indent=1) + "\n")


def broken(d: Path, how: dict | None = None) -> str:
    """Why a result does not count ('': it does). how: how it must have been
    made (recipe())."""
    if not (d / "made.json").exists():
        res = {}
        with contextlib.suppress(ValueError):
            res = gate.read_result(d) or {}
        accuracy = res.get("accuracy", "")
        if res.get("state") == "built" and accuracy != "run" and not gate.without_accuracy(accuracy, True):
            return accuracy
        return res.get("why") or ("its build did not end" if res else "no result")
    try:
        made = json.loads((d / "made.json").read_text())
        files, was = made["files"], made["how"]
        if not files or files != hashes(d):
            return "the stored result is damaged"
        if how and any(was[k] != v for k, v in how.items()):
            return "the stored result was made in another way"
    except (ValueError, KeyError, TypeError):
        return "the stored result is damaged"
    return ""


def build(repo: Path, store: Path, todo: dict, names: list, src: Path, work: Path, strict: bool = True) -> int:
    """Build what the store lacks of the versions todo; 1 if a build failed.
    strict: a qemu-user that is missing is a failure too."""
    failed = 0
    with gate.own_directories(src, work):
        for version, sha in todo.items():
            lacking = [n for n in names if broken(store / version / n, recipe(n, src, work))]
            if not lacking:
                print(f"{version} ({sha[:12]}): all results are there", flush=True)
                continue
            shutil.rmtree(src)
            paths = git(repo, "ls-tree", "--name-only", sha, "--", *INPUTS).splitlines()
            gate.checkout(sha, src, repo, set(), paths)
            for n in lacking:
                failed |= bool(build_one(n, store / version / n, src, work, strict, f"{version} ({sha[:12]}) {n}"))
    return int(failed)


def build_one(name: str, out: Path, src: Path, work: Path, strict: bool, what: str) -> str:
    """Build a target of the version in src; '' or why it failed."""
    t = gate.TARGETS[name]
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    why = gate.available(t)
    gate.write_result(out, state="started", accuracy=gate.no_accuracy(t, True) or "started")
    why = why or gate.build_target(name, t, src, work, out, True)
    log = out / re.sub(r".*\((.*)\)$", r"\1", why)  # build failed (build.log)
    if why and log.is_file():
        lines = [line for line in log.read_text(errors="replace").splitlines() if "error" in line.lower()]
        why += f": {lines[0][:300]}" if lines else ""
    gate.write_result(out, state="failed" if why else "built", why=why)
    accuracy = gate.read_result(out)["accuracy"]
    if not why and accuracy != "run" and not gate.without_accuracy(accuracy, strict):
        why = accuracy
    if not why:
        seal(out, recipe(name, src, work))
    print(f"{what}: {why or 'built'}", flush=True)
    return why


# ---- the comparison of two versions ----

@dataclasses.dataclass
class Result:
    """What a target shows between two versions. A key is (place, name): the
    object or the precision ('' for the whole library), and a name as in a
    message."""
    errors: list = dataclasses.field(default_factory=list)
    changed: dict = dataclasses.field(default_factory=dict)    # key -> text
    tolerated: dict = dataclasses.field(default_factory=dict)  # key -> text
    same: set = dataclasses.field(default_factory=set)         # keys
    notes: list = dataclasses.field(default_factory=list)
    renamed: set = dataclasses.field(default_factory=set)      # the renames (OLD, NEW) that it has

    def has(self, name: str, prec: str = "") -> bool:
        """Whether the target has a name. One that only the parent or only the
        commit has can be missing on any target."""
        return name[0] in "+-" or any(n == name and (not prec or within(at, prec))
                                      for at, n in {*self.same, *self.tolerated, *self.changed})


PIECE = re.compile(r"(\.cold(\.\d+)?|#\d+)+$")  # a .cold part, a clone
DATA = "**other data** "  # the mark for a change of a constant or a table


def read_records(found: list, res: Result) -> None:
    """The records of codegen.compare() by function: its clones and its .cold
    part belong to it, so that a clone more is a change of the function."""
    whole = {(kind, obj, name) for kind, obj, name, _ in found}
    for kind, obj, name, text in found:
        base = PIECE.sub("", name)
        if kind == "none":
            res.errors.append(text)
        elif kind == "eight":
            res.notes.append(text)
        elif kind in ("same", "near"):
            res.same.add((obj, base))
        elif kind == "tolerated":
            res.tolerated[obj, base] = text
        elif kind in ("added", "removed") and base == name:
            res.changed[obj, ("+" if kind == "added" else "-") + name] = text
        elif kind == "data":
            res.changed[obj, base] = DATA + text
        elif (kind, obj, base) not in whole or kind == "changed":
            res.changed.setdefault((obj, base), text)
    res.notes += [f"other data near that of functions in {obj}" for obj in sorted({r[1] for r in found if r[0] == "near"})]


def library_names(lib: Path) -> set:
    """The names of the functions and data objects of a library, without lanes."""
    out = set()
    with tempfile.TemporaryDirectory() as tmp:
        for f in codegen.objects(lib, Path(tmp) / "x").values():
            obj = codegen.parsed(f, f.read_bytes())
            names = [*obj.functions(), *obj.objects()] if obj else []
            symbols.prime(names)
            out |= {PIECE.sub("", symbols.without_lanes(symbols.source_name(n))[0]) for n in names}
    return out


def compare_target(name: str, da: Path, db: Path, renames=()) -> Result:
    """Compare the results da and db of a target. Never raises: what goes
    wrong is an error of the result."""
    res = Result()
    for d, who in ((da, "the parent"), (db, "the commit")):
        why = broken(d)
        if why:
            res.errors.append(f"{who}: {why}")
    if res.errors:
        return res
    try:
        ma, mb = (json.loads((d / "made.json").read_text())["how"] for d in (da, db))
        for k in ma:
            if ma[k] != mb[k]:
                res.errors.append(f"the parent and the commit were built with other {k} ({ma[k][:200]} | "
                                  f"{mb[k][:200]}): run all jobs again")
        if not res.errors:
            compare_libraries(name, da, db, renames, res)
            compare_contraction(da, db, res)
            compare_bits(da, db, res)
    except (Error, codegen.Error, subprocess.CalledProcessError, OSError, ValueError, KeyError) as e:
        res.errors.append(f"the comparison failed: {e}")
    return res


def compare_libraries(name: str, da: Path, db: Path, renames, res: Result) -> None:
    t = gate.TARGETS[name]
    rules = [rename_rule(*r) for r in renames]
    libs = [{re.sub("^lib", "", p.stem): p for p in d.iterdir() if p.suffix in (".a", ".lib")} for d in (da, db)]
    for lib in gate.LIBRARIES:
        a, b = (x.get(lib) for x in libs)
        if not a or not b:
            res.errors.append(f"no library {lib} of the {'commit' if a else 'parent'}")
            continue
        found = []
        codegen.compare(a, b, level=t["level"], out=io.StringIO(), rename=rules, found=found,
                        objdump_args=t.get("objdump_args", ()))
        read_records(found, res)
        compare_interface(lib, a, b, da, db, res)
        if renames:
            old, new = library_names(a), library_names(b)
            for r, rule in zip(renames, rules):
                if any((n := symbols.renamed(o, [rule])) != o and n in new for o in old):
                    res.renamed.add(r)


def compare_interface(lib: str, a: Path, b: Path, da: Path, db: Path, res: Result) -> None:
    """The exports, the size and the order of the functions of a library of ELF."""
    with tempfile.TemporaryDirectory() as tmp:
        fa = gate.library_facts(a, Path(tmp) / "a", gate.public_names(da / "include"))
        fb = gate.library_facts(b, Path(tmp) / "b", gate.public_names(db / "include"))
    if fa is None or fb is None:  # not ELF
        return
    if not fa["exports"] or not fb["exports"]:
        res.errors.append(f"{lib}: no export found")
    lost, more = sorted(fa["exports"] - fb["exports"]), sorted(fb["exports"] - fa["exports"])
    if lost or more:
        res.changed["", "[exports]"] = f"{lib}: exports: " + ", ".join(["-" + n for n in lost] + ["+" + n for n in more])
    else:
        res.same.add(("", "[exports]"))
    if fb["text"] > fa["text"] * (1 + gate.TEXT_REVIEW):
        res.notes.append(f"the code of {lib} is more than {gate.TEXT_REVIEW:.0%} larger")
    for obj in sorted(set(fa["order"]) & set(fb["order"])):
        oa, ob = fa["order"][obj], fb["order"][obj]
        if [f for f in oa if f in ob] != [f for f in ob if f in oa]:
            res.notes.append(f"another order of the functions in {obj}")


def compare_contraction(da: Path, db: Path, res: Result) -> None:
    a, b, both = gate.paired_policy(gate.read_policy(da), gate.read_policy(db))
    lost = sorted(k for p in (a, b) for k, v in p.items() if "not probed" in v)
    if lost or not both:
        res.errors.append(f"contraction: {'not probed: ' + ', '.join(lost) if lost else 'no source on both sides'}")
    for source, (x, y) in both.items():
        if x != y:
            res.changed[source, "[contraction]"] = f"{source}: contraction: {x} -> {y}"
        else:
            res.same.add((source, "[contraction]"))


def compare_bits(da: Path, db: Path, res: Result) -> None:
    accuracy = [gate.read_result(d)["accuracy"] for d in (da, db)]
    if accuracy[0] != accuracy[1]:
        res.errors.append(f"test_accuracy: the parent: {accuracy[0]}; the commit: {accuracy[1]}")
    if accuracy != ["run", "run"]:
        if accuracy[0] not in gate.NO_ACCURACY:
            res.notes.append(f"the bits were not compared: {accuracy[0]}")
        if res.tolerated:
            res.notes.append("level 2 tolerates differences, and no results of test_accuracy tell whether the code "
                             "computes the same")
        return
    a, b = gate.read_cases(da / "accuracy.csv"), gate.read_cases(db / "accuracy.csv")
    differ = {prec: {"[cases]": [], "[bits]": []} for prec in PRECISIONS}
    for key in sorted(set(a) | set(b)):
        _, prec, xform, n = key
        if key not in a or key not in b or a[key]["simd"] != b[key]["simd"]:
            differ[prec]["[cases]"].append(f"{xform} n={n}")
        elif any(a[key][c] != b[key][c] for c in gate.SAME):
            differ[prec]["[bits]"].append(f"{xform} n={n}")
    for prec, kinds in differ.items():
        for kind, cases in kinds.items():
            if cases:
                res.changed[prec, kind] = (f"{prec}: {len(cases)} cases of test_accuracy: {', '.join(cases[:5])}"
                                           + (" ..." if len(cases) > 5 else ""))
            else:
                res.same.add((prec, kind))


# ---- the verdict ----

@dataclasses.dataclass
class Verdict:
    errors: list = dataclasses.field(default_factory=list)      # what nothing can accept
    unlisted: dict = dataclasses.field(default_factory=dict)    # name -> {(target, place): text}
    accepted: dict = dataclasses.field(default_factory=dict)    # likewise, what the message lists
    unchanged: dict = dataclasses.field(default_factory=dict)   # name of these -> the other targets of the lines
    missing: list = dataclasses.field(default_factory=list)     # listed, but not changed
    unjudged: list = dataclasses.field(default_factory=list)    # listed, but a target has no results
    lines: list = dataclasses.field(default_factory=list)       # the lines that are right for this commit
    advise: bool = False                                        # whether the message needs other lines

    @property
    def ok(self) -> bool:
        return not (self.errors or self.unlisted or self.missing)


def within(place: str, word: str) -> bool:
    """Whether a place (Result) is one that a message names."""
    return place == word or word in PRECISIONS and place.endswith("_" + word)


def judge(message: Message, results: dict, not_built=(), no_input: bool = False) -> Verdict:
    """results: {target: Result}. not_built: the targets that are not here.
    no_input: the commit changes no file that the build reads."""
    v = Verdict([*message.errors])
    v.errors += [f"{t}: {e}" for t, r in results.items() for e in r.errors]
    absent = {*not_built, *(t for t, r in results.items() if r.errors)}
    for rename in message.renames:
        if not any(rename in r.renamed for r in results.values()):
            why = "the commit changes no file of the build" if no_input else "no target has the old and the new name"
            (v.unjudged if absent else v.missing).append(f"`Codegen-Rename: {' -> '.join(rename)}`: {why}")
    right = []  # the lines without the names that are wrong
    for line in message.lines:
        good = []
        for name in line.names:
            lacks = [(w, p) for w in line.words for p in line.places or [""]
                     if not any(matches(name, n) and (not p or within(at, p))
                                for t in word_targets(w) for at, n in (results[t].changed if t in results else ()))]
            here = [x for x in lacks if not absent & set(word_targets(x[0]))]
            if not here:
                good.append(name)
            for w, p in here or lacks:
                where = f"{w} {p}".strip()
                if here:
                    v.missing.append(f"`{name}` on {where}: " + why_not(name, w, p, results, no_input))
                else:
                    v.unjudged.append(f"`{name}` on {where}: not all of its targets have results")
        if good:
            text = line.text if good == line.names else f"Codegen: {' '.join(line.words + line.places)}: {', '.join(good)}"
            right.append(Line(text, line.words, line.places, good))
    for target, r in results.items():
        for (place, name), text in r.changed.items():
            to = v.accepted if listed(message.lines, target, place, name) else v.unlisted
            to.setdefault(name, {})[target, place] = text
    for name, at in v.accepted.items():
        v.unchanged[name] = [t for t, r in results.items() if t not in {target for target, _ in at}
                             and r.has(name) and any(listed(message.lines, t, place, name) for _, place in at)]
    rest = {t: {k for k in r.changed if not listed(right, t, *k)} for t, r in results.items()}
    v.lines = [line.text for line in right] + make_lines(rest, results)
    v.advise = bool(v.lines and (message.errors or v.unlisted or v.missing))
    return v


def listed(lines: list, target: str, place: str, name: str) -> bool:
    return any(target in word_targets(w) for line in lines
               if any(matches(n, name) for n in line.names)
               and (not line.places or any(within(place, p) for p in line.places)) for w in line.words)


def why_not(name: str, word: str, place: str, results: dict, no_input: bool) -> str:
    """Why a name of a message counts as not changed."""
    if no_input:
        return "the commit changes no file of the build"
    here = {t: r for t, r in results.items() if t in word_targets(word)}
    fits = lambda key, n=name: matches(n, key[1]) and (not place or within(key[0], place))  # noqa: E731
    tolerated = sorted(t for t, r in here.items() if any(fits(k) for k in r.tolerated))
    if tolerated:
        return f"only differences that level 2 tolerates ({', '.join(tolerated)}), and these are no changes"
    plain = name.lstrip("+-")
    for other in {plain, "+" + plain, "-" + plain} - {name}:
        if any(fits(k, other) for r in here.values() for k in r.changed):
            return f"write `{other}`: " + {"+": "only the commit has it", "-": "only the parent has it"}.get(
                other[0], "the commit and its parent have it")
    elsewhere = {t: {k[0] for k in r.changed if matches(name, k[1])} for t, r in results.items()}
    if any(elsewhere.values()):
        return "it changed only on " + "; ".join(f"{t} ({', '.join(sorted(filter(None, places))) or 'library'})"
                                                 for t, places in elsewhere.items() if places)
    if name.startswith("[") or any(fits(k) for r in here.values() for k in r.same):
        return "no change"
    return "no function or data object has this name there"


def make_lines(changed: dict, results: dict) -> list:
    """The lines for {target: {(place, name)}}: with the group of the targets if
    all of them that have the name changed, and with the precision."""
    where = {}  # name -> {precision: the targets}
    for t, found in changed.items():
        for place, name in found:
            prec = next((p for p in PRECISIONS if within(place, p)), "")
            where.setdefault(name, {}).setdefault(prec, set()).add(t)
    lists = {}  # (words, precision) -> the names
    for name, by_prec in where.items():
        by_words = {}
        for prec, targets in by_prec.items():
            words, whole = [], True
            for w, members in WORDS.items():
                have = {t for t in members if t in results and results[t].has(name, prec)}
                hit = targets & set(members)
                words += [w] if hit and hit == have else [t for t in members if t in hit]
                whole &= hit == set(members)
            by_words.setdefault("*" if whole else " ".join(words), []).append(prec)
        for words, precs in by_words.items():
            for prec in [""] if set(precs) >= set(PRECISIONS) else precs:
                lists.setdefault((words, prec), []).append(name)
    out = []
    for (words, prec), names in sorted(lists.items()):
        head = f"Codegen: {words} {prec}".rstrip() + ":"
        line = head
        for n in sorted(map(printable, names), key=lambda n: (n[0] == "[", n.lstrip("+-"))):
            if line != head and len(line) + len(n) > 70:
                out.append(line.rstrip(","))
                line = head
            line += f" {n},"
        out.append(line.rstrip(","))
    return out


def printable(name: str) -> str:
    """A name for a line of a message, with ? for what a line cannot have. White
    space is left out, because matches() ignores it."""
    for text in (name, squash(name)):
        with contextlib.suppress(Error):
            if split_names(text) == [text]:
                return text
    return re.sub(r"[<>()\[\],]", "?", squash(name))


# ---- the report ----

def report(commits: list, verdicts: dict, notes: dict, not_built: dict) -> tuple:
    """(whether a commit fails, the report). verdicts: {sha: Verdict}, notes:
    {sha: {note: the targets}}, not_built: {target: why}."""
    failed = [c for c in commits if c.error or c.sha in verdicts and not verdicts[c.sha].ok]
    checked = [c for c in commits if not c.skip]
    out = ["# Codegen gate", ""]
    out += [f"❌ {len(failed)} of {count(len(checked), 'commit')} fail." if failed else
            f"✅ {count(len(checked), 'commit')}: the code changes as the messages say." if checked else
            "✅ No commit to check."]
    if not_built:
        by = {}
        for t, why in not_built.items():
            by.setdefault(why, []).append(t)
        out += ["", "**Not judged here:** " + "; ".join(f"{', '.join(ts)} ({why})" for why, ts in by.items())
                + ". A name in a message that changes only there is not judged either. The CI judges all targets."]
    out += ["", "| | commit | subject | result |", "|---|---|---|---|"]
    skipped = {}
    for c in commits:
        if c.skip:
            skipped.setdefault(c.skip, []).append(c)
            continue
        out.append(f"| {'❌' if c in failed else '✅'} | {c.sha[:12]} | {cell(c.subject)} | {cell(summary(c, verdicts))} |")
    out += [f"| ⏭️ | {len(cs)} skipped | {cell(cs[0].subject) if len(cs) == 1 else ''} | {why} |"
            for why, cs in skipped.items()]
    for c in checked:
        body = details(c, verdicts[c.sha], notes.get(c.sha, {})) if c.sha in verdicts else [c.error]
        if body:
            out += ["", f"## {'❌' if c in failed else '✅'} {c.sha[:12]} {cell(c.subject)}", "", *body]
    if any(v.advise for v in verdicts.values()):
        out += ["", "If a change is right, give the commit the lines above (`git commit --amend`, or `git rebase -i` "
                "and `reword`), and push with `--force-with-lease`. docs/codegen-gate.md explains the lines."]
    return bool(failed), "\n".join(out) + "\n"


def cell(text: str) -> str:
    return text.replace("|", "\\|").replace("<", "&lt;")


def count(n: int, what: str) -> str:
    return f"{n} {what}{'' if n == 1 else 's'}"


def summary(c: Commit, verdicts: dict) -> str:
    if c.error:
        return "a merge that is not checked"
    v = verdicts[c.sha]
    if v.ok:
        some = "; ".join(sorted(v.accepted)[:6]) + (" ..." if len(v.accepted) > 6 else "")
        return (f"changed as listed: {some}" if v.accepted else "the same code" if c.compared else
                "no file of the build changes") + ("; not all judged" if v.unjudged else "")
    return ", ".join(text for n, text in (
        (len(v.errors), count(len(v.errors), "error")), (len(v.unlisted), f"{count(len(v.unlisted), 'change')} not listed"),
        (len(v.missing), f"{len(v.missing)} listed without a change")) if n)


SHOWN = 40   # entries of a list in the report
FOLDED = 10  # a list of accepted changes with more entries is folded


def changes(changed: dict, unchanged: dict) -> list:
    """The entries of a list: each name with its targets and what codegen.py says,
    code and other data apart."""
    out = []
    for name, at in sorted(changed.items()):
        entry = f"`{name}`"
        for data in (True, False):
            some = {t: text for (t, _), text in at.items() if text.startswith(DATA) == data}
            if some:
                entry += f" on {', '.join(sorted(some))}<br>{cell(next(iter(some.values()))[:400])}<br>"
        if unchanged.get(name):
            entry += f"not on {', '.join(unchanged[name])}"
        out.append(entry.removesuffix("<br>"))
    return out


def details(c: Commit, v: Verdict, notes: dict) -> list:
    out = []

    def section(title, items, fold=False):
        if items:
            body = [*(f"- {i}" for i in items[:SHOWN])]
            if len(items) > SHOWN:
                body.append(f"- ... and {len(items) - SHOWN} more")
            out.extend([f"<details><summary><b>{title}</b> ({len(items)})</summary>", "", *body, "", "</details>", ""]
                       if fold and len(items) > FOLDED else [f"**{title}**", "", *body, ""])
    section("Errors", v.errors)
    section("Changed, but not listed", changes(v.unlisted, {}))
    section("Listed, but not changed", v.missing)
    section("Listed, but not judged", v.unjudged)
    if v.advise:
        out.extend(["The lines `Codegen:` that are right for this commit:", "", "```", *v.lines, "```", ""])
        if len(v.unlisted) > SHOWN:
            out.extend(["If all of the code is meant to change, one line with `*` is enough.", ""])
    section("Changed as listed", changes(v.accepted, v.unchanged), fold=True)
    section("Renamed", [f"`{old}` to `{new}`" for old, new in c.message.renames])
    section("Only for information", [f"{note} ({', '.join(targets)})" for note, targets in sorted(notes.items())])
    return out[:-1]


# ---- commands ----

def check(repo: Path, store: Path, commits: list, names: list, jobs: int) -> tuple:
    """Compare and judge the commits: ({sha: Verdict}, {sha: {note: targets}})."""
    todo = {}  # (sha, target) -> the arguments of compare_target
    for c in commits:
        if c.compared:
            todo.update(((c.sha, n), (n, store / c.before / n, store / c.after / n, c.message.renames)) for n in names)
    if jobs > 1 and len(todo) > 1:
        with concurrent.futures.ProcessPoolExecutor(jobs) as pool:
            results = dict(zip(todo, pool.map(compare_target, *zip(*todo.values()))))
    else:
        results = {k: compare_target(*args) for k, args in todo.items()}
    verdicts, notes = {}, {}
    for c in commits:
        if c.skip or c.error:
            continue
        mine = {n: results[c.sha, n] for n in names if (c.sha, n) in results}
        verdicts[c.sha] = judge(c.message, mine, [t for t in gate.TARGETS if t not in names] if c.compared else (),
                                not c.compared)
        for n, r in mine.items():
            for note in r.notes:
                notes.setdefault(c.sha, {}).setdefault(note, []).append(n)
    return verdicts, notes


def directories(args) -> tuple:
    """(the repository, where a version is checked out, where it is built)."""
    return Path(args.repo).resolve(), Path(args.src).resolve() / "source", Path(args.work).resolve() / "build"


def cmd_check(args) -> int:
    repo, src, work = directories(args)
    commits = find_commits(repo, args.base, args.head)
    if not commits:
        raise Error(f"no commit between {args.base} and {args.head}")
    names, lacking = gate.targets_arg(args.targets), {}
    if not args.no_build:
        lacking = {n: why for n in names if (why := gate.available(gate.TARGETS[n]))}
        if lacking and args.targets not in ("", "all"):
            raise Error("; ".join(f"{n}: {why}" for n, why in lacking.items()))
        names = [n for n in names if n not in lacking]
        if not names:
            raise Error("no target can be built here (codegen_gate.py targets says what is missing)")
        if git(repo, "status", "--porcelain", "--", *INPUTS):
            print("The working tree has changes that are not committed. They are not checked.")
    not_built = {n: lacking.get(n, "not asked for") for n in gate.TARGETS if n not in names}
    store = open_store(Path(args.store).resolve())
    todo = versions(commits)
    if todo and not args.no_build:
        print(f"{len(todo)} versions, {len(names)} targets; results in {store}", flush=True)
        build(repo, store, todo, names, src, work, args.targets not in ("", "all"))  # what fails is in the report
    failed, text = report(commits, *check(repo, store, commits, names, args.jobs), not_built)
    (store / "report.md").write_text(text, encoding="utf-8")
    if os.environ.get("GITHUB_STEP_SUMMARY"):
        limit = 900_000  # GitHub takes 1 MiB
        cut = text if len(text.encode()) < limit else text.encode()[:limit].decode(errors="ignore") + "\n\n(cut short)\n"
        with open(os.environ["GITHUB_STEP_SUMMARY"], "a", encoding="utf-8") as f:
            f.write(cut)
    print(text)
    return int(failed)


def output(**values) -> None:
    """Print values, and give them to the later steps of a workflow."""
    text = "".join(f"{k}<<END_OF_VALUE\n{v}\nEND_OF_VALUE\n" if "\n" in v else f"{k}={v}\n" for k, v in values.items())
    print(text, end="")
    if os.environ.get("GITHUB_OUTPUT"):
        with open(os.environ["GITHUB_OUTPUT"], "a", encoding="utf-8") as f:
            f.write(text)


def matrix(todo: dict, size: int) -> list:
    """The versions todo in parts for the jobs of a matrix, at least one part."""
    shas = list(todo.values())
    return [dict(part=i // size, commits=" ".join(shas[i:i + size])) for i in range(0, max(len(shas), 1), size)]


def accepted_bits(repo: Path, base: str, head: str) -> str:
    """The groups of targets for which a commit accepts other bits: any commit from
    base to head, also one of a branch that was merged."""
    text = "\n".join(line for line in git(repo, "log", "--format=%B", f"{base}..{head}").splitlines() if "[bits]" in line)
    lines = [line for line in parse_message(text, object_names(repo, base, head)).lines if "[bits]" in line.names]
    return " ".join(g for g, members in WORDS.items()
                    if any(set(word_targets(w)) & set(members) for line in lines for w in line.words))


def cmd_plan(args) -> int:
    """What the jobs need to know: base and head; build, whether there is
    anything to build; bits, the groups of targets that accept other bits; and for
    each of JOBS its matrix."""
    repo = Path(args.repo).resolve()
    base, head = find_ends(repo, args.base, args.head)
    commits = find_commits(repo, base, head)
    todo = versions(commits)
    for c in commits:
        print(f"{c.sha[:12]} {c.subject}: {c.skip or c.error or (c.before + ' -> ' + c.after)}")
        for e in c.message.errors if c.message else ():
            print(f"::error::{c.sha[:12]}: {e}")
    parts = {job.replace("-", "_"): matrix(todo, size) for job, (_, size) in JOBS.items()}
    if any(len(p) > MAX_JOBS for p in parts.values()):
        raise Error(f"{len(todo)} versions are too many for one run: choose a later base, or split the pull request")
    output(base=base, head=head, build=str(bool(todo)).lower(), bits=accepted_bits(repo, base, head),
           **{job: json.dumps(p) for job, p in parts.items()})
    return 0


def cmd_cache(args) -> int:
    """What the job of a matrix needs to know: key, that of its cache; restore,
    beginnings of the keys of caches that can have some of its versions; complete,
    whether the store has all results; finished, the key for the versions at the
    start of the list that are complete. GitHub takes 10 keys of 512 characters.
    Other versions, which a cache may bring along, are deleted from the store."""
    repo, src, work = directories(args)
    store, names = open_store(Path(args.store).resolve()), JOBS[args.job][0]
    ids = [version_of(repo, sha) for sha in args.commits.split()]
    for d in store.iterdir():
        if d.is_dir() and d.name not in ids:
            shutil.rmtree(d)
    how = {n: recipe(n, src, work, not args.compilers) for n in names}
    text = json.dumps([how, args.compilers])
    start = f"codegen-{args.job}-{hashlib.sha256(text.encode()).hexdigest()[:16]}"
    good = [all(not broken(store / i / n, how[n]) for n in names) for i in ids]
    done = good.index(False) if False in good else len(good)
    output(key="-".join([start, *ids]), restore="\n".join(["-".join([start, *ids[:1]]), start]),
           complete=str(all(good)).lower(), finished="-".join([start, *ids[:done]]) if done else "")
    return 0


def cmd_build(args) -> int:
    repo, src, work = directories(args)
    todo = {version_of(repo, sha): sha for sha in args.commits.split()}
    return build(repo, open_store(Path(args.store).resolve()), todo, JOBS[args.job][0], src, work)


def cmd_selftest(args) -> int:
    import codegen_commits_selftest
    return codegen_commits_selftest.selftest(args.cc)


def main() -> None:
    for stream in (sys.stdout, sys.stderr):  # Windows' console code page lacks the marks of the report
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(encoding="utf-8")
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    temp = Path(os.environ.get("RUNNER_TEMP", "/tmp"))
    for name in ("check", "plan", "cache", "build"):
        p = sub.add_parser(name)
        p.add_argument("--repo", default=str(HERE.parent))
        if name in ("check", "plan"):
            p.add_argument("base", help="a branch or commit: the commits after its merge base with HEAD are checked")
            p.add_argument("head", nargs="?", default="HEAD")
        else:
            p.add_argument("--job", choices=JOBS, required=True)
            p.add_argument("--commits", required=True, help="the commits whose versions are built")
        if name != "plan":
            p.add_argument("--store", default=str(HERE.parent / "build_codegen"), help="the directory of the results")
            p.add_argument("--src", default=str(temp / "pffft-gate-src"), help="the versions are checked out into SRC/source")
            p.add_argument("--work", default=str(temp / "pffft-gate-build"), help="they are built in WORK/build")
        if name == "check":
            p.add_argument("--targets", default="all", help="default: all that can be built here")
            p.add_argument("--no-build", action="store_true", help="every result must be in the store")
            p.add_argument("--jobs", type=int, default=min(4, os.cpu_count() or 1), help="comparisons at a time")
        if name == "cache":
            p.add_argument("--compilers", default="", help="a text that tells their versions, if they are not installed")
    t = sub.add_parser("selftest")
    t.add_argument("--cc", default=gate.SELFTEST_CC, help="a compiler that makes ELF objects")
    args = ap.parse_args()
    try:
        sys.exit(dict(check=cmd_check, plan=cmd_plan, cache=cmd_cache, build=cmd_build,
                      selftest=cmd_selftest)[args.cmd](args))
    except (Error, codegen.Error, ValueError, OSError, subprocess.CalledProcessError) as e:
        print(f"codegen_commits.py: {e}", file=sys.stderr)
        sys.exit(2)


if __name__ == "__main__":
    # the self-test imports this file as the module codegen_commits: main() must be that module's
    import codegen_commits
    codegen_commits.main()
