#!/usr/bin/env python3
"""Check the style of the C++ files.

    pip install -r .github/clang-tools.txt        (in a virtual environment)
    cmake -S . -B build_style -DCMAKE_EXPORT_COMPILE_COMMANDS=ON
    python3 .github/scripts/check_cxx_style.py build_style

The C++ files are include/pffft/pffft.hpp and every .hpp, .cpp and .h file
of src/, except the headers which C sources include (C_HEADERS_OF_SRC below).
Three tools check them:

* clang-format: src/**/*.hpp must stay as .clang-format leaves them. The
  other files keep their layout.
* clang-tidy (.clang-tidy), through the sources that include a file: no C
  cast and no class with only some of the special member functions, in any C++
  file; typedef and the names of types only in src/**/*.hpp. The files in
  src/**/*.hpp are parts of one translation unit, so clang-tidy sees them
  through their sources. It reads pffft.hpp by itself.
  BUILD, the build directory, says how CMake compiles the sources. On x86-64
  they include the variants for AVX2 and AVX-512, with the kernels for eight
  lanes. clang-tidy sees only the code that this build compiles.
* Rules of our own, on the text of every C++ file (TEXT_RULES below). They
  hold for the C++ files of tests/, benchmarks/ and examples/ too (other_files
  below), all but the rule on repeated types. The other tools do not check
  those.
* clang-tidy's misc-include-cleaner, on each .hpp and .cpp file by itself: a
  file includes the headers of all that it uses, and no others. A header which
  is needed but not seen as used gets // IWYU pragma: keep.

--self-test shows that each check can fail. The text rules run on small pieces
of bad code. clang-tidy gets every one of the src/**/*.hpp with bad code at
its end, before the #endif of its guard, and must find it in each. So it also
shows that BUILD's sources include every file. The bad code is only in a
temporary file that clang-tidy reads instead of the real one.
misc-include-cleaner gets a small file with an unused and a missing include.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]
VERSIONS = ROOT / ".github" / "clang-tools.txt"

# The headers of src/ which C sources include: they keep /* */ comments and C
# casts. Each with the reason.
C_HEADERS_OF_SRC = {
    "src/pffft_config.h": "pffft_common.c and the dispatchers",
    "src/pffft_tuning.h": "pffft_common.c",
    "src/pf_concat.h": "pffft_dispatch_impl.h, of the C dispatchers",
    "src/pffft_setup_head.h": "pffft_dispatch_impl.h",
    "src/dispatch/pffft_dispatch.h": "the C dispatchers",
    "src/dispatch/pffft_dispatch_impl.h": "pffft_dispatch_f32.c and pffft_dispatch_f64.c",
    "src/cpu_features/arm32.h": "pf_cpu_features.h",
    "src/cpu_features/pf_cpu_features.h": "pffft_common.c and tests in C",
    "src/cpu_features/ppc.h": "pf_cpu_features.h",
    "src/cpu_features/rv64.h": "pf_cpu_features.h",
    "src/cpu_features/x86.h": "pf_cpu_features.h",
    "src/dsp/pfdsp_dispatch.h": "tests in C",
    "src/dsp/pfdsp_dispatch_carrier.h": "tests in C",
    "src/dsp/pfdsp_dispatch_mixer.h": "tests in C",
}
# the public C++ header, which works with C++98: typedef and its names stay
PUBLIC_HPP = ROOT / "include" / "pffft" / "pffft.hpp"

# the sources that include the C++ files
SOURCE = re.compile(r"src/(pffft_f(32|64)|selftest/selftest_f(32|64)|variants/\w+|dsp/\w+)\.cpp")

# the types that a conversion writes as T(x)
NUMERIC = (r"(?:(?:(?:::\s*)?std\s*::\s*)?(?:u?int(?:8|16|32|64|ptr)_t|size_t|ptrdiff_t)|(?:\w+\s*::\s*)*\w*Scalar"
           r"|float|double|int|unsigned|long|short|char|bool)(?![\w:])")

# clang-tidy's checks that hold only for src/**/*.hpp
HPP_ONLY = {"modernize-use-using", "readability-identifier-naming"}
C_CAST = "modernize-avoid-c-style-cast"

# headers about which misc-include-cleaner is wrong
INCLUDES_IGNORED = [
    # <cmath> includes it
    r"math\.h",
    # they have template specialisations, which the check does not count as used
    r"math_constants\.hpp", r"radix_(complex|real)_.*\.hpp", r"steps_real[48]\.hpp",
    r"cplx_block[48]\.hpp",
    # __restrict is a keyword, and also a macro of the C library
    r"sys/cdefs\.h",
]


# --- the rules of our own -------------------------------------------------

LEXEME = re.compile(
    r"""(?P<line>//(?:\\\n|[^\n])*)
      | (?P<block>/\*.*?\*/)
      | (?P<raw>R"(?P<delimiter>[^(\s]*)\(.*?\)(?P=delimiter)")
      | (?P<string>"(?:\\.|[^"\\\n])*")
      | (?P<number>\b\d(?:'?[\w.])*)
      | (?P<char>'(?:\\.|[^'\\\n])+')""",
    re.S | re.X)


def blank(text):
    return re.sub(r"[^\n]", " ", text)


class Source:
    """A C++ file: its text, and the code, which is the text with blanks for
    the comments and the strings."""

    def __init__(self, text):
        self.text = text
        self.comments = []  # (offset, comment)
        parts, end = [], 0
        for m in LEXEME.finditer(text):
            if m.lastgroup == "number":
                continue
            if m.lastgroup in ("line", "block"):
                self.comments.append((m.start(), m.group()))
            parts += [text[end:m.start()], blank(m.group())]
            end = m.end()
        self.code = "".join(parts) + text[end:]
        self.lines = text.split("\n")
        self.code_lines = self.code.split("\n")

    def line(self, offset):
        return self.text.count("\n", 0, offset) + 1

    def in_macro(self, line):
        """whether line (from 1) is part of a macro of more than one line"""
        return any(self.lines[i].endswith("\\") for i in (line - 1, line - 2) if i >= 0)


def block_comments(source):
    """C++ files have // comments"""
    for offset, comment in source.comments:
        if not comment.startswith("/*") or source.in_macro(source.line(offset)):
            continue
        if re.fullmatch(r"/\*\s*\w+\s*=\s*\*/", comment):  # the name of an argument
            continue
        # the name of an unused parameter, such as f(int /* n */)
        after = source.text[offset + len(comment):].lstrip()
        if re.fullmatch(r"/\*\s*\w+\s*\*/", comment) and after[:1] in (",", ")"):
            continue
        # the licence at the top of a file
        if not source.code[:offset].strip() and re.search(r"Copyright|Redistribution", comment):
            continue
        yield source.line(offset), "/* */ comment: write //"


def adjacent_conditions(source):
    """a blank line between two #if blocks"""
    for n, code in enumerate(source.code_lines):
        if not re.match(r"\s*#\s*endif\b", code):
            continue
        for m in range(n + 1, len(source.lines)):
            if re.match(r"\s*#\s*if", source.code_lines[m]):
                yield m + 1, "no blank line between #endif and #if"
            if source.code_lines[m].strip() or not source.lines[m].strip():
                break


def classes_without_blank_line(source):
    """a blank line before a class, or before its comment"""
    for n, code in enumerate(source.code_lines):
        m = re.match(r"\s*(?:template\s*<.*>\s*)?(?:typedef\s+)?(?:struct|class|union)\b", code)
        if not m:
            continue
        rest = " ".join([code[m.end():], *source.code_lines[n + 1:n + 6]])
        head = re.match(r"[^;{}=()]*\{", rest)
        if not head:
            continue
        before = n - 1
        while before >= 0 and (re.match(r"\s*template\b", source.code_lines[before])
                               or source.lines[before].strip() and not source.code_lines[before].strip()):
            before -= 1
        if before < 0 or not source.lines[before].strip():
            continue
        previous = source.code_lines[before].strip()
        if not (previous.startswith("#") or previous.endswith(("{", ":"))):
            yield n + 1, "no blank line before a class, or before its comment"


def defines_without_blank_lines(source):
    """a blank line before and after a #define of more than one line"""
    lines, code = source.lines, source.code_lines
    for n, line in enumerate(lines):
        if not (re.match(r"\s*#\s*define\b", code[n]) and line.endswith("\\")):
            continue
        before = n - 1
        while before >= 0 and lines[before].strip() and not code[before].strip():  # its comment
            before -= 1
        start = before
        while start > 0 and lines[start - 1].endswith("\\"):
            start -= 1
        if before >= 0 and lines[before].strip() and not re.match(r"\s*#\s*(?:if|el)", code[start]):
            yield before + 2, "no blank line before a #define of more than one line, or before its comment"
        end = n
        while lines[end].endswith("\\"):
            end += 1
        after = end + 1
        if after < len(lines) and lines[after].strip() and not re.match(r"\s*#\s*(?:endif|el)", code[after]):
            yield after + 1, "no blank line after a #define of more than one line"


C_HEADERS = ("assert|complex|ctype|errno|fenv|float|inttypes|limits|locale|math|setjmp|signal|stdarg|stddef|"
             "stdint|stdio|stdlib|string|time|uchar|wchar|wctype")


def c_headers(source):
    """C++ files include <cmath> and so on, not the headers of C"""
    for n, code in enumerate(source.code_lines):
        m = re.match(rf"\s*#\s*include\s*<({C_HEADERS})\.h>", code)
        if m:
            yield n + 1, f"<{m.group(1)}.h>: include <c{m.group(1)}>"


def c_casts(source):
    """no C casts, also in macros and in code that no build of the check compiles"""
    cast = re.compile(
        rf"\(\s*(?:(?:const|volatile)\s+)*"
        rf"(?:(?:[A-Za-z_][\w:]*)(?:\s+const)?\s*(?:\*\s*(?:const\s*)?)+|{NUMERIC}(?:\s+const)?\s*"
        rf"|[A-Za-z_][\w:]*\s*\(\s*\*\s*\)\s*\[[^\]]*\]\s*)"
        rf"\)(?=\s*[\w(&*~!+\-.])")
    for m in cast.finditer(source.code):
        before = source.code[:m.start()].rstrip()
        if not before or before[-1] in "=(,;{}+-*/%<>&|^?:!~[" or re.search(r"\breturn$", before):
            yield source.line(m.start()), f"C cast {m.group()}: write T(x), static_cast or reinterpret_cast"


def numeric_static_casts(source):
    """numeric conversions as T(x)"""
    for m in re.finditer(rf"\bstatic_cast\s*<\s*({NUMERIC})\s*>", source.code):
        yield source.line(m.start()), f"static_cast<{m.group(1)}>(x): write {m.group(1)}(x)"


def definitions(code):
    """the (start, end) of the functions, with their signatures, and of the classes"""
    # without the preprocessor's lines: macros have braces of their own
    code = re.sub(r"^[ \t]*#(?:.*\\\n)*.*", lambda m: blank(m.group()), code, flags=re.M)
    depth, start, head = 0, None, 0
    for m in re.finditer(r"[{};]", code):
        if m.group() == "{":
            if start is None:
                before = code[head:m.start()].rstrip()
                function = (re.search(r"\)\s*(?:(?:const|noexcept|override|final|mutable)\s*|->[\w:<>*& ]+)*$", before)
                            and not re.match(r"\s*(?:if|for|while|switch|catch)\b", before))
                if function or re.search(r"\b(?:struct|class|union)\b[^=()]*(?:<.*>)?[^=()]*$", before):
                    start, depth = head, 0
            if start is not None:
                depth += 1
        elif m.group() == "}" and start is not None:
            depth -= 1
            if not depth:
                yield start, m.start()
                start = None
        head = m.end()


def repeated_types(source):
    """a type of a template, spelled out twice in a function or class, gets a using"""
    name = r"[A-Za-z_]\w*(?:\s*<[^;{}()]*?>)?"
    spelled = re.compile(rf"\btypename\s+{name}(?:\s*::\s*(?:template\s+)?{name})+")
    for start, end in definitions(source.code):
        seen = {}
        for m in spelled.finditer(source.code, start, end):
            key = re.sub(r"\s+", "", m.group()[len("typename"):])
            seen[key] = seen.get(key, 0) + 1
            if seen[key] == 2:
                yield source.line(m.start()), f"typename {key} is spelled twice in a function or class: add a using"


TEXT_RULES = {
    "block-comment": block_comments,
    "adjacent-if": adjacent_conditions,
    "class-blank-line": classes_without_blank_line,
    "define-blank-line": defines_without_blank_lines,
    "c-cast": c_casts,
    "c-header": c_headers,
    "numeric-static-cast": numeric_static_casts,
    "repeated-type": repeated_types,
}


def text_findings(text):
    source = Source(text)
    return sorted((line, rule, message) for rule, check in TEXT_RULES.items() for line, message in check(source))


# pieces of code, and the rules that must find something in them
TEXT_FIXTURES = [
    ("int a; /* one */\n", ["block-comment"]),
    ("// Copyright\n#define A(x) \\\n  f(x) /* in a macro */ \\\n  g(x)\n\nf(/*size=*/1);\nvoid g(int /* n */);\nchar const *s = \"/*\";\n", []),
    ("/* Copyright (c) */\nint a; // /* no comment of its own */\n", []),
    ("#if A\n#endif\n#ifdef B\n#endif\n", ["adjacent-if"]),
    ("#  endif\n// for C\n#  if C\n#  endif\n", ["adjacent-if"]),
    ("#endif\n\n// for C\n#if C\n#endif\n", []),
    ("int a;\n// X\nstruct X {};\n", ["class-blank-line"]),
    ("int a;\ntemplate <class T>\nclass X\n{\n};\n", ["class-blank-line"]),
    ("int a;\n\n// X\ntemplate <class T>\nstruct X {\n  struct Y {};\n};\nstruct Z z = {};\n", []),
    ("int a;\n#define A(x) \\\n  f(x)\nint b;\n", 2 * ["define-blank-line"]),
    ("#define A 1\n// B\n#define B(x) \\\n  f(x)\n\n", ["define-blank-line"]),
    ("#if A && \\\n    B\n// C\n#  define C(x) \\\n    f(x)\n#else\n#  define C(x) \\\n    g(x)\n#endif\n\n#define D 1\n", []),
    ("#include <stddef.h>\n#  include <math.h>\n", 2 * ["c-header"]),
    ("#include <cstddef>\n#include <arm_neon.h>\n#include <xmmintrin.h>\n#include \"stdint.h\"\n", []),
    ("p = (float *)q;\n", ["c-cast"]),
    ("#define N ((int)sizeof(a))\n", ["c-cast"]),
    ("return (Scalar)x;\n", ["c-cast"]),
    ("return (FftScalar)( x * y );\n", ["c-cast"]),
    ("a = *(const Vec(*)[2]) p;\n", ["c-cast"]),
    ("a = *reinterpret_cast<const Vec(*)[2]>(p); void f(int (*g)[2]);\n", []),
    ("n = sizeof(float) * n; (void)n; void f(int) const; g(float(x), sizeof(T *));\n", []),
    ("x = static_cast<size_t>(n) + static_cast<L::Scalar>(y);\n", 2 * ["numeric-static-cast"]),
    ("p = static_cast<float *>(q); r = static_cast<Pointer>(q);\n", []),
    ("template <class L> void f()\n{\n  typename L::Vec a;\n  if (a) { typename L::Vec b; }\n}\n",
     ["repeated-type"]),
    ("template <class L> void f(typename L::Vec a, typename L::Vec b) {}\n", ["repeated-type"]),
    ("template <class L> struct X\n{\n  typename L::Vec a;\n  typename L::Vec b;\n};\n", ["repeated-type"]),
    ("template <class L> void f(int a)\n{\n  using V = typename L::Vec;\n}\n"
     "template <class L> void g()\n{\n  typename L::Vec c;\n}\n", []),
]


# --- clang-format and clang-tidy -------------------------------------------

# what --self-test adds to file N, and the findings that it must cause
BAD_CODE = """
typedef int FixtureTypedef{n};
struct fixture_struct_{n}
{{
  using fixture_member = int;
}};
#define FIXTURE_CAST_{n}(p) ((float *)(p))
using FixturePointer{n} = int *;
inline double fixture_casts_{n}(double x, void *p)
{{
  float *q = FIXTURE_CAST_{n}(p);
  return (int)x + *FixturePointer{n}(p) + float(x) + int(x) + *q;
}}
struct FixtureOwner{n}
{{
  ~FixtureOwner{n}() {{}}
}};
"""
BAD_CODE_FINDINGS = sorted(
    ["modernize-use-using"] + 2 * ["readability-identifier-naming"]
    # the C cast, the functional cast to a pointer; the cast in the macro
    + 2 * [C_CAST] + ["cppcoreguidelines-pro-type-cstyle-cast"]
    + ["cppcoreguidelines-special-member-functions"])
BAD_FORMATS = ["struct  Fixture { } ;\n", "struct A {};\nstruct B {};\n"]

FORMAT = ["clang-format", "--dry-run", "-Werror"]
FINDING = re.compile(r"^(.+?):(\d+):(\d+): (?:warning|error): (.*) \[([\w.-]+)[^\]]*\]$", re.M)


def run(cmd, **kwargs):
    return subprocess.run([str(c) for c in cmd], cwd=ROOT, text=True, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, **kwargs)


def name(path):
    """the path below the repository, for messages"""
    return Path(os.path.relpath(path, ROOT)).as_posix()


def is_in_src(path):
    return path.is_relative_to(ROOT / "src")


def cxx_files():
    c_headers = {ROOT / f for f in C_HEADERS_OF_SRC}
    missing = [name(f) for f in c_headers if not f.exists()]
    if missing:
        sys.exit(f"C_HEADERS_OF_SRC names files which do not exist: {sorted(missing)}")
    src = ROOT / "src"
    files = {*src.rglob("*.hpp"), *src.rglob("*.cpp"), *src.rglob("*.h")} - c_headers
    return sorted([*files, PUBLIC_HPP])


# the headers outside src/ which only C++ sources include
OTHER_CXX_HEADERS = ["benchmarks/papi_perf_counter.h", "benchmarks/pf_conv.h",
                     "benchmarks/pf_conv_dispatcher.h"]
# the text rules which hold only for include/ and src/
LIBRARY_RULES = {"repeated-type"}


def other_files():
    """the C++ files of the tests, the benchmarks and the examples"""
    files = [f for d in ("tests", "benchmarks", "examples") for suffix in ("cpp", "hpp")
             for f in (ROOT / d).rglob(f"*.{suffix}")]
    return sorted([*files, *(ROOT / f for f in OTHER_CXX_HEADERS)])


def check_versions():
    for tool, want in re.findall(r"^([\w-]+)==(\S+)$", VERSIONS.read_text(), re.M):
        try:
            out = run([tool, "--version"]).stdout
        except FileNotFoundError:
            sys.exit(f"{tool} not found: pip install -r {name(VERSIONS)}")
        have = re.search(r"version (\S+)", out)
        if not have or have.group(1) != want:
            sys.exit(f"{tool} {want} is needed ({name(VERSIONS)}), this is {out.strip()}")


def included_sources(build):
    database = build / "compile_commands.json"
    if not database.exists():
        sys.exit(f"no {database}: configure with -DCMAKE_EXPORT_COMPILE_COMMANDS=ON")
    files = {Path(e["directory"], e["file"]).resolve() for e in json.loads(database.read_text())}
    files = sorted(f for f in files if SOURCE.fullmatch(name(f)))
    if not files:
        sys.exit(f"{database} has no C++ source of src/")
    return files


def tidy(build, sources, *options):
    """clang-tidy on each source, side by side: the results"""
    with ThreadPoolExecutor(os.cpu_count()) as pool:
        return list(pool.map(lambda s: run(["clang-tidy", "--quiet", "-p", build, *options, s]), sources))


def tidy_findings(output):
    """{(path, line, column, rule, message)}"""
    return {(Path(os.path.normpath(path)), int(line), int(column), rule, message)
            for path, line, column, message, rule in FINDING.findall(output)}


def header_flags(path):
    """the flags for a file which no source of the build is"""
    flags = ["-x", "c++", "-std=c++17", f"-I{ROOT / 'include' / 'pffft'}", f"-I{ROOT / 'include'}"]
    if path == PUBLIC_HPP:  # both precisions
        flags += ["-DPFFFT_ENABLE_FLOAT", "-DPFFFT_ENABLE_DOUBLE"]
    if sys.platform == "darwin":
        flags += ["-isysroot", os.environ["SDKROOT"]]
    return flags


def include_findings(files, build=None):
    """misc-include-cleaner on each file by itself: the results. BUILD says how
    its sources are compiled, the other files get the usual flags."""
    ignored = ";".join(INCLUDES_IGNORED)
    config = ("{Checks: '-*,misc-include-cleaner', "
              f"CheckOptions: {{misc-include-cleaner.IgnoreHeaders: '{ignored}'}}}}")
    built = set(included_sources(build)) if build else set()

    def one(path):
        how = ["-p", build, path] if path in built else [path, "--", *header_flags(path)]
        return run(["clang-tidy", "--quiet", f"--config={config}", *how])

    with ThreadPoolExecutor(os.cpu_count()) as pool:
        return list(pool.map(one, files))


def check_includes(build, files):
    results = include_findings(files, build)
    findings, broken = set(), []
    for result in results:
        findings |= tidy_findings(result.stdout)
        if result.returncode:
            broken.append(result.stdout)
    for path, line, column, rule, message in sorted(findings):
        print(f"{name(path)}:{line}:{column}: {message} [{rule}]")
    print("".join(broken), end="")
    ok = not findings and not broken
    print(f"includes: {len(files)} files, {'nothing to report' if ok else 'FAILED'}")
    return ok


def self_test_includes():
    with tempfile.TemporaryDirectory() as directory:
        directory = Path(directory).resolve()
        (directory / "a.hpp").write_text('#pragma once\n#include "b.hpp"\n')
        (directory / "b.hpp").write_text("#pragma once\nstruct B {};\n")
        main_file = directory / "main.cpp"
        main_file.write_text('#include "a.hpp"\nB b;\n')
        output = include_findings([main_file])[0].stdout
    found = sorted(message.split()[0] for *_, message in tidy_findings(output))
    ok = found == ["included", "no"]  # "... is not used directly", "no header providing ..."
    if not ok:
        print(f"self-test: includes: {output}")
    return ok


def is_finding(path, line, column, rule, text_lines):
    """whether a finding of clang-tidy breaks a rule of this project"""
    if rule in HPP_ONLY:
        return path.suffix == ".hpp" and is_in_src(path)
    if rule == C_CAST:
        # clang-tidy calls float(x) a C cast too, which is the form that we want
        return not re.match(rf"{NUMERIC}\s*[({{]", text_lines[line - 1][column - 1:])
    return True


def tidy_public_header():
    """clang-tidy on pffft.hpp by itself: the result"""
    return run(["clang-tidy", "--quiet", PUBLIC_HPP, "--", *header_flags(PUBLIC_HPP)])


def check(build, sources, files):
    headers = [f for f in files if f.suffix == ".hpp" and is_in_src(f)]
    result = run([*FORMAT, *headers])
    print(result.stdout, end="")
    print(f"clang-format: {'FAILED' if result.returncode else 'nothing to report'}")
    ok = not result.returncode

    findings, broken = set(), []
    for result in [*tidy(build, sources), tidy_public_header()]:
        findings |= tidy_findings(result.stdout)
        if result.returncode:
            broken.append(result.stdout)
    texts, bad = {}, []
    for path, line, column, rule, message in sorted(findings):
        if path not in texts:
            texts[path] = path.read_text(encoding="utf-8").split("\n")
        if is_finding(path, line, column, rule, texts[path]):
            bad.append(f"{name(path)}:{line}:{column}: {message} [{rule}]")
    print("".join(f"{b}\n" for b in [*broken, *bad]), end="")
    print(f"clang-tidy: {'FAILED' if bad or broken else 'nothing to report'}")
    ok = ok and not bad and not broken

    others = other_files()
    bad = [f"{name(f)}:{line}: {message} [{rule}]"
           for f in [*files, *others] for line, rule, message in text_findings(f.read_text(encoding="utf-8"))
           if f in files or rule not in LIBRARY_RULES]
    print("".join(f"{b}\n" for b in bad), end="")
    print(f"rules of our own: {'FAILED' if bad else 'nothing to report'} ({len(files) + len(others)} files)")
    ok = ok and not bad

    own = [f for f in files if f.suffix in (".hpp", ".cpp")]
    return check_includes(build, own) and ok


def self_test(build, sources, files):
    ok = True
    for code, rules in TEXT_FIXTURES:
        found = [rule for _, rule, _ in text_findings(code)]
        if found != rules:
            print(f"self-test: found {found}, not {rules}, in:\n{code}")
            ok = False
    for rule in TEXT_RULES:
        if not any(rule in rules for _, rules in TEXT_FIXTURES):
            print(f"self-test: no bad code for the rule {rule}")
            ok = False

    headers = [f for f in files if f.suffix == ".hpp" and is_in_src(f)]
    for code in BAD_FORMATS:
        if run([*FORMAT, f"--assume-filename={headers[0]}"], input=code).returncode == 0:
            print(f"self-test: clang-format accepted:\n{code}")
            ok = False

    with tempfile.TemporaryDirectory() as tmp:
        overlay, lengths = [], {}
        for n, header in enumerate(headers):
            bad = Path(tmp, f"{n}.hpp")
            text = header.read_text(encoding="utf-8")
            # before the #endif of the guard, so that the bad code is read once
            end = text.rfind("\n#endif") + 1 or len(text)
            lengths[header] = text.count("\n", 0, end)
            bad.write_text(text[:end] + BAD_CODE.format(n=n) + text[end:], encoding="utf-8")
            overlay.append({"type": "file", "name": str(header), "external-contents": str(bad)})
        overlay_file = Path(tmp, "overlay.json")
        overlay_file.write_text(json.dumps({"version": 0, "use-external-names": False, "roots": overlay}))
        found = {}
        for source, result in zip(sources, tidy(build, sources, f"--vfsoverlay={overlay_file}")):
            for path, line, column, rule, _ in tidy_findings(result.stdout):
                if path in lengths and line > lengths[path]:
                    # the lines of the file as clang-tidy read it: here only the bad code counts
                    bad_lines = BAD_CODE.format(n=headers.index(path)).split("\n")
                    text_lines = [""] * lengths[path] + bad_lines
                    if is_finding(path, line, column, rule, text_lines):
                        found.setdefault(path, {}).setdefault(source, []).append(rule)

    for header in headers:
        if header not in found:
            print(f"self-test: {name(header)}: nothing found, no source of this build includes it")
            ok = False
        for source, rules in found.get(header, {}).items():
            if sorted(rules) != BAD_CODE_FINDINGS:
                print(f"self-test: {name(header)}: found {sorted(rules)} through {name(source)}")
                ok = False
    ok = self_test_includes() and ok
    print(f"self-test: {'passed' if ok else 'FAILED'} ({len(headers)} files, {len(sources)} sources)")
    return ok


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("build", metavar="BUILD", type=Path, help="build directory with a compile_commands.json")
    p.add_argument("--self-test", action="store_true", help="show that the check can fail")
    args = p.parse_args()

    # Apple's compiler finds the SDK by itself, clang-tidy does not
    if sys.platform == "darwin" and "SDKROOT" not in os.environ:
        os.environ["SDKROOT"] = run(["xcrun", "--show-sdk-path"]).stdout.strip()

    check_versions()
    build = args.build.resolve()
    sources = included_sources(build)
    ok = (self_test if args.self_test else check)(build, sources, cxx_files())
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
