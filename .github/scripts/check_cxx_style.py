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
  below), all but those of LIBRARY_RULES. The other tools do not check those.
  The C headers and the C sources of src/ have only four of these rules (rules_of below).
  The rules about documentation (DOCUMENTATION_RULES) do not hold yet for the
  files of COMMENTS_TO_DO: --all checks these files too.
* Clang's -Wdocumentation: the @param of a comment is a parameter, a function
  with @returns returns something, HTML tags are closed.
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
import platform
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
C_SOURCES_OF_SRC = """
src/dispatch/pffft_dispatch_f32.c
src/dispatch/pffft_dispatch_f64.c
src/pffastconv.c
src/pffft_common.c
src/selftest/selftest_dispatch_f32.c
src/selftest/selftest_dispatch_f64.c
""".split()
C_FILES_OF_SRC = [*C_HEADERS_OF_SRC, *C_SOURCES_OF_SRC]

# Files whose comments do not have the new form yet: remove a line when its file
# follows the DOCUMENTATION_RULES.
COMMENTS_TO_DO = """
include/pffft/pffft.hpp
src/cpu_features/arm32.h
src/cpu_features/pf_cpu_features.h
src/cpu_features/ppc.h
src/cpu_features/rv64.h
src/cpu_features/x86.h
src/dispatch/pffft_dispatch.h
src/dispatch/pffft_dispatch_f32.c
src/dispatch/pffft_dispatch_f64.c
src/dispatch/pffft_dispatch_impl.h
src/dispatch/pffft_dispatch_variant.hpp
src/dsp/pf_carrier.cpp
src/dsp/pf_cic.cpp
src/dsp/pf_mixer.cpp
src/dsp/pfdsp_dispatch.cpp
src/dsp/pfdsp_dispatch.h
src/dsp/pfdsp_dispatch_carrier.cpp
src/dsp/pfdsp_dispatch_carrier.h
src/dsp/pfdsp_dispatch_mixer.cpp
src/dsp/pfdsp_dispatch_mixer.h
src/dsp/pfdsp_dispatch_names.h
src/dsp/pfdsp_variant_armv7neon_carrier.cpp
src/dsp/pfdsp_variant_armv7neon_mixer.cpp
src/dsp/pfdsp_variant_x86v3_carrier.cpp
src/dsp/pfdsp_variant_x86v3_mixer.cpp
src/fft/aligned_memory.hpp
src/fft/convolution.hpp
src/fft/factors.hpp
src/fft/layout.hpp
src/fft/math_constants.hpp
src/fft/passes/passes.hpp
src/fft/passes/radix.hpp
src/fft/passes/radix_complex_2_to_5.hpp
src/fft/passes/radix_complex_8_6.hpp
src/fft/passes/radix_real_2_3.hpp
src/fft/passes/radix_real_4.hpp
src/fft/passes/radix_real_5_8_6.hpp
src/fft/setup.hpp
src/fft/short_lengths.hpp
src/fft/short_transform.hpp
src/fft/sizes.hpp
src/fft/split.hpp
src/fft/split_top.hpp
src/fft/steps/cplx_block.hpp
src/fft/steps/cplx_block4.hpp
src/fft/steps/cplx_block8.hpp
src/fft/steps/pair_access.hpp
src/fft/steps/reorder.hpp
src/fft/steps/steps_complex.hpp
src/fft/steps/steps_real.hpp
src/fft/steps/steps_real4.hpp
src/fft/steps/steps_real8.hpp
src/fft/transform.hpp
src/fft/twiddles.hpp
src/pf_concat.h
src/pf_stack_array.hpp
src/pffastconv.c
src/pffft_common.c
src/pffft_config.h
src/pffft_f32.cpp
src/pffft_f64.cpp
src/pffft_names.h
src/pffft_priv_impl.hpp
src/pffft_setup_head.h
src/pffft_tuning.h
src/selftest/selftest_dispatch_f32.c
src/selftest/selftest_dispatch_f64.c
src/selftest/selftest_f32.cpp
src/selftest/selftest_f64.cpp
src/selftest/selftest_ops.hpp
src/selftest/selftest_simd.hpp
src/simd/pf_altivec_f32.h
src/simd/pf_avx512_f64.h
src/simd/pf_avx_f32.h
src/simd/pf_avx_f64.h
src/simd/pf_backend.h
src/simd/pf_f32.h
src/simd/pf_f64.h
src/simd/pf_helium_f32.h
src/simd/pf_may_alias.h
src/simd/pf_neon_f32.h
src/simd/pf_neon_f64.h
src/simd/pf_ops.h
src/simd/pf_ops_settings.h
src/simd/pf_rvv_f32.h
src/simd/pf_rvv_f64.h
src/simd/pf_rvv_impl.h
src/simd/pf_scalar_f32.h
src/simd/pf_scalar_f64.h
src/simd/pf_scalar_impl.h
src/simd/pf_sse1_f32.h
src/simd/pf_sse2_f64.h
src/simd/pf_wasm_f32.h
src/simd/pf_wasm_f64.h
src/variants/armv7_neon_f32.cpp
src/variants/armv7_neon_vfpv4_f32.cpp
src/variants/ppc_altivec_f32.cpp
src/variants/rv64_v256_f32.cpp
src/variants/rv64_v256_f64.cpp
src/variants/rv64_v_f32.cpp
src/variants/selftest_armv7_neon_f32.cpp
src/variants/selftest_armv7_neon_vfpv4_f32.cpp
src/variants/selftest_ppc_altivec_f32.cpp
src/variants/selftest_rv64_v256_f32.cpp
src/variants/selftest_rv64_v256_f64.cpp
src/variants/selftest_rv64_v_f32.cpp
src/variants/selftest_x86_64_v3_f32.cpp
src/variants/selftest_x86_64_v3_f64.cpp
src/variants/selftest_x86_64_v4_f32.cpp
src/variants/selftest_x86_64_v4_f64.cpp
src/variants/x86_64_v3_f32.cpp
src/variants/x86_64_v3_f64.cpp
src/variants/x86_64_v4_f32.cpp
src/variants/x86_64_v4_f64.cpp
""".split()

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
# the header which only the sources of a build with runtime dispatch include
DISPATCH_HEADER = "src/dispatch/pffft_dispatch_variant.hpp"
# Clang does not know that @param a, b describes two parameters. The rule tags() does.
PARAM_GROUP = re.compile(r"parameter '\w+,' not found in the function declaration")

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


# the lines of a long comment, which is a block /** */ or /* */ and not a run of // or ///
LONG_COMMENT = 12


def block_comments(source):
    """C++ files have // comments, but documentation can be /** */, and a long comment /* */"""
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
        if comment.startswith("/**") or comment.count("\n") >= 10:
            continue
        yield source.line(offset), "short /* */ comment: write //"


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


def long_line_comments(source):
    """a long comment is a block"""
    start = 0
    for n, line in enumerate([*source.lines, ""]):
        if re.match(r"\s*//", line) and not re.match(r"// (?:Copyright|SPDX)", line):
            continue
        if n - start > LONG_COMMENT:
            yield start + 1, f"{n - start} lines of // or ///: write /** */ or /* */"
        start = n + 1


def file_top(source, licence=r"(?://[^\n]*\n)+", form="// Copyright and SPDX lines", tag="SPDX-License-Identifier:"):
    """a file starts with its copyright, its licence and what it is for"""
    top = re.match(licence + r"\n/\*\*\n(.*?)\*/", source.text, re.S)
    if not top:
        yield 1, f"the file does not start with {form}, an empty line and /**"
        return
    lines = source.text[:top.start(1)]
    for tag, where in (("Copyright (c)", lines), (tag, lines), ("@file", top.group(1)), ("@brief", top.group(1))):
        if tag not in where:
            yield 1, f"the top of the file has no {tag}"


def refilled(source):
    """a table or a list keeps its lines, also when a comment is filled again to the width of the page"""
    for offset, comment in source.comments:
        for n, line in enumerate(comment.split("\n")):
            text = re.sub(r"^\s*(?:/{2,}|/?\*+)?", "", line)
            separator = re.search(r"\|\s*:?-{3,}:?\s*\|", text)
            if separator and re.sub(r"[-:|\s]", "", text):
                yield source.line(offset) + n, "a table in running text"
            elif re.match(r"\s*- ", text) and re.search(r"[;:.,] - \S", text):
                yield source.line(offset) + n, "two items of a list on one line"


BLOCK = r"/\*(?:(?!\*/).)*\*/\n"


def c_file_top(source):
    """the same for a C file of src/"""
    return file_top(source, BLOCK, "/* Copyright and SPDX lines */")


def public_file_top(source):
    """the same for the public C++ header, which has the text of its licence"""
    return file_top(source, BLOCK, "/* Copyright and licence */", "Redistribution and use")


def without_angles(text):
    """text without the <...> of templates"""
    while (shorter := re.sub(r"<[^<>()]*>", "", text)) != text:
        text = shorter
    return text


class Definition:
    """a function, class or constant: its declaration, and the comment before it.
    The kind "declaration" is a member function that its class only declares."""

    def __init__(self, source, kind, start, end, code, classes):
        head = code[start:end]
        head = re.sub(r"^(?:\s*(?:public|private|protected)\s*:(?!:))+", lambda m: blank(m.group()), head)
        self.offset = start + len(head) - len(head.lstrip())
        self.line = source.line(self.offset)
        self.kind, self.head = kind, " ".join(head.split())
        self.classes = classes  # the names of the classes around it
        self.member = bool(classes)
        self.specialisation = kind == "class" and re.search(r"\b(?:struct|class|union)\s+\w+\s*<", self.head)
        self.comment = self.comment_before(source)

    def comment_before(self, source):
        """the comment which ends on the line above the definition"""
        end, parts = self.offset, []
        for offset, comment in reversed([c for c in source.comments if c[0] < self.offset]):
            between = source.text[offset + len(comment):end]
            if between.strip() or between.count("\n") > 1 or parts and comment[:2] == "/*":
                break
            parts.insert(0, comment)
            end = offset
            if comment[:2] == "/*":
                break
        return "\n".join(parts)

    @staticmethod
    def split(text):
        """text at the commas outside brackets"""
        parts, depth = [""], 0
        for c in text:
            depth += (c in "([{<") - (c in ")]}>")
            if c == "," and not depth:
                parts.append("")
            else:
                parts[-1] += c
        return [p.strip() for p in parts if p.strip()]

    @staticmethod
    def closing(text, start):
        """the end of the bracket at start"""
        pair, depth = {"(": "()", "<": "<>"}[text[start]], 0
        for n in range(start, len(text)):
            depth += (text[n] == pair[0]) - (text[n] == pair[1])
            if not depth:
                return n + 1
        return len(text)

    def without_templates(self):
        """(the parameters of template <...>, the declaration without this)"""
        head, templates = self.head, []
        while m := re.match(r"template\s*(?=<)", head):
            end = self.closing(head, m.end())
            templates += self.split(head[m.end() + 1:end - 1])
            head = head[end:].lstrip()
        return templates, head

    @staticmethod
    def parameter_list(head):
        """(start, end) of the brackets with the parameters of a function"""
        groups, n = [], 0
        while n < len(head):
            if head[n] == "(":
                end = Definition.closing(head, n)
                groups.append((n, end))
                n = end
            elif head[n] == ":" and head[n - 1:n + 1] != "::" and head[n:n + 2] != "::" and groups:
                break  # the initialisers of a constructor
            else:
                n += 1
        return groups[-1]

    @staticmethod
    def parameter_name(text):
        """the name of a parameter, or None"""
        text = re.sub(r"\[\[.*?\]\]|\[[^\[\]]*\]", " ", text.split("=")[0]).strip()
        text = re.sub(r"\(\s*([*&])\s*(\w+)\s*\)\s*(?:\(.*\))?$", r"\1\2", text)  # int (&x)[N], int (*x)(int)
        name = re.search(r"(?:[\s*&.]|^\W*)([A-Za-z_]\w*)$", text)
        return name.group(1) if name and re.search(r"\w[\s\w:<>,*&.]*[\s*&.]", text[:name.start(1)]) else None

    def signature(self):
        """(class, name, types of the parameters) of a member function, which are the same
        for its declaration in the class and for its definition outside; None for other functions"""
        _, head = self.without_templates()
        start, end = self.parameter_list(head)
        path = re.search(r"((?:\w+\s*::\s*)*)(~?\s*\w+|operator\s*[^\w\s]+|operator\b.*)\s*$",
                         without_angles(head[:start]))
        if not path:
            return None
        around = re.findall(r"\w+", path.group(1)) or self.classes
        if not around:
            return None
        types = []
        for part in self.split(head[start + 1:end - 1]):
            name, part = self.parameter_name(part), part.split("=")[0]
            part = re.sub(rf"\b{name}\b(?!.*\b{name}\b)", "", part) if name else part
            part = re.sub(rf"\btypename\b|\b{around[-1]}\s*(?:<[^<>]*>)?\s*::", "", part)
            types.append(tuple(sorted(re.findall(r"\w+|[^\w\s]", part))))
        const = bool(re.match(r"\s*const\b", head[end:]))
        return around[-1], re.sub(r"\s+", "", path.group(2)), tuple(types), const

    def parse(self):
        """(names of the template parameters, names of the parameters, whether there is a result)"""
        parts, head = self.without_templates()
        templates = []
        for part in parts:
            name = re.search(r"(\w+)$", part.split("=")[0].strip())
            # a name follows a type: not one of these alone
            if name and part.split("=")[0].split()[:-1] or re.search(r"\.\.\.\s*\w+$", part):
                templates.append(name.group(1))
        if self.kind == "class":
            # the comment of the template describes the parameters of a specialisation
            return ([] if self.specialisation else templates), [], False
        if self.kind == "constant":
            return [], [], False
        start, end = self.parameter_list(head)
        parameters = [name for part in self.split(head[start + 1:end - 1]) if (name := self.parameter_name(part))]
        before = head[:start]
        constructor = re.fullmatch(r"(?:(?:explicit|constexpr|inline|virtual|(?:ALWAYS|NEVER)_INLINE\(\))\s+)*"
                                   r"(?:\w+\s*::\s*)*~?\s*\w+\s*", without_angles(before))
        result = not constructor and not re.search(r"\bvoid\b(?!\s*\*)", before)
        return templates, parameters, result


# int f(int a) const; but neither a variable (int a = f();) nor a deleted function
MEMBER_DECLARATION = re.compile(r"^(?!.*\)\s*=)(?!typedef\b|using\b|friend\b)[^=]*?[\w>=\]]\s*\(.*\)"
                                r"\s*(?:(?:const|noexcept|override|final)\s*)*$")


def documented(source):
    """the definitions of a file, outside of functions: classes, functions, and constants of
    namespaces. And the member functions that their class only declares."""
    code = re.sub(r"^[ \t]*#(?:.*\\\n)*.*", lambda m: blank(m.group()), source.code, flags=re.M)
    scopes, classes, head = [], [], 0
    for m in re.finditer(r"[{};]", code):
        # without a line before that is only the call of a macro, such as PD_EACH_VARIANT(PD_EXTERN)
        if call := re.match(r"\s*[A-Z][A-Z_]+\([A-Z_]+\)[ \t]*\n(?=\s*typedef\b)", code[head:m.start()]):
            head += call.end()
        text = code[head:m.start()]
        plain = " ".join(text.split())
        outside = all(s in ("namespace", "class") for s in scopes)
        constant = (outside and "class" not in scopes
                    and re.match(r"(?:template\s*<.*?>\s*)?(?:(?:static|inline)\s+)*(?:constexpr\b|using\s+\w+\s*=)", plain))
        if m.group() == "{":
            kind = "other"
            if not outside:
                pass
            elif re.search(r"\bnamespace\b|\bextern\s*$", plain):
                kind = "namespace"
            elif "=" in re.sub(r"<.*>", "", re.sub(r"\(.*\)|operator\s*\S*", "", plain)):
                kind = "constant" if constant else "other"
            elif (re.search(r"\)\s*(?:(?:const|noexcept|override|final)\s*|->[\w:<>*& ]+)*$", plain)
                  and not plain.startswith("typedef")):
                kind = "function"
            elif re.search(r"\b(?:struct|class|union|enum)\b", plain):
                kind = "class"
            if kind in ("function", "class", "constant"):
                yield Definition(source, kind, head, m.start(), code, classes)
            scopes.append(kind)
            if kind == "class":
                # not enum class, whose name follows both words
                named = re.search(r"\b(?:struct|class|union|enum)\s+(?!class\b|struct\b)(\w+)[^()]*$", without_angles(plain))
                classes = [*classes, named.group(1) if named else ""]
        elif m.group() == "}":
            if scopes and scopes.pop() == "class":
                classes = classes[:-1]
        elif constant and plain:
            yield Definition(source, "constant", head, m.start(), code, classes)
        elif scopes and scopes[-1] == "class" and outside and re.search(MEMBER_DECLARATION, plain):
            yield Definition(source, "declaration", head, m.start(), code, classes)
        head = m.end()


def has_comment(definition):
    return bool(re.match(r"///|/\*\*", definition.comment))


def described_in_class(definitions):
    """{signature: declaration} of the member functions with a comment at the declaration in
    their class. Then the definition outside of the class needs none."""
    return {s: d for d in definitions if d.kind == "declaration" and has_comment(d) and (s := d.signature())}


def missing_comments(source):
    """a /// or /** */ comment before every function, class, and constant of a namespace, but
    a specialisation of a class can do without, and so can what #else declares once more, and
    a member function outside of its class, if the declaration in the class has the comment"""
    seen, definitions = set(), list(documented(source))
    in_class = described_in_class(definitions)
    for d in definitions:
        if d.kind == "declaration" or d.kind == "function" and d.signature() in in_class:
            continue
        if d.member and d.kind == "function" or d.specialisation:
            continue
        declared = d.head.split("=")[0] if d.kind == "constant" else d.head
        if has_comment(d):
            seen.add(declared)
        elif declared not in seen:
            yield d.line, f"{d.kind} without a /// or /** */ comment: {d.head[:60]}"


def operations(text):
    """the words in the comments of OPERATIONS, whose text is this"""
    return {word for _, comment in Source(text).comments for word in re.findall(r"\w+", comment)}


def missing_member_comments(source, described=frozenset()):
    """a /// or /** */ comment before every member function, except those which are described elsewhere"""
    for d in documented(source):
        if (d.member and d.kind == "function" and not has_comment(d)
                and not described.intersection(re.findall(r"\b([a-z]\w*)\(", d.head)[:1])):
            yield d.line, f"member function without a /// or /** */ comment: {d.head[:60]}"


def tags(source):
    """@tparam, @param and @returns describe what the function or class has, and all of that.
    For a member function outside of its class, they can be at the declaration in the class."""
    definitions = list(documented(source))
    in_class = described_in_class(definitions)
    for d in definitions:
        if d.kind == "function" and not has_comment(d):
            d = in_class.get(d.signature(), d)
        elif d.kind == "declaration":
            continue
        if not has_comment(d):
            continue
        templates, parameters, result = d.parse()
        for tag, wanted in ("tparam", templates), ("param", parameters):
            found = [n for names in re.findall(rf"@{tag}\s+(\w+(?:,\s*\w+)*)", d.comment)
                     for n in re.split(r",\s*", names)]
            for n in wanted:
                if n not in found:
                    yield d.line, f"no @{tag} {n}"
            if d.kind in ("function", "declaration"):
                for n in found:
                    if n not in wanted:
                        yield d.line, f"@{tag} {n}: there is no such parameter"
        if d.kind in ("function", "declaration") and result != ("@returns" in d.comment):
            yield d.line, "no @returns" if result else "@returns, but the function returns nothing"


TEXT_RULES = {
    "block-comment": block_comments,
    "adjacent-if": adjacent_conditions,
    "class-blank-line": classes_without_blank_line,
    "define-blank-line": defines_without_blank_lines,
    "c-cast": c_casts,
    "c-header": c_headers,
    "numeric-static-cast": numeric_static_casts,
    "repeated-type": repeated_types,
    "long-line-comment": long_line_comments,
    "refilled": refilled,
    "file-top": file_top,
    "missing-comment": missing_comments,
    "missing-member-comment": missing_member_comments,
    "tags": tags,
}


# the rules which do not hold yet for the files of COMMENTS_TO_DO
DOCUMENTATION_RULES = {"long-line-comment", "file-top", "missing-comment", "missing-member-comment", "tags"}
# the SIMD backends: OPERATIONS describes the functions which several of them have, and a backend its own ones
OPERATIONS = "src/simd/pf_ops.h"
BACKENDS = re.compile(r"src/simd/pf_\w+_(f32|f64|impl)\.h")
# the text rules which hold only for include/ and src/
LIBRARY_RULES = {"repeated-type"} | DOCUMENTATION_RULES


def rules_of(file, described):
    """the TEXT_RULES in the form for this file. described: see missing_member_comments"""
    if file in C_FILES_OF_SRC:
        return {"refilled": refilled, "file-top": c_file_top, "missing-comment": missing_comments, "tags": tags}
    if file == name(PUBLIC_HPP):
        return TEXT_RULES | {"file-top": public_file_top}
    if BACKENDS.fullmatch(file):
        return TEXT_RULES | {"missing-member-comment": lambda source: missing_member_comments(source, described)}
    return TEXT_RULES


def text_findings(text, without=frozenset(), rules=TEXT_RULES):
    source = Source(text)
    return sorted((line, rule, message) for rule, check in rules.items() if rule not in without
                  for line, message in check(source))


# pieces of code, and the rules that must find something in them
TEXT_FIXTURES = [
    ("/** one */\nint a;\n/*\n" + 10 * "two\n" + "*/\n", []),
    ("/*\n" + 4 * "two\n" + "*/\n", ["block-comment"]),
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
    ("/**\n| a | b |\n|---|:-:|\n| c | d |\n- e;\n- f - g, h-i\n*/\n/// |  A |  | |\nint a; // x; - y\n", []),
    ("/**\n| a | b | |---|---| | c | d |\n*/\n", ["refilled"]),
    ("/// - a; - b\n/// - a\n///   and - c. - d\n", ["refilled"]),
]

# the same for the DOCUMENTATION_RULES, which TEXT_FIXTURES does not test
TOP = "// Copyright (c) 2026 A\n// SPDX-License-Identifier: NCL\n\n/**\n@file\n@brief A.\n*/\n\n"
DOCUMENTATION_FIXTURES = [
    (TOP + "int a;\n", []),
    ("// Copyright (c) 2026 A\nint a;\n", ["file-top"]),
    (TOP.replace("SPDX", "SPD").replace("@brief ", ""), 2 * ["file-top"]),
    (TOP + 13 * "/// a\n", ["long-line-comment"]),
    (TOP + 12 * "// a\n", []),
    (TOP + "void f() {}\n", ["missing-comment"]),
    (TOP + "// F\nvoid f() {}\n/// G\n\nvoid g() {}\n", 2 * ["missing-comment"]),
    (TOP + "namespace {\nconstexpr int a = 1;\nusing B = int;\n\nstruct S {\n  void f() const {}\n};\n}\n",
     3 * ["missing-comment"] + ["missing-member-comment"]),
    (TOP + "#if A\n/// F\nvoid f() {}\n/// B\nconstexpr int b = 1;\n#else\nvoid f() {}\nconstexpr int b = 2;\n"
     "constexpr int c = 2;\n#endif\n", ["missing-comment"]),
    (TOP + "/// F\n#if A\nALWAYS_INLINE(void) f() { if (a) { g(); } }\n#endif\n", ["missing-comment"]),
    (TOP + "/// F\n/// @param x  a\nALWAYS_INLINE(int) f(int x) { return x; }\n", ["tags"]),
    (TOP + "/// F\n/// @returns a\nstatic void PF_VNAME(f)(void) {}\n", ["tags"]),
    (TOP + "/// F\n/// @param x, z  a\ntemplate <class L, int N> void f(const T<L, N>* x, int y = 1) {}\n", 4 * ["tags"]),
    (TOP + "/**\nF\n@tparam L  a\n@tparam N  b\n@param x, y  c\n@returns d\n*/\n"
     "template <class L, class... N>\nNEVER_INLINE(const T<L, 1>*)\nf([[maybe_unused]] const A<B, C>& x, int (*)(), N... y) "
     "noexcept\n{}\n", []),
    (TOP + "/// S\n/// @tparam L  a\ntemplate <class L, class = void> struct S\n{\n"
     "  /// X\n  /// @param a  b\n  S(int a) : a(a), b{} {}\n  int a;\n"
     "  /// Y\n  /// @returns a\n  constexpr operator int() const { return a; }\n};\n\n"
     "template <class L> struct S<L, int> {};\n", []),
    (TOP + "/// S\ntemplate <class L> struct S {};\n", ["tags"]),
    # constructors and destructors return nothing
    (TOP + "/// S\nstruct S\n{\n  /// @param a  b\n  ALWAYS_INLINE() S(int a) : a(a) {}\n"
     "  /// C\n  explicit NEVER_INLINE() S() {}\n  /// D\n  ALWAYS_INLINE() ~S() {}\n  /// F\n  ALWAYS_INLINE(int) f() {}\n};\n",
     ["tags"]),
    (TOP + "/// C\n/// @tparam T  a\n/// @param a  b\ntemplate <class T> inline S<T>::S(int a) : a(a) {}\n"
     "/// D\n/// @tparam T  a\ntemplate <class T> inline a::S<T>::~S() {}\n"
     "/// F\n/// @tparam T  a\ntemplate <class T> inline S<T> S<T>::f() {}\n", ["tags"]),
    # references and pointers to arrays, pointers to functions
    (TOP + "/// F\n/// @param a, b, c, d, e  f\nvoid f(const int (&a)[N], const Reg (&b)[Count][L::n], int (*c)[4], "
     "int d[L::n], int (*e)(int, int)) {}\n", []),
    (TOP + "/// F\n/// @param b  c\nvoid f(const int (&a)[N]) {}\n", 2 * ["tags"]),
    # a function outside of its class: the comment is there or in the class
    (TOP + "/// S\n/// @tparam T  a\ntemplate <class T> class S\n{\npublic:\n  using V = int;\n"
     "  /// C\n  /// @param n  a\n  explicit S(int n = 4);\n"
     "  /** F\n      @param x, y  a\n      @returns b */\n  V f(const V* x, int y = f(1, 2)) const;\n};\n\n"
     "template <class T> S<T>::S(int n) : n(n) {}\n"
     "template <class T>\ninline typename S<T>::V S<T>::f(const typename S<T>::V* x, int z) const\n{\n}\n", []),
    (TOP + "/// S\nclass S\n{\n  /// F\n  int f(int x);\n  int g(int x);\n  /// H\n  void h(int x);\n};\n\n"
     "int S::f(int x) {}\nint S::g(int x) {}\nvoid S::h(float x) {}\nvoid T::h(int x) {}\n",
     2 * ["tags"] + 3 * ["missing-comment"]),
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
/// @param fixture  no parameter
inline void fixture_documentation_{n}() {{}}
struct FixtureOwner{n}
{{
  ~FixtureOwner{n}() {{}}
}};
"""
BAD_CODE_FINDINGS = sorted(
    ["modernize-use-using"] + 2 * ["readability-identifier-naming"]
    # the C cast, the functional cast to a pointer; the cast in the macro
    + 2 * [C_CAST] + ["cppcoreguidelines-pro-type-cstyle-cast"]
    + ["cppcoreguidelines-special-member-functions", "clang-diagnostic-documentation"])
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
    files = {Path(e["directory"], e["file"]).resolve() for e in json.loads(database.read_text(encoding="utf-8"))}
    files = sorted(f for f in files if SOURCE.fullmatch(name(f)))
    if not files:
        sys.exit(f"{database} has no C++ source of src/")
    return files


def has_dispatch(build):
    """whether the library of this build chooses a SIMD variant at run time (PFFFT_DISPATCH)"""
    return "-DPFFFT_DISPATCH" in (build / "compile_commands.json").read_text(encoding="utf-8")


def tidy(build, sources, *options):
    """clang-tidy on each source, side by side: the results"""
    with ThreadPoolExecutor(os.cpu_count()) as pool:
        return list(pool.map(lambda s: run(["clang-tidy", "--quiet", "-p", build, "--extra-arg=-Wdocumentation", *options, s]), sources))


def tidy_findings(output):
    """{(path, line, column, rule, message)}"""
    return {(Path(os.path.normpath(path)), int(line), int(column), rule, message)
            for path, line, column, message, rule in FINDING.findall(output)}


def header_flags(path):
    """the flags for a file which no source of the build is"""
    flags = ["-x", "c++", "-std=c++17", f"-I{ROOT / 'include' / 'pffft'}", f"-I{ROOT / 'include'}"]
    if path == PUBLIC_HPP:  # both precisions
        flags += ["-DPFFFT_ENABLE_FLOAT", "-DPFFFT_ENABLE_DOUBLE"]
    if platform.machine() in ("x86_64", "AMD64"):  # as the variants for AVX2: a build for SSE leaves out some code
        flags += ["-march=x86-64-v3"]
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


def is_finding(path, line, column, rule, message, text_lines):
    """whether a finding of clang-tidy breaks a rule of this project"""
    if PARAM_GROUP.match(message):
        return False
    if rule in HPP_ONLY:
        return path.suffix == ".hpp" and is_in_src(path)
    if rule == C_CAST:
        # clang-tidy calls float(x) a C cast too, which is the form that we want
        return not re.match(rf"{NUMERIC}\s*[({{]", text_lines[line - 1][column - 1:])
    return True


def tidy_public_header():
    """clang-tidy on pffft.hpp by itself: the result"""
    return run(["clang-tidy", "--quiet", PUBLIC_HPP, "--", *header_flags(PUBLIC_HPP)])


def check(build, sources, files, everything):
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
    lines_of, bad = {}, []
    for path, line, column, rule, message in sorted(findings):
        if path not in lines_of:
            lines_of[path] = path.read_text(encoding="utf-8").split("\n")
        if is_finding(path, line, column, rule, message, lines_of[path]):
            bad.append(f"{name(path)}:{line}:{column}: {message} [{rule}]")
    print("".join(f"{b}\n" for b in [*broken, *bad]), end="")
    print(f"clang-tidy: {'FAILED' if bad or broken else 'nothing to report'}")
    ok = ok and not bad and not broken

    others = other_files()
    without = {f: LIBRARY_RULES for f in others}
    if not everything:
        without |= {ROOT / f: DOCUMENTATION_RULES for f in COMMENTS_TO_DO}
    described = operations((ROOT / OPERATIONS).read_text(encoding="utf-8"))
    texts = [*files, *(ROOT / f for f in C_FILES_OF_SRC), *others]
    bad = [f"{name(f)}:{line}: {message} [{rule}]" for f in texts
           for line, rule, message in text_findings(f.read_text(encoding="utf-8"), without.get(f, frozenset()),
                                                    rules_of(name(f), described))]
    print("".join(f"{b}\n" for b in bad), end="")
    print(f"rules of our own: {'FAILED' if bad else 'nothing to report'} ({len(texts)} files)")
    ok = ok and not bad
    gone = [f for f in COMMENTS_TO_DO if ROOT / f not in texts]
    if gone:
        print(f"COMMENTS_TO_DO names files which are not checked: {gone}")
        ok = False

    own = [f for f in files if f.suffix in (".hpp", ".cpp")]
    return check_includes(build, own) and ok


def self_test(build, sources, files):
    ok = True
    fixtures = [(code, rules, DOCUMENTATION_RULES) for code, rules in TEXT_FIXTURES]
    fixtures += [(code, rules, LIBRARY_RULES - DOCUMENTATION_RULES) for code, rules in DOCUMENTATION_FIXTURES]
    for code, rules, without in fixtures:
        found = [rule for _, rule, _ in text_findings(code, without)]
        if found != rules:
            print(f"self-test: found {found}, not {rules}, in:\n{code}")
            ok = False
    backend = TOP + "/// S\nstruct S\n{\n  ALWAYS_INLINE(int) add(int a) {}\n  ALWAYS_INLINE(int) idx(int a) {}\n};\n"
    described = operations("// ALWAYS_INLINE, a\n//   add(a)  a sum\nint idx;\n")
    found = [message for _, _, message in text_findings(backend, rules=rules_of("src/simd/pf_a_f32.h", described))]
    if len(found) != 1 or "idx" not in found[0]:
        print(f"self-test: a function that {OPERATIONS} does not describe: found {found}")
        ok = False
    c_top = TOP.replace("// C", "/* C").replace("// S", "   S").replace("NCL\n", "NCL */\n")
    for text, rules in ((c_top + "/** F */\nvoid f(void) {}\n", []), (TOP + "p = (float *)q; /* a */\n", ["file-top"]),
                        (c_top + "/* F */\nstatic int f(int a)\n{\n}\n/** S */\ntypedef struct M(s) {\n  int a;\n} M(s);\nvoid g(void)\n{\n}\n", 2 * ["missing-comment"]),
                        (c_top + "/** F\n    @param a  b */\nint f(int a)\n{\n}\n", ["tags"])):
        found = [rule for _, rule, _ in text_findings(text, rules=rules_of("src/pf_concat.h", frozenset()))]
        if found != rules:
            print(f"self-test: found {found}, not {rules}, in the C file:\n{text}")
            ok = False
    licence = c_top.replace("SPDX-License-Identifier: NCL", "Redistribution and use")
    for text, rules in (licence, []), (c_top, ["file-top"]):
        found = [rule for _, rule, _ in text_findings(text, rules=rules_of(name(PUBLIC_HPP), frozenset()))]
        if found != rules:
            print(f"self-test: found {found}, not {rules}, in the public header:\n{text}")
            ok = False
    for rule in TEXT_RULES:
        if not any(rule in rules for _, rules, _ in fixtures):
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
            for path, line, column, rule, message in tidy_findings(result.stdout):
                if path in lengths and line > lengths[path]:
                    # the lines of the file as clang-tidy read it: here only the bad code counts
                    bad_lines = BAD_CODE.format(n=headers.index(path)).split("\n")
                    text_lines = [""] * lengths[path] + bad_lines
                    if is_finding(path, line, column, rule, message, text_lines):
                        found.setdefault(path, {}).setdefault(source, []).append(rule)

    for header in headers:
        if name(header) == DISPATCH_HEADER and not has_dispatch(build):
            print(f"self-test: {DISPATCH_HEADER}: skipped, this build has no runtime dispatch")
            if header in found:
                print("self-test: but a source of this build includes it")
                ok = False
        elif header not in found:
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
    p.add_argument("--all", action="store_true", help="check the comments of the files of COMMENTS_TO_DO too")
    args = p.parse_args()

    # Apple's compiler finds the SDK by itself, clang-tidy does not
    if sys.platform == "darwin" and "SDKROOT" not in os.environ:
        os.environ["SDKROOT"] = run(["xcrun", "--show-sdk-path"]).stdout.strip()

    check_versions()
    build = args.build.resolve()
    sources = included_sources(build)
    files = cxx_files()
    ok = self_test(build, sources, files) if args.self_test else check(build, sources, files, args.all)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
