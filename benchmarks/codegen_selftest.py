"""The self-test of codegen.py: small sources that it compiles in pairs, what
diff must report of each pair, and the names that symbols.py must give a few
C++ and cloned symbols. codegen.py selftest --cc CC runs it."""
from __future__ import annotations

import io
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import symbols  # noqa: E402 (next to this file)
from codegen import COMPARED, SUMMARY, Error, compare, object_format  # noqa: E402

OWN_ALIGNMENT = ("const float s[8] __attribute__((aligned(64))) = {1, 2, 3, 4, 5, 6, 7, 8};\nconst float t[12] = {1, 2, 3, 4};\n"
                 "const float v[16] %s = {8, 7, 6, 5, 4, 3, 2, 1};\nconst float w[12] = {5, 6, 7, 8};\n"
                 "const float x[8] __attribute__((aligned(64))) = {4, 3, 2, 1, 8, 7, 6, 5};\nint f(void) { return 0; }\n")
RELATIVE_TABLE = ("__asm__(\".pushsection .rodata\\n.p2align 3\\n\"\n"
                  "        \".type t.rel, %%object\\nt.rel: .long .Lv1-t.rel, .Lv2-t.rel\\n.size t.rel, 8\\n\"\n"
                  "        \".Lv1: .long 0, 0x%s00000\\n.Lv2: .long 0, 0x%s00000\\n.popsection\");\n"
                  "extern const int t[] __asm__(\"t.rel\") __attribute__((visibility(\"hidden\")));\n"
                  "double g(int i) { return *(const double *)((const char *)t + t[i & 1]); }\n")
JUMP_TABLE = ("extern int e(int);\nint f(int i, int x) {\n"
              "  static const void *const t[] = {&&a, &&b, &&c, &&d, &&e, &&f, %s};\n  goto *t[i & 7];\n"
              "a: return e(x + 1) * 3;\nb: return e(x + 5) - 1;\nc: return e(x ^ 9) + 7;\nd: return e(x * 3) ^ 1;\n"
              "e: return e(x - 4) * 5;\nf: return e(x + 8) - 9;\ng: return e(x | 6) + 3;\nh: return e(x & 7) ^ 5;\n}\n")
# name: (source A, source B, what a FAIL line must say, or None: identical)
FIXTURES = {
    # one source twice: a table of constants
    "same": ("static const double one = 1.0, two = 2.0;\n"
             "static const double *const tab[] = {&one, &two};\n"
             "double g(int i) { return *tab[i & 1]; }\n",) * 2 + (None,),
    # a value in a table of constants (as of twiddles)
    "constant": ("static const float k[4] = {0.1f, 0.2f, 0.3f, 0.4f};\n"
                 "float f(int i) { return k[i & 3]; }\n",
                 "static const float k[4] = {0.1f, 0.2f, 0.7f, 0.4f};\n"
                 "float f(int i) { return k[i & 3]; }\n", "f: same code, other data"),
    # the table's bytes are the same; only what its pointers point to differs
    "table": ("static const double one = 1.0, two = 2.0;\n"
              "static const double *const tab[] = {&one, &two};\n"
              "double g(int i) { return *tab[i & 1]; }\n",
              "static const double one = 1.0, two = 2.0;\n"
              "static const double *const tab[] = {&two, &one};\n"
              "double g(int i) { return *tab[i & 1]; }\n", "g: same code, other data"),
    # the same as Clang 21 writes it for AArch64, by an assembler statement: a
    # table t.rel of the distances from its start; the constants that it points
    # to trade places, its bytes stay
    "relative-table": (RELATIVE_TABLE % ("3ff", "400"), RELATIVE_TABLE % ("400", "3ff"), "g: same code, other data"),
    # an alignment attribute lost: the same loads, the table aligned to less
    "alignment": ("static const float t[16] __attribute__((aligned(64))) = {1, 2, 3, 4, 5, 6, 7, 8};\n"
                  "float h(int i) { return t[i & 15]; }\n",
                  "static const float t[16] = {1, 2, 3, 4, 5, 6, 7, 8};\n"
                  "float h(int i) { return t[i & 15]; }\n", "h: same code, other data"),
    # the same for one table of two: the other one keeps the section's
    # alignment, and only the table's address tells
    "own-alignment": (OWN_ALIGNMENT % "__attribute__((aligned(64)))", OWN_ALIGNMENT % "",
                      "data object v: "),
    # another callee of a tail call, in the first function of the section
    # (on 32-bit Arm, a Thumb function's odd address must not hide it)
    "callee": ("extern int h1(int); extern int h2(int);\nint w(int x) { return h1(x); }\n",
               "extern int h1(int); extern int h2(int);\nint w(int x) { return h2(x); }\n",
               "w: same code, other data"),
    # the same, where the names differ in what reads like an alignment
    "callee-align": ("extern int p_align16(int); extern int p_align32(int);\nint w(int x) { return p_align16(x); }\n",
                     "extern int p_align16(int); extern int p_align32(int);\nint w(int x) { return p_align32(x); }\n",
                     "w: same code, other data"),
    # another immediate in an instruction whose address a relocation fills
    # (x86: movl $1, x(%rip))
    "store": ("int x;\nvoid f(void) { x = 1; }\n", "int x;\nvoid f(void) { x = 2; }\n", "f: code differs"),
    # another offset from the same symbol, which 32-bit Arm and x86 keep in
    # the bits that the relocation fills
    "addend": ("extern int y[8];\nint *f(void) { return &y[3]; }\n",
               "extern int y[8];\nint *f(void) { return &y[4]; }\n", "fix: f: "),
    # two functions trade places in a table of pointers, which the compiler
    # addresses by their section: their order and code stay
    "function-table": ("__attribute__((noinline)) static int p(void) { return 1; }\n"
                       "__attribute__((noinline)) static int q(void) { return 2; }\n"
                       "int r(void) { return p() + 2 * q(); }\nint (*const tab[2])(void) = {p, q};\n",
                       "__attribute__((noinline)) static int p(void) { return 1; }\n"
                       "__attribute__((noinline)) static int q(void) { return 2; }\n"
                       "int r(void) { return p() + 2 * q(); }\nint (*const tab[2])(void) = {q, p};\n",
                       "data object tab: differs"),
    # the last two targets of a table of labels, as a switch has, trade places
    "jump-table": (JUMP_TABLE % "&&g, &&h", JUMP_TABLE % "&&h, &&g", "fix: f: "),
    # a function that only A has
    "missing": ("int p(int x) { return x + 1; }\nint q(int x) { return x * 3; }\n",
                "int p(int x) { return x + 1; }\n", "function q: only in A"),
    # nothing to compare: the comparison must not pass for want of functions
    "empty": ("extern int unused;\n", "extern int unused;\n", "no function compared"),
}
# a vector type aligned to 16 bytes, as pffft's AVX backends declare v4sf,
# against the same type with its natural alignment of 32: vmovups becomes
# vmovaps, which faults on the buffers aligned to 16 that pffft accepts
VECTOR_ALIGN = ("typedef float v __attribute__((vector_size(32), aligned(16)));\n"
                "void h(v *p, const v *q) { p[0] = q[0] + q[1]; }\n",
                "typedef float v __attribute__((vector_size(32)));\n"
                "void h(v *p, const v *q) { p[0] = q[0] + q[1]; }\n", "h: code differs")
# two lanes of a vector of 64 bytes trade places: the last two of a shuffle's
# index (x86-64 with AVX-512), whose first 16 bytes stay. The scalar of h can
# come out of the middle of the constant k, which must stay one constant.
_WIDE = ("typedef double v __attribute__((vector_size(64)));\ntypedef float w __attribute__((vector_size(64)));\n"
         "v k(v a) { return a * (v){1, 2, 3, 4, 5, 6, 7, %d}; }\ndouble h(double x) { return x * 3.0; }\n"
         "w f(w a) { return __builtin_shufflevector(a, a, 3, 9, 4, 1, 12, 7, 15, 2, 0, 5, 11, 6, 8, 13, %s); }\n")
WIDE = (_WIDE % (8, "10, 14"), _WIDE % (8, "14, 10"), "f: same code, other data")
WIDE_LAST = (_WIDE % (8, "10, 14"), _WIDE % (9, "10, 14"), "k: same code, other data")
# the end of a long string behind a table of pointers, which the first 16
# bytes do not tell
_STRINGS = ("%sconst char *const tab[2] = {\"one string that is long: %s\", \"two strings that are long: Y\"};\n"
           "%s\n")
_STRING_OF = "const char *f(int i) { return tab[i & 1]; }"
STRING_TABLE = (_STRINGS % ("static ", "X", _STRING_OF), _STRINGS % ("static ", "Z", _STRING_OF),
                "f: same code, other data")
STRING_GLOBAL = (_STRINGS % ("", "X", "int f(void) { return 0; }"), _STRINGS % ("", "Z", "int f(void) { return 0; }"),
                 "data object tab: differs")
# GCC takes the scalar of f from the vector of g, where the first lane has it:
# another lane is other data of g alone
SHARED = ("typedef float v __attribute__((vector_size(16)));\nfloat f(float x) { return x * 14.0f; }\n"
          "v g(v a) { return a * (v){14, %d, 13, 23}; }\n")
SHARED = (SHARED % 24, SHARED % 25, "g: same code, other data")
# GCC takes the 16 bytes of f from the 32 of another function that has them:
# another section, the same constant
_HALF = ("typedef double v __attribute__((vector_size(16)));\ntypedef double w __attribute__((vector_size(32)));\n"
         "void f(v *x) { *x = *x * (v){3, 4}; }\n%s")
SHARED_HALF = (_HALF % "", _HALF % "__attribute__((noinline, used)) static void more(w *x) { *x = *x * (w){1, 2, 3, 4}; }\n",
               None)
# f loads 16 bytes into a register of 32: the constant after them is another
# function's
_INSERT = ("typedef float v __attribute__((vector_size(16)));\ntypedef float w __attribute__((vector_size(32)));\n"
           "w f(w a) { return __builtin_ia32_vinsertf128_ps256(a, (v){9, 8, 7, 6}, 1); }\n%s")
INSERT = (_INSERT % "", _INSERT % "__attribute__((noinline, used)) static void more(v *x) { *x = *x * (v){1, 2, 3, 4}; }\n",
          None)
# a function takes another global variable, which GCC reaches by the same
# distance from the first one: for review
_PLACES = "%s int t%s, %s%s, %s%s;\nint f(void) { return t * 3 + %s; }\n"
PLACES = {name: (_PLACES % (tls, one, "u", two, "v", two, "u"), _PLACES % (tls, one, "v", two, "u", two, "v"), "f: ")
          for name, tls, one, two in (("places", "", "", ""), ("places-data", "", " = 1", " = 2"),
                                      ("places-tls", "__thread", " = 1", " = 2"))}
# the same for static variables, whose addresses other functions give away
_STATICS = ("static int t = 1, %s = 2, %s = 2;\nint f(void) { return t * 3 + %s; }\nint *g(void) { return &u; }\n"
            "int *h(void) { return &v; }\nvoid s(int x) { t = x; }\n")
STATICS = (_STATICS % ("u", "v", "u"), _STATICS % ("v", "u", "v"), "fix: f: ")
# a function that keeps other registers than usual for its caller, against one
# that does not: c is called, d is defined, both with the same code
_VARIANT = ("void c(void);\nvoid d(void) { __asm__ volatile(\"nop\"); }\nvoid f(void) { c(); c(); }\n"
            "__asm__(\"%s %s\");\n")
VARIANTS = {"__aarch64__": ".variant_pcs", "__riscv": ".variant_cc"}
# one more static function, with a table, a switch and strings of its own. The
# others stay what they were, though it moves their constants, gives the
# compiler's constants other numbers and raises the alignment of a section.
# Nothing may fail, neither if it comes nor if it goes.
# (Newer Clangs make k's table one of distances without a name.)
_UNRELATED = ("extern int e(const char *);\n%s"
              "const char *f(void) { return \"NEON\"; }\n"
              "int g(int i, int x) {\n"
              "  switch (i) { case 0: return e(\"zero\"); case 1: return x * 3; case 2: return e(\"two\") - x;\n"
              "  case 3: return x ^ 5; case 4: return e(\"four, of more than 16 bytes\") + 7; case 5: return x | 9; }\n"
              "  return 0;\n}\n"
              "int h(unsigned i) { static const int t[7] = {3, 1, 4, 1, 5, 9, 2}; return i < 7 ? t[i] : 8; }\n"
              "#if !defined __clang__ || __clang_major__ < 19\nconst char *k(int i) {\n"
              "  switch (i) { case 0: return \"a\"; case 1: return \"b\"; case 2: return \"c\"; case 3: return \"d\"; }\n"
              "  return \"none\";\n}\n#endif\n"
              "double m(double x) { return x * 1.2345678 + 3.0; }\n")
_MORE = ("__attribute__((noinline, used)) static int more(int i, int j) {\n"
         "  static const float t[5] %s = {1, 2, 3, 4, 5};\n"
         "  switch (i) {\n  case 0: return e(\"NEW\"); case 1: return (int)t[j]; case 2: return e(\"another\") - j;\n"
         "  case 3: return j * 5; case 4: return e(\"a third, longer than 16 bytes\") + 7; case 5: return j ^ 77; }\n"
         "  switch (j) {\n  case 0: return 17; case 1: return 4; case 2: return 99; case 3: return 1; case 4: return 70; }\n"
         "  return e(\"4th\") + e(\"5th\");\n}\n")
UNRELATED = (_UNRELATED % "", _UNRELATED % _MORE % "__attribute__((aligned(32)))", None)
UNRELATED_GONE = (_UNRELATED % _MORE % "", _UNRELATED % "", None)
# one instruction of x86 encoded in two ways, which llvm-objdump prints the same
ENCODING = ("void f(void) { __asm__ volatile(\".byte 0x89, 0xc3\" ::: \"ebx\"); }\n",
            "void f(void) { __asm__ volatile(\".byte 0x8b, 0xd8\" ::: \"ebx\"); }\n", "the same text, other bytes")
# four and eight lanes (x86-64 alone has eight). LANES[0]: two files, as
# before, with the interface's function in the one for four lanes, which calls
# the other one's. LANES[1]: the same in one file. The function called is
# local there. Nothing else may differ
_LANES = ("namespace {\nstruct SimdBackend {};\ntemplate <class B, int N> struct Layout {};\n"
          "template <class L> struct Cplx;\ntemplate <int N> struct Cplx<Layout<SimdBackend, N>> {\n"
          "  template <int F> __attribute__((noinline)) static int k(int x) { return (x ^ F) * (N + 5) + N; }\n"
          "};\ntemplate <int N> using Lanes = Cplx<Layout<SimdBackend, N>>;\n}\n")
_LANES_API = ("extern \"C\" int pffft_zreorder(int x) { return %s(x + 4); }\n"
              "extern \"C\" int pffft_transform(int x) { return Lanes<4>::k<0>(x) + 4; }\n")
_LANES_USE = "extern \"C\" int f(int x) { return %s; }\n"
_LANES_ONE = ("namespace { template <int N> struct Api {\n"
              "  __attribute__((always_inline)) static inline int zreorder(int x) { return Lanes<%d>::k<0>(x) + N; } };\n"
              "template <auto F, class... A> __attribute__((noinline, used)) auto out_of_line(A... a) { return F(a...); } }\n")
LANES = ({"fix.cpp": _LANES + "extern \"C\" __attribute__((visibility(\"hidden\"))) int pffft_eight_zreorder(int);\n"
          + _LANES_API % "pffft_eight_zreorder",
          "fix_eight.cpp": _LANES + "extern \"C\" __attribute__((visibility(\"hidden\"))) int pffft_eight_zreorder(int x) {\n"
          "  return Lanes<8>::k<0>(x) + 8; }\n"},
         _LANES + _LANES_ONE % 8 + _LANES_API % "out_of_line<Api<8>::zreorder>", "name Api<8>::zreorder: global")
# the same, but a function for eight lanes calls the kernel for four
LANES_MIXED = (LANES[0], _LANES + _LANES_ONE % 4 + _LANES_API % "out_of_line<Api<8>::zreorder>"
               + _LANES_USE % "Lanes<8>::k<0>(x)",
               "Api<8>::zreorder: ")
# a kernel for four lanes goes: the one for eight must not take its place
_LANES_BOTH = _LANES + _LANES_USE % "Lanes<4>::k<0>(x) ^ Lanes<8>::k<0>(x + 1)"
LANES_FOUR = (_LANES_BOTH, _LANES + _LANES_USE % "Lanes<8>::k<0>(x + 1) + 3", "function k<0>: only in A")
# a function for eight lanes calls the kernel for four. At level 2: the code has
# as many instructions, and the assembler resolves the call without a relocation
_LANES_CALL = _LANES + ("extern \"C\" int f(int x) { return Lanes<%d>::k<0>(x) + 8; }\n"
                        "extern \"C\" int g(int x) { return Lanes<4>::k<0>(x) ^ Lanes<8>::k<0>(x + 1); }\n")
LANES_CALL = (_LANES_CALL % 8, _LANES_CALL % 4, "f: ")
# all functions for eight lanes go, and all are local
LANES_LOST = (_LANES_BOTH, _LANES + _LANES_USE % "Lanes<4>::k<0>(x) + 3", "eight lanes: only in A")
# a call to another function of the object, at level 2 too
_CALLS = ("__attribute__((noinline, used)) static int k(int x) { return x * 3 + 1; }\n"
          "__attribute__((noinline, used)) static int l(int x) { return (x ^ 5) - 2; }\n"
          "int f(int x) { return %s(x) + 8; }\n")
OTHER_CALL = (_CALLS % "k", _CALLS % "l", "f: ")
# the same where the function calls both of them on both sides, and its code
# differs also in a number: for review
_CALLS_BOTH = _CALLS.replace("%s(x) + 8", "k(x) + (l(x + 1) ^ %s(x + %d))")
OTHER_CALL_OF_TWO = (_CALLS_BOTH % ("k", 2), _CALLS_BOTH % ("l", 3), "calls of k: 2 -> 1")
# two calls exchanged, and the code differs also in a number: for review
_CALL_ORDER = _CALLS.replace("%s(x) + 8", "%s(x) + (%s(x + 1) ^ %d)")
CALL_ORDER = (_CALL_ORDER % ("k", "l", 2), _CALL_ORDER % ("l", "k", 3), "the same calls in another order")
# a local function that is inlined on one side: for review, no other data, where
# the assembler resolves the call
_HELPER = "%s static int k(int x) { return x * 3 + 1; }\nint f(int x) { return k(x) ^ 8; }\n"
HELPER = (_HELPER % "__attribute__((noinline))", _HELPER % "inline", "it calls k, only on one side")
# another target of a branch inside a function (on RISC-V, each branch has a
# relocation): the machine's macro, a branch, an instruction
BRANCH = ("int f(int x) {\n  __asm__ volatile(\"%s 1f\\n%s\\n1: %s\\n2:\" : \"+r\"(x) :: \"cc\");\n  return x;\n}\n",
          "int f(int x) {\n  __asm__ volatile(\"%s 2f\\n%s\\n1: %s\\n2:\" : \"+r\"(x) :: \"cc\");\n  return x;\n}\n")
BRANCHES = {"__x86_64__": ("jz", "incl %0"), "__aarch64__": ("cbz %w0,", "add %w0, %w0, #1"),
            "__arm__": ("beq", "adds %0, %0, #1"), "__powerpc64__": ("beq 0,", "addi %0, %0, 1"),
            "__riscv": ("beqz %0,", "addi %0, %0, 1")}
# two functions in the other order: their constants move within their
# section, none changes: for review, not other data
ORDER = ("double f(double x) { return x * 1.5; }\ndouble g(double x) { return x + 2.0; }\n",
         "double g(double x) { return x + 2.0; }\ndouble f(double x) { return x * 1.5; }\n", None)
# two functions that load an address from the TOC of 64-bit PowerPC, in the
# other order: their entries trade places, and the entry after each is
# another (data near the functions' own, not other data)
TOC = ("extern int x, y;\nint *f(void) { return &x; }\nint *g(void) { return &y; }\n",
       "extern int x, y;\nint *g(void) { return &y; }\nint *f(void) { return &x; }\n", None)
# a function and the same with a no-op at its start, which moves every
# branch inside it: identical but for the padding (an assembler statement on
# both sides, so that the compiler sees the same code)
PADDING = ("int f(const int *p, int n) {\n  __asm__ volatile(\"\");\n  int s = 0;\n"
           "  for (int i = 0; i < n; i++) if (p[i] > 3) s += p[i]; else s ^= i;\n  return s;\n}\n",
           "int f(const int *p, int n) {\n  __asm__ volatile(\"nop\");\n  int s = 0;\n"
           "  for (int i = 0; i < n; i++) if (p[i] > 3) s += p[i]; else s ^= i;\n  return s;\n}\n", None)
# the same loop with another operation: accepted at level 2, and its length
# measured (a branch whose target a relocation gives, as on RISC-V, too;
# not in WebAssembly, whose branches name blocks, not addresses)
LOOP = ("void f(int *p, const int *q, int n) { for (int i = 0; i < n; i++) p[i] += q[i]; }\n",
        "void f(int *p, const int *q, int n) { for (int i = 0; i < n; i++) p[i] ^= q[i]; }\n", None)
# a function that loads a constant (AArch64: adrp, its page by relocation)
# after another of either size: on one side its page starts in the other
# function, on the other side 4 KiB further in it, which llvm-objdump names in
# the adrp's operand (<operator>> and <operator>>+0x1000: a C++ name with a >
# in it, and an offset after it). The other function differs, f must not.
_PAGE = ("struct s { int v; };\n"
         "__attribute__((noinline)) bool operator>(s a, s b) {\n"
         "  __asm__ volatile(\".rept %d\\nadd x9, x9, #1\\n.endr\" ::: \"x9\");\n  return a.v > b.v;\n}\n"
         "extern \"C\" double f(double x) { return x * 1.2345678; }\n")
ADRP_PAGE = (_PAGE % 750, _PAGE % 1050, "operator>: code differs")
# two functions and two arrays in the other order: WebAssembly calls a
# function by its number in the object and loads from an address in the
# object's data; f uses the same ones on both sides
NUMBERS = ("int u[4] = {1, 2, 3, 4}, v[4] = {5, 6, 7, 8};\n"
           "__attribute__((noinline)) int p(int x) { return x * u[x & 3]; }\n"
           "__attribute__((noinline)) int q(int x) { return x ^ v[x & 3]; }\n"
           "int f(int x) { return p(x) + q(x + 1) + v[1]; }\n",
           "int v[4] = {5, 6, 7, 8}, u[4] = {1, 2, 3, 4};\n"
           "__attribute__((noinline)) int q(int x) { return x ^ v[x & 3]; }\n"
           "__attribute__((noinline)) int p(int x) { return x * u[x & 3]; }\n"
           "int f(int x) { return p(x) + q(x + 1) + v[1]; }\n", None)
# what the numbers are left out for must not hide: another function, another
# array, both external, so that the relocation's name alone tells them apart
OTHER_CALLEE = ("extern int p(int), q(int);\nint f(int x) { return p(x) + 1; }\n",
                "extern int p(int), q(int);\nint f(int x) { return q(x) + 1; }\n", "f: same code, other data")
OTHER_ARRAY = ("extern int u[4], v[4];\nint f(int i) { return u[i]; }\n",
               "extern int u[4], v[4];\nint f(int i) { return v[i]; }\n", "f: same code, other data")
# a double in a literal pool of 32-bit Arm, which the code holds as .word
# lines: at level 2, the code that differs (another operation) must not hide
# the changed constant
LITERAL_POOL = ("double f(double x) { return x * 1.2345678; }\n",
                "double f(double x) { return x / 1.2345679; }\n", "f: code differs")
# 32-bit Arm, whose calls and jumps llvm-objdump prints with the distance too:
# the function l between k and its callers grows, and no other function differs
_DISTANCE = ("__attribute__((noinline, used)) static int k(int x) { return x * 3 + 1; }\n"
             "__attribute__((noinline, used)) static int m(int x) { return (x ^ 5) - 2; }\n"
             "__attribute__((noinline, used)) static int l(int x) {\n"
             "  __asm__ volatile(\".rept %d\\nadds %%0, %%0, #1\\n.endr\" : \"+r\"(x) :: \"cc\");\n  return x;\n}\n"
             "int f(int x) { return %s(x) + 8; }\nint g(int x) { return k(x + 1); }\n")
CALL_DISTANCE = (_DISTANCE % (2, "k"), _DISTANCE % (40, "k"), "l: code differs")
# the same, and f calls another function
CALL_DISTANCE_OTHER = (_DISTANCE % (2, "k"), _DISTANCE % (40, "m"), "fix: f: ")
# position-independent code of 32-bit Arm: the words of the literal pool hold
# the distance from an instruction to the global offset table and to y, which
# another file defines. A no-op moves the pool: only the padding differs
_POOL = ("extern int y[8] __attribute__((visibility(\"hidden\")));\nextern int z;\n"
         "int f(int x) {\n  __asm__ volatile(\"%s\");\n  return x * y[3] + z;\n}\n")
POOL_PLACE = (_POOL % "", _POOL % "nop", None)
# the same in assembly, where the word leads to another address besides
_POOL_WORD = ("__asm__(\".text\\n.syntax unified\\n.thumb\\n.p2align 2\\n.global f\\n.type f, %%function\\n.thumb_func\\n\"\n"
              "        \"f: ldr r0, 2f\\n1: add r0, pc\\n%s\\nbx lr\\n.p2align 2\\n\"\n"
              "        \"2: .word %s-(1b+4)\\n.size f, .-f\");\n")
POOL_WORD = {name: (_POOL_WORD % ("nop", a), _POOL_WORD % ("nop\\nnop\\nnop", b), want) for name, a, b, want in (
    ("pool-word", "y+12", "y+12", None), ("pool-word-addend", "y+12", "y+16", "f: same code, other data"),
    ("pool-word-symbol", "y+12", "x+12", "f: same code, other data"),
    # before the symbol: the word of the second is the offset of the first
    ("pool-word-before", "y+2", "y-4", "f: same code, other data"),
    ("pool-word-got-before", "_GLOBAL_OFFSET_TABLE_", "_GLOBAL_OFFSET_TABLE_-6", "f: same code, other data"),
    ("pool-word-got", "_GLOBAL_OFFSET_TABLE_", "_GLOBAL_OFFSET_TABLE_", None),
    ("pool-word-got-addend", "_GLOBAL_OFFSET_TABLE_", "_GLOBAL_OFFSET_TABLE_+4", "f: same code, other data"))}
# a static C function and its caller, against the same compiled as C++: the
# helper in an unnamed namespace, the caller extern "C" (fix.c.o, fix.cpp.o)
CXX_C = ("__attribute__((noinline)) static float k(float x) { return x * 3.0f + 1.0f; }\n"
         "float f(float x) { return k(x) * k(x + 1.0f); }\n")
CXX_CPP = ("namespace { __attribute__((noinline)) float k(float x) { return x * 3.0f + 1.0f; } }\n"
           "extern \"C\" float f(float x) { return k(x) * k(x + 1.0f); }\n")
# two functions of one name in two scopes, and a caller that goes to the other
# one: functions that other objects can call (the call has a relocation),
# functions of this object alone (it has none), and functions of others
_SCOPES = ("namespace X { __attribute__((noinline)) %s int k(int x) { return x * 3; } }\n"
           "namespace Y { __attribute__((noinline)) %s int k(int x) { return x ^ 9; } }\n"
           "extern \"C\" int f(int x) { return %s::k(x + 1); }\n"
           "extern \"C\" int g(int x) { return X::k(x) + Y::k(x + 1); }\n")
SCOPES = (_SCOPES % ("", "", "X"), _SCOPES % ("", "", "Y"), "fix: f: ")
SCOPES_STATIC = (_SCOPES % ("static", "static", "X"), _SCOPES % ("static", "static", "Y"), "fix: f: ")
SCOPES_EXTERN = ("namespace X { int k(int); }\nextern \"C\" int f(int x) { return X::k(x + 1); }\n",
                 "namespace Y { int k(int); }\nextern \"C\" int f(int x) { return Y::k(x + 1); }\n", "fix: f: ")
# a function that became a template instance, and its callers: the same
# code with RENAMED applied to A (codegen_gate.py: .github/codegen-renames)
RENAMED_C = ("__attribute__((noinline)) static float k_ps(float x) { return x * 3.0f + 1.0f; }\n"
             "__attribute__((noinline)) static float k_pf_ps(float x) { return x * 5.0f + 1.0f; }\n"
             "float f(float x) { return k_ps(x) * k_pf_ps(x + 1.0f); }\n")
RENAMED_CPP = ("namespace { template <int N> struct fam {\n"
               "  template <int F> __attribute__((noinline)) static float k(float x) {\n"
               "    return x * (F ? 5.0f : 3.0f) + 1.0f; } }; }\n"
               "extern \"C\" float f(float x) { return fam<4>::k<0>(x) * fam<4>::k<1>(x + 1.0f); }\n")
RENAMED = (("^k_ps$", "k<0>"), ("^k_pf_ps$", "k<1>"))
# one function with two names, defined under the one on one side and the
# other on the other: Clang's llvm-objdump heads it by the name it was
# defined under (GCC's identical code folding makes such aliases; ELF only)
ALIASED_A = ("__attribute__((noinline)) float k_ps(float x) { return x * 3.0f + 1.0f; }\n"
             "float k_ln_ps(float x) __attribute__((alias(\"k_ps\")));\n"
             "float f(float x) { return k_ps(x) * k_ln_ps(x + 1.0f); }\n")
ALIASED_B = ("__attribute__((noinline)) float k_ln_ps(float x) { return x * 3.0f + 1.0f; }\n"
             "float k_ps(float x) __attribute__((alias(\"k_ln_ps\")));\n"
             "float f(float x) { return k_ps(x) * k_ln_ps(x + 1.0f); }\n")
# a second name of a function that B lacks, or that B gives to another one
# (ELF only)
_SECOND = ("float k(float x) { return x * 3.0f + 1.0f; }\nfloat m(float x) { return x * 5.0f + 1.0f; }\n%s")
_ALIAS_OF = "float %s(float x) __attribute__((%salias(\"%s\")));\n"
SECOND_NAME = (_SECOND % (_ALIAS_OF % ("z", "", "k")), _SECOND % "", "name z: global")
OTHER_ALIASED = (_SECOND % (_ALIAS_OF % ("z", "", "k")), _SECOND % (_ALIAS_OF % ("z", "", "m")), "name z: ")
# a function that another object's may replace (weak) in B
WEAK = ("int k(int x) { return x * 3; }\n", "__attribute__((weak)) int k(int x) { return x * 3; }\n", "name k: global")
# a function that need not exist, called without a test
WEAK_CALL = ("int e(int);\nint f(int x) { return e(x) + 1; }\n",
             "__attribute__((weak)) int e(int);\nint f(int x) { return e(x) + 1; }\n", "FAIL fix: f: ")
# another function that runs before main
_INIT = "void e(int);\n%svoid p(void) { e(1); }\n%svoid q(void) { e(2); }\n"
INIT = (_INIT % ("__attribute__((constructor)) ", ""), _INIT % ("", "__attribute__((constructor)) "),
        "data object [")
NAMES = {
    # clang-cl's names of instances (with llvm-undname, or without)
    "??$passf4@$0A@@?$Cplx4@H@?A0xCD73FA8F@@SAXHPEBMPEAM@Z": "passf4<0>",
    "??$passf4@$07@?$Cplx4@H@?A0xCD73FA8F@@SAXHPEBMPEAM@Z": "passf4<8>",
    "??$passf4@$0BF@@?$Cplx4@H@?A0xCD73FA8F@@SAXHPEBMPEAM@Z": "passf4<21>",
    "??$passf4@$0?0@?$Cplx4@H@?A0xCD73FA8F@@SAXHPEBMPEAM@Z": "passf4<-1>",
    "?make_setup@@YAPEAUPFFFT_Setup@@HW4pffft_transform_t@@AEBUpffft_tuning_t@@@Z": "make_setup",
    "passf4_ps.constprop.0": "passf4_ps",
    "split_top_ps.part.0.isra.0": "split_top_ps",
    "radf4_ps.cold": "radf4_ps.cold",
    "_ZN12_GLOBAL__N_19passf4_psEiiPKfPfS2_f": "passf4_ps",
    "_ZN5pffft6detail6passf4INS_3SseEEEviiPKfPf": "passf4<pffft::Sse>",
    "_ZN1A1fEv.llvm.12345": "f",
    "_ZN12_GLOBAL__N_15Cplx3INS_6LayoutINS_11SimdBackendELi4EEEE6passf3ILi0EEEviiPK19__simd128_float32_tPS6_PKfSB_f":
        "passf3<0>",
    # with eight lanes: the class tells it, not a parameter or the type returned
    "_ZN12_GLOBAL__N_15Cplx3INS_6LayoutINS_11SimdBackendELi8EEEE6passf3ILi0EEEviiPKDv8_fPS6_PKfSB_f": "passf3<0>/8",
    "_ZN12_GLOBAL__N_13FftINS_6LayoutINS_11SimdBackendELi8EEEE15setup_long_pathEPNS4_5SetupEm.isra.0": "setup_long_path/8",
    "_ZN12_GLOBAL__N_14pickEPNS_3FftINS_6LayoutINS_11SimdBackendELi8EEEE5SetupE": "pick",
    "_ZN12_GLOBAL__N_14castILi1EEEPNS_3FftINS_6LayoutINS_11SimdBackendELi8EEEE5SetupEv": "cast<1>",
    "_ZZN12_GLOBAL__N_13FftINS_6LayoutINS_11SimdBackendELi8EEEE9cffti1_psEiPfPiE5ntryh": "ntryh/8",
    # the radix 8 of the class is not the lanes, which the layout tells
    "_ZN12_GLOBAL__N_18CplxPassINS_6LayoutINS_11SimdBackendELi4EEELi8EE6passf8ILi0EEEviPKDv4_fPS6_f": "passf8<0>",
    "_ZN12_GLOBAL__N_18CplxPassINS_6LayoutINS_11SimdBackendELi8EEELi8EE6passf8ILi0EEEviPKDv8_fPS6_f": "passf8<0>/8",
    "??$passf8@$0A@@?$CplxPass@U?$Layout@USimdBackend@?A0x18B39BD5@@$03@?A0x18B39BD5@@$07@?A0x18B39BD5@@"
    "SAXHPEIBT__m128@@PEIAT1@M@Z": "passf8<0>",
    "??$passf8@$0A@@?$CplxPass@U?$Layout@USimdBackend@?A0x18B39BD5@@$07@?A0x18B39BD5@@$07@?A0x18B39BD5@@"
    "SAXHPEIBT__m256@@PEIAT1@M@Z": "passf8<0>/8",
    "?passb8_il@?$CplxPass@U?$Layout@USimdBackend@?A0x18B39BD5@@$03@?A0x18B39BD5@@$07@?A0x18B39BD5@@"
    "SAXHPEIBT__m128@@PEIAT2@H@Z": "passb8_il",
    # an enumerator as a template argument
    "_ZN12_GLOBAL__N_18SplitTopINS_6LayoutINS_11SimdBackendELi4EEEE9split_topILi3ELNS_12SplitTopModeE2EEEvi":
        "split_top<3, 2>",
    # a class in it, a lambda in its function, a class with more arguments
    "_ZNK12_GLOBAL__N_13FftINS_6LayoutINS_11SimdBackendELi8EEEE5Setup5bytesEi": "bytes/8",
    "_ZZN12_GLOBAL__N_13FftINS_6LayoutINS_11SimdBackendELi8EEEE9new_setupEiENKUliE_clEi": "operator()/8",
    "_ZN12_GLOBAL__N_13TopINS_6LayoutINS_11SimdBackendELi8EEELi3EE3runEi": "run/8",
    # the functions of the interface for eight lanes, as they are and as they were
    "_ZN12_GLOBAL__N_111out_of_lineITnDaXadL_ZNS_3ApiILi8EE8zreorderEPK11PFFFT_SetupPKfPf17pffft_direction_tEE"
    "JS5_S7_S8_S9_EEEDaDpT0_": "Api<8>::zreorder",
    "_ZN12_GLOBAL__N_111out_of_lineIXadL_ZNS_3ApiILi8EE15zconvolve_scaleEPK11PFFFT_SetupPKfS7_PfRS6_EE"
    "JS5_S7_S7_S8_fEEEDaDpT0_": "Api<8>::zconvolve_scale",
    "_ZN12_GLOBAL__N_13ApiILi8EE8zreorderEPK11PFFFT_SetupPKfPf17pffft_direction_t": "Api<8>::zreorder",
    "_ZN12_GLOBAL__N_18EightApi8zreorderEPK11PFFFT_SetupPKfPf17pffft_direction_t": "Api<8>::zreorder",
    "??$passf4@$00@?$Cplx4@U?$Layout@USimdBackend@?A0xB59947A7@@$07@?A0xB59947A7@@@?A0xB59947A7@@"
    "SAXHHPEIBT__m256@@PEIAT1@PEBM22M@Z": "passf4<1>/8",
    "??$passf4@$07@?$Cplx4@U?$Layout@USimdBackend@?A0xB59947A7@@$03@?A0xB59947A7@@@?A0xB59947A7@@"
    "SAXHHPEIBT__m128@@PEIAT1@PEBM22M@Z": "passf4<8>",
    "?destroy_setup@?$Fft@U?$Layout@USimdBackend@?A0xB59947A7@@$07@?A0xB59947A7@@@?A0xB59947A7@@"
    "SAXPEAUSetup@1?A0xB59947A7@@@Z": "destroy_setup/8",
    "?ntryh@?1??cffti1_ps@?$Fft@U?$Layout@USimdBackend@?A0xB59947A7@@$07@?A0xB59947A7@@@?A0xB59947A7@@"
    "SAXHPEAMPEAH@Z@4QBHB": "ntryh/8",
    "??$out_of_line@$MP6AXPEBUPFFFT_Setup@@AEBM@Z1?zreorder@?$Api@$07@?A0x556CCD7C@@SAX01@ZPEBU1@M@?A0x556CCD7C@@"
    "YA?A_PPEBUPFFFT_Setup@@M@Z": "Api<8>::zreorder",
    "?zconvolve@EightApi@?A0xB59947A7@@SAXPEBUPFFFT_Setup@@PEBM1PEAM@Z": "Api<8>::zconvolve",
    # the functions of a file for eight lanes, called by the one for four
    "pffft_x86_64_v3_eight_zconvolve_scale": "Api<8>::zconvolve_scale",
    "pffftd_eight_transform_internal": "Api<8>::transform",
    "pffft_eight_new_setup_tuned": "make_setup/8",
    "pffft_transform_main_lanes": "pffft_transform_main_lanes",
    # a static variable of an instance's function, by its own name
    "_ZZN12_GLOBAL__N_15Cplx3INS_6LayoutINS_11SimdBackendELi4EEEE4bodyEiiPK19__simd128_float32_tPS5_PKfSA_fiE4taur":
        "taur",
}
# the objects of the files for eight lanes, and what a function of theirs is
# called now, whose symbol does not tell the lanes
OBJECTS = {"pffft_eight": ("pffft", True), "x86_64_v3_f32_eight.c.o": ("x86_64_v3_f32.c.o", True),
           "pffft_double": ("pffft_double", False), "pffft_double.cpp.obj": ("pffft_double.cpp.obj", False)}
# older names of objects and the names that they have now
CURRENT = {"pffft": "pffft_f32", "pffft.c.o": "pffft_f32.c.o", "pffft_double.cpp.obj": "pffft_f64.cpp.obj",
           "pffft_eight": "pffft_f32_eight", "pffft_dispatch_double": "pffft_dispatch_f64",
           "validate_pffft": "selftest_f32", "validate_pffft_dispatch": "selftest_dispatch_f32",
           "validate_x86_64_v3_f32": "selftest_x86_64_v3_f32", "x86_64_v3_f32": "x86_64_v3_f32",
           "pffft_f32.cpp.o": "pffft_f32.cpp.o", "pffft_common": "pffft_common"}
EIGHT_OF_C = {"passf8_ps": "passf8<0>/8", "pffft_eight_cplx_finalize": "cplx_finalize/8",
              "passf4_pf_ps.constprop.0": "passf4<1>/8", "cfftf1_plan_ps": "cfftf1_plan_ps/8",
              "__real@3f800000": "__real@3f800000", "CSWTCH.7": "CSWTCH.7"}  # constants of no function


# the cases compared at level 2
AT_LEVEL_2 = ("literal-pool", "loop", "lanes-call", "other-call", "other-call-of-two", "call-order", "helper")


def selftest(cc: str, objdump_args=()) -> int:
    failed = 0
    probe = subprocess.run([*cc.split(), "-dM", "-E", "-x", "c", "-"], input="", capture_output=True, text=True)
    if probe.returncode:
        raise Error(f"{cc}: {probe.stderr.strip()}")
    # absolute addresses: 32-bit Arm's movw and movt, where it has them
    absolute = any(m in probe.stdout for m in ("__x86_64__", "__i386__", "__arm__"))
    pic = ["-fno-pic"] if absolute else []
    cases = {k: (a, b, w, "c", "c", []) for k, (a, b, w) in FIXTURES.items()}
    if "__x86_64__" in probe.stdout:
        cases["vector-align"] = VECTOR_ALIGN + ("c", "c", ["-mavx2"])
        cases["encoding"] = ENCODING + ("c", "c", [])
        cases["wide"] = WIDE + ("c", "c", ["-mavx512f"])
        cases["wide-last"] = WIDE_LAST + ("c", "c", ["-mavx512f"])
        cases["shared-half"] = SHARED_HALF + ("c", "c", ["-mavx"])
        cases["insert"] = INSERT + ("c", "c", ["-mavx"])
        cases["lanes"] = LANES + ("cpp", "cpp", [])
        cases["lanes-mixed"] = LANES_MIXED + ("cpp", "cpp", [])
        cases["lanes-four"] = LANES_FOUR + ("cpp", "cpp", [])
        cases["lanes-lost"] = LANES_LOST + ("cpp", "cpp", [])
        cases["lanes-call"] = LANES_CALL + ("cpp", "cpp", [])
    cases["other-call"] = OTHER_CALL + ("c", "c", [])
    cases["other-call-of-two"] = OTHER_CALL_OF_TWO + ("c", "c", [])
    cases["call-order"] = CALL_ORDER + ("c", "c", [])
    if any(f"#define {m} " in probe.stdout for m in ("__x86_64__", "__aarch64__")):
        cases["helper"] = HELPER + ("c", "c", [])
    if any(f"#define {m} " in probe.stdout for m in ("__x86_64__", "__aarch64__", "__powerpc64__")):
        cases["shared"] = SHARED + ("c", "c", [])
    for name, case in PLACES.items():
        cases[name] = case + ("c", "c", ["-fno-common"])
    cases["statics"] = STATICS + ("c", "c", [])
    cases["unrelated"] = UNRELATED + ("c", "c", [])
    cases["unrelated-gone"] = UNRELATED_GONE + ("c", "c", [])
    cases["string-table"] = STRING_TABLE + ("c", "c", [])
    cases["string-global"] = STRING_GLOBAL + ("c", "c", [])
    cases["c-and-c++"] = (CXX_C, CXX_CPP, None, "c", "cpp", [])
    cases["scopes"] = SCOPES + ("cpp", "cpp", [])
    cases["scopes-static"] = SCOPES_STATIC + ("cpp", "cpp", [])
    cases["scopes-extern"] = SCOPES_EXTERN + ("cpp", "cpp", [])
    cases["renamed"] = (RENAMED_C, RENAMED_CPP, None, "c", "cpp", [])
    cases["not-renamed"] = (RENAMED_C, RENAMED_CPP, "only in", "c", "cpp", [])
    cases["aliased"] = (ALIASED_A, ALIASED_B, None, "c", "c", [])
    cases["second-name"] = SECOND_NAME + ("c", "c", [])
    cases["other-aliased"] = OTHER_ALIASED + ("c", "c", [])
    cases["weak"] = WEAK + ("c", "c", [])
    cases["weak-call"] = WEAK_CALL + ("c", "c", [])
    cases["init"] = INIT + ("c", "c", [])
    cases["loop"] = LOOP + ("c", "c", ["-fno-tree-vectorize"])
    cases["order"] = ORDER + ("c", "c", [])
    cases["padding"] = PADDING + ("c", "c", ["-fno-tree-vectorize"])
    for macro, (branch, insn) in BRANCHES.items():
        if f"#define {macro} " in probe.stdout:
            cases["branch"] = tuple(t % (branch, insn, insn) for t in BRANCH) + ("fix: f: ", "c", "c", [])
    for macro, directive in VARIANTS.items():
        if f"#define {macro} " in probe.stdout:
            for name, sym, want in (("variant-call", "c", "f: same code, other data"),
                                    ("variant-function", "d", "name d: ")):
                cases[name] = (_VARIANT % ("", ""), _VARIANT % (directive, sym), want, "c", "c", [])
    if "__powerpc64__" in probe.stdout:
        cases["toc"] = TOC + ("c", "c", [])
    if "__aarch64__" in probe.stdout:
        cases["adrp-page"] = ADRP_PAGE + ("cpp", "cpp", [])
    if "__arm__" in probe.stdout and "__aarch64__" not in probe.stdout:
        cases["literal-pool"] = LITERAL_POOL + ("c", "c", ["-mfpu=vfpv3-d16"] if "__ARM_FP" not in probe.stdout else [])
        cases["call-distance"] = CALL_DISTANCE + ("c", "c", [])
        cases["call-distance-other"] = CALL_DISTANCE_OTHER + ("c", "c", [])
        if "__thumb__" in probe.stdout:  # the code of Arm state is not searched for the add
            cases["pool-place"] = POOL_PLACE + ("c", "c", ["-fPIC"])
        cases.update((name, case + ("c", "c", [])) for name, case in POOL_WORD.items())
    with tempfile.TemporaryDirectory() as td:
        t = Path(td)
        # the format of the target's objects: in Mach-O, the code alone is
        # compared, and the fixtures of data do not apply but for a constant
        # that the instructions hold
        (t / "probe.c").write_text("int probe(void) { return 1; }\n")
        subprocess.run([*cc.split(), "-x", "c", "-c", *pic, "probe.c", "-o", "probe.o"], cwd=t, check=True)
        fmt = object_format((t / "probe.o").read_bytes())
        code_only = fmt not in COMPARED
        if fmt != "ELF":  # assembly for ELF
            for name in ("relative-table", "variant-call", "variant-function"):
                cases.pop(name, None)
        if fmt == "COFF":  # a weak function is on one side: its code has another name, .weak.k.default
            del cases["weak"], cases["weak-call"]
            cases.pop("helper", None)  # a call to a local function has a relocation, and so is data
        if fmt == "WebAssembly":
            del cases["padding"]  # no inline assembly
            cases["numbers"] = NUMBERS + ("c", "c", [])
            cases["other-callee"] = OTHER_CALLEE + ("c", "c", [])
            cases["other-array"] = OTHER_ARRAY + ("c", "c", [])
        if code_only:
            print(f"{fmt}: code only; the fixtures of data and names do not apply")
            for k in ("constant", "table", "alignment", "callee", "callee-align", "aliased", "function-table",
                      "jump-table", "lanes", "lanes-mixed", "lanes-lost", "lanes-call", "other-call",
                      "other-call-of-two", "call-order", "helper", *PLACES, "statics", "unrelated", "unrelated-gone",
                      "string-table", "string-global", "shared", "shared-half", "insert", "wide", "wide-last",
                      "second-name", "other-aliased", "weak", "weak-call", "init", "own-alignment"):
                cases.pop(k, None)
            cases["immediate"] = ("float f(float x) { return x * 0.5f + 0.25f; }\n",
                                  "float f(float x) { return x * 0.5f + 0.75f; }\n", "f: code differs",
                                  "c", "c", [])
        if fmt == "Mach-O" and "__x86_64__" in probe.stdout:
            # The code loads its constants from memory, and does not tell which.
            # Apple's compiler uses vmovups for every load, aligned or not
            print("Mach-O for x86-64: the fixtures order, immediate and vector-align do not apply either")
            for k in ("order", "immediate", "vector-align"):
                del cases[k]
        for name, (src_a, src_b, want, ext_a, ext_b, extra) in cases.items():
            dirs = []
            for side, src, ext in (("a", src_a, ext_a), ("b", src_b, ext_b)):
                d = t / name / side
                d.mkdir(parents=True)
                lang = ["-x", "c++", "-std=c++17"] if ext == "cpp" else ["-x", "c"]
                for file, text in (src if isinstance(src, dict) else {f"fix.{ext}": src}).items():
                    (d / file).write_text(text)
                    subprocess.run([*cc.split(), *lang, "-O2", "-c", *pic, *extra, file, "-o", f"{file}.o"],
                                   cwd=d, check=True)
                dirs.append(d)
            buf, found = io.StringIO(), []
            rc = compare(dirs[0], dirs[1], out=buf, code_only=code_only, found=found,
                         level=2 if name in AT_LEVEL_2 else 1,
                         rename=RENAMED if name == "renamed" else (), objdump_args=objdump_args)
            text = buf.getvalue()
            fails = [l for l in text.splitlines() if l.startswith("FAIL ")]
            # the fixture's own verdict, and no other failure but that of the
            # fixture's named data object
            mine = [l for l in fails if want and want in l
                    and (name != "literal-pool" or "data differs too" in l)]
            other = [l for l in fails if l not in mine and "data object" not in l
                     and not (name in ("shared", "wide", "wide-last") and "other data near it" in l)
                     and not (name == "statics" and re.search(r"fix: [ghs]: ", l))]
            ok = (rc == 0 and not fails) if want is None else (rc == 1 and bool(mine) and not other)
            if name == "lanes":
                ok = ok and "functions: 5 identical" in text
            if name == "lanes-mixed":  # f is new, to have the kernel for eight lanes, and only a name differs besides
                ok = any("code differs" in l or "other data" in l for l in mine) and \
                    all(re.search("name Api<8>|name f:|function f:", l) for l in other)
            if name == "lanes-four":  # their caller differs, but no kernel
                ok = bool(mine) and not any("k<0>/8" in l for l in fails)
            if name in ("lanes-call", "other-call"):  # a failure for a gate
                n = SUMMARY.search(text)
                ok = ok and int(n.group(5)) == 1 and int(n.group(6)) == 0
            if name in ("other-call-of-two", "call-order"):  # for review
                n = SUMMARY.search(text)
                ok = ok and [int(n.group(k)) for k in (2, 3, 5)] == [0, 1, 0]
            if name == "helper":  # for review
                n = SUMMARY.search(text)
                ok = bool(mine) and [int(n.group(k)) for k in (3, 5, 6, 7)] == [1, 0, 0, 1]
            if name == "lanes-lost":
                n = SUMMARY.search(text)
                ok = bool(mine) and int(n.group(6)) == 1 and int(n.group(7)) == 1
            if name == "not-renamed":
                # without the renames, the two functions are on one side each
                # (and the caller's calls differ): the pairing is the renames'
                ok = rc == 1 and bool(mine)
            if name in ("unrelated", "unrelated-gone", "shared-half", "insert"):
                # the function itself is on one side; the others may have other data nearby
                n = SUMMARY.search(text)
                ok = bool(n) and all(int(n.group(k)) == 0 for k in (5, 6, 8, 9)) and "function more: only in" in text
            if name in ("order", "toc"):
                # identical, or other data near the functions' own: no failure for a gate
                n = SUMMARY.search(text)
                ok = bool(n) and all(int(n.group(k)) == 0 for k in (3, 5, 6, 7, 8, 9))
            if name == "call-distance-other":  # besides l, whose code is longer
                ok = bool(mine) and all("fix: l: code differs" in l for l in other)
            if name in ("padding", "pool-place", "pool-word", "pool-word-got"):
                # the no-op must have moved the branches: the code differs
                # but for it
                ok = ok and "the same but for padding" in text
            if name == "loop" and fmt != "WebAssembly":
                m = re.search(r"accepted at level 2: .*loops \[(\d+)[^]]*\] -> \[(\d+)", text)
                ok = ok and bool(m)
                text += "" if m else "(the loop must be accepted at level 2, its length found)\n"
            # the records are the failures, with their kinds
            n = SUMMARY.search(text)
            kinds = [kind for kind, *_ in found]
            if ["FAIL " + r[3] for r in found if r[0] not in ("same", "tolerated")] != fails or n and (
                    kinds.count("near") != int(n.group(4)) or kinds.count("data") != int(n.group(5)) + int(n.group(8))):
                ok = False
                text += f"(other records: {found})\n"
            print(f"{'ok' if ok else 'FAILED'}: {name}: " + (fails[0] if fails else text.strip().splitlines()[-1]))
            if not ok:
                print(text)
            failed |= not ok
    symbols.prime(NAMES)
    names_ok = symbols._demangler() is not None
    for sym, want in NAMES.items():
        got = symbols.source_name(sym)
        if got != want:
            print(f"FAILED: name {sym}: {got}, not {want}")
            names_ok = False
    # clang-cl's again as without llvm-undname, which Visual Studio's LLVM lacks
    msvc, which = [n for n in NAMES if n.startswith("?")], symbols.shutil.which
    symbols._cache.clear()
    symbols.shutil.which = lambda tool: None if tool == "llvm-undname" else which(tool)
    try:
        wrong = [f"{n} without llvm-undname: {symbols.source_name(n)}, not {NAMES[n]}" for n in msvc
                 if symbols.source_name(n) != NAMES[n]]
    finally:
        symbols.shutil.which = which
        symbols._cache.clear()
    wrong += [f"object {n}: {symbols.whole_object(n)}" for n, want in OBJECTS.items() if symbols.whole_object(n) != want]
    wrong += [f"current name of {n}: {symbols.current_object(n)}" for n, want in CURRENT.items()
              if symbols.current_object(n) != want]
    for n, want in EIGHT_OF_C.items():
        got = symbols.current_name(symbols.source_name(n, eight=True))
        if got != want:
            wrong.append(f"{n} of a file for eight lanes: {got}, not {want}")
    for line in wrong:
        print("FAILED: name " + line)
        names_ok = False
    print(f"{'ok' if names_ok else 'FAILED'}: names of {len(NAMES)} C++ and cloned symbols"
          + ("" if symbols._demangler() else " (no demangler: llvm-cxxfilt or GNU c++filt)"))
    failed |= not names_ok
    return 1 if failed else 0
