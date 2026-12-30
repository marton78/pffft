"""The function of the source that a symbol of an object belongs to, for
the tools that compare or order code (codegen.py, layout.py,
function_order.py), so that a function keeps its name whether it was
compiled as C or as C++ and whether the compiler cloned it.

    source_name("passf4_ps")                                  passf4_ps
    source_name("passf4_ps.constprop.0")                      passf4_ps
    source_name("_ZN12_GLOBAL__N_19passf4_psEiiPKfPfS2_f")    passf4_ps
    source_name("_ZN5pffft6detail6passf4INS_3SseEEEviiPKfPf")  passf4<pffft::Sse>
    source_name("radf4_ps.cold")                              radf4_ps.cold
    source_name(passf8<0> of the layout with eight lanes)     passf8<0>/8

    current_name("radf4_ps")                                  radf4<0>

A C++ name is demangled (llvm-cxxfilt, or GNU's c++filt; llvm-undname for
those of clang-cl), once per process for all names asked. Then its
parameters, its return type and the namespaces and classes around it are
dropped. A template's arguments stay, as they tell its instances apart. The
suffixes of compiler clones go: GCC's .isra.N, .constprop.N, .part.N,
.lto_priv.N, .localalias, and Clang's .llvm.N and .specialized.N. A part
that GCC moved out of a function keeps its .cold: it is code of its own,
elsewhere.

One object can hold a function twice, for four and for eight lanes: the
name of a function for eight lanes ends in /8, or it starts with Api<8>::
(the functions of the interface). A name without it is that of
the file's own layout, with four lanes, or two or one. "Four and eight lanes"
below says how the lanes are found, also in older revisions, which had a
file of its own for eight lanes.

current_name() gives the present name of a function of an older revision. The
file .github/codegen-renames has these names, for the kernels that became
template instances. So two revisions have the same name for one kernel.

Python 3.7 and later (function_order.py runs on the Raspberry Pi's).
"""
import os
import re
import shutil
import subprocess
import sys

CLONE = re.compile(r"(\.(isra|constprop|part|lto_priv|llvm|specialized)\.\d+|\.localalias)+")
COLD = re.compile(r"\.cold(\.\d+)?$")

RENAMES = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), ".github", "codegen-renames")

_cache = {}
_renames = None


# ---- four and eight lanes ----
#
# The lanes of a function are those of the layout around it
# (CplxPass<Layout<SimdBackend, 8>, 6>::passf6<0>). Revisions without that layout,
# and those of C, tell them only by the file. They had one more file for
# eight lanes next to each: pffft_eight.cpp next to pffft.cpp,
# x86_64_v3_f32_eight.cpp next to x86_64_v3_f32.cpp. All functions of such an
# object have eight lanes. The tools read both objects as one, as if one file
# had made them. All rules for these files and their names are here.
#
# The rules for two files can go once no revision that is compared has them:
# neither the pinned reference nor the base of an open branch. These are, here,
# whole_object(), _EIGHT_CALLED and the argument eight of source_name(). In
# codegen.py, parts(), Parts, join_calls() and what they use. In codegen_gate.py,
# the rule of compare_policy() for a source that B lacks. In layout.py,
# one_copy(), and the rule of elf_functions() for an object without a copy. In
# function_order.py, the argument eight. Their self-tests go with them.

EIGHT = "/8"
# the layout with eight lanes in the scope of a function, demangled, and the class
# of a function for eight lanes as clang-cl mangles it
_EIGHT_LAYOUT = re.compile(r"\bLayout<([^<>]*\W)?SimdBackend, 8>")
_EIGHT_CLASS_MSVC = re.compile(r"^\?(?:\w+@\?\w+@?\?\?)?(?:\?\$)?\w+@(?:\$0\??(?:\d|[A-P]+@))*@?"
                               r"\?\$\w+@[UV]\?\$Layout@[UV]SimdBackend@(?:\?A0x[0-9A-F]+@)?@\$07@")
# The functions of the interface for eight lanes are those of the class Api<8>, in older
# revisions EightApi. The compiler inlines a function of Api<8> in an instance of the
# template out_of_line, which has the function as its first argument
_EIGHT_API = re.compile(r"(^|::)(EightApi|Api<8>)$")
_API_CALL = re.compile(r"^out_of_line<.*?\bApi<8>::(\w+)")
_API_CALL_MSVC = re.compile(r"^\?\?\$out_of_line@.*?\?(\w+)@\?\$Api@\$07@")
# a constant that clang-cl names by its value: floats, vectors, strings
VALUE_NAME = re.compile(r"__(real|[xyz]mm)@|\?\?_C@")
# a constant that the compiler makes and names: by its value, or as the table of
# a switch. Its name tells no lanes, so it never gets any
_COMPILERS_OWN = re.compile(VALUE_NAME.pattern + r"|CSWTCH\b|(\.L)?(switch\.table|reltable)\.")
# the functions of a file for eight lanes that the file for four called, by the
# name of what replaced them
_EIGHT_CALLED = (
    (re.compile(r"^pffftd?_(?:\w+_)?eight_(zreorder|zconvolve|zconvolve_accumulate|zconvolve_scale)$"),
     r"Api<8>::\1"),
    (re.compile(r"^pffftd?_(?:\w+_)?eight_transform_internal$"), "Api<8>::transform"),
    (re.compile(r"^pffftd?_(?:\w+_)?eight_new_setup_tuned$"), "make_setup" + EIGHT))


def whole_object(name):
    """(the object that object name is a part of, whether name is the part
    with eight lanes): pffft_eight -> (pffft, True), pffft_eight.c.o ->
    (pffft.c.o, True), pffft -> (pffft, False)."""
    m = re.match(r"^(.+)_eight((?:\.\w+)*)$", name)
    return (m.group(1) + m.group(2), True) if m else (name, False)


# ---- renamed sources ----
#
# Older revisions have other names for some sources, and so for their objects.
# The tools pair an old object with its new name. These rules can go once no
# revision that is compared has the old names.

_OLD_OBJECTS = {"pffft": "pffft_f32",
                "pffft_double": "pffft_f64",
                "pffft_dispatch": "pffft_dispatch_f32",
                "pffft_dispatch_double": "pffft_dispatch_f64",
                "validate_pffft": "selftest_f32",
                "validate_pffft_double": "selftest_f64",
                "validate_pffft_dispatch": "selftest_dispatch_f32",
                "validate_pffft_dispatch_double": "selftest_dispatch_f64"}


def current_object(name):
    """The present name of an object, or of the source it comes from, without
    directories: pffft -> pffft_f32, pffft_double.cpp.o -> pffft_f64.cpp.o,
    validate_x86_64_v3_f32 -> selftest_x86_64_v3_f32. A present name stays.
    So does the _eight of an older revision's object for eight lanes."""
    base, eight, ext = re.match(r"^(.*?)(_eight)?((?:\.\w+)*)$", name).groups()
    base = _OLD_OBJECTS.get(base, base)
    if base.startswith("validate_"):  # the self-test of a variant
        base = "selftest_" + base[len("validate_"):]
    return base + (eight or "") + ext


def has_eight(name):
    """Whether a name (source_name()) is that of a function for eight lanes."""
    return EIGHT in name or name.startswith("Api<8>::")


def without_lanes(name):
    """(name, its /8 or nothing)."""
    return (name[:-len(EIGHT)], EIGHT) if name.endswith(EIGHT) else (name, "")


def demangle(names):
    """{name: demangled} for the C++ names among names (others are left
    out), with one run of the demangler for those not seen before."""
    names = list(names)
    todo = sorted({n for n in names if _mangled(n) and n not in _cache})
    itanium = [n for n in todo if not n.startswith("?")]
    msvc = [n for n in todo if n.startswith("?")]
    if itanium:
        tool = _demangler()
        out = []
        if tool is not None:
            p = subprocess.run([tool], input="\n".join(itanium) + "\n", stdout=subprocess.PIPE,
                               stderr=subprocess.DEVNULL, universal_newlines=True)
            out = p.stdout.splitlines() if p.returncode == 0 else []
        if len(out) != len(itanium):
            out = itanium  # no demangler: the mangled names, which still pair with each other
        _cache.update(zip(itanium, out))
    if msvc:
        # clang-cl's names: llvm-undname prints each name, then what it means,
        # then an empty line
        tool = shutil.which("llvm-undname")
        out = {}
        if tool is not None:
            p = subprocess.run([tool], input="\n".join(msvc) + "\n", stdout=subprocess.PIPE,
                               stderr=subprocess.DEVNULL, universal_newlines=True)
            lines = p.stdout.splitlines()
            for k in range(len(lines) - 1):
                if lines[k] in msvc and lines[k + 1] and not lines[k + 1].startswith("error"):
                    out[lines[k]] = lines[k + 1]
        for n in msvc:
            if n not in out:
                # no llvm-undname (Visual Studio's LLVM has none): the name
                # of the function itself, the first component
                # ("?k@?A0x31E910BA@@YAMM@Z" -> "k"), which pairs with the C
                # function k; a function template with integer arguments
                # ("??$passf4@$07@?$CplxPass@..." -> "passf4<8>") as
                # llvm-undname names it; other special names ("??0", "??_G")
                # stay mangled
                m = re.match(r"\?([A-Za-z_][A-Za-z_0-9]*)@", n)
                t = _MSVC_TEMPLATE.match(n)
                if m:
                    out[n] = m.group(1)
                elif t:
                    args = [_msvc_int(neg, v) for neg, v in _MSVC_INT.findall(t.group(2))]
                    out[n] = f"{t.group(1)}<{', '.join(map(str, args))}>"
                if n in out and _EIGHT_CLASS_MSVC.match(n):
                    out[n] += EIGHT
                elif m and n[m.end():].startswith("EightApi@"):
                    out[n] = "Api<8>::" + out[n]
                elif _API_CALL_MSVC.match(n):
                    out[n] = "Api<8>::" + _API_CALL_MSVC.match(n).group(1)
        _cache.update((n, out.get(n, n)) for n in msvc)
    return {n: _cache[n] for n in names if n in _cache}


# a function template whose arguments are integers, as MSVC mangles it: each
# argument $0, then ? where it is negative, then a digit d for d + 1 or
# hexadecimal digits A..P ending in @
_MSVC_TEMPLATE = re.compile(r"\?\?\$([A-Za-z_][A-Za-z_0-9]*)@((?:\$0\??(?:[0-9]|[A-P]+@))+)@")
_MSVC_INT = re.compile(r"\$0(\??)([0-9]|[A-P]+@)")


def _msvc_int(neg: str, v: str) -> int:
    n = int(v) + 1 if v.isdigit() else int("".join("%x" % (ord(c) - ord("A")) for c in v[:-1]), 16)
    return -n if neg else n


def _demangler():
    """llvm-cxxfilt, or c++filt where it is GNU's (Apple's, an old one,
    takes _ZL5helperv for helpe(void restrict)); None without either."""
    tool = shutil.which("llvm-cxxfilt")
    if tool is None and sys.platform == "darwin":
        p = subprocess.run(["xcrun", "-f", "llvm-cxxfilt"], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                           universal_newlines=True)
        tool = p.stdout.strip() if p.returncode == 0 else None
    if tool is None and sys.platform != "darwin":
        tool = shutil.which("c++filt")
    return tool


def _mangled(name):
    return name.startswith("_Z") or name.startswith("__Z") or name.startswith("?")


# the type before an enumerator in a list of template arguments
_ENUM_CAST = re.compile(r"([<,] ?)\((?:\(anonymous namespace\)::)?\w+(?:::\w+)*\)(?=\d)")


def _unqualified(text):
    """The last component of a demangled name without its parameters:
    "(anonymous namespace)::a<b::c>(int) const" -> "a<b::c>"; a static
    variable of a function by its own name: "a<1>::body(int)::taur" ->
    "taur", as "body::taur" of a function with C linkage. With /8 if the
    layout around it has eight lanes, also for a function of a class or a
    lambda inside such a class. A function of the interface for eight lanes
    is "Api<8>::zreorder" (_EIGHT_API, _API_CALL). An enumerator that is a
    template argument is only its number, as clang-cl's names have it:
    "a<((anonymous namespace)::E)0>()" -> "a<0>"."""
    text = _ENUM_CAST.sub(r"\1", text)
    m = re.search(r"(\))[^()]*::([A-Za-z_][A-Za-z_0-9]*)$", text)
    if m:
        return m.group(2) + without_lanes(_unqualified(text[:m.end(1)]))[1]
    # the parameters: the last top-level (...) group, and what follows it
    depth, cut = 0, len(text)
    for i in range(len(text) - 1, -1, -1):
        c = text[i]
        if c == ")":
            depth += 1
        elif c == "(":
            depth -= 1
            if depth == 0:
                head = text[:i]
                if head and not head.endswith(("::", " ", "<")) and not head.endswith("(anonymous namespace)"):
                    cut = i
                    break
    text = text[:cut]
    text = re.sub(r"\b__(cdecl|stdcall|fastcall|vectorcall|thiscall|clrcall|ptr64)\b", "", text).strip()
    # the scope: up to the last :: outside <...> and (...); outer: where it
    # starts, after the type returned
    depth, start, outer, last = 0, 0, 0, 0
    i = 0
    while i < len(text):
        c = text[i]
        if c in "<(":
            depth += 1
        elif c in ">)":
            depth -= 1
        elif depth == 0 and text.startswith("::", i):
            start, outer = i + 2, last
            i += 1
        elif depth == 0 and c == " " and text[i - 1] != ")":  # (not "f(int) const::")
            last = i + 1
        i += 1
    scope, text = text[outer:max(start - 2, 0)], text[start:]
    if _EIGHT_API.search(scope):
        return "Api<8>::" + text
    m = _API_CALL.match(text)
    if m:
        return "Api<8>::" + m.group(1)
    lanes = EIGHT if _EIGHT_LAYOUT.search(scope) else ""
    # a return type before the name (templates: "void f<int>")
    depth = 0
    for i, c in enumerate(text):
        if c == "<":
            depth += 1
        elif c == ">":
            depth -= 1
        elif c == " " and depth == 0:
            # llvm-undname: "struct S * f", with the type of a function too
            name = re.sub(r"^([\w:]+ )?[*&]\s+(?=\w)", "", text[i + 1:].strip())
            return (name or text) + lanes
    return text + lanes


def prime(names):
    """Demangle the C++ names among names in one run of the demangler, for
    the source_name() calls that follow."""
    demangle([CLONE.sub("", COLD.sub("", n)) for n in names])


def source_name(name, eight=False):
    """The function of the source that symbol name belongs to (see the
    module's doc). prime() first, for many names. eight: the symbol is one of
    an object for eight lanes alone (whole_object())."""
    cold = COLD.search(name)
    base = name[:cold.start()] if cold else name
    base = CLONE.sub("", base)
    if _mangled(base):
        d = demangle([base]).get(base, base)
        if d != base:
            base = _unqualified(d)
    for old, new in _EIGHT_CALLED:
        base = old.sub(new, base)
    if eight and not has_eight(base) and not _COMPILERS_OWN.match(name):
        base += EIGHT
    return base + (cold.group(0) if cold else "")


def read_renames(path):
    """[(OLD, NEW)] of a file of renames (.github/codegen-renames): a line
    OLD=NEW per function, OLD a regular expression for its name in an older
    revision (source_name()), NEW its present name; # starts a comment. Two
    lines with one NEW fail: their functions would pair with each other's.
    A file that is not there has no renames."""
    out, seen = [], {}
    if not os.path.exists(str(path)):
        return out
    with open(str(path)) as f:
        lines = f.read().splitlines()
    for n, line in enumerate(lines, 1):
        line = line.split("#", 1)[0].strip()
        if not line:
            continue
        old, sep, new = (x.strip() for x in line.partition("="))
        if not sep or not old or not new:
            raise ValueError("%s:%d: not OLD=NEW: %s" % (path, n, line))
        re.compile(old)
        if new in seen:
            raise ValueError("%s:%d: %s already at line %d" % (path, n, new, seen[new]))
        seen[new] = n
        out.append((old, new))
    return out


def renamed(name, renames):
    """name renamed by the first of renames that matches it: one rename per
    name, none applied to another's result. A rename is one of the function
    with any number of lanes: it sees the name without its /8, which stays."""
    plain, lanes = without_lanes(name)
    for old, new in renames:
        if re.search(old, plain):
            return re.sub(old, new, plain) + lanes
    return name


def current_name(name):
    """The name that a function of an older revision (source_name()) has now."""
    global _renames
    if _renames is None:
        _renames = read_renames(RENAMES)
    return renamed(name, _renames)
