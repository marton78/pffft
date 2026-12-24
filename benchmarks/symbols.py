"""The function of the source that a symbol of an object belongs to, for
the tools that compare or order code (codegen.py, layout.py,
function_order.py), so that a function keeps its name whether it was
compiled as C or as C++ and whether the compiler cloned it.

    source_name("passf4_ps")                                  passf4_ps
    source_name("passf4_ps.constprop.0")                      passf4_ps
    source_name("_ZN12_GLOBAL__N_19passf4_psEiiPKfPfS2_f")    passf4_ps
    source_name("_ZN5pffft6detail6passf4INS_3SseEEEviiPKfPf")  passf4<pffft::Sse>
    source_name("radf4_ps.cold")                              radf4_ps.cold

    current_name("radf4_ps")                                  radf4<0>

A C++ name is demangled (llvm-cxxfilt, or GNU's c++filt; llvm-undname for
those of clang-cl), once per process for all names asked. Then its
parameters, its return type and the namespaces and classes around it are
dropped. A template's arguments stay, as they tell its instances apart. The
suffixes of compiler clones go: GCC's .isra.N, .constprop.N, .part.N,
.lto_priv.N, .localalias, and Clang's .llvm.N and .specialized.N. A part
that GCC moved out of a function keeps its .cold: it is code of its own,
elsewhere.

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
                # ("??$passf4@$07@?$Cplx4@..." -> "passf4<8>") as
                # llvm-undname names it; other special names ("??0", "??_G")
                # stay mangled
                m = re.match(r"\?([A-Za-z_][A-Za-z_0-9]*)@", n)
                t = _MSVC_TEMPLATE.match(n)
                if m:
                    out[n] = m.group(1)
                elif t:
                    args = [_msvc_int(neg, v) for neg, v in _MSVC_INT.findall(t.group(2))]
                    out[n] = f"{t.group(1)}<{', '.join(map(str, args))}>"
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


def _unqualified(text):
    """The last component of a demangled name without its parameters:
    "(anonymous namespace)::a<b::c>(int) const" -> "a<b::c>"; a static
    variable of a function by its own name: "a<1>::body(int)::taur" ->
    "taur", as "body::taur" of a function with C linkage."""
    m = re.search(r"\)[^()]*::([A-Za-z_][A-Za-z_0-9]*)$", text)
    if m:
        return m.group(1)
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
    # the scope: up to the last :: outside <...> and (...)
    depth, start = 0, 0
    i = 0
    while i < len(text):
        c = text[i]
        if c in "<(":
            depth += 1
        elif c in ">)":
            depth -= 1
        elif depth == 0 and text.startswith("::", i):
            start = i + 2
            i += 1
        i += 1
    text = text[start:]
    # a return type before the name (templates: "void f<int>")
    depth = 0
    for i, c in enumerate(text):
        if c == "<":
            depth += 1
        elif c == ">":
            depth -= 1
        elif c == " " and depth == 0:
            return text[i + 1:].strip() or text
    return text


def prime(names):
    """Demangle the C++ names among names in one run of the demangler, for
    the source_name() calls that follow."""
    demangle([CLONE.sub("", COLD.sub("", n)) for n in names])


def source_name(name):
    """The function of the source that symbol name belongs to (see the
    module's doc). prime() first, for many names."""
    cold = COLD.search(name)
    base = name[:cold.start()] if cold else name
    base = CLONE.sub("", base)
    if _mangled(base):
        d = demangle([base]).get(base, base)
        if d != base:
            base = _unqualified(d)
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
    name, none applied to another's result."""
    for old, new in renames:
        if re.search(old, name):
            return re.sub(old, new, name)
    return name


def current_name(name):
    """The name that a function of an older revision (source_name()) has now."""
    global _renames
    if _renames is None:
        _renames = read_renames(RENAMES)
    return renamed(name, _renames)
