#!/usr/bin/env python3
"""Build pffft with its functions in another order, the code of each function
unchanged: a sample of the code layout that the pads (layout_pad.cmake) do
not vary, where the functions lie relative to each other.

As a compiler launcher (CMAKE_C_COMPILER_LAUNCHER and
CMAKE_CXX_COMPILER_LAUNCHER), for GCC and Clang:

    function_order.py cc ORDER -- COMPILER ARGS...

compiles to assembly (-S), reorders the functions of the assembly file and
assembles it into the object that ARGS ask for. Each function moves as one
unit, with its constants, its cold part (GCC) and its section switches, and
the section it starts in is restored explicitly, so that the instructions of
each function stay the same; only the alignment padding inside a function can
change where its position modulo the alignment changes (GCC aligns loops and
labels by skipping up to a few bytes). After assembling, the order of the
functions in the object is read back (nm) and compared with the one asked
for: a mismatch fails the build. ORDER:

    identity       the compiler's order, through the same assembly step
    reverse        the compiler's order reversed
    seed:N         sorted by a hash of N and each function's name: functions
                   that two revisions share keep the same relative order, also
                   the renamed ones (.github/codegen-renames). Those for
                   eight lanes come after all others, as in revisions that
                   compiled them in a file of their own
    file:PATH      the names in PATH (one per line, # comments) in that order,
                   the others after them in the compiler's order, or where a
                   line "*" alone stands; a name may be a pattern
                   (*transform_internal: the function of every copy). A
                   function for eight lanes has its own name (passf8<0>/8).
                   Without a line for that name it comes after all others, in
                   the order of the lines for four lanes. A pattern sees names
                   without /8

    function_order.py permute IN.s OUT.s ORDER     the same, on one file
    function_order.py names OBJ                    the functions of an object, in order
    function_order.py selftest

Python 3.7 (the Raspberry Pi's) and later.
"""
import fnmatch
import hashlib
import os
import re
import subprocess
import sys
import tempfile

SECT = re.compile(r"^\s*(\.text|\.data|\.bss|\.section\s+.*|\.previous)\s*(?:[#;@].*)?$")
SECT_FULL = re.compile(r"^\s*\.section\s+([^,\s]+)\s*,")
SECT_SHORT = re.compile(r"^(\s*)\.section\s+([^,\s]+)\s*$")
CLANG_END = re.compile(r"^\s*[#;@/]+\s*-- End function")
FUNC_TYPE = re.compile(r"^\s*\.type\s+([^,\s]+)\s*,\s*[@%]function")
SIZE_SELF = re.compile(r"^\s*\.size\s+([^,\s]+)\s*,\s*\.-([^\s]+)\s*$")
# what follows GCC's ".size f, .-f" and still belongs to f: section switches,
# the size of its cold part and the labels that close its hot and cold parts
END_GROUP = re.compile(r"^\s*(\.text|\.section\s+.*|\.previous|\.size\s+\S+\.cold\S*\s*,.*|\.L(COLD|HOT)E\d+:)\s*$")
FILE_LEVEL = re.compile(r"^\s*(\.file|\.build_version|\.macosx_version_min|\.ios_version_min|\.intel_syntax|"
                        r"\.att_syntax|\.machine|\.arch|\.cpu|\.fpu|\.option|\.attribute|\.eabi_attribute|"
                        r"\.abiversion|\.syntax|\.ident)\b")
LABEL = re.compile(r"^([A-Za-z_.$][\w.$]*):")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import symbols  # noqa: E402 (next to this file)


class Error(Exception):
    pass


def base_name(name: str, eight: bool = False) -> str:
    """The function of the source: the name without Mach-O's underscore, a
    C++ name demangled and without its scope and parameters, and without
    the suffixes of clones and of GCC's cold parts (rfftf1_ps.isra.0,
    radf4_ps.cold, split_top_ps.part.0: symbols.source_name()). So a
    function has one name whether compiled as C or C++, and the seed:N and
    file:PATH orders place it the same way. A renamed function
    goes by its new name (symbols.current_name()). eight: a function of a file
    for eight lanes alone, which older revisions have (symbols.whole_object())."""
    return symbols.current_name(old_name(name, eight))


def old_name(name: str, eight: bool = False) -> str:
    """base_name(), but for the renames."""
    if name.startswith("_") and sys.platform == "darwin":
        name = name[1:]
    return symbols.COLD.sub("", symbols.source_name(name, eight))


class Section:
    """The assembler's section state: current and previous (for .previous)."""

    def __init__(self, cur=None, prev=None):
        self.cur, self.prev = cur, prev

    def see(self, line: str) -> None:
        m = SECT.match(line)
        if m:
            d = m.group(1).strip()
            if d == ".previous":
                self.cur, self.prev = self.prev, self.cur
            else:
                self.cur, self.prev = d, self.cur

    def copy(self):
        return Section(self.cur, self.prev)

    def directives(self) -> list:
        return ["\t" + d for d in (self.prev, self.cur) if d]


def split(lines):
    """(header, units, suffix, states, end): the file's header (kept first),
    one unit per function, what follows the last function, the section state
    at the start of each unit, and at the start of the suffix."""
    clang = any(CLANG_END.match(l) for l in lines)
    funcs = {m.group(1) for m in map(FUNC_TYPE.match, lines) if m}
    # the header: up to its last file-level directive before the first function
    # (with -g, Clang names more files with .file further down)
    first = next((i for i, l in enumerate(lines) if FUNC_TYPE.match(l)), None)
    if first is None:
        first = next((i for i, l in enumerate(lines)
                      if LABEL.match(l) and not LABEL.match(l).group(1).startswith(("L", "l", "."))), len(lines))
    hdr_end = max((i for i, l in enumerate(lines[:first]) if FILE_LEVEL.match(l) and not l.lstrip().startswith(".ident")),
                  default=-1) + 1
    sec = Section()
    for l in lines[:hdr_end]:
        sec.see(l)
    starts, states = [hdr_end], [sec.copy()]
    i, n = hdr_end, len(lines)
    while i < n:
        sec.see(lines[i])
        end = False
        if clang:
            end = bool(CLANG_END.match(lines[i]))
        else:
            m = SIZE_SELF.match(lines[i])
            if m and m.group(1) == m.group(2) and m.group(1) in funcs:
                end = True
                while i + 1 < n and END_GROUP.match(lines[i + 1]):
                    i += 1
                    sec.see(lines[i])
        if end:
            starts.append(i + 1)
            states.append(sec.copy())
        i += 1
    bounds = starts[1:]
    units = [lines[s:e] for s, e in zip(starts, bounds)]
    return lines[:hdr_end], units, lines[starts[-1]:], states[:-1], states[-1]


def unit_name(unit) -> str:
    """The function a unit defines: its .type (ELF), else its first label that
    is not local (Mach-O: L..., l...; ELF: .L...)."""
    for l in unit:
        m = FUNC_TYPE.match(l)
        if m:
            return m.group(1)
    for l in unit:
        m = LABEL.match(l)
        if m and not m.group(1).startswith(("L", "l", ".L")):
            return m.group(1)
    raise Error("a function without a name:\n" + "\n".join(unit[:12]))


def order_keys(names, spec: str, eight: bool = False):
    """The index of each unit in the new order. eight: base_name()."""
    kind, _, arg = spec.partition(":")
    idx = list(range(len(names)))
    if kind == "identity":
        return idx
    if kind == "reverse":
        return idx[::-1]
    if kind == "seed":
        def h(i):
            name = base_name(names[i], eight)
            return symbols.has_eight(name), hashlib.sha256(f"{arg}:{name}".encode()).hexdigest()
        return sorted(idx, key=lambda i: (h(i), i))
    if kind == "file":
        want = []
        with open(arg) as f:
            for line in f:
                line = line.split("#")[0].strip()
                if line:
                    want.append(line)
        # a name as it is first (GCC's clones: rfftf1_ps.isra.0), else by its
        # base, else by a pattern (*transform_internal: every copy's); a line
        # "*" alone is where the functions not named go (default: the end)
        exact, base, globs = {}, {}, []
        rest = len(want)
        for k, w in enumerate(want):
            if w == "*":
                rest = k
            elif any(c in w for c in "*?["):
                globs.append((w, k))
            else:
                exact.setdefault(w, k)
                base.setdefault(base_name(w), k)

        def pos(i):
            # (whether after all others, line). A symbol can be the same in the
            # files for four and for eight lanes. Its line is one for four then
            n = names[i]
            for key in (n, n.lstrip("_")):
                if key in exact:
                    return eight, exact[key]
            now, old = base_name(n, eight), symbols.without_lanes(old_name(n, eight))[0]
            if now in base:
                return False, base[now]
            last, now = symbols.has_eight(now), symbols.without_lanes(now)[0]
            if now in base:
                return last, base[now]
            return last, next((k for w, k in globs if fnmatch.fnmatchcase(now, w) or fnmatch.fnmatchcase(old, w)), rest)
        return sorted(idx, key=lambda i: (pos(i), i))
    raise Error(f"unknown order '{spec}': identity, reverse, seed:N or file:PATH")


def permute(text: str, spec: str, eight: bool = False):
    """(new text, [function names in the new order]). eight: base_name()."""
    lines = text.split("\n")
    header, units, suffix, states, end = split(lines)
    if not units:
        return text, []
    names = [unit_name(u) for u in units]
    symbols.prime(n[1:] if n.startswith("_") and sys.platform == "darwin" else n for n in names)
    order = order_keys(names, spec, eight)
    if order == list(range(len(units))):
        return text, names
    out = list(header)
    for k in order:
        out += states[k].directives() + units[k]
    out += end.directives() + suffix
    # a section's first mention may now be a short form (".section .rodata.str1.1")
    # whose flags came with a unit that moved later: give every short form the full one
    full = {}
    for l in lines:
        m = SECT_FULL.match(l)
        if m:
            full.setdefault(m.group(1), l.strip())

    def fix(l):
        m = SECT_SHORT.match(l)
        return m.group(1) + full[m.group(2)] if m and m.group(2) in full else l
    return "\n".join(fix(l) for l in out), [names[k] for k in order]


def run(*cmd) -> str:
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    if p.returncode:
        raise Error(f"{' '.join(cmd)}: {p.stderr.strip()}")
    return p.stdout


def object_names(obj: str) -> list:
    """The functions of an object file in the order the linker takes them:
    by address in their main code section (GCC's .cold parts left out), or,
    where each function has a section of its own (-ffunction-sections: the
    Android NDK), by the order of the sections."""
    out = []
    for line in run("nm", "-n", obj).splitlines():
        f = line.split()
        if len(f) == 3 and f[1] in "tT" and not f[2].startswith(("ltmp", ".L", "L")) and ".cold" not in f[2]:
            out.append((int(f[0], 16), f[2]))
    if len({a for a, _ in out}) == len(out):
        return [n for _, n in out]
    # sections per function: their index (objdump -h), then the address in them (objdump -t)
    index = {}
    for line in run("objdump", "-h", obj).splitlines():
        f = line.split()
        if len(f) >= 2 and f[0].isdigit():
            index.setdefault(f[1], int(f[0]))
    funcs = []
    for line in run("objdump", "-t", obj).splitlines():
        m = re.match(r"^([0-9a-fA-F]+)\s.{7}F\s+(\S+)\s+[0-9a-fA-F]+\s+(?:\.hidden\s+)?(\S+)$", line)
        if m and m.group(2) in index and ".cold" not in m.group(3) and not m.group(2).startswith(".text.unlikely"):
            funcs.append((index[m.group(2)], int(m.group(1), 16), m.group(3)))
    return [n for _, _, n in sorted(funcs)]


# flags that only the compiler takes: left out when assembling (Clang warns of them)
COMPILE_ONLY = re.compile(r"^(-D|-U|-I|-isystem|-include|-O|-std=|-W(?!a,)|-g|-M|-pedantic|-fvisibility)")
COMPILE_ONLY_ARG = {"-D", "-U", "-I", "-isystem", "-include", "-MT", "-MF", "-MQ"}


def launch(spec: str, cmd: list) -> int:
    if "-c" not in cmd or "-o" not in cmd:
        return subprocess.call(cmd)
    o, c = cmd.index("-o"), cmd.index("-c")
    obj = cmd[o + 1]
    s1, s2 = obj + ".s", obj + ".order.s"
    # no debug information (the Android NDK asks for it): its .loc lines need the numbers of the .file lines before them
    comp = [*cmd, "-g0"]
    comp[c], comp[o + 1] = "-S", s1
    r = subprocess.call(comp)
    if r:
        return r
    eight = symbols.whole_object(os.path.basename(obj))[1]
    with open(s1, encoding="latin-1") as f:
        text, names = permute(f.read(), spec, eight)
    with open(s2, "w", encoding="latin-1") as f:
        f.write(text)
    asm, skip = [], 0
    for k, a in enumerate(cmd):
        if skip:
            skip -= 1
        elif k in (c, o):
            skip = 1
        elif a in COMPILE_ONLY_ARG:
            skip = 1
        elif not COMPILE_ONLY.match(a):
            asm.append(a)
    r = subprocess.call(asm + ["-c", s2, "-o", obj])
    if r:
        return r
    got = [base_name(n, eight) for n in object_names(obj)]
    want = [base_name(n, eight) for n in names]
    # functions the assembler or compiler did not keep (none so far) are ignored
    common = set(got) & set(want)
    if [n for n in got if n in common] != [n for n in want if n in common]:
        os.remove(obj)
        raise Error(f"{obj}: the functions are not in the order asked for ({spec})")
    with open(obj + ".order", "w") as f:
        f.write(f"# {spec}\n" + "".join(n + "\n" for n in names))
    return 0


def selftest() -> int:
    """The functions of two revisions get the same order, also where a kernel
    of C became a template instance with another name."""
    renames = {"radf4_ps": "radf4<0>", "passf4_ln_ps": "passf4<4>", "radf8_ps": "radf8",
               "split_top3_il_ps": "split_top<3, 0>", "pffftd_real_finalize": "real_finalize"}
    old = ["rfftf1_ps", "zreorder_x", *renames, "transform_internal"]
    new = [renames.get(n, n) for n in old]
    # four and eight lanes of C, from a file each, and the same from one file.
    # The one file has the functions in the order of the two, one after the other
    mangled = "__ZN" if sys.platform == "darwin" else "_ZN"  # as old_name() takes it
    kernel = mangled + "12_GLOBAL__N_15Cplx%dINS_6LayoutINS_11SimdBackendELi%dEEEE6passf%dILi0EEEvv"
    files = {False: ["passf4_ps", "passf6_ps", "passf8_ps", "pffft_zreorder"],
             True: ["passf4_ps", "passf6_ps", "passf8_ps", "pffft_eight_zreorder"]}
    lanes = {e: [kernel % (n, 8 if e else 4, n) for n in (4, 6, 8)] + [api] for e, api in
             ((False, "pffft_zreorder"), (True, mangled + "12_GLOBAL__N_18EightApi8zreorderEv"))}
    failed = 0
    specs = ["seed:%d" % k for k in range(8)]
    with tempfile.TemporaryDirectory() as tmp:
        names, pattern, both_kinds = (os.path.join(tmp, n) for n in ("names", "pattern", "both-kinds"))
        for path, lines in ((names, "radf4_ps\n*\npassf4<4>\n"), (pattern, "passf4_*\n*_internal\n"),
                            (both_kinds, "passf8<?>\npassf6<0>\n*\npassf4_ps\n")):  # old and present names
            with open(path, "w") as f:
                f.write(lines)
        for spec in [*specs, "file:" + names]:
            ok = order_keys(old, spec) == order_keys(new, spec)
            failed += not ok
            print("%s: %s of the old and the new names" % ("ok" if ok else "FAILED", os.path.basename(spec)))
        for spec in [*specs, "file:" + names, "file:" + both_kinds]:
            both = lanes[False] + lanes[True]
            got = [both[k] for k in order_keys(both, spec)]
            ok = got == [lanes[e][k] for e in (False, True) for k in order_keys(files[e], spec, e)]
            failed += not ok
            print("%s: %s of a file for eight lanes and of one file" % ("ok" if ok else "FAILED", os.path.basename(spec)))
        # a pattern for the old names finds them in the old revision
        ok = [old[k] for k in order_keys(old, "file:" + pattern)][:2] == ["passf4_ln_ps", "transform_internal"]
        failed += not ok
        print("%s: a pattern of old names" % ("ok" if ok else "FAILED"))
    return 1 if failed else 0


def main(argv) -> int:
    try:
        if argv == ["selftest"]:
            return selftest()
        if len(argv) >= 4 and argv[0] == "cc" and argv[2] == "--":
            return launch(argv[1], argv[3:])
        if len(argv) == 4 and argv[0] == "permute":
            with open(argv[1], encoding="latin-1") as f:
                text, _ = permute(f.read(), argv[3])
            with open(argv[2], "w", encoding="latin-1") as f:
                f.write(text)
            return 0
        if len(argv) == 2 and argv[0] == "names":
            print("\n".join(object_names(argv[1])))
            return 0
    except Error as e:
        print(f"function_order.py: {e}", file=sys.stderr)
        return 1
    print(__doc__, file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
