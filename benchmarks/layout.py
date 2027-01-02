#!/usr/bin/env python3
"""Where the code of a pffft library lies, and what it is.

    python3 benchmarks/layout.py LIB [LIB ...]
    python3 benchmarks/layout.py loops LIB [FUNCTION ...]
    python3 benchmarks/layout.py diff LIB_A LIB_B [-v FUNCTION ...]
    python3 benchmarks/layout.py copies LIB [LIB ...]
    python3 benchmarks/layout.py selftest

The first form prints each library's functions with their address and its
offset modulo 64 (the alignment that decoders and op caches see).
compare_many.py --pads uses the functions here to show that each pad moved
the code as intended, and saves the addresses with its CSV.

loops lists, per function, where it starts and where its loops start (the
targets of backward branches inside it), with their offsets modulo 64 and
32 and their length in bytes.

diff compares the code of two libraries function by function, with the
addresses taken out (branch targets as FUNCTION+OFFSET, other addresses as
ADDR): which functions differ, by how many instructions. Two pads of one
revision must come out the same; for two revisions it shows which code
the change touched. -v prints the differences of the functions named.
Functions are paired by their names in the source, as the first form and
loops print them, with their copy where the library tells it (see copies):
rfftf1_ps [f32], whether it was compiled as C or as C++, and radf4<0> [f64]
for an instance of a template. A function for eight lanes ends in /8
(passf8<0>/8 [f32]). A kernel of an older revision goes by its present name
(.github/codegen-renames: radf4<0> for radf4_ps). FUNCTION
is such a name, or one without its copy, which stands for the function in
every copy. diff compares linked libraries, and code alone: a changed constant
or table is not seen, nor a call through the PLT that goes elsewhere. On Arm
the low bits of an address are an immediate, so functions that differ in
immediates only are counted apart and named. codegen.py compares static
libraries, and their data too.

The disassembly is llvm-objdump's (objdump on macOS is llvm-objdump; it reads
ELF, Mach-O and the DLLs that MSVC links, for x86 and Arm alike).

copies lists the copies of pffft_priv_impl.hpp in each library, the object
each came from and how many functions it has. A copy is a precision and a
tag: pffft_f32.cpp and pffft_f64.cpp are the copies f32 and f64; in a build with
SIMD variants every copy's external functions have the prefix
pffft_TAG_ or pffftd_TAG_, where TAG is the variant's id (x86_64_v3:
pffft_x86_64_v3_, the copy f32 x86_64_v3; the baseline's is baseline; in
libraries from before the variants were checked in, the variant's name in
lower case with every other character turned into _: SSE1+FMA, sse1_fma). The object that holds a copy's *_transform_main_lanes is
that copy, and every function of the object, static ones included, is part
of it. Older revisions compiled the functions for eight lanes in a file of
their own (pffft_eight.cpp): a copy then has two objects.

The addresses come from nm (llvm-nm or GNU nm: ELF and Mach-O), or, for a
library linked by MSVC or lld-link (clang-cl), from the map file that
layout_pad.cmake makes the linker write (pffft.map in the build directory). Static functions are
included: they are most of pffft's kernels. A name that occurs more than once
(the same static function in the f32 and the f64 object) gets #2, #3, ... in
the order of the addresses in the first form and in diff; functions() tells
the copies apart by their objects instead. The object of each function
comes from the map file with MSVC and lld-link (its last column, which also
names each function that the linker folded into another of the same code);
with ELF from the symbol table, where each object's static functions follow
the name of its source; with Mach-O from the map that layout_pad.cmake makes
Apple's linker write too (LIB.map, or pffft.map in the build directory).
Without one, the external functions go by their names and the static ones
are of an unknown copy: the tools then say so rather than guess.
"""
from __future__ import annotations

import bisect
import difflib
import re
import shutil
import statistics
import subprocess
import sys
from pathlib import Path
from typing import NamedTuple

import symbols


class Error(Exception):
    pass


def text_symbols(lib: Path) -> dict:
    """{name: address} of the functions in lib, in address order, by their
    names in the source (plain_name()) and their copies, so that a function
    which only one copy has does not take another copy's place."""
    return numbered(f._replace(name=plain_name(f) + (f" [{f.copy}]" if f.copy not in (None, UNKNOWN) else ""))
                    for f in functions(lib))


def is_named(name: str, names) -> bool:
    """Whether names has name (of text_symbols()), or it without its number
    or without its copy."""
    unnumbered = name.split("#")[0]
    return not {name, unnumbered, unnumbered.split(" [")[0]}.isdisjoint(names)


def numbered(fns) -> dict:
    """{name: address} of the functions fns (functions()), in address order;
    a name that occurs again gets #2, #3, ..."""
    out, seen = {}, {}
    for addr, name in sorted((f.addr, f.name) for f in fns):
        seen[name] = seen.get(name, 0) + 1
        out[name if seen[name] == 1 else f"{name}#{seen[name]}"] = addr
    return out


class Fn(NamedTuple):
    """A function of a library: its address and name; the object it came
    from (the name of its source without extensions: pffft, pffft_double;
    None if the library does not tell); the copy of pffft_priv_impl.hpp it is
    part of (copy_name(): "f32", "f64 x86_64_v3"; None for the functions of
    no copy, e.g. pffft_common.c's; UNKNOWN for a function whose object the
    library does not tell and whose name does not either); and its base (kernel_base(), and
    without the copy's prefix for the C functions of pffft_priv_impl.hpp:
    transform_main_lanes)."""
    addr: int
    name: str
    obj: str | None
    copy: str | None
    base: str


UNKNOWN = "?"

# the names after the prefix of the functions that each copy of pffft_priv_impl.hpp
# defines with external linkage (fft/api.hpp), and pffft[d]_zconvolve_no_accu.
# Only older revisions have new_setup_tuned (now priv_new_setup_tuned),
# transform_internal (now transform_main_lanes), and the
# real_* and cplx_* ones with the prefix: these are static
FUNC_BASES = {
    "new_setup", "new_setup_tuned", "priv_new_setup_tuned", "default_tuning", "destroy_setup", "transform", "transform_ordered",
    "transform_main_lanes", "transform_internal", "zreorder", "zconvolve_accumulate", "zconvolve", "zconvert_zp", "zconvolve_zp",
    "zconvolve_scale", "zconvolve_no_accu", "simd_size", "min_fft_size", "is_valid_size",
    "nearest_transform_size", "simd_arch", "cplx_finalize", "cplx_preprocess", "real_preprocess_4x4",
    "real_preprocess", "real_finalize_4x4", "real_finalize"}

# pffft_transform_main_lanes, pffftd_x86_64_v3_transform_main_lanes: one per copy.
# In older revisions pffft_transform_internal, ...
COPY_ANCHOR = re.compile(r"^(pffftd?)(?:_(\w+?))?_transform_(?:main_lanes|internal)$")


def kernel_base(name: str) -> str:
    """The function of the source that name belongs to: a C++ name
    demangled and without its scope and parameters, without the suffixes of
    compiler clones (GCC's .isra.0, .constprop.1, .part.0, .lto_priv.0,
    Clang's .llvm.N, and combinations; symbols.source_name()), and without
    that of the part of a function that GCC moves out of line (.cold)."""
    return symbols.COLD.sub("", symbols.source_name(name))


# static functions, by their base: older revisions gave them the prefix of
# their copy (pffftd_real_finalize)
UNPREFIXED = {"real_preprocess_4x4", "real_preprocess", "real_finalize_4x4", "real_finalize", "cplx_preprocess",
              "cplx_finalize"}


def c_name(name: str) -> str:
    """A name with C linkage without the suffixes of clones and .cold."""
    return symbols.CLONE.sub("", symbols.COLD.sub("", name))


def plain_name(f: Fn) -> str:
    """The name of a function that two revisions share, whether each has it
    as C or as C++: demangled, without scope and parameters
    (symbols.source_name()), and for UNPREFIXED without the copy's prefix. The
    suffixes of clones and .cold stay: each is code of its own. A function for
    eight lanes ends in /8, or is one of Api<8>."""
    cold = symbols.COLD.search(f.name)
    name = f.name[:cold.start()] if cold else f.name
    clone = symbols.CLONE.search(name)
    base, lanes = symbols.without_lanes(f.base)
    base = base + lanes if base in UNPREFIXED else symbols.source_name(name, eight=bool(lanes))
    return base + (clone.group(0) if clone else "") + (cold.group(0) if cold else "")


def is_cold(name: str) -> bool:
    """A part that GCC moved out of a function (name.cold): it lies away
    from the function, among the code that rarely runs."""
    return re.search(r"\.cold(\.\d+)?$", name) is not None


def variant_tags(variant: str) -> list:
    """The tags that the copy which runs SIMD variant variant (its name, as
    pffft_variant_name() gives it) can have in a build with variants:
    the variant's id, after the / of its name (AVX/x86_64_v3: x86_64_v3, its
    functions pffftd_x86_64_v3_...), or baseline for a name without one
    (SSE2); then, for libraries from before the variants were checked in,
    the name in lower case, every character but letters and digits turned
    into _ (SSE1+FMA: sse1_fma)."""
    new = variant.split("/", 1)[1] if "/" in variant else "baseline"
    return [new, re.sub(r"[^a-z0-9]", "_", variant.lower())]


def copy_name(prec: str, tag: str) -> str:
    """"f32" or "f64 x86_64_v3": a copy by its precision and tag (empty for a
    build without variants, whose copies have pffft's own names)."""
    return f"{prec} {tag}" if tag else prec


def copy_prefixes(names) -> dict:
    """{prefix: copy} of the copies whose *_transform_main_lanes is among
    names: pffft_ -> f32, pffftd_x86_64_v3_ -> f64 x86_64_v3."""
    out = {}
    for name in names:
        m = COPY_ANCHOR.match(c_name(name))
        if m:
            tag = m.group(2) or ""
            out[f"{m.group(1)}_{tag + '_' if tag else ''}"] = copy_name("f64" if m.group(1) == "pffftd" else "f32", tag)
    return out


def named_copy(name: str, prefixes: dict):
    """(copy, base) of a function that its name puts into a copy: the
    prefix of the copy and one of FUNC_BASES (pffftd_x86_64_v3_transform ->
    f64 x86_64_v3, transform), or validate_PREFIXsimd[_ex]; else (None,
    None). In a build without variants, pffft_common.c's functions have the
    prefix too (pffft_aligned_malloc), but not a name of FUNC_BASES."""
    base = c_name(name)
    for prefix in sorted(prefixes, key=len, reverse=True):  # the longest first: pffft_sse1_fma_ before pffft_sse1_
        if base.startswith(prefix) and base[len(prefix):] in FUNC_BASES:
            return prefixes[prefix], base[len(prefix):]
        if base in (f"validate_{prefix}simd", f"validate_{prefix}simd_ex"):
            return prefixes[prefix], "validate_simd" + base[len(f"validate_{prefix}simd"):]
    return None, None


def obj_stem(path: str) -> str:
    """The object of a map or symbol table by the name of its source:
    pffft_f32.obj, MSVCRT:utility.obj and .../pffft_f32.cpp.o as pffft_f32 and
    utility, by the present name (symbols.current_object(): pffft.cpp is
    pffft_f32). The self-test of a copy, an object of its own (selftest_f32.cpp),
    counts as a part of the copy's object: older revisions have one object for
    both."""
    stem = re.split(r"[/\\:]", path)[-1]
    for ext in (".obj", ".o", ".c", ".cpp", ".cc", ".S", ".s"):
        stem = stem.removesuffix(ext)
    stem = symbols.current_object(stem)
    if stem.startswith("selftest_"):
        stem = stem.removeprefix("selftest_")
        if stem in ("f32", "f64") or stem.startswith("dispatch_"):
            stem = "pffft_" + stem
    return stem


def one_copy(fns: list) -> list:
    """[Fn] with one copy for four and eight lanes. A library of an older
    revision has two, as it had two files (symbols.whole_object()). Its
    copies f32 and "f32 eight" are the copy f32 here, and the base of a
    function for eight lanes ends in /8."""
    out = []
    for f in fns:
        copy, eight = symbols.whole_object((f.copy or "").replace(" ", "_"))
        if eight:
            base = f.base if symbols.has_eight(f.base) else f.base + symbols.EIGHT
            f = f._replace(copy=copy.replace("_", " ", 1), base=base)
        out.append(f)
    return out


def functions(lib: Path) -> list:
    """The functions of lib (static ones included), each with the object
    and the copy it came from: [Fn], in no particular order."""
    return attribute(lib)[0]


def attribute(lib: Path):
    """(functions(lib), where their objects came from: "map file NAME",
    "ld64 map file NAME", "ELF file entries", or "names only (...)")."""
    fns, source = library_functions(lib)
    return one_copy(fns), source


def library_functions(lib: Path):
    """attribute(), with a copy per file (one_copy())."""
    lib = Path(lib)
    if lib.suffix.lower() == ".dll":
        path = find_map(lib)
        found = [(a, n, obj_stem(o) if o else None) for a, n, o in map_symbols(path, objects=True)]
        return with_copies(found), f"map file {path.name}"
    if magic(lib) in ELF:
        return elf_functions(lib), "ELF file entries"
    syms = nm_symbols(lib, kinds=True)
    try:
        path = find_map(lib)
    except Error:
        path = None
    if path is not None:
        objs = ld64_map_objects(path)
        if objs is not None and all(objs.get((a, n)) for a, n, _ in syms):
            # several names at one address: one has the object, the others were folded into it
            for v in objs.values():
                v.sort(key=lambda o: o is None)
            return with_copies([(a, n, objs[a, n].pop(0)) for a, n, _ in syms]), f"ld64 map file {path.name}"
        why = f"{path.name} is not the map of this library"
    else:
        why = "no map file: layout_pad.cmake makes the linker write one"
    # without objects: the names put the external functions into their copy
    # or into none; a static function's copy is unknown
    prefixes = copy_prefixes(n for _, n, _ in syms)
    out = []
    for addr, name, kind in syms:
        copy, base = named_copy(name, prefixes)
        if copy is None:
            copy, base = (UNKNOWN if kind == "t" else None), kernel_base(name)
        out.append(Fn(addr, name, None, copy, base))
    return out, f"names only ({why})"


def with_copies(found) -> list:
    """[Fn] from [(address, name, object or None)]: an object is the copy
    whose *_transform_main_lanes it holds. A function without an object (one
    that Apple's linker folded into another of the same code) goes by its
    name, or is of an unknown copy."""
    prefixes = copy_prefixes(n for _, n, _ in found)
    copy_of = {}
    for _, name, obj in found:
        if COPY_ANCHOR.match(name) and obj is not None:
            copy_of[obj] = named_copy(name, prefixes)[0]
    prefix_of = {c: p for p, c in prefixes.items()}
    out = []
    for addr, name, obj in found:
        if obj is None:
            copy, base = named_copy(name, prefixes)
            out.append(Fn(addr, name, None, copy or UNKNOWN, base or kernel_base(name)))
        else:
            out.append(Fn(addr, name, obj, copy_of.get(obj), func_base(name, prefix_of.get(copy_of.get(obj)))))
    return out


def func_base(name: str, prefix) -> str:
    """kernel_base(name), without prefix if the rest is one of FUNC_BASES."""
    return (named_copy(name, {prefix: ""})[1] if prefix else None) or kernel_base(name)


ELF = {b"\x7fELF"}
MACH_O = {b"\xcf\xfa\xed\xfe", b"\xce\xfa\xed\xfe", b"\xca\xfe\xba\xbe"}  # 64 and 32 bits, universal


def magic(lib: Path) -> bytes:
    """The first bytes of lib, or of the first object in a static library, which
    tell its format: ELF, MACH_O or neither."""
    try:
        with open(lib, "rb") as f:
            head = f.read(4)
            if head != b"!<ar":
                return head
            # members: a header of 60 bytes (size at 48, a name's length in
            # "#1/N" of BSD's, which stands before the contents), then the
            # contents, padded to an even length
            f.seek(8)
            while len(h := f.read(60)) == 60:
                size, at = int(h[48:58]), f.tell()
                if h.startswith(b"#1/"):
                    f.seek(int(h[3:16]), 1)
                head = f.read(4)
                if head in ELF or head in MACH_O:
                    return head
                f.seek(at + size + size % 2)
            return head
    except OSError as e:
        raise Error(f"{lib}: {e.strerror or e}")


def run_nm(lib: Path, *options) -> str:
    nm = next((t for t in ("llvm-nm", "nm") if shutil.which(t)), None)
    if nm is None:
        raise Error("no nm on the PATH")
    p = subprocess.run([nm, *options, str(lib)], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if p.returncode:
        raise Error(f"{nm} {lib}: {p.stderr.strip()}")
    return p.stdout


def nm_symbols(lib: Path, kinds: bool = False) -> list:
    """[(address, name)] of the functions in lib's symbol table (with kinds:
    [(address, name, t or T)])."""
    out, macho = [], magic(lib) in MACH_O
    for line in run_nm(lib, "--defined-only").splitlines():
        f = line.split()
        if len(f) == 3 and f[1] in "tT":
            name = f[2]
            if macho:
                name = name.removeprefix("_")  # Mach-O C names
            out.append((int(f[0], 16), name, f[1]) if kinds else (int(f[0], 16), name))
    symbols.prime(x[1] for x in out)
    return out


def elf_functions(lib: Path) -> list:
    """[Fn] of an ELF library, from its symbol table in the order of the
    file (nm -a -p, GNU nm and llvm-nm alike): each object's local symbols
    follow an entry with the name of its source (a pffft_f32.cpp). Static functions
    so carry their object. The linker puts the hidden functions (a
    pffft_transform_main_lanes) after an entry without a name (GNU ld; lld
    keeps them in their object's group), and the exported ones come last:
    their names put them into their copy (named_copy()). An object is the
    copy whose named functions are mostly in its group, or lie after one
    of its functions: the nearest function of a group before them is of
    that object. (Not in a span from an object's first function on: the
    setup code that GCC puts into .text.unlikely lies at the start of
    .text, before every object's other code.)"""
    plain = set(nm_symbols(lib))
    grouped, loose, obj = [], [], None
    for line in run_nm(lib, "-a", "-p").splitlines():
        f = line.split()
        if len(f) in (2, 3) and f[1] == "a":
            # a source file (at 0, with an extension), or the end of the
            # objects (no name); not another absolute symbol (_DYNAMIC, shift)
            if len(f) == 2:
                obj = None
            elif int(f[0], 16) == 0 and "." in f[2]:
                obj = obj_stem(f[2])
        elif len(f) == 3 and f[1] in "tT":
            name = f[2]
            if (int(f[0], 16), name) not in plain:  # nm -a only: sections (.text), Arm's $x
                continue
            if f[1] == "t" and obj is not None:
                grouped.append((int(f[0], 16), name, obj))
            else:
                loose.append((int(f[0], 16), name))
    prefixes = copy_prefixes([n for _, n, _ in grouped] + [n for _, n in loose])
    # GCC's .cold parts lie elsewhere, before every object's code
    marks = sorted((addr, o) for addr, name, o in grouped if not is_cold(name))
    bounds = [a for a, _ in marks]
    votes = {}
    for addr, name, o in grouped:
        copy = named_copy(name, prefixes)[0]
        if copy:
            votes.setdefault(copy, {}).setdefault(o, 0)
            votes[copy][o] += 1
    for addr, name in loose:
        copy, k = named_copy(name, prefixes)[0], bisect.bisect_right(bounds, addr) - 1
        if copy and k >= 0:
            votes.setdefault(copy, {}).setdefault(marks[k][1], 0)
            votes[copy][marks[k][1]] += 1
    # the copy with the most votes chooses first: a small one (eight lanes) can
    # have most of its few in another copy's object
    obj_of, copy_of = {}, {}
    for copy, by in sorted(votes.items(), key=lambda kv: -max(kv[1].values())):
        o = max(by, key=by.get)
        if 2 * by[o] > sum(by.values()) and o not in copy_of:
            obj_of[copy], copy_of[o] = o, copy
    # An object for eight lanes can be left without a copy. It then belongs to the
    # copy of the object next to it
    for o in {o for _, _, o in grouped} - set(copy_of):
        whole, eight = symbols.whole_object(o)
        copy = copy_of.get(whole) if eight else None
        if copy:
            copy += "_eight" if " " in copy else " eight"
            obj_of[copy], copy_of[o] = o, copy
    prefix_of = {c: p for p, c in prefixes.items()}
    out = [Fn(a, n, o, copy_of.get(o), func_base(n, prefix_of.get(copy_of.get(o)))) for a, n, o in grouped]
    for addr, name in loose:
        copy, base = named_copy(name, prefixes)
        if copy is None:
            copy, base = None, kernel_base(name)
        out.append(Fn(addr, name, obj_of.get(copy) if copy else None, copy, base))
    return out


def find_map(lib: Path) -> Path:
    """LIB.map next to lib (a copy that compare_many.py saved), or pffft.map
    in the build directory of lib (the one with CMakeCache.txt)."""
    if lib.with_suffix(".map").is_file():
        return lib.with_suffix(".map")
    for d in [lib.parent, *lib.parents]:
        if (d / "pffft.map").is_file():
            return d / "pffft.map"
        if (d / "CMakeCache.txt").is_file():
            break
    raise Error(f"no pffft.map for {lib}: was it built with layout_pad.cmake?")


# " 0001:00000a40       passf4_ps                  0000000180001a40 f   pffft_f32.obj"
MAP_LINE = re.compile(r"^\s*([0-9a-fA-F]{4}):[0-9a-fA-F]{8}\s+(\S+)\s+([0-9a-fA-F]{8,16})\s+(f\s+)?")


# " 0001:00000000 00033a77H .text                   CODE"
MAP_SECTION = re.compile(r"^\s*([0-9a-fA-F]{4}):[0-9a-fA-F]{8}\s+[0-9a-fA-F]+H\s+\S+\s+CODE\s*$")


def map_symbols(path: Path, objects: bool = False) -> list:
    """Functions of an MSVC map file, publics and statics: the lines marked f
    (function); the pad, which is data, by its name. lld-link (clang-cl)
    marks no line f: there every symbol in a section of code counts, but for
    the records of the compiler (.bf, .ef, $LN11, ...). [(address, name)],
    with objects [(address, name, Lib:Object or None)]: the last column says
    which object each function came from, also where the linker folded the
    identical code of several functions into one (/OPT:ICF), which leaves
    their names at one address."""
    text = path.read_text(errors="replace").splitlines()
    code = {m.group(1) for m in map(MAP_SECTION.match, text) if m}
    lines = [(m, line) for line in text for m in [MAP_LINE.match(line)] if m]
    marked = any(m.group(4) for m, _ in lines)
    out = []
    for m, line in lines:
        name = m.group(2)
        lld = not marked and m.group(1) in code and not name.startswith((".", "$"))  # not .bf/.ef, $LN11
        if m.group(4) or name == "pffft_layout_pad" or lld:
            if objects:
                rest = line[m.end():].split()
                rest = rest[1:] if rest[:1] == ["i"] else rest  # f i: an inline function
                out.append((int(m.group(3), 16), name, rest[0] if rest else None))
            else:
                out.append((int(m.group(3), 16), name))
    return out


def ld64_map_objects(path: Path):
    """{(address, name): [object or None, ...]} of the code of a map file
    that Apple's linker writes (-map; as ld-prime writes it), or None if
    path is not one: its Object files are numbered, and each of its Symbols
    gives the number of the object it came from. A function that the linker
    folded into another of the same code is listed with no object (0,
    "linker synthesized"), at that one's address: then several objects come
    under one name and address."""
    objs, text_range, out, part = {}, None, {}, None
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith("#"):
            head = line[1:].strip().rstrip(":")
            if head in ("Object files", "Sections", "Symbols", "Dead Stripped Symbols"):
                part = head
            continue
        if part == "Object files":
            m = re.match(r"^\[\s*(\d+)\]\s+(.*)$", line)
            if m:
                objs[int(m.group(1))] = m.group(2)
        elif part == "Sections":
            f = line.split()
            if len(f) == 4 and f[2:] == ["__TEXT", "__text"]:
                text_range = (int(f[0], 16), int(f[0], 16) + int(f[1], 16))
        elif part == "Symbols":
            m = re.match(r"^0x([0-9A-Fa-f]+)\s+0x[0-9A-Fa-f]+\s+\[\s*(\d+)\]\s+(.*)$", line)
            if m and text_range and text_range[0] <= int(m.group(1), 16) < text_range[1]:
                name = m.group(3).removeprefix("_")  # Mach-O C names, as nm_symbols() reads them
                # [0] "linker synthesized": a function folded into another of the same code
                k = int(m.group(2))
                out.setdefault((int(m.group(1), 16), name), []).append(obj_stem(objs[k]) if k and k in objs else None)
    if not objs or text_range is None:
        return None
    return out


def shift(base: dict, moved: dict) -> dict:
    """How far moved's functions lie from base's, for the names in both:
    {"shift": the most common difference, "same": how many functions moved by
    it, "of": of how many, "groups": {difference: functions}}. The objects
    of a library can move by different amounts (each by its pad, and by the
    pads of the objects before it), and the start-up code in front of the
    first object does not move."""
    common = [n for n in base if n in moved and not n.startswith("pffft_layout_pad")]
    if not common:
        return {"shift": None, "same": 0, "of": 0, "groups": {}}
    d = [moved[n] - base[n] for n in common]
    groups = {}
    for x in d:
        groups[x] = groups.get(x, 0) + 1
    mode = max(groups, key=groups.get)
    return {"shift": mode, "same": groups[mode], "of": len(d),
            "groups": dict(sorted(groups.items(), key=lambda kv: -kv[1]))}


def objdump() -> str:
    for tool in ("llvm-objdump", "objdump"):
        path = shutil.which(tool)
        if path:
            p = subprocess.run([path, "--version"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            if "LLVM" in p.stdout:
                return path
    raise Error("no llvm-objdump on the PATH (objdump on macOS is one)")


LINE = re.compile(r"^\s*([0-9a-fA-F]+):\s+(.*)$")
HEX = re.compile(r"0x([0-9a-fA-F]+)")
BRANCH = re.compile(r"^(j[a-z]*|loop[a-z]*|b(\.[a-z]+)?|b[a-z]{2}(\.w)?|cbn?z|tbn?z)$")


def disassemble(lib: Path) -> dict:
    """{function: [(address, instruction text), ...]} for the functions of
    text_symbols(lib), the comments of the disassembler taken out. Functions
    that the linker folded onto one address (the same code: MSVC's /OPT:ICF,
    e.g. split_sub_ifac of the f32 and the f64 object) share one list."""
    names = {}
    for n, a in text_symbols(lib).items():
        if n != "pffft_layout_pad":
            names.setdefault(a, []).append(n)
    addrs = sorted(names)
    starts = [(a, names[a][0]) for a in addrs]
    p = subprocess.run([objdump(), "-d", "--no-show-raw-insn", str(lib)], stdout=subprocess.PIPE,
                       stderr=subprocess.PIPE, text=True)
    if p.returncode:
        raise Error(f"objdump {lib}: {p.stderr.strip()}")
    out, text_section = {}, False
    for line in p.stdout.splitlines():
        if line.startswith("Disassembly of section "):
            # only the code of the functions: not the stubs, the PLT, ...
            sect = line[len("Disassembly of section "):].rstrip(":").strip()
            text_section = sect in (".text", "__TEXT,__text")
            continue
        m = LINE.match(line)
        if not m or not text_section:
            continue
        addr = int(m.group(1), 16)
        k = bisect.bisect_right(addrs, addr) - 1
        if k < 0:
            continue
        text = re.split(r"\s+(?:;|//)\s|\s+##?\s", m.group(2).strip())[0].strip()
        if not text or text.startswith("<"):
            continue
        out.setdefault(starts[k][1], []).append((addr, text))
    # Without symbols in the file (MSVC's DLLs) objdump decodes on from the
    # padding between functions, which can swallow a function's first bytes:
    # such a function is decoded again from its own start.
    ends = {n: (addrs[i + 1] if i + 1 < len(addrs) else None) for i, (_, n) in enumerate(starts)}
    for addr, name in starts:
        if name in out and out[name][0][0] != addr:
            out[name] = decode_range(lib, addr, ends[name]) or out[name]
        for other in names[addr][1:]:
            if name in out:
                out[other] = out[name]
    return out


def decode_range(lib: Path, start: int, stop) -> list:
    """[(address, text)] from start to stop (None: to the end of the section)."""
    cmd = [objdump(), "-d", "--no-show-raw-insn", f"--start-address={start:#x}", str(lib)]
    if stop is not None:
        cmd.insert(-1, f"--stop-address={stop:#x}")
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    out = []
    for line in p.stdout.splitlines():
        m = LINE.match(line)
        if m:
            text = re.split(r"\s+(?:;|//)\s|\s+##?\s", m.group(2).strip())[0].strip()
            if text and not text.startswith("<"):
                out.append((int(m.group(1), 16), text))
    return out


def normalize(insns, code: dict, immediates: bool = True) -> list:
    """The instructions without addresses: targets inside a function of code
    (disassemble()) as <FUNCTION+OFFSET>, other addresses (0x1000 and up)
    and displacements from the instruction pointer as ADDR. A displacement
    from another register (0x1040(%rsp)) is kept. Immediates (#...
    on Arm, $... on x86) are kept, or with immediates=False replaced by IMM:
    on Arm the low bits of a data address are an immediate, which moves
    with the code."""
    starts = sorted((v[0][0], n) for n, v in code.items())
    addrs = [a for a, _ in starts]
    # one past the last instruction: a target inside a function is the start of
    # one of its instructions, and the stubs may follow the code at once
    lo, hi = (addrs[0], max(v[-1][0] for v in code.values()) + 1) if addrs else (0, 0)

    def sub(m):
        v = int(m.group(2), 16)
        if lo <= v < hi:
            k = bisect.bisect_right(addrs, v) - 1
            return f"{m.group(1)}<{starts[k][1]}+{v - starts[k][0]:#x}>"
        return m.group(1) + ("ADDR" if v >= 0x1000 else m.group(0)[len(m.group(1)):])

    def outside(m):  # a target outside the functions: a stub, the PLT (the label of a stub can be wrong)
        v = int(m.group(1), 16)
        return m.group(0) if lo <= v < hi else "<EXT>"

    out = []
    for _, text in insns:
        text = re.sub(r"0x([0-9a-fA-F]+) <([^>]*)>", outside, text)
        # the disassembler's label after an address inside the functions goes: sub() names it
        text = " ".join(re.sub(r"(0x[0-9a-fA-F]+)\s*<[^>]*>", r"\1", text).split())
        # and after a distance (adr r1, #8 <f+0x7e>), which says the same without the symbol's raw name
        text = re.sub(r"(#-?\d+) <[^>]*>", r"\1", text)
        if text.split()[0] == "adrp":  # a page: of data, or of anything
            text = re.sub(r",\s*\S+$", ", PAGE", text)
        text = re.sub(r"-?0x[0-9a-fA-F]+\(%rip\)", "ADDR(%rip)", text)
        text = re.sub(r"\[rip ?[+-] ?0x[0-9a-fA-F]+\]", "[rip+ADDR]", text)
        if not immediates:
            text = re.sub(r"[#$]-?(0x[0-9a-fA-F]+|\d+)", "IMM", text)
        out.append(re.sub(r"(^|[^#$\w])0x([0-9a-fA-F]+)(?![0-9a-fA-F]*\([%,])", sub, text))
    return out


def loops(insns) -> list:
    """(head, end) of each backward branch inside the function: the loop
    runs from head to the branch at end."""
    if not insns:
        return []
    start, out = insns[0][0], []
    for addr, text in insns:
        mnemonic = text.split()[0].lower()
        if not BRANCH.match(mnemonic):
            continue
        for m in HEX.finditer(text):
            v = int(m.group(1), 16)
            if start <= v <= addr:
                out.append((v, addr))
                break
    return sorted(set(out))


def cmd_loops(lib: Path, names) -> None:
    code = disassemble(lib)
    for name, insns in code.items():
        if names and not is_named(name, names):
            continue
        start = insns[0][0]
        print(f"{name}: {start:#x} (mod 64: {start % 64}), {insns[-1][0] - start + 4} bytes")
        for head, end in loops(insns):
            print(f"  loop +{head - start:#06x}: mod 64 {head % 64:2d}, mod 32 {head % 32:2d}, {end - head + 4:4d} bytes")


def cmd_diff(a: Path, b: Path, verbose) -> None:
    sys.stdout.writelines(diff_lines(disassemble(a), disassemble(b), verbose))


def current(name: str) -> str:
    """A name of text_symbols() with the function's present name
    (symbols.current_name()). What follows the name stays."""
    m = re.match(r"\w+(?!\w|<)", name)
    return symbols.current_name(m.group(0)) + name[m.end():] if m else name


def diff_lines(code_a: dict, code_b: dict, verbose):
    """What diff prints of two libraries (disassemble())."""
    code_a, code_b = ({current(n): v for n, v in c.items()} for c in (code_a, code_b))
    verbose = {n for v in verbose for n in (v, current(v))}
    same = pad = 0
    imm = []
    for name in sorted(set(code_a) | set(code_b)):
        if name not in code_a or name not in code_b:
            yield f"only in {'B' if name in code_b else 'A'}: {name}\n"
            continue
        na, nb = normalize(code_a[name], code_a), normalize(code_b[name], code_b)
        if na == nb:
            same += 1
            continue
        x86 = any("%" in t for t in na)  # where an immediate holds no part of an address
        if not x86 and normalize(code_a[name], code_a, False) == normalize(code_b[name], code_b, False):
            imm.append(name)
            if is_named(name, verbose):
                yield from difflib.unified_diff([x + "\n" for x in na], [x + "\n" for x in nb], "A", "B", n=2)
            continue
        if [t for t in na if is_padding(t)] != [t for t in nb if is_padding(t)] \
                and loose(code_a[name], code_a, x86) == loose(code_b[name], code_b, x86):
            pad += 1
            continue
        changed = sum(1 for op in difflib.SequenceMatcher(None, na, nb, autojunk=False).get_opcodes() if op[0] != "equal")
        yield f"differs: {name}: {len(na)} -> {len(nb)} instructions, {changed} changed runs\n"
        if is_named(name, verbose):
            yield from difflib.unified_diff([x + "\n" for x in na], [x + "\n" for x in nb], "A", "B", n=2)
    if imm:
        yield f"other immediates (-v FUNCTION prints them): {', '.join(imm)}\n"
    yield (f"{same} functions the same, {len(imm)} the same but for immediates (e.g. the low bits of data addresses "
           "on Arm)" + (f", {pad} the same but for alignment no-ops and data in the code (another order of the"
                        " functions: compare_many.py --orders)" if pad else "") + "\n")


def selftest_eight_object() -> bool:
    """elf_functions() of what nm prints of a library with a file for eight
    lanes. No function with a name of its copy lies in the code of that file."""
    global run_nm, nm_symbols
    text = ("0 a pffft.cpp\n10 t passf8_ps\n0 a pffft_eight.cpp\n20 t passf8_ps\n0 a\n"
            "18 t pffft_transform_internal\n1c t pffft_eight_transform_internal\n")
    kept = run_nm, nm_symbols
    run_nm = lambda lib, *options: text
    nm_symbols = lambda lib: [(int(f[0], 16), f[2]) for f in map(str.split, text.splitlines()) if f[1] == "t"]
    try:
        fns = elf_functions(Path("libpffft.so"))
    finally:
        run_nm, nm_symbols = kept
    return [(f.obj, f.copy) for f in fns] == [("pffft_f32", "f32"), ("pffft_f32_eight", "f32 eight"),
                                              ("pffft_f32", "f32"), ("pffft_f32_eight", "f32 eight")]


def selftest() -> int:
    """diff takes out addresses, and nothing else."""
    def lib(at: int, *texts) -> dict:
        """A library whose function f, of these instructions, starts at at."""
        return {"g": [(0x1000, "ret")], "f": [(at + 4 * k, t) for k, t in enumerate(texts)]}
    failed = 0
    for what, a, b, want in (
            ("a branch", ("jmp 0x2000 <f>", "ret %x"), ("jmp 0x3000 <f>", "ret %x"), "2 functions the same"),
            ("a branch inside a function", ("jmp 0x2000 <f>", "ret %x"), ("jmp 0x3004 <f+0x4>", "ret %x"), "differs: f"),
            ("an address of data", ("leaq 0x5678(%rip), %rax",), ("leaq 0x4678(%rip), %rax",), "2 functions the same"),
            ("a displacement", ("movaps 0x1040(%rsp), %xmm0",), ("movaps 0x1050(%rsp), %xmm0",), "differs: f"),
            ("a displacement below zero", ("movaps -0x1040(%rbp), %xmm0",), ("movaps -0x1050(%rbp), %xmm0",),
             "differs: f"),
            ("a displacement in the range of the code", ("movl 0x1000(%rsp), %eax",), ("movl 0x1000(%rsp), %eax",),
             "2 functions the same"),
            ("a displacement and an index", ("movl 0x1040(,%rcx,4), %eax",), ("movl 0x1050(,%rcx,4), %eax",),
             "differs: f"),
            ("an immediate of x86", ("shufps $0x1b, %xmm0, %xmm1",), ("shufps $0x4e, %xmm0, %xmm1",), "differs: f"),
            ("an immediate of Arm", ("add x0, x0, #0x10",), ("add x0, x0, #0x20",), "other immediates"),
            ("other padding before a loop", ("nop", "addl %eax, %eax", "jne 0x2004 <f+0x4>"),
             ("nop", "nopw (%rax)", "addl %eax, %eax", "jne 0x3008 <f+0x8>"), "alignment no-ops"),
            ("other padding and another target", ("nop", "addl %eax, %eax", "jne 0x2004 <f+0x4>"),
             ("nop", "nopw (%rax)", "addl %eax, %eax", "jne 0x300c <f+0xc>"), "differs: f"),
            ("a register", ("fadd v0.4s, v1.4s, v2.4s",), ("fadd v0.4s, v1.4s, v3.4s",), "differs: f")):
        text = "".join(diff_lines(lib(0x2000, *a), lib(0x3000, *b), []))
        ok = want in text
        failed += not ok
        print(f"{'ok' if ok else 'FAILED'}: {what}: {text.splitlines()[0]}")
    old, new = ({n: [(0x1000, "ret")]} for n in ("radf4_ps [f32]", "radf4<0> [f32]"))
    ok = "1 functions the same" in "".join(diff_lines(old, new, []))
    failed += not ok
    print(f"{'ok' if ok else 'FAILED'}: a renamed kernel")
    # four and eight lanes from two files of C, and from one file
    cplx8 = "_ZN12_GLOBAL__N_15Cplx8INS_6LayoutINS_11SimdBackendELi%dEEEE6passf8ILi0EEEvv"
    api8 = "_ZN12_GLOBAL__N_111out_of_lineITnDaXadL_ZNS_3ApiILi8EE%sEvEEJEEEDaDpT0_"
    two = with_copies([(1, "passf8_ps", "pffft"), (2, "passf8_ps", "pffft_eight"), (3, "pffft_transform_internal", "pffft"),
                       (4, "pffft_eight_transform_internal", "pffft_eight"), (5, "pffft_eight_cplx_finalize", "pffft_eight"),
                       (6, "pffft_x_eight_zreorder", "x_eight"), (7, "pffft_x_eight_transform_internal", "x_eight")])
    one = with_copies([(1, cplx8 % 4, "pffft"), (2, cplx8 % 8, "pffft"), (3, "pffft_transform_main_lanes", "pffft"),
                       (4, api8 % "9transform", "pffft"),
                       (5, "_ZN12_GLOBAL__N_13FftINS_6LayoutINS_11SimdBackendELi8EEEE13cplx_finalizeEv", "pffft"),
                       (6, api8 % "8zreorder", "x"), (7, api8 % "9transform", "x"),
                       (8, "pffft_x_transform_main_lanes", "x")])
    names = [[current(f"{plain_name(f)} [{f.copy}]") for f in one_copy(fns)] for fns in (two, one)]
    ok = names[0] == names[1][:7] == ["passf8<0> [f32]", "passf8<0>/8 [f32]", "pffft_transform_main_lanes [f32]",
                                      "Api<8>::transform [f32]", "cplx_finalize/8 [f32]", "Api<8>::zreorder [f32 x]",
                                      "Api<8>::transform [f32 x]"]
    ok = ok and list(copies(one_copy(two))) == list(copies(one_copy(one))) == ["f32", "f32 x"]
    failed += not ok
    print(f"{'ok' if ok else 'FAILED'}: four and eight lanes from two files and from one" + ("" if ok else f": {names}"))
    ok = selftest_eight_object()
    failed += not ok
    print(f"{'ok' if ok else 'FAILED'}: the object for eight lanes, with its hidden function in the other object's code")
    return 1 if failed else 0


NOP = re.compile(r"^(nop\w*|xchg\s+%ax,\s*%ax|(data16\s+)*(cs\s+)?nop\w*)\b", re.I)
DATA = re.compile(r"^(\.word|\.short|\.byte|\.long|\.quad|\.inst)\b")


def is_padding(text: str) -> bool:
    """An alignment no-op, or data in the code."""
    return bool(NOP.match(text) or DATA.match(text) or re.match(r"^[0-9a-f]{2}( [0-9a-f]{2})* \.", text))


def loose(insns, code: dict, immediates: bool) -> list:
    """normalize() without what moves when the functions change their order
    but the instructions do not: the alignment no-ops (GCC aligns loops
    inside a function by skipping a few bytes, so their number follows the
    function's address), the data in the code (literal pools and jump tables
    of 32-bit Arm), and a zero offset that the disassembler leaves out ([x5]
    for [x5, #0]). A branch target is the number of its instruction, these
    not counted."""
    def number(m):
        f = code[m.group(1)]
        at = f[0][0] + int(m.group(2), 16)
        return f"<{m.group(1)}@{sum(1 for a, t in f if a < at and not is_padding(t))}>"
    out = []
    for t in normalize(insns, code, immediates):
        if is_padding(t):
            continue
        t = re.sub(r"<([^>+]*(?:<[^>]*>[^>+]*)?)\+0x([0-9a-f]+)>", number, t)
        out.append(t if immediates else re.sub(r"\[(\w+)\]", r"[\1, IMM]", t))
    return out


def copies(fns) -> dict:
    """{copy: {prec, tag, obj, functions}} of [Fn], in the order of their
    names: the copies of pffft_priv_impl.hpp in a library, the object each
    came from (two for a copy that had a file for eight lanes) and how many
    functions it has."""
    out = {}
    for f in fns:
        if f.copy in (None, UNKNOWN):
            continue
        prec, _, tag = f.copy.partition(" ")
        c = out.setdefault(f.copy, {"prec": prec, "tag": tag, "obj": f.obj, "functions": 0})
        c["functions"] += 1
        if f.obj is not None and f.obj not in (c["obj"] or "").split(", "):
            c["obj"] = ", ".join(sorted([o for o in (c["obj"], f.obj) if o]))
    return dict(sorted(out.items()))


def cmd_copies(lib: Path) -> None:
    fns, source = attribute(lib)
    print(f"{lib}: objects from the {source}")
    for copy, c in copies(fns).items():
        print(f"  {copy:<16} {c['obj'] or '-':<36} {c['functions']:4d} functions")
    none = sum(1 for f in fns if f.copy is None)
    unknown = sum(1 for f in fns if f.copy == UNKNOWN)
    print(f"  {'no copy':<16} {'':<36} {none:4d} functions")
    if unknown:
        print(f"  {'copy unknown':<16} {'':<36} {unknown:4d} functions (the library does not tell their object)")


def main() -> None:
    args = sys.argv[1:]
    if not args or args[0] in ("-h", "--help"):
        sys.exit(__doc__)
    if args[0] == "copies":
        for lib in args[1:]:
            cmd_copies(Path(lib))
    elif args[0] == "loops":
        cmd_loops(Path(args[1]), args[2:])
    elif args == ["selftest"]:
        sys.exit(selftest())
    elif args[0] == "diff":
        verbose = args[args.index("-v") + 1:] if "-v" in args else []
        cmd_diff(Path(args[1]), Path(args[2]), verbose)
    else:
        for lib in args:
            print(lib)
            for name, addr in text_symbols(Path(lib)).items():
                print(f"  {addr:#10x}  {addr % 64:2d}  {name}")


if __name__ == "__main__":
    try:
        main()
    except Error as e:
        sys.exit(f"layout.py: {e}")
