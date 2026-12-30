#!/usr/bin/env python3
"""Compare the code of two builds of a library, function by function.

    python3 benchmarks/codegen.py diff A B [--level 1|2] [--code-only] [--only REGEX]
                                           [--rename OLD=NEW ...] [-v FUNCTION ...]
                                           [--objdump-arg ARG ...]
    python3 benchmarks/codegen.py selftest [--cc CC] [--objdump-arg ARG ...]

A and B are static libraries (.a, .lib) or directories of objects, built
from two revisions with the same compiler, flags and configuration. The
objects are paired by name (pffft.c.o, pffft.cpp.o and pffft_f32.cpp.o are
the same object, pffft_f32: symbols.current_object()), their functions and data objects by the function of the source they
belong to (symbols.py): a C++ name demangled, without its scope and
parameters, and without the suffixes of compiler clones, so that a function
compiled as C pairs with the same function compiled as C++ in an unnamed
namespace. Where two functions of an object then have the same name (X::k
and Y::k, two clones), the second is k#2, in the order of their symbols.
Calls of it and pointers to it use that name too. A function that the object
does not define goes by its whole C++ name. --rename OLD=NEW renames A's
functions whose name matches the regular expression OLD before pairing, and
the targets of A's calls and relocations with them (a function that became a
template instance: --rename '^passf4_ps$=passf4<0>').

A function for eight lanes is named so (passf8<0>/8), as an object can have
it for four lanes too. Older revisions had a second object for eight lanes
(pffft_eight). It is read as part of the first one, and a call from one to the
other as a call within one object. Names and objects of both are in symbols.py.

Two things are compared, each on its own:

  code   each function's instructions, disassembled by llvm-objdump (or
         $OBJDUMP), with addresses taken out: branches inside a function
         as FUNCTION+OFFSET, calls by name, and the bits that a
         relocation fills in left out (these bits alone: the immediate of a
         store to a relocated address stays). An instruction whose text is
         the same but whose bytes are not differs too. Where only the
         no-ops inside a function differ (padding that aligns a loop or a
         branch target, and so moves the branches after it), the function
         is identical but for padding: compared without them, its branches
         by the instruction they go to and its relocations by the
         instruction that holds each;
  data   what each relocation in a function resolves to: a named
         symbol by name, a local constant by its bytes (those that the
         instruction loads, else up to the next constant) and the alignment
         of its section, a string up to its end, a table of pointers by the
         bytes that its own relocations point to, in turn, and code by the
         function and the number of the instruction there, not counting
         no-ops (a table of functions, the jump table of a switch, a branch
         of RISC-V); inside a function whose code differs, by the function
         alone. Two functions can have the same instructions and load other
         constants; a table can hold the same bytes and relocations that
         differ only in their addends. Named data objects are compared the
         same way. What is near a target but need not belong to it (a digest
         of its section) is compared apart: another order of the functions
         moves the constants of a section, without changing any.

Apart from both: the names of all functions and data objects, a second name
of a function (an alias) too, each with its binding, its visibility and the
flags of its section (write, execute, ...; in WebAssembly, a function's
type; on AArch64 and RISC-V, whether it keeps other registers than usual for
its caller), and the functions that run before main (.init_array).

ELF, COFF for x86-64 (clang-cl) and WebAssembly are compared this way. Mach-O
fails unless --code-only is given; then each relocation's target goes into
the code comparison by its name, and a changed constant, a changed pointer in
a table or a lost alignment is not seen.

What is left out, on purpose, because it follows the order of the functions,
says nothing of what the code does, or comes from the assembler:
  - where a function or a constant is placed, the alignment of functions and
    of their sections, and the order of the static variables, where a function
    names each that it takes;
  - the no-ops between and inside functions, how each is encoded, and
    whether a branch goes to a no-op or to the instruction after it;
  - the bytes between two data objects or two strings; the zeros at the end of
    a data object in COFF, which has no sizes of symbols;
  - for a constant whose load has a known size, the section that holds it,
    unless it is writable, and for a scalar (8 bytes at most) the alignment;
  - what no symbol and no relocation leads to: .comment, .note.*, unwinding
    tables (.eh_frame, .ARM.exidx, .pdata, .xdata), attributes of the target
    (.ARM.attributes, .riscv.attributes, WebAssembly's target_features),
    PowerPC's traceback tables, debug information;
  - in the names, the scope: a function X::k that became Z::k is the same
    function, if the object has one k. Where it has several, their order
    pairs them, and other code tells a wrong pair;
  - in a function whose code differs, where a branch or a jump table goes
    to, the order and number of the constants, and the order and number of the
    calls of functions that the object does not define.
Not seen, and nothing in pffft has it:
  - COFF: the function that stands in for a weak one that nobody defines, the
    size of a common symbol, and an int3 at the end of a function
    (__debugbreak), which reads as padding;
  - WebAssembly: another import_name of an undefined function;
  - ELF: the visibility of a symbol that the object does not define;
  - PowerPC: a missing nop after a bl, which counts as padding. The linker
    puts the instruction there that restores the TOC.
Seen, but only as other data near a function's own, for review:
  - the alignment that one table of several in a section has lost, as long
    as the section keeps its own;
  - the order of the variables, where a function does not name each (GCC
    reaches several from one address);
  - more alignment of a section;
  - a table without a name that GCC for Arm, AArch64 or RISC-V reaches by its
    distance from another constant: no relocation leads to it.
These can fail though the function is as good as before:
  - where the size of a load is not known (32-bit Arm, RISC-V, WebAssembly, an
    address in a register) and a compiler shares one constant between two
    functions: the bytes up to the next constant count, so that another lane
    of a shared vector is other data for both functions;
  - where the one table that needed a large alignment goes: the section is
    aligned to less, and whether another table needed it does not show;
  - a table without a name that holds distances from its start (Clang's, of
    strings and of a switch): what lies between moves the targets;
  - where GCC reaches a table by its distance from the first one of a section:
    another table can come first while the distance stays the same;
  - where A has a file each for four and for eight lanes and B has one file for
    both: the functions of the interface for eight lanes are local in B or
    gone, and their callers call other functions. Most functions have other data
    near their own, as one section of B has the constants of both.

A function that differs in its code gets a summary: instructions, loops
(their lengths in instructions, from the target of each backward branch
inside it to the branch, measured on the whole function) and stack
accesses (operands based on the stack or frame pointer). --level 2 accepts
a function whose loops have the same lengths and whose stack accesses are
as many on both sides; --level 1 (the default) accepts identical code
only. A constant that an instruction holds (an immediate: AArch64's fmov
#2.0) is code: at level 2 another one is accepted where the loops and
stack accesses are the same, and only the bits of the results tell it. So is
another table that GCC reaches by its distance from the first one.
Where the code differs, the data is compared as the set of what the
relocations point to (other code may load the same constants in another
order), and the data inside the function (Arm's literal pools, not a
Thumb tbb/tbh table) as its words. The set has the functions of the object
that the code calls, also those without a relocation. So a call to another
function fails at level 2 too. Another number of calls of a function is for
review there, and so is another order of the calls. Every difference is a FAIL
line and makes the exit status 1; the summary line counts apart what a gate fails
on (codegen_gate.py: other data, a global function or data object or an
object on one side only, nothing compared) and what it leaves for review
(other code, other data only near a function's own, a local function or
data object on one side only, which comes and goes with the code: a static
helper inlined, GCC's f.cold, a switch table).

--objdump-arg passes an option to llvm-objdump (--mcpu=cortex-m55, where
it does not decode Armv8.1-M's FP64 from the object alone); an
instruction it does not decode is an error (but on PowerPC, where the
traceback and jump tables inside the code read as such).

Exit status: 0 if everything is accepted, 1 if not, 2 on an error.

selftest compiles small fixtures with CC (default: $CC, else cc) and checks
that diff reports each as it must, and that symbols.py names a few C++ and
cloned symbols as it should. codegen_selftest.py has the fixtures.
"""
from __future__ import annotations

import argparse
import bisect
import contextlib
import functools
import os
import re
import shutil
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import symbols  # noqa: E402 (next to this file)


class Error(Exception):
    pass


# ---- ELF: sections, symbols, relocations (32/64-bit, either endianness) ----

class Elf:
    def __init__(self, data: bytes):
        if data[:4] != b"\x7fELF":
            raise Error("not ELF")
        self.data = data
        self.is64 = data[4] == 2
        self.end = "<" if data[5] == 1 else ">"
        e = self.end
        if self.is64:
            (self.machine,) = struct.unpack_from(e + "H", data, 18)
            shoff, = struct.unpack_from(e + "Q", data, 40)
            shentsize, shnum, shstrndx = struct.unpack_from(e + "HHH", data, 58)
        else:
            (self.machine,) = struct.unpack_from(e + "H", data, 18)
            shoff, = struct.unpack_from(e + "I", data, 32)
            shentsize, shnum, shstrndx = struct.unpack_from(e + "HHH", data, 46)
        self.sections = []
        for i in range(shnum):
            o = shoff + i * shentsize
            if self.is64:
                name, typ, flags, addr, off, size, link, info, align, entsize = struct.unpack_from(
                    e + "IIQQQQIIQQ", data, o)
            else:
                name, typ, flags, addr, off, size, link, info, align, entsize = struct.unpack_from(
                    e + "IIIIIIIIII", data, o)
            self.sections.append(dict(name_off=name, type=typ, off=off, size=size, link=link, info=info,
                                      entsize=entsize, align=align, flags=flags))
        strtab = self.sections[shstrndx] if shstrndx < len(self.sections) else None
        for s in self.sections:
            s["name"] = self.cstr(strtab["off"] + s["name_off"]) if strtab else ""
        self.symbols = []
        self.relocs = {}  # section index -> [(offset, type, symbol index, addend or None)]
        for idx, s in enumerate(self.sections):
            if s["type"] == 2:  # SHT_SYMTAB
                names = self.sections[s["link"]]
                n = s["size"] // (24 if self.is64 else 16)
                for k in range(n):
                    o = s["off"] + k * (24 if self.is64 else 16)
                    if self.is64:
                        nm, info, other, shndx, value, size = struct.unpack_from(e + "IBBHQQ", data, o)
                    else:
                        nm, value, size, info, other, shndx = struct.unpack_from(e + "IIIBBH", data, o)
                    if self.machine == 40 and info & 15 == 2:
                        value &= ~1  # Arm: bit 0 of a function's address says Thumb
                    self.symbols.append(dict(name=self.cstr(names["off"] + nm), value=value, size=size,
                                             type=info & 15, bind=info >> 4, shndx=shndx,
                                             visibility=other & 3))
                    if other & 0x80 and self.machine in (183, 243):
                        # .variant_pcs of AArch64, .variant_cc of RISC-V: the
                        # function keeps other registers for its caller. The
                        # bits of other machines follow from the code
                        self.symbols[-1]["more"] = "variant call"
        for idx, s in enumerate(self.sections):
            if s["type"] in (4, 9):  # SHT_RELA, SHT_REL
                rela = s["type"] == 4
                esz = (24 if rela else 16) if self.is64 else (12 if rela else 8)
                out = []
                for k in range(s["size"] // esz):
                    o = s["off"] + k * esz
                    if self.is64:
                        off, info = struct.unpack_from(e + "QQ", data, o)
                        sym, typ = info >> 32, info & 0xFFFFFFFF
                        add = struct.unpack_from(e + "q", data, o + 16)[0] if rela else None
                    else:
                        off, info = struct.unpack_from(e + "II", data, o)
                        sym, typ = info >> 8, info & 0xFF
                        add = struct.unpack_from(e + "i", data, o + 8)[0] if rela else None
                    out.append((off, typ, sym, add))
                self.relocs.setdefault(s["info"], []).extend(out)
        for v in self.relocs.values():
            v.sort()

    def cstr(self, o: int) -> str:
        end = self.data.index(b"\0", o)
        return self.data[o:end].decode("utf-8", "replace")

    def flags(self, shndx: int) -> str:
        """The flags of a section that say how its bytes may be used: write,
        execute, thread-local, merge (COFF: shared), group (COFF: with the
        rule by which one of several is taken), no bytes in the file. The
        flags that only the linker reads for its own order stay out."""
        s = self.sections[shndx]
        return "".join(c for bit, c in ((1, "W"), (4, "X"), (0x400, "T"), (0x10, "M"), (0x20, "S"), (0x200, "G"))
                       if s["flags"] & bit) + ("0" if s["type"] == 8 else "") + ("" if s["flags"] & 2 else "-") \
            + (str(s["pick"]) if s.get("pick", 0) not in (0, 2) else "")

    def functions(self) -> dict:
        """name -> symbol of the functions defined here."""
        return {s["name"]: s for s in self.symbols
                if s["type"] in (2, 10) and s["name"] and 0 < s["shndx"] < len(self.sections)}

    def objects(self) -> dict:
        """name -> symbol of the data objects defined here. Not the constants
        that the compiler numbers (.L.str.7): one more in the source gives
        them other numbers, and what points to them compares their bytes."""
        out = {}
        for s in self.symbols:
            if s["type"] in (1, 6) and s["name"] and not s["name"].startswith(".L") \
                    and 0 < s["shndx"] < len(self.sections) and s["size"]:
                if s["name"] in out:
                    raise Error(f"two data objects {s['name']}")
                out[s["name"]] = s
        return out

    def section_bytes(self, idx: int) -> bytes:
        s = self.sections[idx]
        if s["type"] == 8:  # SHT_NOBITS
            return b"\0" * s["size"]
        return self.data[s["off"]:s["off"] + s["size"]]


# COFF for x86-64 and WebAssembly, read into the terms of ELF: the machine is
# a name, the sections have ELF's flags, and Resolver reads all three alike


class Coff(Elf):
    """An object of COFF for x86-64. Its symbols have no size: a data object
    ends where the next symbol or the section does. Zeros at the end of one
    with a value are left out, as they may be padding."""

    def __init__(self, data: bytes):
        machine, nsections, _, symptr, nsyms, _, _ = struct.unpack_from("<HHIIIHH", data)
        if machine != 0x8664:
            raise Error("COFF, but not for x86-64")
        self.data, self.end, self.is64, self.machine = data, "<", True, "coff"
        strings = symptr + 18 * nsyms

        def name_of(raw, slash=False):
            if slash and raw[:1] == b"/":
                return self.cstr(strings + int(raw[1:].rstrip(b"\0")))
            if not slash and raw[:4] == b"\0\0\0\0":
                return self.cstr(strings + struct.unpack_from("<I", raw, 4)[0])
            return raw.rstrip(b"\0").decode("utf-8", "replace")
        self.sections = [dict(name="", type=0, off=0, size=0, link=0, info=0, entsize=0, align=0, flags=0)]
        self.relocs = {}
        for i in range(nsections):
            raw, _, _, size, off, relptr, _, nrel, _, chars = struct.unpack_from("<8sIIIIIIHHI", data, 20 + 40 * i)
            flags = sum(e for c, e in ((0x80000000, 1), (0x20000000, 4), (0x1000, 0x200), (0x10000000, 0x10))
                        if chars & c)
            if not chars & 0x02000A00:  # neither information for the linker nor left out by it
                flags |= 2
            align = chars >> 20 & 15
            self.sections.append(dict(name=name_of(raw, True), type=8 if chars & 0x80 else 1, off=off, size=size, link=0,
                                      info=0, entsize=0, align=1 << align - 1 if align else 1, flags=flags))
            first = 0
            if chars & 0x01000000 and nrel == 0xFFFF:  # more than 16 bits count
                nrel, first = struct.unpack_from("<I", data, relptr)[0], 1
            self.relocs[i + 1] = sorted((o, t, k + 1, None) for o, k, t in (
                struct.unpack_from("<IIH", data, relptr + 10 * n) for n in range(first, nrel)))
        # as in ELF, symbol 0 stands for no symbol: the file's numbers plus 1
        self.symbols, skip = [dict(name="", value=0, size=0, type=0, bind=0, shndx=0, visibility=0)], 0
        for k in range(nsyms):
            raw, value, sec, typ, cls, naux = struct.unpack_from("<8sIhHBB", data, symptr + 18 * k)
            if skip:  # what belongs to the symbol before it
                skip -= 1
                self.symbols.append(dict(name="", value=0, size=0, type=0, bind=0, shndx=0, visibility=0))
                continue
            skip, name = naux, name_of(raw)
            section = sec > 0 and cls == 3 and value == 0 and naux > 0 and name == self.sections[sec]["name"]
            if section:  # which of several copies the linker takes: any (2), or a rule
                self.sections[sec]["pick"] = data[symptr + 18 * (k + 1) + 14]
            self.symbols.append(dict(name=name, value=value, size=0, visibility=0,
                                     # a constant that clang-cl names by its value is as good as local
                                     bind=0 if symbols.VALUE_NAME.match(name) else {2: 1, 105: 2}.get(cls, 0),
                                     type=3 if section else 2 if typ == 0x20 else 1 if sec > 0 and cls in (2, 3) else 0,
                                     shndx=sec if sec >= 0 else {-1: 0xFFF1, -2: 0}[sec]))
        starts = {}
        for s in self.symbols:
            if s["shndx"] and s["type"] != 3:
                starts.setdefault(s["shndx"], set()).add(s["value"])
        # a constant or a table without a symbol: where a relocation points
        # from its section's symbol (a label, as an assembler's .L)
        for sec, relocs in self.relocs.items():
            b = self.section_bytes(sec)
            for off, typ, k, _ in relocs:
                s, width = self.symbols[k], _REL_WIDTH.get(("coff", typ), 0)
                if s["type"] == 3 and width and not self.sections[s["shndx"]]["flags"] & 4:
                    at = int.from_bytes(b[off:off + width], "little", signed=True)
                    starts.setdefault(s["shndx"], set()).add(at)
        for s in self.symbols:
            if s["type"] == 1:
                sec = self.sections[s["shndx"]]
                end = min([v for v in starts[s["shndx"]] if v > s["value"]] + [sec["size"]])
                b = self.section_bytes(s["shndx"])[s["value"]:end]
                full = max([o + _REL_WIDTH.get(("coff", t), 4) - s["value"] for o, t, _, _ in self.relocs[s["shndx"]]
                            if s["value"] <= o < end] + [1])
                s["size"] = len(b) if sec["type"] == 8 else max(full, len(b.rstrip(b"\0")))


class Wasm(Elf):
    """An object of WebAssembly: a section for the code and one for each
    segment of the data."""

    def __init__(self, data: bytes):
        self.data, self.end, self.is64, self.machine = data, "<", False, "wasm"
        self.sections = [dict(name="", type=0, off=0, size=0, link=0, info=0, entsize=0, align=0, flags=0)]
        # as in ELF, symbol 0 stands for no symbol: the file's numbers plus 1
        self.symbols = [dict(name="", value=0, size=0, type=0, shndx=0, bind=0, visibility=0)]
        self.relocs = {}
        types, funcs, imports, custom, parts, bodies = [], [], [], {}, {}, []
        segments = []  # (offset in the file, size)
        pos = 8

        def leb(signed=False):
            nonlocal pos
            v = shift = 0
            while True:
                b = data[pos]
                pos += 1
                v |= (b & 0x7F) << shift
                shift += 7
                if not b & 0x80:
                    return v - (1 << shift) if signed and b & 0x40 else v

        def text():
            nonlocal pos
            n = leb()
            pos += n
            return data[pos - n:pos].decode("utf-8", "replace")

        order = []  # the sections of the file by number, as the relocations name them
        while pos < len(data):
            kind = data[pos]
            pos += 1
            size = leb()
            start, end = pos, pos + size
            if kind == 0:
                name = text()
                custom[name] = (pos, end)
                order.append(name)
            else:
                parts[kind] = (start, end)
                order.append(kind)
            pos = end
        value = {0x7F: "i32", 0x7E: "i64", 0x7D: "f32", 0x7C: "f64", 0x7B: "v128", 0x70: "funcref", 0x6F: "externref"}
        if 1 in parts:
            pos = parts[1][0]
            for _ in range(leb()):
                pos += 1  # 0x60, a function
                sides = []
                for _ in range(2):
                    n = leb()
                    sides.append(",".join(value.get(b, hex(b)) for b in data[pos:pos + n]))
                    pos += n
                types.append("(%s)->(%s)" % tuple(sides))
        if 2 in parts:
            pos = parts[2][0]
            for _ in range(leb()):
                module, field = text(), text()
                kind = data[pos]
                pos += 1
                if kind == 0:
                    funcs.append(leb())
                    imports.append(field if module == "env" else f"{module}.{field}")
                elif kind == 3:
                    pos += 2
                else:
                    pos += kind == 1  # a table's type of element
                    if data[pos] & 1:
                        pos += 1
                        leb()
                        leb()
                    else:
                        pos += 1
                        leb()
        if 3 in parts:
            pos = parts[3][0]
            funcs += [leb() for _ in range(leb())]
        code = parts.get(10, (0, 0))
        self.sections.append(dict(name="CODE", type=1, off=code[0], size=code[1] - code[0], link=0, info=0,
                                  entsize=0, align=1, flags=6))
        if 10 in parts:
            pos = code[0]
            for _ in range(leb()):
                at = pos
                size = leb()
                bodies.append(at - code[0])
                pos += size
        if 11 in parts:
            pos = parts[11][0]
            for _ in range(leb()):
                mode = leb()
                if mode == 2:
                    leb()
                if mode != 1:  # where it goes: a constant expression, ended by 0x0b
                    pos += 1
                    leb(True)
                    pos += 1
                size = leb()
                segments.append((pos, size))
                pos += size
        infos, inits, symtab = [], [], None
        if "linking" in custom:
            pos, end = custom["linking"]
            leb()  # the version
            while pos < end:
                kind = data[pos]
                pos += 1
                size = leb()
                after = pos + size
                if kind == 5:
                    infos = [(text(), leb(), leb()) for _ in range(leb())]
                elif kind == 6:
                    inits = [(leb(), leb()) for _ in range(leb())]
                elif kind == 8:
                    symtab = pos
                pos = after
        for k, (off, size) in enumerate(segments):
            name, align, flags = infos[k] if k < len(infos) else (".data", 0, 0)
            zeros = name.startswith(".bss") and not any(data[off:off + size])
            self.sections.append(dict(name=name, type=8 if zeros else 1, off=off, size=size, link=0,
                                      info=0, entsize=0, align=1 << align, flags=2 | (0 if name.startswith(".rodata") else 1)
                                      | (0x20 if flags & 1 else 0) | (0x400 if flags & 2 else 0)))
        if symtab is not None:
            pos = symtab
            for _ in range(leb()):
                kind = data[pos]
                pos += 1
                flags = leb()
                s = dict(name="", value=0, size=0, type=0, shndx=0, bind=2 if flags & 1 else 0 if flags & 2 else 1,
                         visibility=2 if flags & 4 else 0)
                if kind == 1:
                    s["name"], s["type"] = text(), 1
                    if not flags & 0x10:
                        s["shndx"], s["value"], s["size"] = leb() + 2, leb(), leb()
                elif kind == 3:  # a section of the file
                    s["name"], s["type"] = str(order[leb()]), 3
                else:
                    index = leb()
                    if not flags & 0x10 or flags & 0x40:
                        s["name"] = text()
                    if kind == 0:
                        s["type"], s["name"] = 2, s["name"] or imports[index]
                        s["signature"] = types[funcs[index]]
                        if not flags & 0x10:
                            s["shndx"], s["value"] = 1, bodies[index - len(imports)]
                    elif not s["name"]:
                        s["name"] = f"import {kind} {index}"
                more = flags & ~0x57  # exported, kept, thread-local
                if more or "signature" in s:
                    s["more"] = s.pop("signature", "") + (f" flags {more:#x}" if more else "")
                self.symbols.append(s)
        self.init = [(p, self.symbols[k + 1]["name"]) for p, k in inits]
        self.types = len(self.symbols)  # the types of functions, as symbols after the others
        self.symbols += [dict(name=t, value=0, size=0, type=0, shndx=0, bind=1, visibility=0) for t in types]
        for name, sec in (("reloc.CODE", 1), ("reloc.DATA", 0)):
            if name not in custom:
                continue
            pos, end = custom[name]
            leb()  # the section's number
            for _ in range(leb()):
                typ, off, index = leb(), leb(), leb()
                add = leb(True) if typ in (3, 4, 5, 8, 9, 11, 14, 15, 16, 17, 21, 22, 23) else 0
                at, where = off, sec
                if not sec:
                    k = next(k for k, (o, n) in enumerate(segments) if o <= parts[11][0] + off < o + n)
                    at, where = parts[11][0] + off - segments[k][0], k + 2
                self.relocs.setdefault(where, []).append((at, typ, index + (self.types if typ == 6 else 1), add))
        for v in self.relocs.values():
            v.sort()


# x86's PC-relative relocations, (machine, type): the addend counts from the
# field, the instruction from its own end
_PCREL_X86 = {(62, 2), (62, 4), (62, 9), (62, 41), (62, 42), (3, 2), (3, 4), (3, 10),
              *(("coff", t) for t in range(4, 10))}
# relocations of a data word that is a distance from the word, (machine,
# type): in a table of distances from its start (a jump table), the addend
# holds how far the entry is from the start too
_PCREL_DATA = {(62, 2), (62, 24), (3, 2), (183, 260), (183, 261), (40, 3), (20, 26), (21, 26), (21, 44), (243, 57),
               ("coff", 4)}
# the relocations whose addend is the data word that they fill, or, in
# WebAssembly, that fill a word that holds a provisional value: its bytes
_REL_WIDTH = {**{(40, t): 4 for t in (2, 3, 25)},  # ARM ABS32, REL32, BASE_PREL
              **{(3, t): 4 for t in (1, 2, 3, 4, 9, 10, 43)},  # 386 32, PC32, GOT32, PLT32, GOTOFF, GOTPC, GOT32X
              ("coff", 1): 8, **{("coff", t): 4 for t in range(2, 10)},  # ADDR64, ADDR32, ADDR32NB, REL32, REL32_1 to _5
              **{("wasm", t): 4 for t in (2, 5, 8, 9, 13, 23)}, **{("wasm", t): 8 for t in (16, 19, 22)}}
# the relocations of an instruction that finds the page of an address, for
# another one that loads from it: AArch64's adrp, PowerPC's addis
_PAGES = {(183, 275), (183, 276), (21, 50)}
# the bytes that an instruction loads: on AArch64 by its relocation
# (LDST8_ABS_LO12_NC, ...), on PowerPC and x86 by its name
_LOADED_BY_TYPE = {(183, 278): 1, (183, 284): 2, (183, 285): 4, (183, 286): 8, (183, 299): 16}
_LOADED_PPC = {"lfs": 4, "lxssp": 4, "lfd": 8, "lxsd": 8, "lxv": 16}
_LOADED_X86 = tuple((re.compile(r"(?!v?pdp)v?(" + r + ")$"), n) for r, n in (
    (r"pinsrb|pbroadcastb", 1), (r"pinsrw|pbroadcastw", 2),
    (r"\w*ss|movd|insertps|pinsrd|pbroadcastd", 4),
    (r"\w*sd|movq|mov[lh]p[sd]|pinsrq|pbroadcastq|broadcast[fi]32x2", 8),
    (r"(broadcast|insert)[fi](128|32x4|64x2)", 16), (r"(broadcast|insert)[fi](32x8|64x4)", 32)))
_LOADED_MOV = {"movb": 1, "movw": 2, "movl": 4, "movq": 8}  # into a general register
_GOT_X86 = {(62, 9), (62, 41), (62, 42), (3, 3), (3, 43)}  # GOTPCREL, ...: an entry of the table of addresses


def _loaded(machine, typ: int, text: str) -> int | None:
    """How many bytes an instruction loads from where its relocation points,
    or None if that is not known. For an instruction of x86 with a vector
    register that _LOADED_X86 does not have: that register's bytes, which can
    be too many."""
    text = _plain(text)
    op = text.split(" ", 1)[0]
    if machine == 21:
        return _LOADED_PPC.get(op)
    if machine not in (3, 62, "coff"):
        return _LOADED_BY_TYPE.get((machine, typ))
    regs = re.findall(r"%([xyz])mm", text)
    if not regs:
        # movq (%rip), %rax loads. movl $.LC0, %eax takes the address, and
        # movq x@GOTPCREL(%rip), %rax loads that from the table of addresses
        return _LOADED_MOV.get(op) if "$" not in text and (machine, typ) not in _GOT_X86 else None
    if "cvt" in op or "pmov" in op or "gather" in op:  # the memory holds another number of bytes
        return None
    if op in ("movddup", "vmovddup") and "y" not in regs and "z" not in regs:
        return 8  # one lane, for both
    if re.match(r"v?ps(ll|rl|ra)[wdq]$", op) and "$" not in text:
        return 16  # the count of a shift
    size = {"x": 16, "y": 32, "z": 64}[max(regs)]
    each = re.search(r"\{1to(\d+)\}", text)  # one element for all lanes
    return size // int(each.group(1)) if each else next((n for r, n in _LOADED_X86 if r.match(op)), size)


# GCC's number of a function's local static (twiddle.0), which counts the
# statics of the file
_LOCAL_STATIC = re.compile(r"\.\d+$")


class Resolver:
    """What the relocations of an ELF object point to, as text that does not
    depend on where the linker or assembler put anything."""

    def __init__(self, elf: Elf, funcs: dict):
        self.elf = elf
        self.funcs, self.where = funcs, CodeMap(funcs)
        self._digests = {}
        self._offsets = {k: [r[0] for r in v] for k, v in elf.relocs.items()}  # to bisect
        self.by_section = {}  # section index -> sorted symbol (value, size, name, type)
        for s in elf.symbols:
            if 0 < s["shndx"] < len(elf.sections) and s["type"] in (0, 1, 2) and s["name"] \
                    and not s["name"].startswith("$"):
                self.by_section.setdefault(s["shndx"], []).append(s)
        for v in self.by_section.values():
            v.sort(key=lambda s: s["value"])
        self._ends = {name: [i.addr + len(i.enc) for i in f] for name, f in funcs.items()}
        self._loads, self._starts = self._accesses()

    def _accesses(self) -> tuple:
        """What the object points to outside its code:
        {section: {address: the bytes that each instruction loads there, None
        if not known}}, and {section: the sorted addresses at which something
        starts}: those, the symbols' and those in the data."""
        loads = {}
        for name, f in self.funcs.items():
            for off, typ, k, add in self._relocs(f.section, f.start, self._ends[name][-1] if f else f.start):
                sym = self.elf.symbols[k] if 0 < k < len(self.elf.symbols) else None
                if sym and self._is_data(sym["shndx"]):
                    at, size = self._load(name, off, typ, k, add)
                    loads.setdefault(sym["shndx"], {}).setdefault(at, []).append(size)
        starts = {k: {s["value"] for s in self.by_section.get(k, [])} | set(loads.get(k, ()))
                  for k in range(len(self.elf.sections)) if self._is_data(k)}
        known = {k: sorted(v) for k, v in starts.items()}
        for sec, relocs in self.elf.relocs.items():
            for off, typ, k, add in relocs if self._is_data(sec) else ():
                sym = self.elf.symbols[k] if 0 < k < len(self.elf.symbols) else None
                if sym and self._is_data(sym["shndx"]):
                    # in a table of distances, how far the entry is from the table's start
                    n = bisect.bisect_right(known[sec], off)
                    start = known[sec][n - 1] if n else off
                    starts[sym["shndx"]].add(sym["value"] + self.addend(sec, off, typ, add, k)
                                             - self._distance(typ, off - start))
        for obj in self.elf.symbols:
            if obj["type"] == 1 and self._is_data(obj["shndx"]):
                starts[obj["shndx"]].update(self._entries(obj))
        return loads, {k: sorted(v) for k, v in starts.items()}

    def _is_data(self, shndx: int) -> bool:
        return 0 < shndx < len(self.elf.sections) and self.elf.sections[shndx]["flags"] & 6 == 2  # loaded, not code

    def _load(self, name: str, off: int, typ: int, symidx: int, add) -> tuple:
        """(the address in its section, the bytes loaded there or None) of a
        relocation in function name."""
        f, ends = self.funcs[name], self._ends[name]
        k = bisect.bisect_right(ends, off)
        a = self.addend(f.section, off, typ, add, symidx)
        if (self.elf.machine, typ) in _PCREL_X86:
            # from the end of the instruction, which an immediate can be
            # after the field (shufps $i, .LC0(%rip))
            a += ends[k] - off
        size = _loaded(self.elf.machine, typ, f[k].text) if k < len(ends) else None
        if (self.elf.machine, typ) in _PAGES:
            # the instructions that load from this page tell
            sizes = [_loaded(self.elf.machine, t, f[bisect.bisect_right(ends, o)].text)
                     for o, t, s, d in self._relocs(f.section, f.start, ends[-1])
                     if (s, d) == (symidx, add) and (self.elf.machine, t) not in _PAGES]
            size = max(sizes) if sizes and None not in sizes else None
        return self.elf.symbols[symidx]["value"] + a, size

    def addend(self, sec: int, off: int, typ: int, add, symidx: int = 0):
        if add is not None:
            return add
        # REL (32-bit Arm and x86): the addend is in the field, which the code
        # comparison leaves out (_FIELDS). A type that is not read here counts
        # as 0: the code comparison then has the field.
        b = self.elf.section_bytes(sec)
        if self.elf.machine == 40 and off + 4 <= len(b):
            w, = struct.unpack_from(self.elf.end + "I", b, off)
            h1, h2 = struct.unpack_from(self.elf.end + "HH", b, off)
            if typ in (1, 27, 28, 29):  # PC24, PLT32, CALL, JUMP24: words from 8 bytes further
                return (((w & 0xFFFFFF) ^ 0x800000) - 0x800000) * 4 + 8
            if typ in (43, 44):  # MOVW_ABS_NC, MOVT_ABS
                return (((w >> 4 & 0xF000) | (w & 0xFFF)) ^ 0x8000) - 0x8000
            if typ in (10, 30):  # THM_CALL, THM_JUMP24: from 4 bytes further
                s = h1 >> 10 & 1
                i1, i2 = 1 ^ (h2 >> 13 & 1) ^ s, 1 ^ (h2 >> 11 & 1) ^ s
                return (s << 24 | i1 << 23 | i2 << 22 | (h1 & 0x3FF) << 12 | (h2 & 0x7FF) << 1) - (s << 25) + 4
            if typ in (47, 48):  # THM_MOVW_ABS_NC, THM_MOVT_ABS
                return (((h1 & 0xF) << 12 | (h1 >> 10 & 1) << 11 | (h2 >> 12 & 7) << 8 | h2 & 0xFF) ^ 0x8000) - 0x8000
        width = _REL_WIDTH.get((self.elf.machine, typ), 0)
        if width and off + width <= len(b):
            a = struct.unpack_from(self.elf.end + ("i" if width == 4 else "q"), b, off)[0]
            if self.elf.machine == "coff" and typ >= 4:  # REL32, REL32_1, ...: from the end of the field, or later
                a -= typ
            if self.elf.machine == 40 and typ in (3, 25) and self.elf.sections[sec]["flags"] & 4:
                sym = self.elf.symbols[symidx] if 0 < symidx < len(self.elf.symbols) else None
                if sym is not None and 0 < sym["shndx"] < len(self.elf.sections):
                    target = self._thumb_pic(b, off, a, sym["value"], self.elf.sections[sym["shndx"]]["size"])
                    a = a if target is None else target
                elif sym is not None and sym["shndx"] == 0:
                    # BASE_PREL: the global offset table itself. REL32: an
                    # object of another file, whose size is not known
                    target = self._thumb_pic(b, off, a, 0, 1 if typ == 25 else 1 << 16)
                    # a target that is not located gets a number that no
                    # offset has: the word alone can equal another's offset
                    a = a + (1 << 32) if target is None else target
            return a
        return 0

    def _thumb_pic(self, b: bytes, place: int, a: int, base: int, size: int) -> int | None:
        """The offset of the target of Arm's PC-relative REL32 or BASE_PREL in a Thumb
        literal pool (code compiled as PIC or PIE: .word sym-(.LPIC0+4)),
        whose addend holds the distance from the literal to the add rN, pc
        that uses it: found from the ldr that loads the literal and the next
        add of the same register to pc, if that puts the target inside its
        section (base: the symbol's address, size: its section's; of a symbol
        of another object, 0 and the largest offset). Else None: the target is
        not located."""
        h = lambda o: struct.unpack_from(self.elf.end + "H", b, o)[0]  # noqa: E731
        # ldr (16-bit) reaches 1 KiB forward, ldr.w 4 KiB either way
        for at in [*range(place - 2, max(-2, place - 4096), -2), *range(place + 4, min(len(b) - 3, place + 4096), 2)]:
            w = h(at)
            rt = None
            if at < place and w & 0xF800 == 0x4800 and ((at + 4) & ~3) + (w & 0xFF) * 4 == place:
                rt = (w >> 8) & 7
            elif w in (0xF8DF, 0xF85F) and at + 4 <= len(b):
                w2 = h(at + 2)
                if ((at + 4) & ~3) + (w2 & 0xFFF) * (1 if w == 0xF8DF else -1) == place:
                    rt = w2 >> 12
            if rt is None:
                continue
            for add in range(at + 2, min(len(b) - 1, at + 256), 2):
                w = h(add)
                if w & 0xFF78 == 0x4478 and (w & 7) | ((w >> 4) & 8) == rt:
                    if 0 <= base + a + add + 4 - place < size:
                        return a + add + 4 - place
                    break
            # not this one (halfwords that only look like the ldr): go on
        return None

    def describe(self, symidx: int, add: int, depth: int, seen: dict, load=None, loose: bool = False) -> str:
        """What a relocation points to: add bytes after a symbol. load: the
        bytes that an instruction loads there, if known. loose: a target in
        the code as such, in a digest that must not change with the names of
        functions."""
        e = self.elf
        sym = e.symbols[symidx] if symidx < len(e.symbols) else None
        if sym is None or symidx == 0:
            return f"abs+{add}"
        shndx = sym["shndx"]
        named = sym["type"] in (1, 2) and sym["name"]  # object, function
        name = _name(sym["name"]) if sym["shndx"] == 0 or sym["name"] in _KEY else sym["name"]
        if sym["shndx"] == 0 and sym["name"] in _KEY:  # a function of the other part of the object
            return f"code({name}" + (f"+{add})" if add else ")")
        if sym["shndx"] == 0:  # undefined: an external symbol
            return ("weak " if sym["bind"] == 2 else "") \
                + (f"{sym['more']} " if sym.get("more") == "variant call" else "") + f"{name}+{add}"
        if not (0 < shndx < len(e.sections)):
            return f"{name or '?'}+{add}"
        sec = e.sections[shndx]
        if sec["flags"] & 4:  # SHF_EXECINSTR: a function, a label in one, or the section and an offset
            if loose:
                return "code"
            where = self.where.name(shndx, sym["value"] + add)
            if not where:
                return f"code({name or sec['name']}+{add} in no function)"
            return f"code({where})"
        if sym["bind"] != 0 and named:  # a global object: by name
            return f"{name}+{add}"
        if sym["type"] == 1 and sym["size"]:
            # a local data object: all of it, and the addend apart (it can
            # hold a bias of the instruction, as Arm's PC-relative REL32 does)
            data = self.data(shndx, sym["value"], sym["size"], depth, seen, loose)
            return f"{self._object(sym)}+{add}{self._place(shndx, sym['value'], sym['size'], loose)}:{data}" \
                + self._reltable(sym, depth, seen)
        start = sym["value"] + add
        if not 0 <= start < max(1, sec["size"]):
            # not located (an addend with a bias that _thumb_pic did not
            # find, or a negative one with an index): all of the section
            return f"{name or '?'}?+{add}{self._place(shndx)}:{self.data(shndx, 0, sec['size'], depth, seen, True)}"
        # a data object that holds the target (a section anchor's offset)
        obj = next((o for o in self.by_section.get(shndx, []) if o["type"] == 1 and o["size"]
                    and o["value"] <= start < o["value"] + o["size"]), None)
        if obj is not None:
            data = self.data(shndx, obj["value"], obj["size"], depth, seen, loose)
            # in: not by its own symbol. From there, GCC's code can reach
            # what follows by offsets of its own (.LANCHOR0)
            return f"in {self._object(obj)}+{start - obj['value']}" \
                f"{self._place(shndx, obj['value'], obj['size'], loose)}:{data}" + self._reltable(obj, depth, seen)
        # a section symbol by its section's kind (.rodata.cst16 and
        # .rodata.cst16._ZN... are both .rodata.cst16)
        label = re.sub(r"^(\.[a-z]+(?:\.[a-z]+\d*)?).*", r"\1", sec["name"]) \
            if sym["type"] == 3 or not sym["name"] or sym["name"].startswith(".L") else name
        size = self._size(shndx, start, load)
        data = self.data(shndx, start, size, depth, seen, loose)
        if size == load and not sec["flags"] & 0x401:  # neither writable nor thread-local
            # its section does not matter: GCC takes it from the constant of
            # another function that has it. A scalar needs no alignment
            place = re.sub(r"/[A-Z]+$", "", self._place(shndx, start, size, loose)) if load > 8 else ""
            return f"constant{place}:{data}"
        return f"{label}{self._place(shndx, start, size, loose)}:{data}"

    def _object(self, sym: dict) -> str:
        """The name of a data object whose bytes are compared with it. Of
        constants with the same bytes, one can stand for the other: their
        names go without a number. A variable goes by its key."""
        if sym["name"].startswith(".L"):
            return ".L"
        name = _name(sym["name"])
        return name if self.elf.sections[sym["shndx"]]["flags"] & 1 else re.sub(r"#\d+$", "", name)

    def _place(self, shndx: int, start: int = 0, size: int = 0, loose: bool = True) -> str:
        """The alignment and the flags of a section, for a description, and in
        parentheses the alignment that the size bytes at start may need: what
        their address has, but no more than their size can use (a vector's 64
        bytes at most) or, for the table of a switch, than an entry needs."""
        align = self.elf.sections[shndx]["align"]
        flags, need = self.elf.flags(shndx), ""
        if not loose:
            # RISC-V: ADD32, the target, and SUB32, the table's start, fill one word
            relocs = [r for r in self._relocs(shndx, start, start + size) if (self.elf.machine, r[1]) != (243, 39)]
            need = min(align, start & -start or 64, 64, 1 << max(size, 1).bit_length() - 1)
            if relocs and all(self._is_label(shndx, *x) for x in relocs):
                at = sorted({off for off, *_ in relocs})
                need = min(need, at[1] - at[0] if len(at) > 1 else 4)
            need = f"({need})"
        return f"/align{align}{need}" + (f"/{flags}" if flags else "")

    def _is_label(self, shndx: int, off: int, typ: int, symidx: int, add) -> bool:
        """Whether a relocation in data points to an instruction inside a
        function, or holds a distance to code."""
        sym = self.elf.symbols[symidx] if 0 < symidx < len(self.elf.symbols) else None
        if not sym or not 0 < sym["shndx"] < len(self.elf.sections) or not self.elf.sections[sym["shndx"]]["flags"] & 4:
            return False
        at = sym["value"] + self.addend(shndx, off, typ, add, symidx)
        return (self.elf.machine, typ) in _PCREL_DATA or "@" in self.where.name(sym["shndx"], at)

    def _reltable(self, obj: dict, depth: int, seen: dict) -> str:
        """What the entries of LLVM's relative lookup table point to, where
        no relocation tells it."""
        return "" if depth > 8 or not self._entries(obj) else "{" + ",".join(
            self.data(obj["shndx"], t, self._size(obj["shndx"], t), depth + 1, seen) for t in self._entries(obj)) + "}"

    def _entries(self, obj: dict) -> list:
        """The addresses that LLVM's relative lookup table holds: 32-bit
        offsets from the table's start, resolved by the assembler where the
        targets are in the same section (no relocation tells them). The table
        is reltable.FUNCTION, or since LLVM 21 the name of the table of
        pointers that it replaces with .rel after it."""
        if not re.match(r"(\.L)?reltable\.|.*\.rel$", obj["name"]) or not self._is_data(obj["shndx"]):
            return []
        b, out = self.elf.section_bytes(obj["shndx"]), []
        relocated = {off for off, *_ in self._relocs(obj["shndx"], obj["value"], obj["value"] + obj["size"])}
        for o in range(obj["value"], obj["value"] + obj["size"] - 3, 4):
            if o in relocated:
                continue  # its relocation says where it points
            t = obj["value"] + struct.unpack_from(self.elf.end + "i", b, o)[0]
            if not 0 <= t < len(b):
                raise Error(f"{obj['name']}: an entry points out of its section ({t})")
            out.append(t)
        return out

    def _size(self, shndx: int, start: int, load: int | None = None) -> int:
        """The bytes compared at an address without a data object:
          - of a string, up to its zero;
          - in a section of constants of one size (.rodata.cst16), up to the
            next one;
          - in the TOC of 64-bit PowerPC, the address that the code loads (the
            entry after it is another function's);
          - else up to the next address at which something starts, without the
            zeros at the end, which may be padding.
        If the instruction loads fewer (load), those alone: GCC takes a
        scalar out of another function's vector. Every byte must be
        some function's own, though: the bytes that follow count too, unless
        they are zeros or another instruction is known to load them."""
        sec, b = self.elf.sections[shndx], self.elf.section_bytes(shndx)
        entry, starts = sec["entsize"], self._starts.get(shndx, [])
        n = bisect.bisect_right(starts, start)
        end = starts[n] if n < len(starts) else len(b)
        if sec["flags"] & 0x20 and entry:  # SHF_STRINGS
            zero = next((o for o in range(start, len(b), entry) if not any(b[o:o + entry])), len(b))
            return zero + entry - start
        if entry > 1:
            end = start + entry - start % entry
        elif sec["name"] == ".toc" and self.elf.is64:
            return 8
        # a word that a relocation fills is no padding
        filled = [off + 4 for off, *_ in self._relocs(shndx, start, end)]
        end = max(start + 1, start + len(b[start:end].rstrip(b"\0")), *filled) if entry <= 1 else end
        if load:
            at, loads = start + load, self._loads.get(shndx, {})
            if None in loads.get(start, []):
                return load
            for k in starts[max(0, n - 64):n]:  # what starts further back than 64 bytes ends before
                at = max([at, *(k + v for v in loads.get(k, []) if v and k + v > at)])
            if at >= end or not any(b[at:end]) and not self._relocs(shndx, at, end):
                return load
        return end - start

    def _relocs(self, shndx: int, start: int, end: int) -> list:
        """The relocations of a section from start up to end."""
        at = self._offsets.get(shndx, [])
        return self.elf.relocs.get(shndx, [])[bisect.bisect_left(at, start):bisect.bisect_left(at, end)]

    def _distance(self, typ: int, off: int) -> int:
        return off if (self.elf.machine, typ) in _PCREL_DATA else 0

    def data(self, shndx: int, start: int, size: int, depth: int = 0, seen=None, loose: bool = False) -> str:
        """The bytes [start, start + size) of a section, with what the
        relocations among them point to. loose (describe): a stretch that
        need not be the start of an object, whose distances then have no
        known target."""
        seen = {} if seen is None else seen  # the stretches being described, the outermost first
        key = (shndx, start, size)
        b = bytearray(self.elf.section_bytes(shndx)[start:start + size])
        relocs = self._relocs(shndx, start, start + size)
        for off, typ, *_ in relocs:
            width = _REL_WIDTH.get((self.elf.machine, typ), 0)  # the word is the addend, part of the target
            b[off - start:off - start + width] = bytes(len(b[off - start:off - start + width]))
        if key in seen:  # inside its own description: how many steps up
            return f"^{len(seen) - list(seen).index(key)}"
        if depth > 8:  # a chain too long to follow: the targets by name
            names = [f"@{off - start}:{typ}={self.elf.symbols[k]['name']}+{self.addend(shndx, off, typ, add, k)}"
                     for off, typ, k, add in relocs]
            return b.hex() + ("{" + ",".join(names) + "}" if names else "")
        seen[key] = True
        parts = []
        for off, typ, symidx, add in relocs:
            a = self.addend(shndx, off, typ, add, symidx) - self._distance(typ, 0 if loose else off - start)
            target = self.describe(symidx, a, depth + 1, seen, loose=loose)
            parts.append(f"@{off - start}:{typ}=[{target}]")
        del seen[key]
        return b.hex() + ("{" + ",".join(parts) + "}" if parts else "")

    def function_targets(self, name: str, shndx: int, value: int, size: int) -> list:
        """What each relocation in a function points to, as
        OFFSET:TYPE:TARGET~NEAR. TARGET is the constant, table or object
        itself; NEAR what may be reached from it but need not be (a digest of
        the section: code can reach constants by offsets that are not relocations,
        Clang's tables of offsets, or through an addend that holds an
        instruction's bias, Arm's PC-relative REL32). Another TARGET is
        other data; another NEAR alone may be another order of functions
        or a constant changed elsewhere, for review (codegen_gate.py)."""
        out = []
        for off, typ, symidx, add in self._relocs(shndx, value, value + size):
            at, load = self._load(name, off, typ, symidx, add)
            near = []
            desc = self.describe(symidx, at - self.elf.symbols[symidx]["value"], 0, {}, load)
            sym = self.elf.symbols[symidx] if 0 < symidx < len(self.elf.symbols) else None
            if sym and 0 < sym["shndx"] < len(self.elf.sections) and sym["type"] != 2 \
                    and not self.elf.sections[sym["shndx"]]["flags"] & 4 \
                    and not (sym["bind"] != 0 and sym["type"] == 1):
                near.append(self.digest(sym["shndx"]))
                if desc.startswith("in ") and self.elf.sections[sym["shndx"]]["flags"] & 1:
                    # one variable is reached by its distance from another:
                    # two static ones that trade places can hold the same bytes
                    near.append(",".join(f"{_name(o['name'])}@{o['value']}" for o in self.by_section[sym["shndx"]]
                                         if o["type"] == 1 and o["bind"] == 0))
            out.append(f"{off - value}:{typ}:{desc}" + ("~" + "|".join(near) if near else ""))
        pool = self.pool(shndx, value, size)
        if pool:
            out.append("pool:" + pool)
        return out

    def pool(self, shndx: int, value: int, size: int) -> str:
        """The data inside a function (Arm's literal pools, between a $d
        mapping symbol and the next $a, $t or $x), as its sorted 4-byte
        words, those that relocations fill masked (what they point to is in
        function_targets): the code comparison sees them as .word lines,
        but at level 2 the code may differ while a constant changes."""
        maps = sorted((s["value"], s["name"][:2]) for s in self.elf.symbols
                      if s["shndx"] == shndx and s["name"][:2] in ("$d", "$a", "$t", "$x")
                      and value <= s["value"] < value + size)
        if not any(m == "$d" for _, m in maps):
            return ""
        raw = self.elf.section_bytes(shndx)
        b = bytearray(raw)
        for off, _typ, _sym, _add in self._relocs(shndx, value, value + size):
            b[off:off + 4] = b"\xff\xff\xff\xfe"[:len(b[off:off + 4])]
        words = []
        for k, (at, m) in enumerate(maps):
            if m != "$d":
                continue
            end = min(maps[k + 1][0] if k + 1 < len(maps) else value + size, len(b))
            # the table of a Thumb tbb/tbh that precedes it holds offsets
            # into the code, which move with it: code, not constants
            if at >= 4 and self.elf.machine == 40:
                h1, h2 = struct.unpack_from(self.elf.end + "HH", raw, at - 4)
                if h1 & 0xFFF0 == 0xE8D0 and h2 & 0xFFE0 == 0xF000:
                    continue
            # whole aligned words: a region of padding bytes holds none
            words += [b[o:o + 4].hex() for o in range(at + (-at % 4), end - 3, 4)]
        return ",".join(sorted(words))

    def digest(self, shndx: int) -> str:
        """A digest of a section's bytes and of what its relocations point to.
        In a writable section, the places of the global variables too: GCC
        reaches one by its distance from another, and two that trade places
        can hold the same bytes."""
        if shndx not in self._digests:
            import hashlib
            sec = self.elf.sections[shndx]
            self._digests[shndx] = "?"  # a cycle
            text = self.data(shndx, 0, sec["size"], 1, loose=True)
            if sec["flags"] & 1:
                text += "".join(sorted(f"|{s['value']}:{_name(s['name'])}" for s in self.elf.symbols
                                       if s["shndx"] == shndx and s["bind"] != 0 and s["type"] in (1, 6)))
            self._digests[shndx] = hashlib.sha1(text.encode()).hexdigest()[:12]
        return self._digests[shndx]

    def objects(self) -> dict:
        """The named data objects: source name -> the alignment of their
        section, their bytes and what they point to."""
        out, objs = {}, self.elf.objects()
        self.multiple = {}  # key -> what its address is a multiple of
        k = object_keys(self.elf)
        self.local_objects = {key for key, sym in k.items() if objs[sym]["bind"] == 0}
        self.local_constants = {key for key in self.local_objects
                                if not self.elf.sections[objs[k[key]]["shndx"]]["flags"] & 1}
        for key, sym in k.items():
            s = objs[sym]
            out[key] = self._place(s["shndx"], s["value"], s["size"], False)[1:] + ":" \
                + self.data(s["shndx"], s["value"], s["size"])
            # the alignment that it has, the section's but for its place there,
            # up to what an object of its size can need (a vector's 64)
            self.multiple[key] = min(self.elf.sections[s["shndx"]]["align"], s["value"] & -s["value"] or 64,
                                     64, 1 << s["size"].bit_length() - 1)
        # functions that run before main, and COFF's options for the linker:
        # no symbol leads to them
        for i, sec in enumerate(self.elf.sections):
            if sec["type"] in (14, 15, 16) or sec["name"].startswith((".ctors", ".dtors", ".CRT$", ".drectve")):
                key = f"[{sec['name']}]"
                out[key] = out.get(key, "") + self._place(i)[1:] + ":" + self.data(i, 0, sec["size"])
        if getattr(self.elf, "init", None):
            out["[init]"] = ", ".join(f"{priority} {_name(name)}" for priority, name in self.elf.init)
        return out

    def local_functions(self) -> set:
        return {s["name"] for s in self.elf.symbols if s["type"] == 2 and s["bind"] == 0}

    def labels(self, name: str) -> dict:
        """The symbols of the section of function name: name -> address."""
        sec = next((s["shndx"] for s in self.elf.symbols if s["name"] == name and s["type"] == 2), None)
        return {s["name"]: s["value"] for s in self.elf.symbols if s["shndx"] == sec and s["name"]}

    def functions(self) -> dict:
        """symbol -> what the relocations of the function point to."""
        out = {}
        for name, s in self.elf.functions().items():
            f = self.funcs.get(name)
            if f is not None:
                end = f[-1].addr + len(f[-1].enc) if f else f.start
                out[name] = self.function_targets(name, s["shndx"], f.start, s["size"] or end - f.start)
        return out


def object_keys(elf: Elf) -> dict:
    """{key: symbol} of the named data objects."""
    return keys(elf.objects(), ((_LOCAL_STATIC.pattern, ""),))


def _order(sym: str) -> list:
    # x.9 before x.10
    return [(int(p), "") if p.isdigit() else (-1, p) for p in re.split(r"(\d+)", sym)]


def keys(syms, rename=(), eight=False) -> dict:
    """{key: symbol} of the symbols syms: the key is the source name
    (symbols.py), renamed by rename ([(regex, replacement)]); a name that
    two symbols share (two clones of one function) gets #2, #3, ... in the
    order of the symbols' names (of a function with more than one name,
    that of the name it goes by: aliases()). eight: the object is one for
    eight lanes alone, outside ObjInfo (symbols.whole_object())."""
    symbols.prime(syms)
    out = {}
    for sym in sorted(syms, key=lambda s: (_order(_ALIAS.get(s, s)), _order(s))):
        name = symbols.renamed(_source(sym, eight), rename)
        k, key = 1, name
        while key in out:
            k += 1
            key = f"{name}#{k}"
        out[key] = sym
    return out


_MACHO_NAMES = False  # set while reading a Mach-O object: C names have a leading _


class CodeMap:
    """Which instruction of which function an address in the code is, so that
    a target in the code can be named: K, the function K itself, or K@7,
    its instruction 7. The no-ops that pad a function do not count: its
    padding does not change the names."""

    def __init__(self, funcs: dict):
        self.by_section = {}  # section -> [(start, end, name)]
        self.funcs, self._kept = funcs, {}
        for name, f in funcs.items():
            end = max([f.start, *(i.addr + len(i.enc) for i in f)])
            self.by_section.setdefault(f.section, []).append((f.start, end, name))
        for v in self.by_section.values():
            v.sort()

    def name(self, section, addr: int) -> str:
        """The name of an address, or '' if it is in no function."""
        v = self.by_section.get(section, [])
        k = bisect.bisect_right(v, (addr, float("inf"), "")) - 1
        if k < 0 or addr > v[k][1]:
            return ""
        start, _, name = v[k]
        if addr == start:
            return _name(name)
        if name not in self._kept:
            f = self.funcs[name]
            self._kept[name] = ([i.addr for i in f if not _INNER_PAD.match(_plain(i.text))], {i.addr for i in f})
        kept, every = self._kept[name]
        inside = "" if addr in every or addr == v[k][1] else f"+{addr - start}"  # in the middle of an instruction
        return f"{_name(name)}@{bisect.bisect_left(kept, addr)}{inside}"


# ---- disassembly ----

def objdump_tool() -> str:
    for c in (os.environ.get("OBJDUMP"), "llvm-objdump", *[f"llvm-objdump-{v}" for v in range(25, 13, -1)]):
        if c and shutil.which(c):
            return c
    if sys.platform == "darwin":
        p = subprocess.run(["xcrun", "-f", "llvm-objdump"], capture_output=True, text=True)
        if p.returncode == 0:
            return p.stdout.strip()
    raise Error("llvm-objdump not found (set OBJDUMP)")


_HEADER = re.compile(r"^([0-9a-f]+) <(.+)>:$")
_INSN = re.compile(r"^\s*([0-9a-f]+):((?: [0-9a-f]{2,8})+) *\t(.*)$")
_RELOC = re.compile(r"^\s*([0-9a-f]+):\s+(R_\S+|ARM64_RELOC_\S+|X86_64_RELOC_\S+|IMAGE_REL_\S+)\s*(.*)$")
_TARGET = re.compile(r"\b0x([0-9a-f]+) <[^>]*>")
_SKIP_HEADER = re.compile(r"^(ltmp\d+|\$[a-z].*|\.L.*|L.*)$")


class Insn:
    """An instruction (or a word of data inside a function): its address,
    its bytes in the order of the memory, its text, its relocations
    [(offset in the section, type, target as llvm-objdump prints it)], and
    for a call that join_calls() resolved, the function called."""
    __slots__ = ("addr", "enc", "text", "relocs", "callee")

    def __init__(self, addr, enc, text):
        self.addr, self.enc, self.text, self.relocs = addr, enc, text, []
        self.callee = ""  # join_calls()


class Function(list):
    """The [Insn] of a function, the address where it starts and its section."""

    def __init__(self, start: int, section: int):
        super().__init__()
        self.start, self.section = start, section


def _encoding(words: str) -> bytes:
    # single bytes in the order of the memory (x86, PowerPC, RISC-V, data),
    # or halfwords and words as numbers (Arm, whose code is little-endian)
    return b"".join(bytes.fromhex(w) if len(w) == 2 else bytes.fromhex(w)[::-1] for w in words.split())


def read_code(obj: Path, tool: str, elf=None, objdump_args=()) -> dict:
    """symbol -> Function, of the functions of an object, from llvm-objdump
    -d -r -z. An ELF function is as long as its symbol says, and all of it
    must have been read; in other formats, whose symbols have no size, the
    padding up to the next function is left out by its instructions.
    objdump_args: e.g. --mcpu=cortex-m55, where llvm-objdump does not tell
    the instructions from the object (FP64 of Armv8.1-M). An instruction it
    does not decode fails."""
    p = subprocess.run([tool, "-d", "-r", "-z", *objdump_args, str(obj)], capture_output=True, text=True)
    if p.returncode != 0:
        raise Error(f"{tool} -d {obj}: {p.stderr.strip()}")
    symbols.prime(re.findall(r"<([^>+]+)", p.stdout) + re.findall(r"(?m)^\s*[0-9a-f]+:\s+[RI]\S+\s+([^\s+-]+)", p.stdout))
    sizes = {k: s["size"] for k, s in elf.functions().items()} if elf else {}
    funcs, cur, section = {}, None, 0
    for line in p.stdout.splitlines():
        m = _HEADER.match(line)
        if m:
            name = m.group(2)
            if name not in sizes and _SKIP_HEADER.match(name) and cur is not None:
                continue  # a label inside the function
            if name in funcs:
                raise Error(f"{obj}: two functions {name}")
            cur = funcs[name] = Function(int(m.group(1), 16), section)
            continue
        if cur is None:
            continue
        m = _RELOC.match(line)
        if m:
            if cur:
                cur[-1].relocs.append((int(m.group(1), 16), m.group(2), m.group(3).strip()))
            continue
        m = _INSN.match(line)
        if m:
            cur.append(Insn(int(m.group(1), 16), _encoding(m.group(2)), m.group(3)))
        elif line.startswith("Disassembly of section"):
            cur, section = None, section + 1
        elif line.strip().startswith(".local "):  # WebAssembly: the function's variables
            cur.append(Insn(cur.start, b"", line.strip()))
        elif line.strip() and not line.strip().startswith("#"):  # WebAssembly's comments
            raise Error(f"{obj}: not understood in llvm-objdump's output: {line.strip()}")
    if isinstance(elf, Wasm) and not funcs.get("CODE", True):
        del funcs["CODE"]  # the head of the section, with the number of functions
    # Mach-O: llvm-objdump heads the first function of a section with the
    # assembler's local label at its address (ltmp0); name it by the symbol
    # there
    local = [k for k in funcs if k not in sizes and _SKIP_HEADER.match(k)]
    if local:
        nm = Path(tool).with_name(Path(tool).name.replace("objdump", "nm"))
        q = subprocess.run([str(nm) if nm.exists() or shutil.which(str(nm)) else "nm", "--defined-only", str(obj)],
                           capture_output=True, text=True)
        named = {}
        for row in q.stdout.splitlines():
            f = row.split()
            if len(f) == 3 and f[1] in "TtWw" and not _SKIP_HEADER.match(f[2]):
                named.setdefault(int(f[0], 16), f[2])
        for k in local:
            real = named.get(funcs[k].start)
            if real is not None and real not in funcs:
                funcs[real] = funcs.pop(k)
    # PowerPC has no mapping symbols: GCC's traceback table after a
    # function's last instruction (left out) and its jump tables inside the
    # code (compared by their bytes) read as undecoded words there, and are
    # not an error
    ppc = re.search(r"file format \S*powerpc", p.stdout) is not None
    unknown = 0
    for k, v in funcs.items():
        if sizes.get(k):
            v[:] = [i for i in v if i.addr < v.start + sizes[k]]
            if sum(len(i.enc) for i in v) != sizes[k]:
                raise Error(f"{obj}: {k} has {sizes[k]} bytes, llvm-objdump shows {sum(len(i.enc) for i in v)}")
        else:
            while v and _PAD.match(_plain(v[-1].text)):
                v.pop()
        while ppc and v and v[-1].text.startswith("<unknown>"):
            v.pop()  # the traceback table, which names the language of the source
        unknown += sum(1 for i in v if i.text.startswith("<unknown>"))
    if unknown and not ppc:
        raise Error(f"{obj}: llvm-objdump does not decode {unknown} instructions (give it the CPU, "
                    "e.g. --objdump-arg=--mcpu=cortex-m55)")
    for k, v in funcs.items():
        if k in sizes:
            v.section = elf.functions()[k]["shndx"]  # as the relocations have it
    lost = set(sizes) - set(funcs) - set(_ALIAS)
    if lost:
        raise Error(f"{obj}: llvm-objdump shows no code of {', '.join(sorted(lost))}")
    return funcs


_X86_CALL = re.compile(r"^(call|j)[a-z]* ")


def join_calls(funcs: dict, elf, others: dict) -> None:
    """Resolve the calls and jumps of x86-64 that go to a function of another
    part of the object (Parts; others: symbol -> key), as an assembler does
    where one file has both: no relocation, the target by its name. In ELF:
    COFF keeps the relocation (Resolver.describe)."""
    for f in funcs.values():
        for i in f:
            if len(i.relocs) != 1 or not _X86_CALL.match(_plain(i.text)):
                continue
            off, kind, target = i.relocs[0]
            if kind in ("R_X86_64_PLT32", "R_X86_64_PC32") and target.endswith("-0x4") and target[:-4] in others:
                i.callee, i.relocs = others[target[:-4]], []
                elf.relocs[f.section] = [x for x in elf.relocs[f.section] if x[0] != off]


def normalised(funcs: dict, code_only: bool = False, elf=None, addrs: dict | None = None,
               encs: dict | None = None) -> dict:
    """symbol -> list of normalised instructions, of the functions funcs
    (read_code). code_only: a relocation's target goes into the code, by
    its name. addrs: filled with symbol -> the address of each normalised
    line (None for a relocation's), for unpadded(). encs: filled with
    symbol -> the bytes of each instruction that names no address, None for
    the others, whose bytes depend on where things lie."""
    big = elf is not None and elf.end == ">"
    where = CodeMap(funcs)
    out = {}
    for name, insns in funcs.items():
        lines, at, enc = out.setdefault(name, []), [], []
        for i in insns:
            if i.text.startswith("<unknown>"):
                lines.append("<unknown> " + i.enc.hex())  # PowerPC: data
            elif i.callee:
                lines.append(f"{i.text.split()[0]} <{i.callee}>")
            elif i.relocs:
                lines.append(_with_reloc(_plain(i.text), i, big))
            else:
                lines.append(_normalise(i, insns, where))
            at.append(i.addr)
            enc.append(None if i.relocs or i.callee or "<" in i.text or "[pc" in i.text else i.enc)
            for _, kind, sym in i.relocs:
                # the target goes to the data comparison; here only the kind
                target = ""
                if code_only:
                    t = re.match(r"(.*?)(?:([+-])(0x[0-9a-f]+|\d+))?$", sym)
                    add = int(t.group(3), 0) if t.group(3) else 0
                    target = " " + _name(t.group(1)) + (f"{t.group(2)}{add}" if add else "")
                lines.append("  reloc " + kind + target)
                at.append(None)
                enc.append(None)
        if addrs is not None:
            addrs[name] = at
        if encs is not None:
            encs[name] = enc
    return out


_PAD = re.compile(r"^((data16 |cs |rex64 )*nop\w*|int3|xchg %ax, ?%ax|\.(short|word|byte|long) 0x0+|"
                  r"(udf|unimp|c\.unimp|trap|\.inst 0x0+)( .*)?|\.p2align.*)( .*)?$")


# the renames of the object being read (ObjInfo of A): they apply to the
# targets of its calls and relocations too, so that a call of a renamed
# function stays the same call
_RENAME = ()
# the functions of the object being read that have more than one name:
# symbol -> the name it goes by (aliases())
_ALIAS = {}
# the functions and data objects defined in the object being read: symbol ->
# key (keys()), so that a call and a pointer name the one of two functions of
# the same name that they go to (X::k is k, Y::k is k#2)
_KEY = {}
# whether the object being read is one for eight lanes alone
_EIGHT = False


def _name(sym: str) -> str:
    """The name of a symbol for a call or a pointer to it: its key if it is
    defined in the object, else extern and all that the symbol tells: a C++
    name with its scope and parameters, as nothing else tells X::k and Y::k
    apart."""
    sym = _ALIAS.get(sym, sym)
    if sym in _KEY or not sym:
        return _KEY.get(sym, "")
    if sym.startswith("?"):  # clang-cl: as it is, but for the hash of the file in an unnamed namespace
        return "extern " + re.sub(r"\?A0x[0-9A-F]+@", "?A@", sym)
    full = symbols.demangle([sym]).get(sym, sym)
    # (not _source(): a function of another object has none of this one's lanes)
    return "extern " + (full if full != sym else symbols.renamed(
        symbols.source_name(sym.removeprefix("_") if _MACHO_NAMES else sym), _RENAME))


def _source(sym: str, eight: bool = False) -> str:
    """The function of the source that a symbol belongs to, renamed."""
    sym = _ALIAS.get(sym, sym)
    return symbols.renamed(symbols.source_name(sym.removeprefix("_") if _MACHO_NAMES else sym, eight or _EIGHT), _RENAME)


def aliases(elf, rename=None) -> dict:
    """{symbol: its name} of the functions of an ELF object that have more
    than one name: one function at one address, as GCC's identical code
    folding makes of two that compile to the same code. llvm-objdump heads
    it, and names it in the calls, by one of them, which one depends on
    the names; it goes by the one that comes first renamed (rename, else
    _RENAME), the same on both sides."""
    rename = _RENAME if rename is None else rename
    at = {}
    for s in elf.symbols:
        if s["type"] == 2 and s["name"] and 0 < s["shndx"] < len(elf.sections):
            at.setdefault((s["shndx"], s["value"]), set()).add(s["name"])
    out = {}
    for names in at.values():
        if len(names) > 1:
            first = min(names, key=lambda n: (symbols.renamed(symbols.source_name(n), rename), n))
            out.update((n, first) for n in names)
    return out


def _plain(text: str) -> str:
    """The text of an instruction without the comments of llvm-objdump."""
    return re.sub(r"\s+", " ", re.split(r"//|\s#\s", text)[0].strip())


def symbol_facts(elf: Elf, rename=()) -> dict:
    """{name: (binding, visibility, section flags and size, key of the function)} of
    every symbol of a function or data object that the object defines, a
    second name of a function included, but not of a local constant, which
    its bytes tell (_pairs). _KEY must hold the object's keys."""
    out, bind = {}, {0: "local", 1: "global", 2: "weak", 10: "unique"}
    syms = [s for s in elf.symbols if s["name"] and s["shndx"] and (s["bind"] or s["type"] in (2, 10)
            or s["type"] in (1, 6) and s["shndx"] < len(elf.sections) and elf.sections[s["shndx"]]["flags"] & 1)]
    symbols.prime(s["name"] for s in syms)
    for s in sorted(syms, key=lambda s: _order(s["name"])):
        name = symbols.renamed(symbols.renamed(symbols.source_name(s["name"], _EIGHT), rename),
                               ((_LOCAL_STATIC.pattern, ""),))
        k, key = 1, name
        while key in out:
            k += 1
            key = f"{name}#{k}"
        facts = bind.get(s["bind"], str(s["bind"])) + ("", " internal", " hidden", " protected")[s["visibility"]]
        if s["shndx"] < len(elf.sections):
            facts += f" {elf.flags(s['shndx'])}"
            if s["type"] in (1, 6) and elf.machine != "coff":
                facts += f" {s['size']} bytes"
        else:  # a number (SHN_ABS), or zeros that the linker makes room for (SHN_COMMON)
            facts += f" section {s['shndx']:#x} value {s['value']} size {s['size']}"
        facts += f" {s['more']}" if "more" in s else ""  # a variant call, WebAssembly's type
        out[key] = (facts, _name(s["name"]) if s["type"] in (2, 10) else "")
    return out


def _normalise(i: Insn, func: Function, where: CodeMap) -> str:
    """The text of an instruction without relocations: an address that
    llvm-objdump names, the target of a branch or of an address relative to
    the instruction, as <SELF+OFFSET> inside the function, else by the
    function and instruction there (CodeMap). Arm: without the distance to
    the target of a branch (bl <f> @ imm = #-0x123c), which changes with every
    function between the two."""
    text = _plain(i.text)

    def sub(m):
        addr = int(m.group(1), 16)
        end = func[-1].addr + len(func[-1].enc)
        if func.start <= addr < end:
            return "<SELF" + (f"+0x{addr - func.start:x}>" if addr > func.start else ">")
        return f"<{where.name(func.section, addr) or hex(addr)}>"
    text = re.sub(r"(?<=>) ?@ imm = #-?(0x)?[0-9a-f]+$", "", _TARGET.sub(sub, text))
    if "(%rip)" in text:  # x86: the target is in the comment
        m = _TARGET.search(i.text)
        text = re.sub(r"(-?0x[0-9a-f]+)?\(%rip\)", sub(m) + "(%rip)", text) if m else text
    elif re.search(r"<(?!SELF)[^>]*>", _TARGET.sub("", i.text)):
        # a name without an address (RISC-V's jalr after an auipc): the bytes instead
        text = re.sub(r"<.*>", "", text) + f" [{i.enc.hex()}]"
    return text


# a no-op that a compiler or assembler puts inside a function to align what
# follows (a loop's start): it comes and goes with where the function lands
_INNER_PAD = re.compile(r"^((data16 |cs |rex64 )*nop[a-z]*( .*)?|nop\.w|c\.nop|xchg %ax, ?%ax)$")
_SELF_AT = re.compile(r"<SELF(\+0x[0-9a-f]+)?>")


def _kept(lines: list, addrs: list) -> tuple:
    # the lines but for the no-ops inside the function (with their
    # relocations), and the addresses of the instructions kept
    keep, drop = [], False
    for line, a in zip(lines, addrs):
        if a is not None:
            drop = bool(_INNER_PAD.match(line))
        if not drop:
            keep.append((line, a))
    return keep, [a for _, a in keep if a is not None]


def _encoded(ia, ib, f: str) -> str:
    """The first instruction of function f (the same text on both sides, but
    for padding) that has other bytes: what llvm-objdump's text does not
    tell. '' if there is none."""
    ea, eb = [], []
    for info, out in ((ia, ea), (ib, eb)):
        drop = False
        for line, a, enc in zip(info.code[f], info.addrs[f], info.encs[f]):
            if a is not None:
                drop = bool(_INNER_PAD.match(line))
            if not drop:
                out.append((line, enc))
    return next((f"{line}: {x.hex()} | {y.hex()}" for (line, x), (_, y) in zip(ea, eb)
                 if x is not None and y is not None and x != y), "")


def unpadded(lines: list, addrs: list) -> list:
    """A function's normalised code without the no-ops inside it (with
    their relocations: RISC-V marks its alignment with one), a branch to
    the function itself by the number of the instruction it goes to, not
    its offset, and without the distance to the literal that Arm's ldr loads:
    what is left when only the padding differs."""
    if not lines:
        return lines
    keep, at = _kept(lines, addrs)
    start = addrs[0]

    def index(m):
        return f"<SELF@{bisect.bisect_left(at, start + (int(m.group(1)[1:], 16) if m.group(1) else 0))}>"
    out = []
    for line, a in keep:
        if "<SELF" in line:
            line = _SELF_AT.sub(index, line)
            line = re.sub(r"\[pc, #-?(0x)?[0-9a-f]+\]", "[pc]", line)
        out.append(line)
    return out


def unpadded_targets(targets: list, lines: list, addrs: list) -> list:
    """The relocations of a function (Resolver.function_targets) by the
    number of the instruction that holds each, not its offset, without
    those of the no-ops inside it: what is left when only the padding
    differs (RISC-V's branches have relocations)."""
    if not lines or not addrs or addrs[0] is None:
        return targets
    _, at = _kept(lines, addrs)
    every = sorted({a for a in addrs if a is not None})
    start, kept, out = addrs[0], set(at), []
    for t in targets:
        off, sep, rest = t.partition(":")
        if not sep or not off.isdigit():
            out.append(t)  # the literal pool
            continue
        a = start + int(off)
        k = bisect.bisect_right(every, a) - 1
        if k < 0:
            out.append(t)
        elif every[k] in kept:
            out.append(f"@{bisect.bisect_left(at, every[k])}+{a - every[k]}:{rest}")
        # else: in a no-op that the code leaves out
    return out


# the bits that the linker fills, by the type of the relocation: how many
# bytes at the relocation's offset, and their mask as one number, in the
# byte order of the code. The addend of a RELA relocation is in the
# relocation; of a REL one (32-bit Arm and x86) it is in these bits, and
# Resolver.addend reads it: a REL type that it does not read must not be
# here. What is not here is not left out: a relocation of another type
# leaves the instruction as it is.
_THUMB2 = lambda first, second: second << 16 | first  # noqa: E731 (two halfwords)
_FIELDS = [(re.compile(r"^(%s)$" % names), size, mask) for names, size, mask in (
    (r"R_X86_64_(PC32|PLT32|32S?|GOT32|GOTPCREL|(REX_)?GOTPCRELX|GOTPC32|TLSGD|TLSLD|[DT]TPOFF32|GOTTPOFF)", 4, 2**32 - 1),
    (r"R_X86_64_(64|PC64|GOTOFF64)", 8, 2**64 - 1),
    (r"R_386_(32|PC32|PLT32|GOT32X?|GOTOFF|GOTPC)", 4, 2**32 - 1),
    (r"R_AARCH64_(ADR_PREL_PG_HI21(_NC)?|ADR_PREL_LO21|ADR_GOT_PAGE)", 4, 0x60FFFFE0),
    (r"R_AARCH64_(ADD_ABS_LO12_NC|LDST(8|16|32|64|128)_ABS_LO12_NC|LD64_GOT_LO12_NC)", 4, 0x003FFC00),
    (r"R_AARCH64_(CALL26|JUMP26)", 4, 0x03FFFFFF),
    (r"R_AARCH64_(CONDBR19|LD_PREL_LO19)", 4, 0x00FFFFE0),
    (r"R_AARCH64_TSTBR14", 4, 0x0007FFE0),
    (r"R_ARM_(ABS32|REL32|BASE_PREL)", 4, 2**32 - 1),
    (r"R_ARM_(CALL|JUMP24|PC24|PLT32)", 4, 0x00FFFFFF),
    (r"R_ARM_(MOVW_ABS_NC|MOVT_ABS)", 4, 0x000F0FFF),
    (r"R_ARM_THM_(CALL|JUMP24)", 4, _THUMB2(0x07FF, 0x2FFF)),
    (r"R_ARM_THM_(MOVW_ABS_NC|MOVT_ABS)", 4, _THUMB2(0x040F, 0x70FF)),
    (r"R_PPC(64)?_REL24(_NOTOC)?", 4, 0x03FFFFFC),
    (r"R_PPC(64)?_REL14", 4, 0x0000FFFC),
    (r"R_PPC64_(TOC16|ADDR16|GOT16)(_LO)?_DS", 2, 0xFFFC),  # the last two bits are the instruction's
    (r"R_PPC(64)?_(TOC16|ADDR16|REL16|GOT16)(_(LO|HI|HA))?", 2, 0xFFFF),
    (r"R_RISCV_(PCREL_HI20|GOT_HI20|HI20|JAL)", 4, 0xFFFFF000),
    (r"R_RISCV_(PCREL_)?LO12_I", 4, 0xFFF00000),
    (r"R_RISCV_((PCREL_)?LO12_S|BRANCH)", 4, 0xFE000F80),
    (r"R_RISCV_CALL(_PLT)?", 4, 0xFFFFF000),  # and the jalr after it, whose field the assembler leaves 0
    (r"IMAGE_REL_AMD64_(REL32(_[1-5])?|ADDR32(NB)?)", 4, 2**32 - 1),
    (r"IMAGE_REL_AMD64_ADDR64", 8, 2**64 - 1),
    (r"R_RISCV_RVC_BRANCH", 2, 0x1C7C),
    (r"R_RISCV_RVC_JUMP", 2, 0x1FFC))]


def _with_reloc(text: str, insn: Insn, big: bool = False) -> str:
    """An instruction with relocations: its text without the operands that
    may hold an address, and its bytes without the bits that the
    relocations fill (_FIELDS), which hold the rest of the operands (x86's
    movl $1, x(%rip) and movl $2, x(%rip) have the same relocation)."""
    # WebAssembly: the operand is the number of a function or a global, or an
    # address, all counted per object; the relocation names the target
    if insn.relocs[0][1].startswith("R_WASM_"):
        return re.sub(r"^(\S+ )-?\w+", r"\1X", text)
    enc = bytearray(insn.enc)
    for off, kind, _ in insn.relocs:
        size, mask = next(((n, m) for names, n, m in _FIELDS if names.match(kind)), (0, 0))
        at = off - insn.addr
        for k in range(size):
            if 0 <= at + k < len(enc):
                enc[at + k] &= ~(mask >> 8 * (size - 1 - k if big else k)) & 0xFF
    # no address and no name (AArch64's adrp names its page by the symbol
    # that it falls in, which depends on where the function lies)
    text = re.sub(r"<.*>", "", text)
    # x86: a displacement of 0 is not printed
    text = re.sub(r"(-?0x[0-9a-f]+)?(?=\([%,])", "X", text)
    return re.sub(r"0x[0-9a-f]+|(?<=#)-?\d+", "X", text) + f" [{enc.hex()}]"


# ---- summaries of differing code ----

_STACK = re.compile(r"\((%rsp|%esp|%rbp|%ebp)\)|\[(sp|x29|fp|r7|r11)\b|\b\d*\((sp|s0|r1|r31|1|31)\)|\bsp\b,? #")


def summary(lines: list) -> dict:
    """Instructions and stack accesses of a function's normalised code."""
    insns = [l for l in lines if not l.startswith("  reloc")]
    return dict(n=len(insns), stack=sum(1 for l in insns if _STACK.search(l)))


_CALL = re.compile(r"^(call\w*|bl|blx|blr|blraa\w*|jal|jalr|c\.jal|c\.jalr|bctrl|bla|bcl|bl[a-z]*l)$")
_NOT_BRANCH = re.compile(r"^(adrp?|ldr\w*|lea\w*|mov\w*|add\w*|auipc|la|lla|lui|vldr\w*|ld|lw|lwz|addis)$")
_ADDR = re.compile(r"(?:0x)?([0-9a-f]+) <[^>]*>")
_BRANCH_RELOC = re.compile(r"BRANCH|JAL$|JUMP|CONDBR|TSTBR|PLT32|PC32|REL14|REL24")


def loop_lengths(raw: list, labels: dict) -> list:
    """The lengths in instructions of the loops of a function: from the
    target of each backward branch inside it to the branch. raw: its
    instructions (read_code); labels: the
    addresses of the symbols of its section, for a branch whose target a
    relocation gives (RISC-V keeps one on each branch, for relaxation)."""
    if not raw:
        return []
    addrs = [i.addr for i in raw]
    start = addrs[0]
    out = []
    for i in raw:
        a, text = i.addr, i.text
        rel = next(((kind, target) for _, kind, target in i.relocs if "RELAX" not in kind), None)
        code = re.split(r"\s[#@;]\s|\s//", text)[0].split()
        mn = code[0].lower() if code else ""
        if not mn or _CALL.match(mn) or _NOT_BRANCH.match(mn):
            continue
        if rel is not None:
            if not _BRANCH_RELOC.search(rel[0]):
                continue  # the low part of an address (RISC-V's %pcrel_lo), a load
            m = re.match(r"(.*?)(?:([+-])(0x[0-9a-f]+|\d+))?$", rel[1])
            if m.group(1) not in labels:
                continue
            target = labels[m.group(1)] + ((-1 if m.group(2) == "-" else 1) * int(m.group(3), 0) if m.group(3) else 0)
        else:
            m = _ADDR.search(" ".join(code[1:]))
            if not m:
                continue
            target = int(m.group(1), 16)
        if start <= target < a:
            out.append(sum(1 for x in addrs if target <= x <= a))
    return sorted(out)


# ---- objects and libraries ----

def stem(name: str) -> str:
    for suf in (".c.o", ".cpp.o", ".cc.o", ".c.obj", ".cpp.obj", ".cc.obj", ".o", ".obj"):
        if name.endswith(suf):
            return name[: -len(suf)]
    return name


def objects(path: Path, tmp: Path) -> dict:
    """stem -> object file, from a directory of objects or a static library."""
    if path.is_dir():
        found = [p for p in path.rglob("*") if p.is_file() and p.suffix in (".o", ".obj")]
    elif path.is_file():
        out = tmp / path.name
        out.mkdir(parents=True)
        # Apple's ar cannot read the long names in libraries of other systems
        tools = ("llvm-ar", *(("arm-none-eabi-ar", "emar") if sys.platform == "darwin" else ()), "ar")
        ar = os.environ.get("AR") or next(filter(None, map(shutil.which, tools)), None)
        if ar is None:
            raise Error("no ar (set AR)")
        lib = str(path.resolve())
        names = subprocess.run([ar, "t", lib], capture_output=True, text=True, check=True).stdout.splitlines()
        names = [n.strip() for n in names if n.strip() and not n.startswith("__.SYMDEF")]
        # each member by its name, to a file of its base name: Microsoft's
        # librarian keeps the path of each object
        # (CMakeFiles\PFFFT.dir\src\pffft_common.c.obj)
        base = [re.split(r"[\\/]", n)[-1] for n in names]
        dup = {b for b in base if base.count(b) > 1}
        if dup:
            raise Error(f"{path}: members of the same name: {', '.join(sorted(dup))}")
        found = []
        for n, b in zip(names, base):
            data = subprocess.run([ar, "p", lib, n], capture_output=True, check=True).stdout
            (out / b).write_bytes(data)
            found.append(out / b)
    else:
        raise Error(f"{path}: no such library or directory")
    res = {}
    for p in found:
        s = stem(p.name)
        if s in res:
            raise Error(f"{path}: two objects {s}")
        res[s] = p
    return res


def parts(objs: dict) -> dict:
    """{object: [(path, whether it is the part with eight lanes)]} of
    objects(), each by its present name (symbols.current_object()): the files of older revisions that one file replaced
    (symbols.whole_object()) are one object, the file for four lanes first."""
    out = {}
    for s, p in objs.items():
        whole, eight = symbols.whole_object(s)
        out.setdefault(symbols.current_object(whole), []).append((p, eight))
    return {s: sorted(ps, key=lambda x: x[1]) for s, ps in out.items()}


def object_format(data: bytes) -> str:
    if data[:4] == b"\x7fELF":
        return "ELF"
    if data[:4] in (b"\xcf\xfa\xed\xfe", b"\xce\xfa\xed\xfe", b"\xfe\xed\xfa\xcf", b"\xfe\xed\xfa\xce"):
        return "Mach-O"
    if data[:4] == b"\0asm":
        return "WebAssembly"
    if data[:2] in (b"\x64\x86", b"\x64\xaa", b"\x4c\x01", b"\xc4\x01", b"\x41\xa6") or data[:4] == b"\0\0\xff\xff":
        return "COFF"
    return "unknown"


COMPARED = ("ELF", "COFF", "WebAssembly")  # the formats whose data is compared


def parsed(path: Path, data: bytes):
    """The symbols, sections and relocations of an object, or None if its
    format is not compared."""
    fmt = object_format(data)
    if fmt not in COMPARED:
        return None
    try:
        return {"ELF": Elf, "COFF": Coff, "WebAssembly": Wasm}[fmt](data)
    except (struct.error, IndexError, KeyError, ValueError, StopIteration) as e:
        raise Error(f"{path}: not a {fmt} object that can be read: {e!r}")


@contextlib.contextmanager
def naming(macho: bool, rename, eight: bool):
    """The module's variables for the names of the object being read. They are
    reset at the end."""
    global _MACHO_NAMES, _RENAME, _ALIAS, _KEY, _EIGHT
    try:
        _MACHO_NAMES, _RENAME, _EIGHT = macho, tuple(rename), eight
        yield
    finally:
        _MACHO_NAMES, _RENAME, _ALIAS, _KEY, _EIGHT = False, (), {}, {}, False


def global_functions(path: Path, rename, eight: bool) -> dict:
    """{symbol: key} of the functions of an object that others can call, from
    its symbol table alone. The keys are those of ObjInfo."""
    global _ALIAS
    elf = parsed(path, path.read_bytes())
    if elf is None:
        return {}
    with naming(False, rename, eight):
        _ALIAS = aliases(elf)
        funcs = elf.functions()
        key = {sym: k for k, sym in keys({_ALIAS.get(s, s) for s in funcs}).items()}
        return {s: key[_ALIAS.get(s, s)] for s, x in funcs.items() if x["bind"]}


class ObjInfo:
    """An object's functions (code, and for ELF data) and named data objects,
    keyed by source name (keys())."""

    def __init__(self, path: Path, tool: str, code_only: bool, rename, objdump_args=(), eight=False, others=None):
        """eight: the object is the part of another one with eight lanes
        (parts()). others: {symbol: key} of the functions of its other part
        that it can call."""
        global _ALIAS, _KEY
        self.path = path
        data = path.read_bytes()
        self.format = object_format(data)
        if self.format not in COMPARED and not code_only:
            raise Error(f"{path}: {self.format}: constants and relocation targets are compared only in objects of "
                        f"{', '.join(COMPARED)} (--code-only compares the code alone)")
        elf = parsed(path, data)
        with naming(self.format == "Mach-O", rename, eight):
            _ALIAS = aliases(elf) if elf else {}
            addrs, encs = {}, {}
            self.raw = read_code(path, tool, elf, objdump_args)
            _KEY = {_ALIAS.get(sym, sym): key for key, sym in keys(self.raw).items()}
            if elf:
                others = {sym: key for sym, key in (others or {}).items() if sym not in _KEY}
                join_calls(self.raw, elf, others)
                _KEY.update(others)
                try:
                    _KEY.update({sym: key for key, sym in object_keys(elf).items()})
                except Error as e:
                    raise Error(f"{path}: {e}")
            code = normalised(self.raw, elf is None, elf, addrs, encs)
            self.sym = keys(code)  # key -> symbol, renamed (_RENAME)
            self.code = {k: code[sym] for k, sym in self.sym.items()}
            self.addrs = {k: addrs[sym] for k, sym in self.sym.items()}
            self.encs = {k: encs[sym] for k, sym in self.sym.items()}
            self.targets, self.objects, self.resolver, self.names = None, None, None, None
            self.local, self.local_objects, self.local_constants = None, set(), set()  # keys of local symbols (ELF)
            self.multiple = {}
            if elf:
                r = self.resolver = Resolver(elf, self.raw)
                t = r.functions()
                self.targets = {k: t.get(sym, []) for k, sym in self.sym.items()}
                self.objects = r.objects()
                self.names = symbol_facts(elf, _RENAME)
                self.local_objects, self.multiple = r.local_objects, r.multiple
                self.local_constants = r.local_constants
                loc = r.local_functions()
                self.local = {k for k, sym in self.sym.items() if sym in loc}

    def loops(self, key: str) -> list:
        sym = self.sym[key]
        return loop_lengths(self.raw.get(sym, []), self.resolver.labels(sym) if self.resolver else {})


class Parts:
    """An object that two files made (parts()), with what ObjInfo has of
    each. The names tell the parts apart: those of the one end in /8."""

    def __init__(self, infos: list):
        self.infos, self.format = infos, infos[0].format
        if len({i.format for i in infos}) > 1:
            raise Error(f"{infos[0].path}, {infos[1].path}: objects of two formats")
        for name in ("code", "addrs", "encs", "targets", "names"):
            got = [getattr(i, name) for i in infos]
            if None in got:  # not compared in this format
                setattr(self, name, None)
                continue
            twice = set(got[0]) & set(got[1])
            if twice:
                raise Error(f"{infos[0].path}, {infos[1].path}: both have {', '.join(sorted(twice))}")
            setattr(self, name, {**got[0], **got[1]})
        self.local = None if infos[0].local is None else infos[0].local | infos[1].local
        self.objects = None if infos[0].objects is None else {}
        self.local_objects, self.local_constants, self.multiple = set(), set(), {}
        for i in infos:
            for k, v in (i.objects or {}).items():
                key, n = k, 1
                if k.startswith("[") and self.objects.get(k, v) != v:
                    v = f"{self.objects[k]}, {v}"  # what no symbol leads to ([.init_array]), of both parts
                while not k.startswith("[") and self.objects.get(key, v) != v:
                    if k not in i.local_constants:
                        raise Error(f"{infos[0].path}, {infos[1].path}: two data objects {k}")
                    n += 1  # as keys() does
                    key = re.sub(r"#\d+$", "", k) + f"#{n}"
                self.objects[key] = v
                if k in i.multiple:
                    self.multiple[key] = min(i.multiple[k], self.multiple.get(key, 64))
                for mine, all_ in ((i.local_objects, self.local_objects), (i.local_constants, self.local_constants)):
                    if k in mine:
                        all_.add(key)

    def loops(self, key: str) -> list:
        return next(i for i in self.infos if key in i.code).loops(key)


def read_object(files: list, tool: str, code_only: bool, rename, objdump_args=()):
    """The ObjInfo of an object of parts(), or its Parts."""
    names = [global_functions(path, rename, eight) if len(files) > 1 else {} for path, eight in files]
    infos = [ObjInfo(path, tool, code_only, rename, objdump_args, eight,
                     {s: k for j, other in enumerate(names) if j != i for s, k in other.items()})
             for i, (path, eight) in enumerate(files)]
    return infos[0] if len(infos) == 1 else Parts(infos)


def compare(a: Path, b: Path, level: int = 1, only: str = "", verbose=(), out=sys.stdout,
            code_only: bool = False, rename=(), objdump_args=(), found: list | None = None) -> int:
    """Print a FAIL line for each difference and a summary; 1 if any.
    The summary counts what fails a gate (codegen_gate.py: other data,
    functions and data objects that one side lacks) apart from other code,
    which is for review.
    found: a list that gets (kind, object, name, text) of each function that
    both sides have and of each difference. The kinds: same, tolerated (accepted
    at level 2), near (other data near its own), changed, data (changed, and it is
    other data), added and removed; eight (only one side has functions for eight
    lanes) and none (nothing was compared) are of no function. An object that one
    side lacks has its name in brackets, as [pf_mixer]."""
    tool = objdump_tool()
    with tempfile.TemporaryDirectory() as td:
        oa, ob = parts(objects(a, Path(td) / "a")), parts(objects(b, Path(td) / "b"))
        failures, s = [], ""
        counts = dict(identical=0, level2=0, code=0, near=0, data=0, missing=0, local=0, objects=0, names=0, padding=0)
        formats = set()

        def note(kind, name, text=""):
            if found is not None:
                found.append((kind, s, name, text))

        def fail(kind, name, text):  # nothing else adds to failures: each has a record
            failures.append(text)
            note(kind, name, text)

        def one_side(what, key, info, other, level):
            fail("added" if info is ib else "removed", key, f"{s}: {what} {key}: only in {'B' if info is ib else 'A'}")
            # a local function or data object comes and goes with the code
            # (a static helper inlined on one side, GCC's f.cold or CSWTCH
            # tables): for review; a global one is part of the library
            local = (info.local_objects if what == "data object" else info.local)
            if local is not None:
                counts["local" if key in local else "missing"] += 1
            else:  # not ELF: no binding read; GCC's split-off pieces at level 2
                counts["local" if level >= 2 and _PIECE.search(key) else "missing"] += 1

        for s in sorted(set(oa) | set(ob)):
            if only and not re.search(only, s):
                continue
            if s not in oa or s not in ob:
                fail("added" if s in ob else "removed", f"[{s}]", f"object {s}: only in {'B' if s in ob else 'A'}")
                counts["missing"] += 1
                continue
            ia = read_object(oa[s], tool, code_only, rename, objdump_args)
            ib = read_object(ob[s], tool, code_only, (), objdump_args)
            formats |= {ia.format, ib.format}
            # the functions for eight lanes may all be local: without them, a
            # library is another one all the same
            ea, eb = (any(symbols.has_eight(f) for f in i.code) for i in (ia, ib))
            if ea != eb:
                fail("eight", "", f"{s}: eight lanes: only in {'B' if eb else 'A'}")
                counts["missing"] += 1
            verdict, encodings = {}, {}  # function -> the same code, padded (the same but for padding), or other
            for f in set(ia.code) & set(ib.code):
                verdict[f] = "same" if ia.code[f] == ib.code[f] else \
                    "padded" if unpadded(ia.code[f], ia.addrs[f]) == unpadded(ib.code[f], ib.addrs[f]) else "other"
                encodings[f] = _encoded(ia, ib, f) if verdict[f] != "other" else ""
                if encodings[f]:
                    verdict[f] = "other"
            # a target inside a function whose code differs has another number
            # there: only its function counts (the function is reported itself)
            unplaced = functools.partial(_unplaced, changed={f for f, v in verdict.items() if v == "other"})
            for f in sorted(set(ia.code) | set(ib.code)):
                if f not in ia.code or f not in ib.code:
                    one_side("function", f, ia if f in ia.code else ib, None, level)
                    continue
                ca, cb = ia.code[f], ib.code[f]
                ta = [unplaced(t) for t in ia.targets.get(f, [])] if ia.targets is not None else []
                tb = [unplaced(t) for t in ib.targets.get(f, [])] if ib.targets is not None else []
                same, encoded = verdict[f] != "other", encodings[f]
                if verdict[f] == "padded":
                    counts["padding"] += 1
                    ta = unpadded_targets(ta, ca, ia.addrs[f])
                    tb = unpadded_targets(tb, cb, ib.addrs[f])
                    print(f"identical but for padding: {s}: {f}", file=out)
                aligned = _alignment(_hard(ta), _hard(tb))
                if same and aligned == "same" and _near(ta) == _near(tb):
                    counts["identical"] += 1
                    note("same", f)
                    continue
                if same:
                    if aligned in ("same", "review"):
                        counts["near"] += 1
                        fail("near", f, f"{s}: {f}: same code and data, " + (
                            "other data near it: " + _first_diff(_near(ta), _near(tb)) if aligned == "same" else
                            "in a section aligned otherwise: " + _first_diff(_hard(ta), _hard(tb))))
                    else:
                        counts["data"] += 1
                        fail("data", f, f"{s}: {f}: same code, other data: " + _first_diff(_hard(ta), _hard(tb)))
                    continue
                la, lb = ia.loops(f), ib.loops(f)
                sa, sb = summary(ca), summary(cb)
                desc = (f"{s}: {f}: code differs: {sa['n']} -> {sb['n']} instructions, "
                        f"stack accesses {sa['stack']} -> {sb['stack']}, loops {la} -> {lb}"
                        + (f"; the same text, other bytes: {encoded}" if encoded else ""))
                # other code may load the same data in another order, by
                # other relocations, or once rather than twice: what the
                # relocations point to is compared as a set
                da, db = _targets(ta), _targets(tb)
                na, ra = _calls(ca, ia.addrs[f], ta)
                nb, rb = _calls(cb, ib.addrs[f], tb)
                # A local function comes and goes with the code (a helper that
                # is inlined on one side). It is reported itself. The function
                # that calls it is for review
                helpers = sorted({k for r, i, other in ((ra, ia, ib), (rb, ib, ia))
                                  for k in r if k not in other.code and i.local and k in i.local})
                for d, reached in ((da, ra), (db, rb)):
                    d.update((f"code({k})", f"code({k})") for k in reached if k not in helpers)
                if helpers:
                    desc += "; it calls " + ", ".join(helpers) + ", only on one side"
                # GCC reaches several objects from the first one of a
                # section. Another one comes first where one was added: for
                # review, as each object is compared as such too
                moved = {k for k in set(da) ^ set(db) if k.startswith("in ")}
                da, db = [{k: v for k, v in d.items() if k not in moved} for d in (da, db)]
                lost = [k for k in sorted(set(da) & set(db)) if _alignment([da[k]], [db[k]]) == "less"]
                if set(da) != set(db) or lost:
                    desc += "; data differs too: " + (_first_diff([da[lost[0]]], [db[lost[0]]]) if lost else _first_diff(
                        [da[k] for k in sorted(set(da) - set(db))] or ["-"],
                        [db[k] for k in sorted(set(db) - set(da))] or ["-"]))
                    counts["data"] += 1
                    fail("data", f, desc)
                    continue
                if moved or set(_near(ta)) != set(_near(tb)):
                    desc += "; other data near it"
                # another number or order of calls: one function can stand for another
                if na != nb and not helpers:
                    k = next((k for k in sorted({*na, *nb}) if na.count(k) != nb.count(k)), None)
                    desc += f"; calls of {k}: {na.count(k)} -> {nb.count(k)}" if k else "; the same calls in another order"
                if level >= 2 and not moved and not helpers and na == nb and la == lb and sa["stack"] == sb["stack"]:
                    counts["level2"] += 1
                    note("tolerated", f, desc)
                    print("accepted at level 2: " + desc, file=out)
                else:
                    counts["code"] += 1
                    fail("changed", f, desc)
                if f in verbose:
                    _print_diff(ca, cb, out)
            if ia.objects is not None and ib.objects is not None:
                for name, ka, kb in _pairs(ia, ib, unplaced):
                    if ka is None or kb is None:
                        one_side("data object", name, ib if ka is None else ia, None, level)
                        continue
                    ta, tb = [unplaced(ia.objects[ka])], [unplaced(ib.objects[kb])]
                    aligned = _alignment(ta, tb)
                    if aligned in ("other", "less"):
                        fail("data", name, f"{s}: data object {name}: differs: " + _first_diff(ta, tb))
                        counts["objects"] += 1
                    elif ib.multiple.get(kb, 0) < ia.multiple.get(ka, 0):
                        fail("near", name, f"{s}: data object {name}: the same, but its address is a multiple of "
                             f"{ib.multiple[kb]}, not of {ia.multiple[ka]}")
                        counts["near"] += 1
                    elif aligned == "review":
                        fail("near", name, f"{s}: data object {name}: the same, in a section aligned otherwise: "
                             + _first_diff(ta, tb))
                        counts["near"] += 1
                # the names: a second one of a function has no body of its own
                for name in sorted(set(ia.names) | set(ib.names)):
                    (fa, ka), (fb, kb) = ia.names.get(name, ("", "")), ib.names.get(name, ("", ""))
                    if fa and fb and (fa, ka) == (fb, kb):
                        continue
                    if any(name in i.code or name in i.objects for i in (ia, ib)) and (
                            not fa or not fb or fa == fb):
                        continue  # a function or data object on one side, or a name with a body on one side: said above
                    fail("changed" if fa and fb else "added" if fb else "removed", name, f"{s}: name {name}: " + " | ".join(
                        (f + (f", of {k}" if k not in ("", name) else "")) if f else "none"
                        for f, k in ((fa, ka), (fb, kb))))
                    counts["local" if fa.split(" ")[0] in ("", "local") and fb.split(" ")[0] in ("", "local")
                           else "names"] += 1
        compared = sum(counts[k] for k in ("identical", "level2", "code", "near", "data"))
        if compared == 0:
            fail("none", "", "no function compared" + (f" (objects matching '{only}')" if only else ""))
        for f in failures:
            print("FAIL " + f, file=out)
        print(f"functions: {counts['identical']} identical, {counts['level2']} accepted at level 2, "
              f"{counts['code']} with other code, {counts['near']} with other data near theirs, "
              f"{counts['data']} with other data, {counts['missing']} on one side, "
              f"{counts['local']} local on one side; {counts['objects']} data objects differ; "
              f"{counts['names']} names differ"
              + (f"; {counts['padding']} of them the same but for padding" if counts["padding"] else "")
              + (f"; {', '.join(sorted(formats - set(COMPARED)))}: code only, constants and relocation targets "
                 "not compared" if formats - set(COMPARED) else ""), file=out)
        return 1 if failures else 0


SUMMARY = re.compile(r"functions: (\d+) identical, (\d+) accepted at level 2, (\d+) with other code, "
                     r"(\d+) with other data near theirs, (\d+) with other data, (\d+) on one side, "
                     r"(\d+) local on one side; (\d+) data objects differ; (\d+) names differ")
_PIECE = re.compile(r"(\.cold(\.\d+)?|#\d+)$")


def _unplaced(text: str, changed: set) -> str:
    """A description (Resolver.describe) without the numbers of the
    instructions that it names in the functions changed."""
    return re.sub(r"\bcode\(((?:(?!\bcode\().)*?)@\d+(?:\+\d+)?\)",
                  lambda m: f"code({m.group(1)}@)" if m.group(1) in changed else m.group(0), text)


def _hard(t: list) -> list:
    """The relocation targets of a function without what is near them."""
    return [x.split("~", 1)[0] for x in t]


def _near(t: list) -> list:
    """What is near the relocation targets of a function."""
    return [x.partition("~")[2] for x in t]


_ALIGN = re.compile(r"(?:^|/)align(\d+)(?:\((\d+)\))?(?=[/:]|$)")


def _alignment(ta: list, tb: list) -> str:
    """How the targets compare: other (more than the alignment of their
    sections differs), less (one in B has less than it had in A), review
    (another constant changed the alignment of a section for all), same."""
    if len(ta) != len(tb) or any(_ALIGN.sub("", x) != _ALIGN.sub("", y) for x, y in zip(ta, tb)):
        return "other"
    pairs = [(m.groups(), n.group(1)) for x, y in zip(ta, tb) for m, n in zip(_ALIGN.finditer(x), _ALIGN.finditer(y))]
    if any(int(b) < int(need or a) for (a, need), b in pairs):
        return "less"
    return "same" if all(a == b for (a, _), b in pairs) else "review"


def _pairs(ia, ib, unplaced) -> list:
    """[(name, A's key or None, B's key or None)] of the data objects. Of
    local constants with the same name (GCC's CSWTCH.7, a static array of two
    functions) those with the same bytes are a pair: their numbers count all
    of the file. A function that loads another one of them has other data."""
    groups = {}
    for side, info in enumerate((ia, ib)):
        for k in info.objects:
            base = re.sub(r"#\d+$", "", k) if k in info.local_constants else k
            groups.setdefault((k in info.local_constants, base), ([], []))[side].append(k)
    out = []
    for (_, name), (ka, kb) in sorted(groups.items(), key=lambda g: g[0][1]):
        ka, kb = list(ka), list(kb)
        text = {(side, k): _ALIGN.sub("", unplaced(i.objects[k]))
                for side, i, ks in ((0, ia, ka), (1, ib, kb)) for k in ks}
        for k in list(ka):
            twin = next((x for x in kb if text[1, x] == text[0, k]), None)
            if twin is not None:
                out.append((k, k, twin))
                ka.remove(k)
                kb.remove(twin)
        n = min(len(ka), len(kb))
        out += [(a, a, b) for a, b in zip(ka, kb)] + [(k, k, None) for k in ka[n:]] + [(k, None, k) for k in kb[n:]]
    return out


def _targets(t: list) -> dict:
    """{without the alignment of its section: with it} of what the relocations
    of a function whose code differs point to, without their offsets and types
    (other instructions take other relocation types), without what is near
    the targets, and without the jump tables into that code, which are part
    of it."""
    t = [x for x in _hard(t) if not re.search(r"^\d+:\d+:\..*=\[code\(.*@\)\]", x)]
    t = [x if x.startswith("pool:") else x.split(":", 2)[2] for x in t]
    return {_ALIGN.sub("", x): x for x in sorted(t)}


def _calls(code: list, addrs: list, t: list) -> tuple:
    """(the functions of the object that a function calls or points to, in the
    order of its code; the set of those that it reaches without a relocation,
    which the assembler resolves in the same section). The functions go by
    their keys. Targets inside a function do not count: branches of RISC-V, and
    jumps from a .cold part back into its function. Nor do GCC's .cold parts,
    which come and go with the code."""
    found = []
    for line, a in zip(code, addrs):
        m = a is not None and re.search(r"<(?!SELF)(.+)>", line)
        if m:
            found.append((a - addrs[0], re.sub(r"@\d+(\+\d+)?$", "", m.group(1)), True))
    for x in _hard(t):
        m = re.match(r"(\d+):\w+:code\(([^@]*)\)$", x)
        if m:
            found.append((int(m.group(1)), m.group(2), False))
    found = [x for x in sorted(found) if not x[1].startswith("0x") and ".cold" not in x[1]]
    return [k for _, k, _ in found], {k for _, k, direct in found if direct}


def _first_diff(ta: list, tb: list) -> str:
    for x, y in zip(ta, tb):
        if x != y:
            x, y = (re.sub(r"(align\d+)\(\d+\)", r"\1", z) for z in (x, y))
            if x == y:
                continue  # but for their places in the section
            k = next((i for i, (p, q) in enumerate(zip(x, y)) if p != q), min(len(x), len(y)))
            k = max(0, k - 40)
            return f"{'...' if k else ''}{x[k:k + 160]} | {'...' if k else ''}{y[k:k + 160]}"
    return f"{len(ta)} -> {len(tb)} relocations"


def _print_diff(ca, cb, out):
    import difflib
    for l in difflib.unified_diff(ca, cb, "A", "B", lineterm="", n=2):
        print("    " + l, file=out)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("diff")
    d.add_argument("a", type=Path)
    d.add_argument("b", type=Path)
    d.add_argument("--level", type=int, choices=(1, 2), default=1)
    d.add_argument("--code-only", action="store_true", help="compare code alone where the objects are Mach-O")
    d.add_argument("--only", default="", help="objects whose name matches this regex")
    d.add_argument("--rename", action="append", default=[], metavar="OLD=NEW",
                   help="rename A's functions matching regex OLD to NEW before pairing")
    d.add_argument("-v", nargs="*", default=[], metavar="FUNCTION", help="print the differences of these functions")
    d.add_argument("--objdump-arg", action="append", default=[], help="an option for llvm-objdump")
    s = sub.add_parser("selftest")
    s.add_argument("--cc", default=os.environ.get("CC", "cc"))
    s.add_argument("--objdump-arg", action="append", default=[], help="an option for llvm-objdump")
    args = ap.parse_args()
    try:
        if args.cmd == "diff":
            rename = [tuple(r.split("=", 1)) for r in args.rename]
            if any(len(r) != 2 for r in rename):
                raise Error("--rename OLD=NEW")
            sys.exit(compare(args.a, args.b, args.level, args.only, args.v, code_only=args.code_only,
                             rename=rename, objdump_args=args.objdump_arg))
        import codegen_selftest
        sys.exit(codegen_selftest.selftest(args.cc, args.objdump_arg))
    except (Error, subprocess.CalledProcessError, OSError) as e:
        print(f"codegen.py: {e}", file=sys.stderr)
        sys.exit(2)


if __name__ == "__main__":
    # codegen_selftest.py imports this file as the module codegen. main() must be
    # the one of that module, or it does not catch that module's Error
    import codegen
    codegen.main()
