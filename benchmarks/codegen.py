#!/usr/bin/env python3
"""Compare the code of two builds of a library, function by function.

    python3 benchmarks/codegen.py diff A B [--level 1|2] [--code-only] [--only REGEX]
                                           [--rename OLD=NEW ...] [-v FUNCTION ...]
                                           [--objdump-arg ARG ...]
    python3 benchmarks/codegen.py selftest [--cc CC] [--objdump-arg ARG ...]

A and B are static libraries (.a, .lib) or directories of objects, built
from two revisions with the same compiler, flags and configuration. The
objects are paired by name (pffft.c.o and pffft.cpp.o are the same object,
pffft), their functions and data objects by the function of the source they
belong to (symbols.py): a C++ name demangled, without its scope and
parameters, and without the suffixes of compiler clones, so that a function
compiled as C pairs with the same function compiled as C++ in an unnamed
namespace. Where two functions of an object then have the same name (X::k
and Y::k, two clones), the second is k#2, in the order of their symbols, and
so are the calls of it and the pointers to it. A function that the object
does not define goes by its whole C++ name. --rename OLD=NEW renames A's functions whose name matches the
regular expression OLD before pairing, and the targets of A's calls and
relocations with them (a function that became a template instance:
--rename '^passf4_ps$=passf4<0>').

Two things are compared, each on its own:

  code   each function's instructions, disassembled by llvm-objdump (or
         $OBJDUMP), with addresses taken out: branches inside a function
         as FUNCTION+OFFSET, calls by name, and the bits that a
         relocation fills in left out (these bits alone: the immediate of a
         store to a relocated address stays). An instruction whose text is
         the same but whose bytes are not differs too. Where only the no-ops inside a
         function differ (padding that aligns a loop or a branch target,
         and so moves the branches after it), the function is identical
         but for padding: compared without them, its branches by the
         instruction they go to and its relocations by the instruction
         that holds each;
  data   what each relocation in a function resolves to (ELF): a named
         symbol by name, a local constant by its bytes and the alignment of
         its section, a table of pointers by the bytes that its own
         relocations point to, in turn, and code by the function and the
         number of the instruction there, not counting no-ops (a table of
         functions, the jump table of a switch, a branch of RISC-V); inside
         a function whose code differs, by the function alone. Two functions can have the same
         instructions and load other constants; a table can hold the same
         bytes and relocations that differ only in their addends. Named
         data objects are compared the same way. What is near a target but
         need not belong to it (the bytes after a constant of unknown size,
         a digest of its section) is compared apart: another order of the
         functions moves the constants of a section, without changing
         any.

Apart from both, in ELF: the names of all functions and data objects, a
second name of a function (an alias) too, each with its binding, its
visibility and the flags of its section (write, execute, ...), and the
functions that run before main (.init_array).

The data comparison reads ELF objects only. Other formats (COFF of
clang-cl, WebAssembly, Mach-O) fail unless --code-only is given; then each
relocation's target goes into the code comparison by its name, which
catches a changed constant where the compiler names constants by value
(clang-cl's __real@3f800000) or holds them in the instruction (WebAssembly),
but not a changed pointer in a table or a lost alignment.

A function that differs in its code gets a summary: instructions, loops
(their lengths in instructions, from the target of each backward branch
inside it to the branch, measured on the whole function) and stack
accesses (operands based on the stack or frame pointer). --level 2 accepts
a function whose loops have the same lengths and whose stack accesses are
as many on both sides; --level 1 (the default) accepts identical code
only. A constant that an instruction holds (an immediate: AArch64's fmov
#2.0) is code: at level 2 another one is accepted where the loops and
stack accesses are the same, and only the bits of the results tell it. Where the code differs, the data is compared as the set of what the
relocations point to (other code may load the same constants in another
order), and the data inside the function (Arm's literal pools, not a
Thumb tbb/tbh table) as its words. Every difference is a FAIL line and
makes the exit status 1; the summary line counts apart what a gate fails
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
that diff reports each as it must:

  same           one source twice: identical
  constant       a changed value in a table of constants: same code, other data
  table          a pointer in a constant table that points to another
                 constant (the same bytes, another addend): same code, other data
  relative-table two constants trade places behind LLVM's relative lookup
                 table: same code, other data
  alignment      the alignment attribute of a table dropped: same code,
                 other data (the section's alignment)
  own-alignment  the alignment attribute of one of two tables dropped: data
                 near the functions' (the section keeps its alignment)
  vector-align   a vector type aligned to 16 bytes against its natural 32
                 (x86-64 only; vmovups becomes vmovaps): code differs
  c-and-c++      a static C function against the same function compiled as
                 C++ in an unnamed namespace: identical (pairing)
  scopes         a call of Y::k in place of X::k, both in the object and with
                 other code: the caller differs; the same with static
                 functions (scopes-static) and with functions of another
                 object (scopes-extern)
  renamed        two C functions and their caller against the template
                 instances that replace them, with renames: identical
  not-renamed    the same without the renames: the functions on one side each
  aliased        one function with two names, defined under one on one side
                 and under the other on the other (ELF): identical
  second-name    a second name of a function that B lacks (ELF): the name
  other-aliased  a second name that belongs to another function (ELF)
  weak           a function that is weak in B (ELF)
  init           another function that runs before main (ELF): other data
  callee         another callee of a tail call: same code, other data
  store          another immediate in an instruction whose address a
                 relocation fills: code differs
  addend         another offset from a symbol: other data, or other code
  encoding       one instruction encoded in two ways, which llvm-objdump
                 prints the same (x86-64 only): code differs
  function-table two static functions trade places in a table: the table
                 differs
  jump-table     two labels of a function trade places in a table: other
                 data, or other code (Clang orders the code by the table)
  branch         another target of a branch inside a function (but in
                 WebAssembly): differs
  missing        a function that B lacks: only in A
  empty          two objects without functions: no function compared
  order          two functions in the other order: identical, or other
                 data near theirs (not other data)
  padding        a function against the same with a no-op at its start
                 (but in WebAssembly): identical but for the padding
  toc            two functions that load an address from PowerPC's TOC, in
                 the other order (64-bit PowerPC only): data near theirs
  loop           a loop that adds against one that xors, at level 2:
                 accepted, with the loop's length found on both sides
                 (but in WebAssembly)
  adrp-page      a function that loads a constant after a C++ function
                 with a > in its name, of another size on each side, so
                 that its adrp names its page by that function with or
                 without an offset (AArch64 only): only the other function
                 differs
  numbers        two functions and two arrays in the other order, and a
                 function that uses all of them, with other numbers for
                 its calls and other addresses (WebAssembly only):
                 identical
  other-callee   a call of another function, and a load from another array,
  other-array    which only their relocations tell apart (WebAssembly only):
                 code differs
  literal-pool   another double in an Arm literal pool (32-bit Arm only),
                 compared at level 2: data differs too

and that symbols.py names a few C++ and cloned symbols as it should.
"""
from __future__ import annotations

import argparse
import bisect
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
        execute, thread-local, merge, group, no bytes in the file. The
        flags that only the linker reads for its own order stay out."""
        s = self.sections[shndx]
        return "".join(c for bit, c in ((1, "W"), (4, "X"), (0x400, "T"), (0x10, "M"), (0x20, "S"), (0x200, "G"))
                       if s["flags"] & bit) + ("0" if s["type"] == 8 else "") + ("" if s["flags"] & 2 else "-")

    def functions(self) -> dict:
        """name -> symbol of the functions defined here."""
        return {s["name"]: s for s in self.symbols
                if s["type"] in (2, 10) and s["name"] and 0 < s["shndx"] < len(self.sections)}

    def objects(self) -> dict:
        """name -> symbol of the data objects defined here."""
        return {s["name"]: s for s in self.symbols
                if s["type"] in (1, 6) and s["name"] and 0 < s["shndx"] < len(self.sections) and s["size"]}

    def section_bytes(self, idx: int) -> bytes:
        s = self.sections[idx]
        if s["type"] == 8:  # SHT_NOBITS
            return b"\0" * s["size"]
        return self.data[s["off"]:s["off"] + s["size"]]


# x86's PC-relative relocations, (machine, type): the addend counts from the
# field, the instruction from its own end
_PCREL_X86 = {(62, 2), (62, 4), (62, 9), (62, 41), (62, 42), (3, 2), (3, 4), (3, 10)}
# relocations of a data word that is a distance from the word, (machine,
# type): in a table of distances from its start (a jump table), the addend
# holds how far the entry is from the start too
_PCREL_DATA = {(62, 2), (62, 24), (3, 2), (183, 260), (183, 261), (40, 3), (20, 26), (21, 26), (21, 44), (243, 57)}
# ARM ABS32, REL32; 386 32, PC32, GOT32, PLT32, GOTOFF, GOTPC, GOT32X
_REL_WORD = {(40, 2), (40, 3), *((3, t) for t in (1, 2, 3, 4, 9, 10, 43))}
_WINDOW = 64  # bytes compared at a target whose size is unknown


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
        if (self.elf.machine, typ) in _REL_WORD and off + 4 <= len(b):
            a = struct.unpack_from(self.elf.end + "i", b, off)[0]
            if self.elf.machine == 40 and typ == 3 and self.elf.sections[sec]["flags"] & 4:
                sym = self.elf.symbols[symidx] if 0 < symidx < len(self.elf.symbols) else None
                if sym is not None and 0 < sym["shndx"] < len(self.elf.sections):
                    a = self._thumb_pic(b, off, a, sym["value"], self.elf.sections[sym["shndx"]]["size"])
            return a
        return 0

    def _thumb_pic(self, b: bytes, place: int, a: int, base: int, size: int) -> int:
        """The offset of the target of Arm's PC-relative REL32 in a Thumb
        literal pool (code compiled as PIC or PIE: .word sym-(.LPIC0+4)),
        whose addend holds the distance from the literal to the add rN, pc
        that uses it: found from the ldr that loads the literal and the next
        add of the same register to pc, if that puts the target inside its
        section (base: the symbol's address, size: its section's). Else the
        addend as it is (the target is then not located; describe compares
        the whole section)."""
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
        return a

    def describe(self, symidx: int, add: int, depth: int, seen: dict, soft=None, loose: bool = False) -> str:
        """What a relocation points to: add bytes after a symbol. soft: a
        list, for a relocation in a function, that gets what is near the
        target but may not be part of it (the bytes after a target of
        unknown size), compared apart. loose: a target in the code as
        such, in a digest that must not change with the names of functions."""
        e = self.elf
        sym = e.symbols[symidx] if symidx < len(e.symbols) else None
        if sym is None or symidx == 0:
            return f"abs+{add}"
        shndx = sym["shndx"]
        named = sym["type"] in (1, 2) and sym["name"]  # object, function
        name = _name(sym["name"]) if sym["shndx"] == 0 or sym["name"] in _KEY else sym["name"]
        if sym["shndx"] == 0:  # undefined: an external symbol
            return ("weak " if sym["bind"] == 2 else "") + f"{name}+{add}"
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
            return f"{self._object(sym)}+{add}{self._place(shndx)}:{data}" + self._reltable(sym, depth, seen)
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
            return f"{self._object(obj)}+{start - obj['value']}{self._place(shndx)}:{data}" + self._reltable(obj, depth, seen)
        # a section symbol by its section's kind (.rodata.cst16 and
        # .rodata.cst16._ZN... are both .rodata.cst16)
        label = re.sub(r"^(\.[a-z]+(?:\.[a-z]+\d*)?).*", r"\1", sec["name"]) \
            if sym["type"] == 3 or not sym["name"] or sym["name"].startswith(".L") else name
        table = 0 if loose else self._jump_table(shndx, start)
        size, near = (table, table) if table else self._size(shndx, start)
        if soft is not None and near > size:
            soft.append(self.data(shndx, start, near, depth, seen))
        return f"{label}{self._place(shndx)}:{self.data(shndx, start, size, depth, seen, loose)}"

    def _object(self, sym: dict) -> str:
        """The name of a data object whose bytes are compared with it: a
        constant by its plain name, as another one of the same name and
        bytes is as good; a variable by its key."""
        name = _name(sym["name"])
        return name if self.elf.sections[sym["shndx"]]["flags"] & 1 else re.sub(r"#\d+$", "", name)

    def _place(self, shndx: int) -> str:
        """The alignment and the flags of a section, for a description."""
        flags = self.elf.flags(shndx)
        return f"/align{self.elf.sections[shndx]['align']}" + (f"/{flags}" if flags else "")

    def _reltable(self, obj: dict, depth: int, seen: dict) -> str:
        """What the entries of LLVM's relative lookup table point to: 32-bit
        offsets from the table's start, resolved by the assembler where the
        targets are in the same section (no relocation tells them). The table
        is reltable.FUNCTION, or since LLVM 21 the name of the table of
        pointers that it replaces with .rel after it."""
        if not (obj["name"].startswith("reltable.") or obj["name"].endswith(".rel")) or depth > 8:
            return ""
        b = self.elf.section_bytes(obj["shndx"])
        relocated = {off for off, *_ in self._relocs(obj["shndx"], obj["value"], obj["value"] + obj["size"])}
        out = []
        for o in range(obj["value"], obj["value"] + obj["size"] - 3, 4):
            if o in relocated:
                continue  # its relocation says where it points
            t = obj["value"] + struct.unpack_from(self.elf.end + "i", b, o)[0]
            if not 0 <= t < len(b):
                raise Error(f"{obj['name']}: an entry points out of its section ({t})")
            size, _ = self._size(obj["shndx"], t)
            out.append(self.data(obj["shndx"], t, size, depth + 1, seen))
        return "{" + ",".join(out) + "}"

    def _size(self, shndx: int, start: int) -> tuple:
        """(the bytes compared at an address without a data object, and the
        bytes near it compared apart): an entry of a section of constants of
        one size (.rodata.cst16), or of the TOC of 64-bit PowerPC (an
        address, which the code loads: the entry after it is another
        function's, and comes with the order of the functions); else up to
        the next symbol, at most a vector of 16 bytes, and _WINDOW bytes
        apart (code may index a block of constants from its start: Clang's
        tables of offsets on AArch64)."""
        sec = self.elf.sections[shndx]
        if sec["entsize"] and sec["entsize"] > 1:
            return sec["entsize"], sec["entsize"]
        if sec["name"] == ".toc" and self.elf.is64:
            return 8, max(0, min(sec["size"], start + _WINDOW) - start)
        end = min(sec["size"], start + 16)
        nxt = [o["value"] for o in self.by_section.get(shndx, []) if start < o["value"] < end]
        if nxt:
            end = min(nxt)
        return max(0, end - start), max(0, min(sec["size"], start + _WINDOW) - start)

    def _relocs(self, shndx: int, start: int, end: int) -> list:
        """The relocations of a section from start up to end."""
        at = self._offsets.get(shndx, [])
        return self.elf.relocs.get(shndx, [])[bisect.bisect_left(at, start):bisect.bisect_left(at, end)]

    def _jump_table(self, shndx: int, start: int) -> int:
        """The bytes of the table of targets inside one function that starts
        here: all of a switch's, not only the first ones. 0: none."""
        func, at, step = None, start, 0
        for off, typ, symidx, add in self._relocs(shndx, start, self.elf.sections[shndx]["size"]):
            if off < at:
                continue  # another relocation of the same entry (RISC-V: ADD32, SUB32)
            if off > at and (step or off not in (at + 4, at + 8)):
                break
            sym = self.elf.symbols[symidx]
            if not (0 < sym["shndx"] < len(self.elf.sections) and self.elf.sections[sym["shndx"]]["flags"] & 4):
                break
            a = self.addend(shndx, off, typ, add, symidx) - self._distance(typ, off - start)
            to = self.where.name(sym["shndx"], sym["value"] + a)
            if "@" not in to or func not in (None, to.split("@")[0]):
                break
            func = to.split("@")[0]
            step = 8 if (self.elf.machine, typ) in ((62, 1), (183, 257), (21, 38), (243, 2)) else 4
            at = off + step
        return at - start if func else 0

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
        for off, typ, _, add in relocs:
            if add is None and (self.elf.machine, typ) in _REL_WORD:  # the word is the addend, part of the target
                b[off - start:off - start + 4] = bytes(len(b[off - start:off - start + 4]))
        if key in seen:  # inside its own description: how many steps up
            return f"^{len(seen) - list(seen).index(key)}"
        if depth > 8:  # a chain too long to follow: the targets by name
            names = [f"@{r[0] - start}={self.elf.symbols[r[2]]['name']}+{self.addend(shndx, *r[:2], r[3], r[2])}" for r in relocs]
            return b.hex() + ("{" + ",".join(names) + "}" if names else "")
        seen[key] = True
        parts = []
        for off, typ, symidx, add in relocs:
            a = self.addend(shndx, off, typ, add, symidx) - self._distance(typ, 0 if loose else off - start)
            target = self.describe(symidx, a, depth + 1, seen, loose=loose)
            parts.append(f"@{off - start}=[{target}]")
        del seen[key]
        return b.hex() + ("{" + ",".join(parts) + "}" if parts else "")

    def function_targets(self, shndx: int, value: int, size: int, insns: Function) -> list:
        """What each relocation in a function points to, as
        OFFSET:TYPE:TARGET~NEAR. TARGET is the constant, table or object
        itself; NEAR what may be reached from it but need not be (the bytes
        after a target of unknown size, a digest of the section of local
        data: code can reach constants by offsets that are not relocations,
        Clang's tables of offsets, or through an addend that holds an
        instruction's bias, Arm's PC-relative REL32). Another TARGET is
        other data; another NEAR alone may be another order of functions
        or a constant changed elsewhere, for review (codegen_gate.py)."""
        out = []
        ends = [i.addr + len(i.enc) for i in insns]
        for off, typ, symidx, add in self._relocs(shndx, value, value + size):
            a = self.addend(shndx, off, typ, add, symidx)
            if (self.elf.machine, typ) in _PCREL_X86:
                # from the end of the instruction, which an immediate can be
                # after the field (shufps $i, .LC0(%rip))
                a += ends[bisect.bisect_right(ends, off)] - off
            near = []
            desc = self.describe(symidx, a, 0, {}, near)
            sym = self.elf.symbols[symidx] if 0 < symidx < len(self.elf.symbols) else None
            if sym and 0 < sym["shndx"] < len(self.elf.sections) and sym["type"] != 2 \
                    and not self.elf.sections[sym["shndx"]]["flags"] & 4 \
                    and not (sym["bind"] != 0 and sym["type"] == 1):
                near.append(self.digest(sym["shndx"]))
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
        """A digest of a section's bytes and of what its relocations point to."""
        if shndx not in self._digests:
            import hashlib
            sec = self.elf.sections[shndx]
            self._digests[shndx] = "?"  # a cycle
            text = self.data(shndx, 0, sec["size"], 1, loose=True)
            self._digests[shndx] = hashlib.sha1(text.encode()).hexdigest()[:12]
        return self._digests[shndx]

    def objects(self) -> dict:
        """The named data objects: source name -> the alignment of their
        section, their bytes and what they point to."""
        out, objs = {}, self.elf.objects()
        self.multiple = {}  # key -> what its address is a multiple of
        k = object_keys(self.elf)
        self.local_objects = {key for key, sym in k.items() if objs[sym]["bind"] == 0}
        for key, sym in k.items():
            s = objs[sym]
            out[key] = self._place(s["shndx"])[1:] + ":" + self.data(s["shndx"], s["value"], s["size"])
            # the alignment that it has, the section's but for its place there,
            # up to what an object of its size can need (a vector's 64)
            self.multiple[key] = min(self.elf.sections[s["shndx"]]["align"], s["value"] & -s["value"] or 64,
                                     64, 1 << s["size"].bit_length() - 1)
        for i, sec in enumerate(self.elf.sections):  # functions that run before main: no symbol leads to them
            if sec["type"] in (14, 15, 16) or sec["name"].startswith((".ctors", ".dtors")):
                out[f"[{sec['name']}]"] = self._place(i)[1:] + ":" + self.data(i, 0, sec["size"])
        return out

    def local_functions(self) -> set:
        return {s["name"] for s in self.elf.symbols if s["type"] == 2 and s["bind"] == 0}

    def labels(self, name: str) -> dict:
        """The symbols of the section of function name: name -> address."""
        sec = next((s["shndx"] for s in self.elf.symbols if s["name"] == name and s["type"] == 2), None)
        return {s["name"]: s["value"] for s in self.elf.symbols if s["shndx"] == sec and s["name"]}

    def functions(self) -> dict:
        """symbol -> what the relocations of the function point to."""
        return {name: self.function_targets(s["shndx"], s["value"], s["size"], self.funcs[name])
                for name, s in self.elf.functions().items() if name in self.funcs}


def object_keys(elf: Elf) -> dict:
    """{key: symbol} of the named data objects."""
    return keys(elf.objects(), ((_LOCAL_STATIC.pattern, ""),))


def _order(sym: str) -> list:
    # x.9 before x.10
    return [(int(p), "") if p.isdigit() else (-1, p) for p in re.split(r"(\d+)", sym)]


def keys(syms, rename=()) -> dict:
    """{key: symbol} of the symbols syms: the key is the source name
    (symbols.py), renamed by rename ([(regex, replacement)]); a name that
    two symbols share (two clones of one function) gets #2, #3, ... in the
    order of the symbols' names (of a function with more than one name,
    that of the name it goes by: aliases())."""
    symbols.prime(syms)
    out = {}
    for sym in sorted(syms, key=lambda s: (_order(_ALIAS.get(s, s)), _order(s))):
        name = _renamed(_source(sym), rename)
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
    [(offset in the section, type, target as llvm-objdump prints it)]."""
    __slots__ = ("addr", "enc", "text", "relocs")

    def __init__(self, addr, enc, text):
        self.addr, self.enc, self.text, self.relocs = addr, enc, text, []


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
            elif i.relocs:
                lines.append(_with_reloc(_plain(i.text), i, big))
            else:
                lines.append(_normalise(i, insns, where))
            at.append(i.addr)
            enc.append(None if i.relocs or "<" in i.text or "[pc" in i.text else i.enc)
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


def _renamed(name: str, rename) -> str:
    """name renamed by the first of rename ([(regex, replacement)]) that
    matches it: one rename per name, none applied to another's result."""
    for old, new in rename:
        if re.search(old, name):
            return re.sub(old, new, name)
    return name


def _name(sym: str) -> str:
    """The name of a symbol for a call or a pointer to it: its key if it is
    defined in the object, else extern and all that the symbol tells: a C++
    name with its scope and parameters, as nothing else tells X::k and Y::k
    apart."""
    sym = _ALIAS.get(sym, sym)
    if sym in _KEY or not sym:
        return _KEY.get(sym, "")
    full = symbols.demangle([sym]).get(sym, sym)
    return "extern " + (full if full != sym else _source(sym))


def _source(sym: str) -> str:
    """The function of the source that a symbol belongs to, renamed."""
    sym = _ALIAS.get(sym, sym)
    return _renamed(symbols.source_name(sym.removeprefix("_") if _MACHO_NAMES else sym), _RENAME)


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
            first = min(names, key=lambda n: (_renamed(symbols.source_name(n), rename), n))
            out.update((n, first) for n in names)
    return out


def _plain(text: str) -> str:
    """The text of an instruction without the comments of llvm-objdump."""
    return re.sub(r"\s+", " ", re.split(r"//|\s#\s", text)[0].strip())


def symbol_facts(elf: Elf, rename=()) -> dict:
    """{name: (binding, visibility, section flags and size, key of the function)} of
    every symbol of a function or data object that the object defines, a
    second name of a function included. _KEY must hold the object's keys."""
    out, bind = {}, {0: "local", 1: "global", 2: "weak", 10: "unique"}
    syms = [s for s in elf.symbols if s["name"] and s["shndx"] and (s["type"] in (1, 2, 6, 10) or s["bind"])]
    symbols.prime(s["name"] for s in syms)
    for s in sorted(syms, key=lambda s: _order(s["name"])):
        name = _LOCAL_STATIC.sub("", _renamed(symbols.source_name(s["name"]), rename))
        k, key = 1, name
        while key in out:
            k += 1
            key = f"{name}#{k}"
        facts = bind.get(s["bind"], str(s["bind"])) + ("", " internal", " hidden", " protected")[s["visibility"]]
        if s["shndx"] < len(elf.sections):
            facts += f" {elf.flags(s['shndx'])}" + (f" {s['size']} bytes" if s["type"] in (1, 6) else "")
        else:  # a number (SHN_ABS), or zeros that the linker makes room for (SHN_COMMON)
            facts += f" section {s['shndx']:#x} value {s['value']} size {s['size']}"
        out[key] = (facts, _name(s["name"]) if s["type"] in (2, 10) else "")
    return out


def _normalise(i: Insn, func: Function, where: CodeMap) -> str:
    """The text of an instruction without relocations: an address that
    llvm-objdump names, the target of a branch or of an address relative to
    the instruction, as <SELF+OFFSET> inside the function, else by the
    function and instruction there (CodeMap)."""
    text = _plain(i.text)

    def sub(m):
        addr = int(m.group(1), 16)
        end = func[-1].addr + len(func[-1].enc)
        if func.start <= addr < end:
            return "<SELF" + (f"+0x{addr - func.start:x}>" if addr > func.start else ">")
        return f"<{where.name(func.section, addr) or hex(addr)}>"
    text = _TARGET.sub(sub, text)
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
    its offset, and without Arm's pc-relative immediates where the target
    is named: what is left when only the padding differs."""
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
            line = re.sub(r" ?@ imm = #-?(0x)?[0-9a-f]+", "", line)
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
    (r"R_ARM_(ABS32|REL32)", 4, 2**32 - 1),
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
    (r"R_RISCV_RVC_BRANCH", 2, 0x1C7C),
    (r"R_RISCV_RVC_JUMP", 2, 0x1FFC))]


def _with_reloc(text: str, insn: Insn, big: bool = False) -> str:
    """An instruction with relocations: its text without the operands that
    may hold an address, and its bytes without the bits that the
    relocations fill (_FIELDS), which hold the rest of the operands (x86's
    movl $1, x(%rip) and movl $2, x(%rip) have the same relocation)."""
    # WebAssembly: the operand is the number of a function or a global, or an
    # address, all counted per object; the relocation names the target. The
    # number of a type stays: the relocation has no name for it.
    kinds = [kind for _, kind, _ in insn.relocs]
    if kinds[0].startswith("R_WASM_"):
        return text if kinds[0] == "R_WASM_TYPE_INDEX_LEB" else re.sub(r"^(\S+ )-?\w+", r"\1X", text)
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
        ar = os.environ.get("AR") or shutil.which("llvm-ar") or shutil.which("ar")
        if ar is None:
            raise Error("no ar (set AR)")
        lib = str(path.resolve())
        names = subprocess.run([ar, "t", lib], capture_output=True, text=True, check=True).stdout.splitlines()
        names = [n.strip() for n in names if n.strip() and not n.startswith("__.SYMDEF")]
        # each member by its name, to a file of its base name: Microsoft's
        # librarian keeps the path of each object
        # (CMakeFiles\PFFFT.dir\src\pffft.c.obj)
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


class ObjInfo:
    """An object's functions (code, and for ELF data) and named data objects,
    keyed by source name (keys())."""

    def __init__(self, path: Path, tool: str, code_only: bool, rename, objdump_args=()):
        global _MACHO_NAMES, _RENAME, _ALIAS, _KEY
        self.path = path
        data = path.read_bytes()
        self.format = object_format(data)
        if self.format != "ELF" and not code_only:
            raise Error(f"{path}: {self.format}, not ELF: constants and relocation targets are compared in ELF "
                        "objects only (--code-only compares the code alone)")
        try:
            _MACHO_NAMES = self.format == "Mach-O"
            _RENAME = tuple(rename)
            elf = Elf(data) if self.format == "ELF" else None
            _ALIAS = aliases(elf) if elf else {}
            addrs, encs = {}, {}
            self.raw = read_code(path, tool, elf, objdump_args)
            _KEY = {_ALIAS.get(sym, sym): key for key, sym in keys(self.raw).items()}
            if elf:
                _KEY.update({sym: key for key, sym in object_keys(elf).items()})
            code = normalised(self.raw, code_only or self.format != "ELF", elf, addrs, encs)
            self.sym = keys(code)  # key -> symbol, renamed (_RENAME)
            self.code = {k: code[sym] for k, sym in self.sym.items()}
            self.addrs = {k: addrs[sym] for k, sym in self.sym.items()}
            self.encs = {k: encs[sym] for k, sym in self.sym.items()}
            self.targets, self.objects, self.resolver, self.names = None, None, None, None
            self.local, self.local_objects = None, set()  # keys of local symbols (ELF)
            if self.format == "ELF":
                r = self.resolver = Resolver(elf, self.raw)
                t = r.functions()
                self.targets = {k: t.get(sym, []) for k, sym in self.sym.items()}
                self.objects = r.objects()
                self.names = symbol_facts(elf, _RENAME)
                self.local_objects, self.multiple = r.local_objects, r.multiple
                loc = r.local_functions()
                self.local = {k for k, sym in self.sym.items() if sym in loc}
        finally:
            _MACHO_NAMES = False
            _RENAME = ()
            _ALIAS = {}
            _KEY = {}

    def loops(self, key: str) -> list:
        sym = self.sym[key]
        return loop_lengths(self.raw.get(sym, []), self.resolver.labels(sym) if self.resolver else {})


def compare(a: Path, b: Path, level: int = 1, only: str = "", verbose=(), out=sys.stdout,
            code_only: bool = False, rename=(), objdump_args=()) -> int:
    """Print a FAIL line for each difference and a summary; 1 if any.
    The summary counts what fails a gate (codegen_gate.py: other data,
    functions and data objects that one side lacks) apart from other code,
    which is for review."""
    tool = objdump_tool()
    with tempfile.TemporaryDirectory() as td:
        oa, ob = objects(a, Path(td) / "a"), objects(b, Path(td) / "b")
        failures = []
        counts = dict(identical=0, level2=0, code=0, near=0, data=0, missing=0, local=0, objects=0, names=0, padding=0)
        formats = set()

        def one_side(what, key, info, other, level):
            failures.append(f"{s}: {what} {key}: only in {'B' if info is ib else 'A'}")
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
                failures.append(f"object {s}: only in {'B' if s in ob else 'A'}")
                counts["missing"] += 1
                continue
            ia = ObjInfo(oa[s], tool, code_only, rename, objdump_args)
            ib = ObjInfo(ob[s], tool, code_only, (), objdump_args)
            formats |= {ia.format, ib.format}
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
                if same and ta == tb:
                    counts["identical"] += 1
                    continue
                if same:
                    if _hard(ta) == _hard(tb):
                        counts["near"] += 1
                        failures.append(f"{s}: {f}: same code and data, other data near it: " + _first_diff(ta, tb))
                    else:
                        counts["data"] += 1
                        failures.append(f"{s}: {f}: same code, other data: " + _first_diff(_hard(ta), _hard(tb)))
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
                if da != db:
                    desc += "; data differs too: " + _first_diff(sorted(da - db) or ["-"], sorted(db - da) or ["-"])
                    counts["data"] += 1
                    failures.append(desc)
                    continue
                if _targets(ta, True) != _targets(tb, True):
                    desc += "; other data near it"
                if level >= 2 and la == lb and sa["stack"] == sb["stack"]:
                    counts["level2"] += 1
                    print("accepted at level 2: " + desc, file=out)
                else:
                    counts["code"] += 1
                    failures.append(desc)
                if f in verbose:
                    _print_diff(ca, cb, out)
            if ia.objects is not None and ib.objects is not None:
                for name in sorted(set(ia.objects) | set(ib.objects)):
                    if name not in ia.objects or name not in ib.objects:
                        one_side("data object", name, ia if name in ia.objects else ib, None, level)
                    elif unplaced(ia.objects[name]) != unplaced(ib.objects[name]):
                        failures.append(f"{s}: data object {name}: differs: "
                                        + _first_diff([unplaced(ia.objects[name])], [unplaced(ib.objects[name])]))
                        counts["objects"] += 1
                    elif ib.multiple.get(name, 0) < ia.multiple.get(name, 0):
                        failures.append(f"{s}: data object {name}: the same, but its address is a multiple of "
                                        f"{ib.multiple[name]}, not of {ia.multiple[name]}")
                        counts["near"] += 1
                # the names: a second one of a function has no body of its own
                for name in sorted(set(ia.names) | set(ib.names)):
                    (fa, ka), (fb, kb) = ia.names.get(name, ("", "")), ib.names.get(name, ("", ""))
                    if fa and fb and (fa, ka) == (fb, kb):
                        continue
                    if any(name in i.code or name in i.objects for i in (ia, ib)) and (
                            not fa or not fb or fa == fb):
                        continue  # a function or data object on one side, or a name with a body on one side: said above
                    failures.append(f"{s}: name {name}: " + " | ".join(
                        (f + (f", of {k}" if k not in ("", name) else "")) if f else "none"
                        for f, k in ((fa, ka), (fb, kb))))
                    counts["local" if fa.split(" ")[0] in ("", "local") and fb.split(" ")[0] in ("", "local")
                           else "names"] += 1
        compared = sum(counts[k] for k in ("identical", "level2", "code", "near", "data"))
        if compared == 0:
            failures.append("no function compared" + (f" (objects matching '{only}')" if only else ""))
        for f in failures:
            print("FAIL " + f, file=out)
        print(f"functions: {counts['identical']} identical, {counts['level2']} accepted at level 2, "
              f"{counts['code']} with other code, {counts['near']} with other data near theirs, "
              f"{counts['data']} with other data, {counts['missing']} on one side, "
              f"{counts['local']} local on one side; {counts['objects']} data objects differ; "
              f"{counts['names']} names differ"
              + (f"; {counts['padding']} of them the same but for padding" if counts["padding"] else "")
              + (f"; {', '.join(sorted(formats - {'ELF'}))}: code only, constants and relocation targets "
                 "not compared" if formats - {"ELF"} else ""), file=out)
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


def _targets(t: list, near: bool = False) -> set:
    """What the relocations of a function whose code differs point to,
    without their offsets and types (other instructions take other
    relocation types), without what is near the targets unless near, and
    without the jump tables into that code, which are part of it."""
    t = [x for x in t if not re.search(r"^\d+:\d+:\..*=\[code\(.*@\)\]", x)]
    return {x if x.startswith("pool:") else x.split(":", 2)[2] if near else x.split(":", 2)[2].split("~", 1)[0]
            for x in t}


def _first_diff(ta: list, tb: list) -> str:
    for x, y in zip(ta, tb):
        if x != y:
            k = next((i for i, (p, q) in enumerate(zip(x, y)) if p != q), min(len(x), len(y)))
            k = max(0, k - 40)
            return f"{'...' if k else ''}{x[k:k + 160]} | {'...' if k else ''}{y[k:k + 160]}"
    return f"{len(ta)} -> {len(tb)} relocations"


def _print_diff(ca, cb, out):
    import difflib
    for l in difflib.unified_diff(ca, cb, "A", "B", lineterm="", n=2):
        print("    " + l, file=out)


# ---- self-test ----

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
    "alignment": ("static const float t[8] __attribute__((aligned(64))) = {1, 2, 3, 4, 5, 6, 7, 8};\n"
                  "float h(int i) { return t[i & 7]; }\n",
                  "static const float t[8] = {1, 2, 3, 4, 5, 6, 7, 8};\n"
                  "float h(int i) { return t[i & 7]; }\n", "h: same code, other data"),
    # the same for one table of two: the other one keeps the section's
    # alignment, and only the table's address tells
    "own-alignment": (OWN_ALIGNMENT % "__attribute__((aligned(64)))", OWN_ALIGNMENT % "",
                      "data object v: the same, but its address is a multiple of"),
    # another callee of a tail call, in the first function of the section
    # (on 32-bit Arm, a Thumb function's odd address must not hide it)
    "callee": ("extern int h1(int); extern int h2(int);\nint w(int x) { return h1(x); }\n",
               "extern int h1(int); extern int h2(int);\nint w(int x) { return h2(x); }\n",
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
# one instruction of x86 encoded in two ways, which llvm-objdump prints the same
ENCODING = ("void f(void) { __asm__ volatile(\".byte 0x89, 0xc3\" ::: \"ebx\"); }\n",
            "void f(void) { __asm__ volatile(\".byte 0x8b, 0xd8\" ::: \"ebx\"); }\n", "the same text, other bytes")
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
                "extern int p(int), q(int);\nint f(int x) { return q(x) + 1; }\n", "f: code differs")
OTHER_ARRAY = ("extern int u[4], v[4];\nint f(int i) { return u[i]; }\n",
               "extern int u[4], v[4];\nint f(int i) { return v[i]; }\n", "f: code differs")
# a double in a literal pool of 32-bit Arm, which the code holds as .word
# lines: at level 2, the code that differs (another operation) must not hide
# the changed constant
LITERAL_POOL = ("double f(double x) { return x * 1.2345678; }\n",
                "double f(double x) { return x / 1.2345679; }\n", "f: code differs")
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
# another function that runs before main
_INIT = "void e(int);\n%svoid p(void) { e(1); }\n%svoid q(void) { e(2); }\n"
INIT = (_INIT % ("__attribute__((constructor)) ", ""), _INIT % ("", "__attribute__((constructor)) "),
        "data object [.init_array]: differs")
NAMES = {
    # clang-cl's names of instances (with llvm-undname, or without)
    "??$passf4@$0A@@?$Cplx4@H@?A0xCD73FA8F@@SAXHPEBMPEAM@Z": "passf4<0>",
    "??$passf4@$07@?$Cplx4@H@?A0xCD73FA8F@@SAXHPEBMPEAM@Z": "passf4<8>",
    "??$passf4@$0BF@@?$Cplx4@H@?A0xCD73FA8F@@SAXHPEBMPEAM@Z": "passf4<21>",
    "??$passf4@$0?0@?$Cplx4@H@?A0xCD73FA8F@@SAXHPEBMPEAM@Z": "passf4<-1>",
    "passf4_ps.constprop.0": "passf4_ps",
    "split_top_ps.part.0.isra.0": "split_top_ps",
    "radf4_ps.cold": "radf4_ps.cold",
    "_ZN12_GLOBAL__N_19passf4_psEiiPKfPfS2_f": "passf4_ps",
    "_ZN5pffft6detail6passf4INS_3SseEEEviiPKfPf": "passf4<pffft::Sse>",
    "_ZN1A1fEv.llvm.12345": "f",
    "_ZN12_GLOBAL__N_15Cplx3INS_6LayoutINS_11SimdBackendELi4EEEE6passf3ILi0EEEviiPK19__simd128_float32_tPS6_PKfSB_f":
        "passf3<0>",
    # a static variable of an instance's function, by its own name
    "_ZZN12_GLOBAL__N_15Cplx3INS_6LayoutINS_11SimdBackendELi4EEEE4bodyEiiPK19__simd128_float32_tPS5_PKfSA_fiE4taur":
        "taur",
}


def selftest(cc: str, objdump_args=()) -> int:
    import io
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
    cases["init"] = INIT + ("c", "c", [])
    cases["loop"] = LOOP + ("c", "c", ["-fno-tree-vectorize"])
    cases["order"] = ORDER + ("c", "c", [])
    cases["padding"] = PADDING + ("c", "c", ["-fno-tree-vectorize"])
    for macro, (branch, insn) in BRANCHES.items():
        if f"#define {macro} " in probe.stdout:
            cases["branch"] = tuple(t % (branch, insn, insn) for t in BRANCH) + ("fix: f: ", "c", "c", [])
    if "__powerpc64__" in probe.stdout:
        cases["toc"] = TOC + ("c", "c", [])
    if "__aarch64__" in probe.stdout:
        cases["adrp-page"] = ADRP_PAGE + ("cpp", "cpp", [])
    if "__arm__" in probe.stdout and "__aarch64__" not in probe.stdout:
        cases["literal-pool"] = LITERAL_POOL + ("c", "c", ["-mfpu=vfpv3-d16"] if "__ARM_FP" not in probe.stdout else [])
    with tempfile.TemporaryDirectory() as td:
        t = Path(td)
        # the format of the target's objects: not ELF, the code alone is
        # compared, and the fixtures of data do not apply but for a constant
        # that the instructions hold
        (t / "probe.c").write_text("int probe(void) { return 1; }\n")
        subprocess.run([*cc.split(), "-x", "c", "-c", *pic, "probe.c", "-o", "probe.o"], cwd=t, check=True)
        fmt = object_format((t / "probe.o").read_bytes())
        code_only = fmt != "ELF"
        if fmt == "WebAssembly":
            del cases["padding"]  # no inline assembly
            cases["numbers"] = NUMBERS + ("c", "c", [])
            cases["other-callee"] = OTHER_CALLEE + ("c", "c", [])
            cases["other-array"] = OTHER_ARRAY + ("c", "c", [])
        if code_only:
            print(f"{fmt}: code only; the fixtures constant, table and alignment do not apply")
            for k in ("constant", "table", "alignment", "callee", "aliased", "function-table", "jump-table",
                      "relative-table", "second-name", "other-aliased", "weak", "init", "own-alignment"):
                del cases[k]
            cases["immediate"] = ("float f(float x) { return x * 0.5f + 0.25f; }\n",
                                  "float f(float x) { return x * 0.5f + 0.75f; }\n", "f: code differs",
                                  "c", "c", [])
        for name, (src_a, src_b, want, ext_a, ext_b, extra) in cases.items():
            dirs = []
            for side, src, ext in (("a", src_a, ext_a), ("b", src_b, ext_b)):
                d = t / name / side
                d.mkdir(parents=True)
                (d / f"fix.{ext}").write_text(src)
                lang = ["-x", "c++"] if ext == "cpp" else ["-x", "c"]
                subprocess.run([*cc.split(), *lang, "-O2", "-c", *pic, *extra, f"fix.{ext}", "-o", f"fix.{ext}.o"],
                               cwd=d, check=True)
                dirs.append(d)
            buf = io.StringIO()
            rc = compare(dirs[0], dirs[1], out=buf, code_only=code_only,
                         level=2 if name in ("literal-pool", "loop") else 1,
                         rename=RENAMED if name == "renamed" else (), objdump_args=objdump_args)
            text = buf.getvalue()
            fails = [l for l in text.splitlines() if l.startswith("FAIL ")]
            # the fixture's own verdict, and no other failure but that of the
            # fixture's named data object
            mine = [l for l in fails if want and want in l
                    and (name != "literal-pool" or "data differs too" in l)]
            other = [l for l in fails if l not in mine and "data object" not in l]
            ok = (rc == 0 and not fails) if want is None else (rc == 1 and bool(mine) and not other)
            if name == "not-renamed":
                # without the renames, the two functions are on one side each
                # (and the caller's calls differ): the pairing is the renames'
                ok = rc == 1 and bool(mine)
            if name in ("order", "toc"):
                # identical, or other data near the functions' own: no failure for a gate
                n = SUMMARY.search(text)
                ok = bool(n) and all(int(n.group(k)) == 0 for k in (3, 5, 6, 7, 8, 9))
            if name == "padding":
                # the no-op must have moved the branches: the code differs
                # but for it
                ok = ok and "the same but for padding" in text
            if name == "loop" and fmt != "WebAssembly":
                m = re.search(r"accepted at level 2: .*loops \[(\d+)[^]]*\] -> \[(\d+)", text)
                ok = ok and bool(m)
                text += "" if m else "(the loop must be accepted at level 2, its length found)\n"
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
    print(f"{'ok' if names_ok else 'FAILED'}: names of {len(NAMES)} C++ and cloned symbols"
          + ("" if symbols._demangler() else " (no demangler: llvm-cxxfilt or GNU c++filt)"))
    failed |= not names_ok
    return 1 if failed else 0


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("diff")
    d.add_argument("a", type=Path)
    d.add_argument("b", type=Path)
    d.add_argument("--level", type=int, choices=(1, 2), default=1)
    d.add_argument("--code-only", action="store_true", help="compare code alone where the objects are not ELF")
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
        sys.exit(selftest(args.cc, args.objdump_arg))
    except (Error, subprocess.CalledProcessError, OSError) as e:
        print(f"codegen.py: {e}", file=sys.stderr)
        sys.exit(2)


if __name__ == "__main__":
    main()
