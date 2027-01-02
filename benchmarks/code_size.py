#!/usr/bin/env python3
"""Compare the compiled size of pffft with that of other FFT libraries.

    python3 benchmarks/code_size.py --platform macos-arm64 --fftw -o sizes.csv
    python3 benchmarks/code_size.py --list
    python3 benchmarks/code_size.py --report sizes.csv more-sizes.csv

It builds a small program with each library (code_size/main.c). The program does
one forward and one backward transform, and its length is known only at run time.
The linker removes every function that the program does not use. The size of the
library is the size of this program minus the size of the same program without an
FFT. Where the program can run here, it has to compute a correct result.

What counts is code and initialised data, constants included, in bytes. The
script adds up the sections of the program, which the linker does not round up to
pages. It lists unwind tables apart, and leaves out symbols, debug information and
what the dynamic linker needs.

It also gives the size of each whole static library.

--platform names what to build for; each needs its compiler (see platforms()).
The other libraries are git submodules. --fftw builds FFTW too, in a few minutes.
"""
from __future__ import annotations

import argparse
import csv
import os
import platform
import shutil
import struct
import subprocess
import sys
from pathlib import Path

import targets
from targets import CACHE, REPO, Error

OLD = "c14802c"  # pffft 1.1.0, the version of docs/benchmarks.md
KINDS = ("real", "complex", "both")
# the columns of the tables, as in docs/benchmarks.md
LIBRARIES = ("pffft", "pffft 1.1.0", "FFTW", "PocketFFT", "KISS FFT", "FFTPACK", "Green FFT", "Ooura's FFT")
COLUMNS = ("platform", "compiler", "opt", "library", "version", "simd", "what", "precision",
           "code", "data", "unwind", "other", "bss", "checked")

# ------------------------------------------------------------------------------
# The sections of a program, an object file or a static library


class Size:
    """Bytes by purpose. data: initialised data, constants included. other: what
    the dynamic linker needs, and notes. bss: zeros, which no file contains."""

    PARTS = ("code", "data", "unwind", "other", "bss")

    def __init__(self, **parts):
        for part in self.PARTS:
            setattr(self, part, parts.get(part, 0))

    def add(self, part: str, size: int) -> None:
        setattr(self, part, getattr(self, part) + size)

    def __add__(self, other: "Size") -> "Size":
        return Size(**{p: getattr(self, p) + getattr(other, p) for p in self.PARTS})


UNWIND = (".eh_frame", ".gcc_except_table", ".ARM.exidx", ".ARM.extab", ".xdata", ".pdata",
          "__eh_frame", "__unwind_info", "__compact_unwind", "__gcc_except_tab")


def name_at(table: bytes, offset: int) -> str:
    return table[offset:table.index(b"\0", offset)].decode()


def elf_size(b: bytes) -> Size:
    wide, end = b[4] == 2, "<" if b[5] == 1 else ">"
    if wide:
        offset, = struct.unpack_from(end + "Q", b, 0x28)
        entry, count, names = struct.unpack_from(end + "3H", b, 0x3A)
    else:
        offset, = struct.unpack_from(end + "I", b, 0x20)
        entry, count, names = struct.unpack_from(end + "3H", b, 0x2E)
    layout = end + ("IIQQQQ" if wide else "IIIIII")  # name, type, flags, address, offset, size
    if offset and not count:  # many sections: the first one has the count
        count = struct.unpack_from(layout, b, offset)[5]
    if names == 0xFFFF:
        names, = struct.unpack_from(end + "I", b, offset + (0x28 if wide else 0x18))
    sections = [struct.unpack_from(layout, b, offset + i * entry) for i in range(count)]
    table = b[sections[names][4]:sections[names][4] + sections[names][5]] if count else b""
    total = Size()
    for name, kind, flags, _, _, size in sections:
        name = name_at(table, name)
        if not flags & 2 or name == ".relro_padding":  # SHF_ALLOC: not loaded, such as symbols
            continue
        if kind == 8:  # SHT_NOBITS
            total.add("bss", size)
        elif name.startswith(UNWIND):
            total.add("unwind", size)
        elif flags & 4:  # SHF_EXECINSTR
            total.add("code", size)
        elif kind in (1, 14, 15, 16) and not name.startswith((".got", ".interp", ".note")):
            total.add("data", size)  # SHT_PROGBITS, and the arrays of constructors
        else:
            total.add("other", size)
    return total


def macho_size(b: bytes) -> Size:
    commands, = struct.unpack_from("<I", b, 16)
    at, total = 32, Size()
    for _ in range(commands):
        command, length = struct.unpack_from("<II", b, at)
        if command == 0x19:  # LC_SEGMENT_64
            count, = struct.unpack_from("<I", b, at + 64)
            for i in range(count):
                name, segment, _, size, _, _, _, _, flags = struct.unpack_from("<16s16sQQ5I", b, at + 72 + i * 80)
                name, segment = (x.rstrip(b"\0").decode() for x in (name, segment))
                if segment == "__DWARF":
                    continue
                if flags & 0xFF in (1, 12, 18):  # S_ZEROFILL and its relatives
                    total.add("bss", size)
                elif name in UNWIND:
                    total.add("unwind", size)
                elif flags & 0x80000400:  # instructions
                    total.add("code", size)
                elif name in ("__got", "__la_symbol_ptr", "__nl_symbol_ptr") or segment == "__LD":
                    total.add("other", size)
                else:
                    total.add("data", size)
        at += length
    return total


def coff_size(b: bytes, at: int, image: bool) -> Size:
    """The sections after the COFF header at the offset at. In an image (a
    program), a section ends with zeros that are not in the file's size."""
    if not image and b[:4] == b"\0\0\xff\xff":  # bigobj, or a member of an import library
        if struct.unpack_from("<H", b, 4)[0] < 2:
            return Size()
        count, symbols, symbol_count = struct.unpack_from("<3I", b, 44)
        table, symbol_size = 56, 20
    else:
        _, count, _, symbols, symbol_count, optional, _ = struct.unpack_from("<HHIIIHH", b, at)
        table, symbol_size = at + 20 + optional, 18
    strings = symbols + symbol_count * symbol_size
    total = Size()
    for i in range(count):
        name, virtual, _, raw, _, _, _, _, _, flags = struct.unpack_from("<8s6I2HI", b, table + i * 40)
        name = name.rstrip(b"\0").decode()
        if name[:1] == "/" and symbols:
            name = name_at(b, strings + int(name[1:]))
        size = virtual if image else raw
        if flags & 0xA00 or name.startswith((".debug", ".reloc", ".rsrc", ".llvm")):
            continue  # IMAGE_SCN_LNK_INFO, IMAGE_SCN_LNK_REMOVE, and what is no part of the code
        if flags & 0x80 and not flags & 0x60:
            total.add("bss", size)
        elif name.startswith(UNWIND):
            total.add("unwind", size)
        elif flags & 0x20:
            total.add("code", size)
        else:
            total.add("data", size)
    return total


def wasm_size(b: bytes) -> Size:
    total, at = Size(), 8
    while at < len(b):
        section, size, shift, at = b[at], 0, 0, at + 1
        while True:  # a LEB128 number
            size |= (b[at] & 0x7F) << shift
            shift, at = shift + 7, at + 1
            if not b[at - 1] & 0x80:
                break
        if section:  # 0: a custom section, such as names
            total.add({10: "code", 11: "data"}.get(section, "other"), size)
        at += size
    return total


def archive_members(b: bytes):
    """(name, contents) of the object files in a static library."""
    at, names = 8, b""
    while at + 60 <= len(b):
        name = b[at:at + 16].decode().rstrip()
        size = int(b[at + 48:at + 58])
        body = b[at + 60:at + 60 + size]
        at += 60 + size + size % 2
        if name == "//":
            names = body
        elif name.startswith("#1/"):  # the BSD way: the name comes first
            n = int(name[3:])
            name, body = body[:n].rstrip(b"\0").decode(), body[n:]
            if not name.startswith("__.SYMDEF"):
                yield name, body
        elif name[:1] == "/" and name[1:].isdigit():
            start = int(name[1:])
            yield names[start:].split(b"\n")[0].split(b"\0")[0].decode().rstrip("/"), body
        elif name not in ("/", "/SYM64/", "/<ECSYMBOLS>/", "__.SYMDEF"):
            yield name.rstrip("/"), body


def file_size(b: bytes) -> Size:
    """The Size of a program, an object file, or a static library."""
    if b[:8] == b"!<arch>\n":
        total = Size()
        for _, body in archive_members(b):
            total = total + file_size(body)
        return total
    if b[:4] == b"\x7fELF":
        return elf_size(b)
    if b[:4] == b"\xcf\xfa\xed\xfe":
        return macho_size(b)
    if b[:4] == b"\0asm":
        return wasm_size(b)
    if b[:2] == b"MZ":
        return coff_size(b, struct.unpack_from("<I", b, 0x3C)[0] + 4, True)
    if b[:4] == b"\0\0\xff\xff" or b[:2] in (b"\x64\x86", b"\x64\xaa"):  # x86-64, ARM64
        return coff_size(b, 0, False)
    raise Error(f"unknown file format, beginning with {b[:8]!r}")


# ------------------------------------------------------------------------------
# The platforms


class Platform:
    """A compiler and its options. flags: machine options for every library.
    fftw: how build_fftw.py builds FFTW, or why there is none. fixed: options of
    pffft for one kind of CPU, by name. run: the command in front of a program;
    None if the programs do not run here. f64: False: single precision only.
    old: options for pffft 1.1.0; None if it does not compile."""

    def __init__(self, *cmake, flags="", link="", fftw="", fixed=(), more=(), run=(), env=(), f64=True,
                 old=()):
        self.cmake, self.flags, self.link, self.fftw = list(cmake), flags, link, fftw
        self.fixed, self.more, self.env, self.f64 = dict(fixed), dict(more), dict(env), f64
        self.run, self.old = (None if x is None else list(x) for x in (run, old))


NO_SHORT, NO_LONG = "-DPFFFT_DISABLE_SHORT_TRANSFORMS=ON", "-DPFFFT_DISABLE_LONG_TRANSFORMS=ON"
LESS = {"no code for long transforms": [NO_LONG]}  # where no transform has a function of its own
LESS_CODE = {"no short transforms": [NO_SHORT], **LESS,
             "no short transforms, no code for long ones": [NO_SHORT, NO_LONG]}
# libraries for named lengths, for programs that need nothing else. 1024 is the length of main.c
NAMED = {"only real 1024": ["-DPFFFT_LENGTHS=real:1024", "-DCODE_SIZE_KINDS=real"],
         "only complex 1024": ["-DPFFFT_LENGTHS=complex:1024", "-DCODE_SIZE_KINDS=complex"],
         "only real 256, 480, 1024 and complex 512, 1024": ["-DPFFFT_LENGTHS=real:256,480,1024;complex:512,1024"]}
ONE_VARIANT = "-DPFFFT_SIMD_VARIANTS_FILE="
X86_FFTW = ["--enable-sse2", "--enable-avx", "--enable-avx2"]
X86_FIXED = {"SSE2 only": [ONE_VARIANT], "AVX2 only": ["-DTARGET_C_ARCH=haswell"]}


def linux(triple: str, arch: str, qemu: str, *cmake, **more) -> Platform:
    """Linux, with GCC 14 of Debian or Ubuntu. On a computer with another CPU, it
    is a cross compiler, and QEMU runs the programs."""
    native = sys.platform == "linux" and platform.machine() == arch
    prefix = "" if native else triple + "-"
    return Platform(*([] if native else ["-DCMAKE_SYSTEM_NAME=Linux", f"-DCMAKE_SYSTEM_PROCESSOR={arch}",
                                         f"-DCMAKE_FIND_ROOT_PATH=/usr/{triple}"]),
                    f"-DCMAKE_C_COMPILER={prefix}gcc-14", f"-DCMAKE_CXX_COMPILER={prefix}g++-14", *cmake,
                    run=() if native else (qemu, "-L", f"/usr/{triple}"), **more)


def platforms() -> dict:
    from build_fftw import ARM64_ARGS
    mac = ["-DCMAKE_SYSTEM_NAME=Darwin"]  # so that older versions see the target's CPU
    ndk_cmake = []
    try:
        import target_android
        ndk_cmake = [f"-DCMAKE_TOOLCHAIN_FILE={target_android.find_ndk() / target_android.TOOLCHAIN}",
                     "-DANDROID_ABI=arm64-v8a", f"-DANDROID_PLATFORM={target_android.API}"]
    except Error:
        pass  # --list works without an NDK; Measurement reports that there is none
    m55 = "-mcpu=cortex-m55 -mfloat-abi=hard -mthumb"
    emscripten = shutil.which("emcc")
    root = Path(emscripten).resolve().parent if emscripten else Path()
    toolchain = next((p for p in (root / "cmake/Modules/Platform/Emscripten.cmake",
                                  root.parent / "libexec/cmake/Modules/Platform/Emscripten.cmake") if p.is_file()), "")
    linux_x86 = dict(fftw=X86_FFTW, fixed=X86_FIXED, more=LESS_CODE)
    return {
        "macos-arm64": Platform(*mac, "-DCMAKE_OSX_ARCHITECTURES=arm64", "-DCMAKE_SYSTEM_PROCESSOR=arm64",
                                fftw=ARM64_ARGS, more=LESS_CODE),
        "macos-x86_64": Platform(*mac, "-DCMAKE_OSX_ARCHITECTURES=x86_64", "-DCMAKE_SYSTEM_PROCESSOR=x86_64",
                                 fftw=X86_FFTW, fixed=X86_FIXED, more=LESS_CODE, env={"ROSETTA_ADVERTISE_AVX": "1"}),
        "ios-arm64": Platform("-DCMAKE_SYSTEM_NAME=iOS", "-DCMAKE_OSX_ARCHITECTURES=arm64",
                              "-DCMAKE_SYSTEM_PROCESSOR=arm64", "-DCMAKE_OSX_DEPLOYMENT_TARGET=15.0",
                              "-DCMAKE_MACOSX_BUNDLE=OFF", fftw=ARM64_ARGS, more=LESS_CODE, run=None),
        "android-arm64": Platform(*ndk_cmake, fftw=ARM64_ARGS, more=LESS_CODE, run=None),
        "linux-x86_64": linux("x86_64-linux-gnu", "x86_64", "qemu-x86_64", **linux_x86),
        # pffft's CMake would find the shared math library
        "linux-x86_64-static": linux("x86_64-linux-gnu", "x86_64", "qemu-x86_64", "-DMATH_LIBRARY:STRING=-lm",
                                     link="-static", **linux_x86),
        "linux-arm64": linux("aarch64-linux-gnu", "aarch64", "qemu-aarch64", fftw=ARM64_ARGS, more=LESS_CODE),
        "linux-riscv64": linux("riscv64-linux-gnu", "riscv64", "qemu-riscv64", fftw=[], more=LESS_CODE,
                               fixed={"scalar code only": [ONE_VARIANT],
                                      "256-bit RVV only": ["-DTARGET_C_ARCH=rv64gcv_zvl256b"]},
                               env={"QEMU_CPU": "rv64,v=true,vlen=256,vext_spec=v1.0"}),
        "linux-armhf": linux("arm-linux-gnueabihf", "arm", "qemu-arm", fftw=["--enable-neon"], f64=False, more=LESS,
                             fixed={"scalar code only": [ONE_VARIANT],
                                    "NEON with FMA only": ["-DTARGET_C_ARCH=armv7-a", "-DTARGET_C_EXTRA=neon_vfpv4"]},
                             env={"QEMU_CPU": "cortex-a7"}),
        "linux-ppc64le": linux("powerpc64le-linux-gnu", "ppc64le", "qemu-ppc64le", fftw=["--enable-vsx"],
                               more=LESS, old=None),  # 1.1.0 does not compile there
        "windows-x86_64": Platform("-A", "x64", fftw=X86_FFTW, more=LESS_CODE,
                                   fixed={"SSE2 only": [ONE_VARIANT], "AVX2 only": ["-DTARGET_C_ARCH=AVX2"]}),
        "windows-arm64": Platform("-A", "ARM64", more=LESS_CODE, fftw="its CMake build has no NEON",
                                  # the CMake files of 1.1.0 do not know the name ARM64 and build scalar code
                                  old=["-DCMAKE_C_FLAGS=/DWIN32 /D_WINDOWS /DPFFFT_ENABLE_NEON=1"]),
        "cortex-m55": Platform(f"-DCMAKE_TOOLCHAIN_FILE={REPO}/tests/cortex-m55/toolchain.cmake", flags=m55,
                               fftw=[], more={**LESS, "Helium": ["-DPFFFT_USE_HELIUM=ON"],
                                              "one lane": ["-DPFFFT_USE_SCALAR_VECT=OFF"]},
                               run=[f"{REPO}/tests/cortex-m55/qemu-run.sh"]),
        "webassembly": Platform(f"-DCMAKE_TOOLCHAIN_FILE={toolchain}", flags="-msimd128", fftw=[],
                                more=LESS, run=["node"]),
    }


def fftw_settings(name: str, p: Platform, cflags: str) -> dict:
    """The arguments of build_fftw.build() for a platform."""
    args = {"cflags": cflags, "configure_args": p.fftw, "precisions": ("float", "double")[:1 + p.f64]}
    if name.startswith("macos"):
        arch = name.split("-")[1]
        args["cc"] = f"cc -arch {arch}"  # configure tests some options without cflags
        args["host"] = "aarch64-apple-darwin" if arch == "arm64" else "x86_64-apple-darwin"
    elif name == "ios-arm64":
        import target_ios
        sdk = targets.call("xcrun", "--sdk", "iphoneos", "--show-sdk-path")
        args["host"] = "aarch64-apple-darwin"
        args["cc"] = (targets.call("xcrun", "--sdk", "iphoneos", "-f", "clang")
                      + f" -arch arm64 -isysroot {sdk} -miphoneos-version-min={target_ios.MIN_IOS}")
    elif name == "android-arm64":
        import target_android
        args["host"] = "aarch64-linux-android"
        args["cc"] = str(next(target_android.find_ndk().glob(
            f"toolchains/llvm/prebuilt/*/bin/aarch64-linux-android{target_android.API}-clang")))
    elif name.startswith("linux"):
        args["cc"] = next(a for a in p.cmake if "C_COMPILER" in a).split("=")[1]
        if "-DCMAKE_SYSTEM_NAME=Linux" in p.cmake:
            args["host"] = args["cc"][:-len("-gcc-14")]
    elif name == "cortex-m55":
        args.update(cc="arm-none-eabi-gcc", host="arm-none-eabi")
        args["cflags"] += " --specs=rdimon.specs"
    elif name == "webassembly":
        args.update(cc="emcc", host="wasm32-unknown-none")  # its config.sub does not know Emscripten
    elif name.startswith("windows"):
        args["cmake_args"] = ["-T", "ClangCL", "-DCMAKE_C_FLAGS=/DWIN32 /D_WINDOWS /Gy /Gw"]
    return args


# ------------------------------------------------------------------------------


def find(build: Path, folder: str, name: str):
    """A program or a static library in a build directory, or None."""
    for sub in (build / folder, build / folder / "Release"):
        for file in (name + ".wasm", name + ".exe", name, f"lib{name}.a", name + ".lib"):
            if (sub / file).is_file():
                return sub / file
    return None


class Measurement:
    def __init__(self, name: str, opt: str, with_fftw: bool):
        self.name, self.opt, self.with_fftw = name, opt, with_fftw
        self.platform = platforms()[name]
        # without its toolchain file, CMake would take the compiler for this computer
        if name == "android-arm64":
            import target_android
            target_android.find_ndk()
        elif "-DCMAKE_TOOLCHAIN_FILE=" in self.platform.cmake:
            raise Error("no Emscripten found: emcc has to be in the PATH")
        self.rows = []
        self.failed = []

    def build(self, config: str, cmake) -> Path:
        p = self.platform
        # as CMake's own flags: /MD links the C library as a DLL, which comes with Windows
        flags = ("/MD /O2 /Ob2" if self.opt == "-O2" else self.opt) + " -DNDEBUG"
        args = ["-DCMAKE_BUILD_TYPE=Release", *p.cmake, *cmake, *(["-DCODE_SIZE_PRECISIONS=f32"] if not p.f64 else []),
                f"-DCMAKE_C_FLAGS_RELEASE={flags}", f"-DCMAKE_CXX_FLAGS_RELEASE={flags}"]
        if self.name.startswith("windows"):
            args += ["-T", "ClangCL"]
        elif p.flags:
            args += [f"-DCMAKE_C_FLAGS={p.flags}", f"-DCMAKE_CXX_FLAGS={p.flags}"]
        if p.link:
            args += [f"-DCMAKE_EXE_LINKER_FLAGS={p.link}"]
        build = CACHE / f"size-{self.name}{self.opt}" / config.replace(" ", "-")
        targets.cmake_build(REPO / "benchmarks/code_size", build, args, "ALL_BUILD" if os.name == "nt" else "all")
        return build

    def execute(self, program: Path):
        """(exit status, output) of a program, or None if it cannot run here."""
        p = self.platform
        if p.run is None:
            return None
        if program.suffix == ".wasm":
            program = program.with_suffix(".js")
        try:
            r = subprocess.run([*p.run, str(program)], env={**os.environ, **p.env}, stdin=subprocess.DEVNULL,
                               stdout=subprocess.PIPE, text=True, timeout=300)
        except subprocess.TimeoutExpired:
            return "timeout", ""
        except OSError:  # no QEMU, or a program for another CPU
            return None
        return r.returncode, r.stdout.strip()

    def add(self, build: Path, library: str, version: str, what: str, prec: str, size: Size, checked="",
            simd="") -> None:
        row = dict(platform=self.name, compiler=(build / "compiler.txt").read_text().strip(), opt=self.opt,
                   library=library, version=version, simd=simd, what=what, precision=prec, checked=checked)
        row.update({part: getattr(size, part) for part in Size.PARTS})
        self.rows.append(row)

    def programs(self, build: Path, library: str, prefix: str, version: str, simd: str = "") -> None:
        for prec in ("f32", "f64"):
            for kind in KINDS:
                program = find(build, "bin", f"{prefix}-{kind}-{prec}")
                if program is None:
                    continue
                result = None if prefix == "none" else self.execute(program)
                checked = "" if prefix == "none" else "not run" if result is None else "correct"
                if result and result[0] != 0:
                    checked = f"failed ({result[0]})"
                    self.failed.append(f"{library} {kind} {prec}: exit status {result[0]}")
                self.add(build, library, version, kind, prec, file_size(program.read_bytes()), checked, simd)

    def library(self, build: Path, library: str, version: str, prec: str, file) -> None:
        if file:
            self.add(build, library, version, "library", prec, file_size(file.read_bytes()))

    def others(self) -> None:
        import build_fftw
        p, prefix = self.platform, None
        if self.with_fftw and isinstance(p.fftw, list):
            sections = "" if self.name.startswith("windows") else " -ffunction-sections -fdata-sections"
            settings = fftw_settings(self.name, p, f"{self.opt} {p.flags}".strip() + sections)
            tools = {"AR": "emar", "RANLIB": "emranlib"} if self.name == "webassembly" else {}
            os.environ.update(tools)
            prefix = build_fftw.build(CACHE / f"size-fftw-{self.name.replace('-static', '')}{self.opt}", **settings)
            for tool in tools:  # the next platform has its own
                del os.environ[tool]
        build = self.build("others", [f"-DFFTW3_ROOT={prefix}" if prefix else "-DFFTW3_ROOT="])
        commit = {d: targets.call("git", "-C", str(REPO / d), "rev-parse", "--short=7", "HEAD")
                  for d in ("pocketfft", "kissfft", "greenffts", "ooura")}
        self.programs(build, "none", "none", "")
        for library, name, version in (("FFTW", "fftw", build_fftw.VERSION), ("PocketFFT", "pocketfft", commit["pocketfft"]),
                                       ("KISS FFT", "kissfft", commit["kissfft"]), ("FFTPACK", "fftpack", ""),
                                       ("Green FFT", "green", commit["greenffts"]), ("Ooura's FFT", "ooura", commit["ooura"])):
            self.programs(build, library, name, version)
            for prec in ("f32", "f64"):
                file = find(build, "lib", f"{name}-{prec}")
                if name == "fftw" and prefix:
                    file = find(prefix, "lib", "fftw3f" if prec == "f32" else "fftw3")
                self.library(build, library, version, prec, file)

    def pffft(self) -> None:
        p = self.platform
        # the last commit that changed the library
        head = targets.call("git", "-C", str(REPO), "log", "-1", "--format=%h", "--abbrev=7", "--",
                            "src", "include", "cmake", "CMakeLists.txt")
        old, old_tree = targets.export_rev(OLD)
        float_only = ["-DPFFFT_USE_TYPE_DOUBLE=OFF", "-DCODE_SIZE_PRECISIONS=f32"]
        builds = [("pffft", head, REPO, []), ("pffft, float only", head, REPO, float_only)]
        builds += [(f"pffft, {name}", head, REPO, args) for name, args in {**p.fixed, **p.more}.items()]
        less, less_args = list(p.more.items())[-1]
        builds += [(f"pffft, {name}, {less}", head, REPO, args + less_args) for name, args in p.fixed.items()]
        builds += [(f"pffft, {cpu}{lengths}", head, REPO, cpu_args + args) for lengths, args in NAMED.items()
                   for cpu, cpu_args in {"": [], **{f"{name}, ": a for name, a in p.fixed.items()}}.items()]
        if p.old is not None:
            builds += [("pffft 1.1.0", old[:7], old_tree, p.old),
                       ("pffft 1.1.0, float only", old[:7], old_tree, p.old + float_only)]
        for library, version, tree, args in builds:
            config = library.replace(",", "").replace(" ", "-")
            build = self.build(config, [f"-DCODE_SIZE_PFFFT={tree}", *args])
            simd = self.execute(find(build, "bin", "pffft-simd"))
            if "float only" not in library:  # the programs would be the same
                self.programs(build, library, "pffft", version, simd[1] if simd else "")
            self.library(build, library, version, "f32" if "float only" in library else "f32+f64",
                         find(build, "lib", "pffft"))


def read(files) -> list:
    rows = []
    for file in files:
        with open(file, newline="") as f:
            for row in csv.DictReader(f):
                rows.append({k: int(v) if k in Size.PARTS else v for k, v in row.items()})
    return rows


def added(rows: list) -> list:
    """The rows with the size of the program without an FFT subtracted. size is
    what counts: code and data."""
    base = {(r["platform"], r["opt"], r["what"], r["precision"]): r for r in rows if r["library"] == "none"}
    out = []
    for r in rows:
        if r["library"] == "none":
            continue
        r = dict(r)
        if r["what"] != "library":
            for part in Size.PARTS:
                r[part] -= base[r["platform"], r["opt"], r["what"], r["precision"]][part]
        r["size"] = r["code"] + r["data"]
        out.append(r)
    return out


TITLES = {"macos-arm64": "macOS, arm64", "macos-x86_64": "macOS, x86-64", "ios-arm64": "iOS, arm64",
          "android-arm64": "Android, arm64", "linux-x86_64": "Linux, x86-64",
          "linux-x86_64-static": "Linux, x86-64, static C library", "linux-arm64": "Linux, arm64",
          "linux-riscv64": "Linux, RISC-V", "linux-armhf": "Linux, 32-bit Arm", "linux-ppc64le": "Linux, PowerPC (ppc64le)",
          "windows-x86_64": "Windows, x86-64", "windows-arm64": "Windows, arm64", "cortex-m55": "Cortex-M55",
          "webassembly": "WebAssembly"}


def kib(size) -> str:
    return "-" if size is None else f"{size / 1024:.1f}" if size < 10 * 1024 else f"{size / 1024:.0f}"


def markdown(head: list, lines: list) -> str:
    return "\n".join("| " + " | ".join(line) + " |" for line in [head, ["---"] * len(head), *lines])


def compared(sizes: list, what: str, prec: str, opt: str) -> str:
    """Platforms down, libraries across, pffft with its default options. In the
    table of whole libraries, pffft is built for the precision of the others."""
    suffix = ", float only" if what == "library" else ""
    cells = {(r["platform"], r["library"].replace(suffix, "")): r["size"] for r in sizes
             if r["what"] == what and r["precision"] == prec and r["opt"] == opt}
    names = list(dict.fromkeys(p for p, _ in cells))
    libraries = [n for n in LIBRARIES if any(c[1] == n for c in cells)]
    return markdown(["Platform", *libraries], [[TITLES[n], *(kib(cells.get((n, lib))) for lib in libraries)] for n in names])


def builds(sizes: list, opt: str) -> str:
    """The builds of pffft, one per line. The program has real and complex
    transforms, or only one kind if the library has no other."""
    both = {(r["platform"], r["library"]) for r in sizes if r["what"] == "both"}
    cells = {}
    for r in sizes:
        if r["library"].startswith("pffft") and r["opt"] == opt:
            key = "both" if r["precision"] == "f32+f64" or (r["what"], r["precision"]) == ("library", "f32") else r["precision"]
            build = r["platform"], r["library"]
            if r["what"] in ("both", "library") or build not in both:
                cells.setdefault(build, {})["library" if r["what"] == "library" else "program", key] = r["size"]
    columns = (("program", "f32"), ("program", "f64"), ("library", "both"))
    return markdown(["Platform", "Build", "Program, float", "Program, double", "Library"],
                    [[TITLES[name], library, *(kib(c.get(column)) for column in columns)]
                     for (name, library), c in cells.items()])


def report(rows: list) -> None:
    sizes = added(rows)
    titles = {"both": "A program with real and complex transforms", "real": "A program with real transforms",
              "complex": "A program with complex transforms", "library": "The whole library"}
    for opt in dict.fromkeys(r["opt"] for r in rows):
        for what, title in titles.items():
            for prec in ("f32", "f64"):
                print(f"{title}, {prec}, {opt}, KiB\n\n{compared(sizes, what, prec, opt)}\n")
        print(f"The builds of pffft, {opt}, KiB\n\n{builds(sizes, opt)}\n")
    unchecked = dict.fromkeys(r["platform"] for r in sizes if r["checked"] == "not run")
    if unchecked:
        print(f"The programs did not run, so nobody checked their results: {', '.join(unchecked)}")
    for r in sizes:
        if r["checked"].startswith("failed"):
            print(f"WRONG: {r['platform']}, {r['library']}, {r['what']}, {r['precision']}: {r['checked']}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--platform", action="append", metavar="NAME", help="build for this platform (repeatable)")
    ap.add_argument("--list", action="store_true", help="print the names of the platforms")
    ap.add_argument("--fftw", action="store_true", help="build FFTW too")
    ap.add_argument("--opt", choices=("-O3", "-Os"), help="default: -O3, on Windows /O2")
    ap.add_argument("-o", metavar="FILE", type=Path, help="save the sizes as CSV")
    ap.add_argument("--report", nargs="+", metavar="FILE", help="print the tables of these CSV files")
    args = ap.parse_args()
    if args.list:
        print("\n".join(platforms()))
        return
    if args.report:
        report(read(args.report))
        return
    if not args.platform:
        ap.error("give --platform, --list or --report")
    unknown = set(args.platform) - set(platforms())
    if unknown:
        ap.error(f"unknown platform {', '.join(sorted(unknown))}: see --list")
    rows, failed = [], []
    for name in args.platform:
        m = Measurement(name, args.opt or ("-O2" if name.startswith("windows") else "-O3"), args.fftw)
        m.others()
        m.pffft()
        rows += m.rows
        failed += [f"{name}: {f}" for f in m.failed]
        if args.o:  # after each platform, so that an error in the next one loses nothing
            with open(args.o, "w", newline="") as f:
                writer = csv.DictWriter(f, COLUMNS, lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
    report(rows)
    if failed:
        raise Error("wrong results:\n" + "\n".join(failed))


if __name__ == "__main__":
    try:
        main()
    except Error as e:
        sys.exit(f"code_size.py: {e}")
