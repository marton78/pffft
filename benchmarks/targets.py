"""Build bench_fft (or bench_pfdsp) and pffft (or pfdsp) shared libraries for a
machine, and run them there.

A target is a machine that runs bench_fft: this computer (LocalTarget), this
Mac running x86-64 code under Rosetta (RosettaTarget, for results only), an
Android phone (target_android.py) or an iPhone (target_ios.py). Everything is
built on this computer, in <repo>/build_bench_cache/ (ignored by git):

    src/<commit>/                    a revision, exported with git archive
    <target>/harness-worktree/       bench_fft from the working tree
    <target>/harness-fftw-worktree/  the same, with FFTW (fftw=True)
    <target>/harness-bench_pfdsp-worktree/  bench_pfdsp from the working tree
    <target>/lib-<commit>/           pffft of a revision as a shared library
    <target>/lib-worktree/           the same, from the working tree
    <target>/lib-split-<commit>/     the same, splitting every array of more
                                     than 1 KiB (accuracy.py)
    <target>/lib-pfdsp-<commit>/     pfdsp (the mixers) of a revision as a
                                     shared library
    fftw-<target>/                   FFTW built by build_fftw.py for the target

A revision's export and build are kept by commit hash; the working tree ('.')
is built in place and incrementally, never cached by hash.

A remote target is a Target subclass in its own module. It sets cmake_args
(its toolchain) and fftw_build_args(), implements run(), and overrides more
only where it must, reusing the helpers here: call(), export_rev(), build_dir(),
cmake_build(), find_file(), lib_options(), console_csv() (which finds the CSV
in console output that mixes in other lines). make_target() imports it only
when asked for it:

    target_android.AndroidTarget(serial)   for "android" / "android:<serial>"
    target_ios.IosTarget(udid)             for "ios" / "ios:<udid>"

where serial and udid are None when the spec names none.
"""
from __future__ import annotations

import hashlib
import io
import os
import shlex
import shutil
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path

import results

REPO = Path(__file__).resolve().parent.parent
CACHE = REPO / "build_bench_cache"

# Both revisions of a comparison, and the harness, get the same flags. The
# architecture is pinned to pffft's default (the toolchain's own target), for
# the C code (pffft) and the C++ code (pfdsp) alike, so that a revision with
# another default cannot differ from the others.
COMMON_ARGS = ["-DCMAKE_BUILD_TYPE=Release", "-DTARGET_C_ARCH=none", "-DTARGET_CXX_ARCH=none"]
HARNESS_ARGS = COMMON_ARGS + ["-DPFFFT_BUILD_BENCHMARKS=ON", "-DPFFFT_BUILD_TESTS=OFF",
                              "-DPFFFT_BUILD_EXAMPLES=OFF", "-DPFFFT_USE_BENCH_FFTW=OFF"]
LIB_ARGS = COMMON_ARGS + ["-DBUILD_SHARED_LIBS=ON", "-DPFFFT_BUILD_BENCHMARKS=OFF",
                          "-DPFFFT_BUILD_TESTS=OFF", "-DPFFFT_BUILD_EXAMPLES=OFF"]
# the file of a library target as the generators name it
LIB_NAMES = ("libpffft.dylib", "libpffft.so", "pffft.dll", "libpffft.dll")
PFDSP_LIB_NAMES = ("libpfdsp.dylib", "libpfdsp.so", "pfdsp.dll", "libpfdsp.dll")


class Error(Exception):
    """A failure the tools report in one message, without a traceback."""


def log(msg: str) -> None:
    print(msg, file=sys.stderr, flush=True)


class Target:
    """A machine that runs bench_fft. build_harness() and build_lib() build on
    this computer with CMake, adding cmake_args; a target whose binaries need
    more (packaging, signing, copying to the device) overrides them."""

    name: str  # names its directory in the build cache, e.g. "local"
    cmake_args: list = []  # for every build: toolchain file, ABI, ...

    def fftw_build_args(self) -> dict:
        """Keyword arguments of build_fftw.build() for this target: cc, cflags,
        host, configure_args (SIMD flags)."""
        raise NotImplementedError

    def build_harness(self, src: Path, cmake_args=(), fftw: bool = False, *,
                      cmake_target: str = "bench_fft") -> object:
        """Build bench_fft (or the benchmark program cmake_target, e.g.
        bench_pfdsp, in a build directory of its own) from source tree src for
        this target, incrementally. With fftw, build FFTW for the target first
        and link it. Returns what run() needs to start it: here the file on
        this computer."""
        args = HARNESS_ARGS + self.cmake_args + list(cmake_args)
        variant = variant_name(list(cmake_args))  # e.g. another compiler: a build directory of its own
        if fftw:
            import build_fftw  # only --fftw needs it
            fargs = self.fftw_build_args()
            if cmake_args:  # FFTW's CMake build on Windows takes them too (e.g. -T ClangCL)
                fargs["cmake_args"] = list(cmake_args)
            prefix = build_fftw.build(CACHE / "-".join(x for x in (f"fftw-{self.name}", variant) if x), **fargs)
            args += [f"-DFFTW3_ROOT={prefix}", "-DPFFFT_USE_BENCH_FFTW=ON"]
        harness = "harness-fftw" if fftw else "harness"
        program = "" if cmake_target == "bench_fft" else cmake_target
        kind = "-".join(x for x in (harness, program, variant) if x)
        build = build_dir(self.name, kind, src)
        cmake_build(src, build, args, cmake_target)
        return find_file(build, (cmake_target, cmake_target + ".exe"))

    def build_lib(self, src: Path, label: str, cmake_args=(), variant: str = "", *,
                  cmake_target: str = "PFFFT", names=LIB_NAMES) -> Path:
        """Build pffft (or the library target cmake_target, e.g. PFDSP, whose
        file is one of names, in a build directory of its own) from source
        tree src as a shared library for this target, with that tree's own
        CMake; return the library file on this computer. label is a short
        name, unique within one run and safe in file names: a remote target
        can use it to name the copy on the device. A variant (e.g. "split")
        is built with cmake_args added, in a directory of its own."""
        library = "" if cmake_target == "PFFFT" else cmake_target.lower()
        build = build_dir(self.name, "-".join(x for x in ("lib", library, variant) if x), src)
        try:
            cmake_build(src, build, LIB_ARGS + self.cmake_args + list(cmake_args), cmake_target)
            return find_file(build, names)
        except Error as e:
            if src == REPO:
                raise
            raise Error(f"{e}\nif {src.name} is older than commit fde5014 (February 2026): pffft builds "
                        "as a shared library with its own CMake only from that commit on") from None

    status = 0  # the exit status of bench_fft in the last run()

    def run(self, harness: object, bench_args: list, libs: dict = None) -> str:
        """Run bench_fft with bench_args and --csv -, plus --lib label=<path
        there> for each label -> library file in libs. Its stderr (progress,
        warnings) goes to the user as it comes. Returns the CSV text and sets
        status; raises Error if bench_fft produced no CSV."""
        raise NotImplementedError


def make_target(spec: str) -> Target:
    """'local', 'rosetta[:arch]', 'android[:serial][/abi]' or 'ios[:udid]'."""
    kind, _, device = spec.partition(":")
    if kind.startswith("android/"):
        kind, device = "android", kind[len("android"):]
    if kind == "local" and not device:
        return LocalTarget()
    if kind == "rosetta":
        return RosettaTarget(device or "haswell")
    if kind == "android":
        import target_android
        serial, _, abi = device.partition("/")
        return target_android.AndroidTarget(serial or None, abi or None)
    if kind == "ios":
        import target_ios
        return target_ios.IosTarget(device or None)
    raise Error(f"unknown target '{spec}': expected local, rosetta[:arch], android[:serial] or ios[:udid]")


def call(*cmd, check: bool = True) -> str:
    """Run cmd without input; its stdout, stripped, or Error with its message."""
    try:
        p = subprocess.run(cmd, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                           stderr=subprocess.PIPE, text=True)
    except FileNotFoundError:
        raise Error(f"{cmd[0]} not found: is it on the PATH?") from None
    if p.returncode and check:
        raise Error(f"{' '.join(map(str, cmd))}: {(p.stderr or p.stdout).strip()}")
    return p.stdout.strip()


def export_rev(rev: str):
    """Return (commit hash, source tree) of a revision; ('.', REPO) for '.'.
    A revision is exported once into CACHE/src/<commit>. Submodules are not
    exported: building the library does not need them."""
    if rev == ".":
        return ".", REPO
    commit = call("git", "-C", str(REPO), "rev-parse", "--verify", "--end-of-options", rev + "^{commit}")
    dst = CACHE / "src" / commit
    if not dst.is_dir():
        dst.parent.mkdir(parents=True, exist_ok=True)
        tmp = Path(tempfile.mkdtemp(prefix=commit + ".", dir=dst.parent))
        try:
            tar = subprocess.run(["git", "-C", str(REPO), "archive", "--format=tar", commit],
                                 stdout=subprocess.PIPE, check=True).stdout
            with tarfile.open(fileobj=io.BytesIO(tar)) as t:
                # the "data" filter exists from Python 3.12 and in later 3.9 to 3.11 releases
                t.extractall(tmp, **({"filter": "data"} if hasattr(tarfile, "data_filter") else {}))
            os.rename(tmp, dst)
        except OSError:
            if not dst.is_dir():  # else another run exported it meanwhile
                raise
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
    return commit, dst


def cmake_options(specs, labels) -> dict:
    """--cmake LABEL=ARGS (repeatable; * for every label) as {label: [args]}.
    Raises Error on a malformed spec or an unknown label."""
    out = {label: [] for label in labels}
    for spec in specs:
        label, sep, extra = spec.partition("=")
        if not sep or (label != "*" and label not in out):
            raise Error(f"--cmake: expected LABEL=ARGS with LABEL one of {', '.join(labels)} or *, got '{spec}'")
        for l in (labels if label == "*" else [label]):
            out[l] += shlex.split(extra)
    return out


def tune_options(specs, labels) -> dict:
    """--tune LABEL=SPEC (repeatable; * for every label) as {label: SPEC},
    the SPECs of one label joined with ',' in the order given (bench_fft
    takes one --tune per label, and the last value of a key), '' for a label
    without one. Raises Error on a malformed spec, an unknown label or a bad
    variant value; the other keys bench_fft checks."""
    out = {label: [] for label in labels}
    for spec in specs:
        label, sep, tune = spec.partition("=")
        if not sep or not tune or (label != "*" and label not in out):
            raise Error(f"--tune: expected LABEL=SPEC with LABEL one of {', '.join(labels)} or *, got '{spec}'")
        try:
            results.tune_variant(tune)
        except ValueError as e:
            raise Error(f"--tune {spec}: {e}") from None
        for l in (labels if label == "*" else [label]):
            out[l].append(tune)
    return {label: ",".join(tunes) for label, tunes in out.items()}


def variant_name(args, kind: str = "") -> str:
    """The name of the build directory of a library built with args added:
    kind (e.g. split), and a hash of args."""
    h = hashlib.sha1(" ".join(args).encode()).hexdigest()[:10] if args else ""
    return "-".join(x for x in (kind, h) if x)


def build_dir(target: str, kind: str, src: Path) -> Path:
    """CACHE/<target>/<kind>-<commit>, or <kind>-worktree for the working tree."""
    return CACHE / target / f"{kind}-{'worktree' if src == REPO else src.name}"


def cmake_build(src: Path, build: Path, args, cmake_target: str) -> None:
    """Configure and build one CMake target, incrementally. Configuring again
    each time is cheap and picks up changed arguments. The tools' output is
    shown only if they fail."""
    first = not (build / "CMakeCache.txt").exists()
    # Ninja where there is one, but not on Windows: there it would take whatever
    # compiler the PATH has; the default generator is Visual Studio, with
    # clang-cl (-T ClangCL) unless args or the environment (CMAKE_GENERATOR)
    # choose the toolset, the generator, the compiler or a toolchain file:
    # pffft is not built with MSVC (cl.exe)
    gen = ["-G", "Ninja"] if first and shutil.which("ninja") and os.name != "nt" else []
    chosen = ("-T", "-G", "-DCMAKE_C_COMPILER=", "-DCMAKE_CXX_COMPILER=", "-DCMAKE_TOOLCHAIN_FILE=", "--toolchain",
              "-DCMAKE_GENERATOR", "-DCMAKE_TOOLCHAIN")
    if (first and os.name == "nt" and not any(a.startswith(chosen) for a in args)
            and not os.environ.get("CMAKE_GENERATOR") and not os.environ.get("CMAKE_GENERATOR_TOOLSET")):
        gen = ["-T", "ClangCL"]
    log(f"building {cmake_target} in {build}")
    for cmd in (["cmake", "-S", str(src), "-B", str(build), *gen, *args],
                ["cmake", "--build", str(build), "--target", cmake_target, "--config", "Release",
                 "--parallel", str(os.cpu_count() or 4)]):
        p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if p.returncode != 0:
            raise Error(f"{p.stdout}\nfailed ({p.returncode}): {' '.join(cmd)}")


def find_file(build: Path, names) -> Path:
    """The first of names in build or the subdirectories where generators put
    their output."""
    for sub in ("", "benchmarks", "Release", "benchmarks/Release"):
        for name in names:
            if (build / sub / name).is_file():
                return build / sub / name
    raise Error(f"none of {', '.join(names)} found in {build}")


def lib_options(libs: dict) -> list:
    """--lib options for bench_fft; libs maps label -> path as bench_fft sees it."""
    return [a for label, path in (libs or {}).items() for a in ("--lib", f"{label}={path}")]


def local_arch() -> str:
    """TARGET_C_ARCH for the best code for this computer's CPU: native for
    GCC and Clang, but auto on RISC-V, where many versions of them have no
    -march=native. On Windows (clang-cl, which takes the /arch values):
    AVX512 or AVX2 where the CPU has them (x64), else its default."""
    import platform
    if os.name != "nt":
        return "auto" if platform.machine() == "riscv64" else "native"
    import ctypes
    if platform.machine().lower() in ("amd64", "x86_64"):
        present = ctypes.windll.kernel32.IsProcessorFeaturePresent
        if present(41):  # PF_AVX512F_INSTRUCTIONS_AVAILABLE
            return "AVX512"
        if present(40):  # PF_AVX2_INSTRUCTIONS_AVAILABLE
            return "AVX2"
    return "none"


class LocalTarget(Target):
    """This computer. Everything is built for its CPU (-march=native, auto on
    RISC-V, or the best /arch), pffft, the other engines and FFTW alike: a
    benchmark that only runs here may use all of it, and a comparison should
    give every library the same chance."""

    name = "local"

    def __init__(self):
        self.arch = local_arch()
        # after COMMON_ARGS: wins
        self.cmake_args = [f"-DTARGET_C_ARCH={self.arch}", f"-DTARGET_CXX_ARCH={self.arch}"]

    def fftw_build_args(self):
        import build_fftw
        cflags = "-O3 -march=native" if self.arch == "native" else "-O3"
        return {"cflags": cflags, "configure_args": build_fftw.native_simd_args()}

    def run(self, harness, bench_args, libs=None):
        cmd = [str(harness), *bench_args, *lib_options(libs), "--csv", "-"]
        p = subprocess.run(cmd, stdout=subprocess.PIPE, text=True)
        self.status = p.returncode
        return console_csv(p.stdout, p.returncode, cmd)


class RosettaTarget(Target):
    """x86-64 code on an Apple arm64 Mac, run by Rosetta 2 with AVX, AVX2 and
    FMA advertised (ROSETTA_ADVERTISE_AVX=1, macOS 15 on), built for -march=arch
    (default haswell: AVX2 and FMA). For checking results, as accuracy.py does
    for the x86 SIMD code: timings under translation say nothing about an x86
    CPU."""

    def __init__(self, arch: str):
        import platform
        if sys.platform != "darwin" or platform.machine() != "arm64":
            raise Error("the rosetta target needs an Apple arm64 Mac")
        self.name = f"rosetta-{arch}"
        self.cmake_args = ["-DCMAKE_OSX_ARCHITECTURES=x86_64", "-DCMAKE_SYSTEM_NAME=Darwin",
                           "-DCMAKE_SYSTEM_PROCESSOR=x86_64",  # older revisions enable SSE only if it is set
                           f"-DTARGET_C_ARCH={arch}", f"-DTARGET_CXX_ARCH={arch}"]

    def fftw_build_args(self):
        raise Error("no FFTW for the rosetta target")

    def run(self, harness, bench_args, libs=None):
        cmd = [str(harness), *bench_args, *lib_options(libs), "--csv", "-"]
        env = dict(os.environ, ROSETTA_ADVERTISE_AVX="1")
        p = subprocess.run(cmd, stdout=subprocess.PIPE, text=True, env=env)
        self.status = p.returncode
        return console_csv(p.stdout, p.returncode, cmd)


def console_csv(output: str, status: int, cmd) -> str:
    """The CSV in bench_fft's console output. bench_fft exits nonzero also
    after measuring, when an engine failed its self-check: then the CSV is
    still returned, as its stderr has told the user."""
    try:
        csv = results.extract_csv(output)
    except ValueError:
        sys.stderr.write(output)  # --help, --list, or why it failed
        raise Error(f"bench_fft {f'failed ({status}) and ' if status else ''}wrote no CSV: "
                    f"{' '.join(map(str, cmd))}") from None
    if status != 0:
        log(f"warning: bench_fft exited with status {status}; see its messages above")
    return csv
