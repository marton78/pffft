#!/usr/bin/env python3
"""Check the format and the types of the C++ files of the kernels.

    pip install -r .github/clang-tools.txt        (in a virtual environment)
    cmake -S . -B build_style -DCMAKE_EXPORT_COMPILE_COMMANDS=ON
    python3 .github/scripts/check_cxx_style.py build_style

The files are all src/**/*.hpp. clang-format must leave them as they are
(.clang-format), and clang-tidy must find nothing in them (.clang-tidy). They
are parts of one translation unit and do not compile alone, so clang-tidy
reads them through the sources that include them. BUILD, the build directory,
says how CMake compiles those sources. On x86-64 they include the variants
for AVX2 and AVX-512, with the kernels for eight lanes.

--self-test shows that the check can fail: clang-tidy gets every one of the
files with a typedef and two types in lower case at its end, and must find
these three in each. So it also shows that BUILD's sources include every file.
The bad code is only in a temporary file that clang-tidy reads instead of the
real one.
"""

import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]
VERSIONS = ROOT / ".github" / "clang-tools.txt"

# the sources that include the kernels, and those that include their self-test
KERNEL_SOURCE = re.compile(r"src/(pffft|pffft_double|selftest/selftest_f(32|64)|variants/\w+)\.cpp")

# what --self-test adds to file N, and the findings that it must cause
BAD_TYPES = """
typedef int FixtureTypedef{n};
struct fixture_struct_{n}
{{
  using fixture_member = int;
}};
"""
BAD_TYPES_FINDINGS = ["modernize-use-using"] + 2 * ["readability-identifier-naming"]
BAD_FORMAT = "struct  Fixture { } ;\n"

FORMAT = ["clang-format", "--dry-run", "-Werror"]
FINDING = re.compile(r"^(.+?):\d+:\d+: (?:warning|error): .*\[([\w.-]+)[^\]]*\]$", re.M)


def run(cmd, **kwargs):
    return subprocess.run([str(c) for c in cmd], cwd=ROOT, text=True, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, **kwargs)


def name(path):
    """the path below the repository, for messages"""
    return Path(os.path.relpath(path, ROOT)).as_posix()


def check_versions():
    for tool, want in re.findall(r"^([\w-]+)==(\S+)$", VERSIONS.read_text(), re.M):
        try:
            out = run([tool, "--version"]).stdout
        except FileNotFoundError:
            sys.exit(f"{tool} not found: pip install -r {name(VERSIONS)}")
        have = re.search(r"version (\S+)", out)
        if not have or have.group(1) != want:
            sys.exit(f"{tool} {want} is needed ({name(VERSIONS)}), this is {out.strip()}")


def kernel_sources(build):
    database = build / "compile_commands.json"
    if not database.exists():
        sys.exit(f"no {database}: configure with -DCMAKE_EXPORT_COMPILE_COMMANDS=ON")
    files = {Path(e["directory"], e["file"]).resolve() for e in json.loads(database.read_text())}
    files = sorted(f for f in files if KERNEL_SOURCE.fullmatch(name(f)))
    if not files:
        sys.exit(f"{database} has no source of the kernels")
    return files


def tidy(build, sources, *options):
    return run(["clang-tidy", "--quiet", "-p", build, "--warnings-as-errors=*", *options, *sources])


def check(build, sources, headers):
    ok = True
    for tool, result in (("clang-format", run([*FORMAT, *headers])), ("clang-tidy", tidy(build, sources))):
        if result.returncode:
            print(result.stdout)
            ok = False
        print(f"{tool}: {'FAILED' if result.returncode else 'nothing to report'}")
    return ok


def self_test(build, sources, headers):
    ok = True
    if run([*FORMAT, f"--assume-filename={headers[0]}"], input=BAD_FORMAT).returncode == 0:
        print("self-test: clang-format accepted a badly formatted line")
        ok = False

    with tempfile.TemporaryDirectory() as tmp:
        overlay = []
        for n, header in enumerate(headers):
            bad = Path(tmp, f"{n}.hpp")
            bad.write_text(header.read_text(encoding="utf-8") + BAD_TYPES.format(n=n), encoding="utf-8")
            overlay.append({"type": "file", "name": str(header), "external-contents": str(bad)})
        overlay_file = Path(tmp, "overlay.json")
        overlay_file.write_text(json.dumps({"version": 0, "use-external-names": False, "roots": overlay}))
        # one source at a time: most of them include the same files
        found = {}
        for source in sources:
            result = tidy(build, [source], f"--vfsoverlay={overlay_file}")
            if result.returncode == 0:
                print(f"self-test: clang-tidy accepted the bad types through {name(source)}")
                ok = False
            for path, rule in FINDING.findall(result.stdout):
                found.setdefault(Path(os.path.normpath(path)), {}).setdefault(source, []).append(rule)

    for header in headers:
        if header not in found:
            print(f"self-test: {name(header)}: nothing found, no source of this build includes it")
            ok = False
        for source, rules in found.get(header, {}).items():
            if sorted(rules) != BAD_TYPES_FINDINGS:
                print(f"self-test: {name(header)}: found {sorted(rules)} through {name(source)}")
                ok = False
    print(f"self-test: {'passed' if ok else 'FAILED'} ({len(headers)} files, {len(sources)} sources)")
    return ok


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("build", metavar="BUILD", type=Path, help="build directory with a compile_commands.json")
    p.add_argument("--self-test", action="store_true", help="show that the check can fail")
    args = p.parse_args()

    # Apple's compiler finds the SDK by itself, clang-tidy does not
    if sys.platform == "darwin" and "SDKROOT" not in os.environ:
        os.environ["SDKROOT"] = run(["xcrun", "--show-sdk-path"]).stdout.strip()

    check_versions()
    build = args.build.resolve()
    sources = kernel_sources(build)
    headers = sorted((ROOT / "src").rglob("*.hpp"))
    ok = (self_test if args.self_test else check)(build, sources, headers)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
