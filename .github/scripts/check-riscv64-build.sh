#!/bin/bash
# Checks a riscv64 build of pffft against what a CI job expects.
#
# usage: check-riscv64-build.sh <build dir> <configure log>
# environment:
#   BACKEND   the SIMD backend that cmake must report for float and double;
#             "RVV (scalar code)" for an RVV backend without vector
#             instructions, which cmake must also warn about
#   DISPATCH  what cmake must report after "Runtime SIMD dispatch for PFFFT: "
#             (the start of it), e.g. "float: 4xScalar + rv64_v, double: ..."
#             for a build that dispatches at run time, "off (" for one that
#             does not
#   MARCH     the only -march the build may use (but for the sources of the
#             SIMD variants of a build that dispatches and test_fused_rounding
#             of these variants, which take theirs from
#             src/variants/rv64.cmake); empty for none
#   OBJDUMP   an objdump for riscv64, default riscv64-linux-gnu-objdump
set -euo pipefail
build=$1
log=$2

grep "SIMD backend for PFFFT" "$log"
grep -qF "SIMD backend for PFFFT: float: $BACKEND, double: $BACKEND" "$log" \
  || { echo "::error::expected the $BACKEND backend"; exit 1; }
if [ "$BACKEND" = "RVV (scalar code)" ]; then
  # cmake wraps the lines of a warning
  tr -s ' \n' '  ' < "$log" | grep -q "compiles pffft's RVV backend to scalar code" \
    || { echo "::error::expected a warning about the scalar RVV code"; exit 1; }
fi
grep "Runtime SIMD dispatch for PFFFT" "$log"
grep -qF "Runtime SIMD dispatch for PFFFT: $DISPATCH" "$log" \
  || { echo "::error::expected 'Runtime SIMD dispatch for PFFFT: $DISPATCH'"; exit 1; }
case $DISPATCH in off*) dispatch=false ;; *) dispatch=true ;; esac

db=$build/compile_commands.json
[ -s "$db" ] || { echo "::error::$db is missing or empty"; exit 1; }
# one line per command (a command may hold \" as in -DX=\"A|B\"). grep exits
# with 1 when nothing matches, which is fine here
cmds=$({ grep '"command": ' "$db" || [ $? -eq 1 ]; })
variant_cmds=$({ grep -E 'src/variants/[A-Za-z0-9_]+_f(32|64)\.c' <<< "$cmds" || [ $? -eq 1 ]; })
other_cmds=$({ grep -vE 'src/variants/[A-Za-z0-9_]+_f(32|64)\.c|test_fused_rounding_(float|double)_rv64_v_ops\.dir' <<< "$cmds" \
  || [ $? -eq 1 ]; })
found=$({ grep -o -- '-march=[^ "]*' <<< "$other_cmds" || [ $? -eq 1 ]; } | sort -u)
expected=${MARCH:+-march=$MARCH}
echo "-march found: '$found', expected: '$expected'"
[ "$found" = "$expected" ] || { echo "::error::unexpected -march"; exit 1; }
# a build that dispatches compiles the variant's two sources (float and
# double) and those of their self-tests (validate_<id>_<precision>.cpp), each
# with the table's -march last, which the compiler takes
n=0
if [ -n "$variant_cmds" ]; then n=$(wc -l <<< "$variant_cmds"); fi
echo "sources of SIMD variants: $n"
if $dispatch; then
  for src in rv64_v_f32 rv64_v_f64 validate_rv64_v_f32 validate_rv64_v_f64; do
    grep -q "src/variants/$src\.cpp" <<< "$variant_cmds" || { echo "::error::src/variants/$src.cpp is not compiled"; exit 1; }
  done
  [ "$n" -eq 4 ] || { echo "::error::expected the 4 sources of rv64_v"; exit 1; }
  while read -r cmd; do
    last=$({ grep -o -- '-march=[^ "]*' <<< "$cmd" || [ $? -eq 1 ]; } | tail -1)
    [ "$last" = "-march=rv64gcv" ] || { echo "::error::a variant's source with '$last'"; exit 1; }
  done <<< "$variant_cmds"
else
  [ "$n" -eq 0 ] || { echo "::error::a build without dispatch compiles a SIMD variant"; exit 1; }
fi

if $dispatch; then
  # vector code in the variant's objects only
  bash "$(dirname "$0")/check-rvv-code.sh" "$build/libpffft.a" none some
else
  if [ "$BACKEND" = RVV ]; then expect=some; else expect=none; fi
  bash "$(dirname "$0")/check-rvv-code.sh" "$build/libpffft.a" $expect
fi
