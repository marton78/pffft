#!/bin/bash
# Checks whether a PowerPC build of pffft has AltiVec code: instructions of
# the vector unit (v*, lvx, stvx and their kind, mfvscr, mtvscr, dst, dss).
#
# usage: check-altivec-code.sh <libpffft.a> <some|none> [<some|none>]
#   the second expectation, if given, is that of the objects of the SIMD
#   variants (src/variants/*.cpp) of a build that dispatches at run time; the
#   first is then that of every other object
# environment:
#   OBJDUMP  an objdump for the target, default powerpc-linux-gnu-objdump
set -euo pipefail
lib=$1
expect=$2
expect_variants=${3:-}
objdump=${OBJDUMP:-powerpc-linux-gnu-objdump}

# (64-bit big-endian ELF, ABI v1: the code of a function is .name)
disasm=$("$objdump" -d "$lib") \
  || { echo "::error::$objdump could not disassemble $lib"; exit 1; }
grep -qE '<\.?pffft_new_setup>:' <<< "$disasm" \
  || { echo "::error::no pffft code in the disassembly of $lib"; exit 1; }

check() {  # <what> <count> <some|none>
  case $3 in
    some) [ "$2" -gt 0 ] || { echo "::error::expected AltiVec instructions in $1, found none"; exit 1; } ;;
    none) [ "$2" -eq 0 ] || { echo "::error::expected no AltiVec instructions in $1, found $2"; exit 1; } ;;
    *) echo "usage: $0 <libpffft.a> <some|none> [<some|none>]" >&2; exit 2 ;;
  esac
}

# per object: "<name>.o:     file format ..." starts each; an instruction
# line is "<address>:<tab><bytes><tab><mnemonic> ...". Not vaddubm: on
# 64-bit PowerPC (ELF ABI v1) a traceback table follows each function in
# .text, whose words objdump shows as vaddubm (0x10..0x13 then zeros);
# pffft's code adds no bytes.
counts=$(awk -F'\t' '/^[^ \t]+\.o:[ \t]+file format/ { obj = $1; sub(/:[ \t]+file format.*/, "", obj); n[obj] = 0; order[++k] = obj; next }
              NF >= 3 && obj != "" { split($3, m, " ");
                if (m[1] != "vaddubm" && m[1] ~ /^(v[a-z0-9]+\.?|lv(x|xl|sl|sr|ebx|ehx|ewx)|stv(x|xl|ebx|ehx|ewx)|mfvscr|mtvscr|dstt?|dststt?|dss|dssall)$/) n[obj]++ }
              END { for (i = 1; i <= k; i++) print order[i], n[order[i]] }' <<< "$disasm")
if [ -z "$expect_variants" ]; then
  total=$(awk '{ s += $2 } END { print s + 0 }' <<< "$counts")
  echo "AltiVec instructions in $lib: $total"
  check "$lib" "$total" "$expect"
  exit 0
fi
echo "AltiVec instructions per object of $lib:"
echo "$counts"
variants=0
while read -r obj n; do
  case $obj in
    pffft_f32.cpp.o | pffft_f64.cpp.o | selftest_f32.cpp.o | selftest_f64.cpp.o) check "$obj" "$n" "$expect" ;;
    # the variants' sources are src/variants/<id>_f32.cpp (and <id>_f64.cpp)
    *_f32.cpp.o | *_f64.cpp.o) check "$obj" "$n" "$expect_variants"; variants=$((variants + 1)) ;;
    *) check "$obj" "$n" "$expect" ;;
  esac
done <<< "$counts"
[ "$variants" -gt 0 ] || { echo "::error::no object of a SIMD variant in $lib"; exit 1; }
