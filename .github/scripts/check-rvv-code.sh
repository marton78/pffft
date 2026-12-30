#!/bin/bash
# Checks whether a riscv64 build of pffft has vector code. The RVV backend is
# written with GCC vector types, which a compiler may lower to scalar code;
# vsetvli/vsetivli start every vector operation.
#
# usage: check-rvv-code.sh <libpffft.a> <some|none|kernels> [<some|none>]
#   the second expectation, if given, is that of the objects of the SIMD
#   variants (src/variants/*.cpp) of a build that dispatches at run time; the
#   first is then that of every other object. kernels: vector code in
#   pffft_f32.cpp.o and pffft_f64.cpp.o, nothing expected of the rest
# environment:
#   OBJDUMP  an objdump for riscv64, default riscv64-linux-gnu-objdump
set -euo pipefail
lib=$1
expect=$2
expect_variants=${3:-}
objdump=${OBJDUMP:-riscv64-linux-gnu-objdump}

disasm=$("$objdump" -d "$lib") \
  || { echo "::error::$objdump could not disassemble $lib"; exit 1; }
grep -q '<pffft_new_setup>:' <<< "$disasm" \
  || { echo "::error::no pffft code in the disassembly of $lib"; exit 1; }

check() {  # <what> <count> <some|none|any>
  case $3 in
    some) [ "$2" -gt 0 ] || { echo "::error::expected vector instructions in $1, found none"; exit 1; } ;;
    none) [ "$2" -eq 0 ] || { echo "::error::expected no vector instructions in $1, found $2"; exit 1; } ;;
    any) ;;
    *) echo "usage: $0 <libpffft.a> <some|none|kernels> [<some|none>]" >&2; exit 2 ;;
  esac
}

if [ -z "$expect_variants" ]; then
  n=$(grep -cE '\svseti?vli\s' <<< "$disasm" || true)
  echo "vsetvli/vsetivli in $lib: $n"
  check "$lib" "$n" "$expect"
  exit 0
fi
# per object: "<name>.o:     file format ..." starts each
counts=$(awk '/^[^ \t]+\.o:[ \t]+file format/ { obj = $1; sub(/:$/, "", obj); n[obj] = 0; order[++k] = obj }
              /\tvseti?vli\t/ && obj != "" { n[obj]++ }
              END { for (i = 1; i <= k; i++) print order[i], n[order[i]] }' <<< "$disasm")
echo "vsetvli/vsetivli per object of $lib:"
echo "$counts"
variants=0
while read -r obj n; do
  case $obj in
    pffft_f32.cpp.o | pffft_f64.cpp.o) check "$obj" "$n" "${expect/kernels/some}" ;;
    selftest_f32.cpp.o | selftest_f64.cpp.o) check "$obj" "$n" "${expect/kernels/any}" ;;
    # the variants' sources are src/variants/<id>_f32.cpp and <id>_f64.cpp
    *_f32.cpp.o | *_f64.cpp.o) check "$obj" "$n" "$expect_variants"; variants=$((variants + 1)) ;;
    *) check "$obj" "$n" "${expect/kernels/any}" ;;
  esac
done <<< "$counts"
[ "$variants" -gt 0 ] || { echo "::error::no object of a SIMD variant in $lib"; exit 1; }
