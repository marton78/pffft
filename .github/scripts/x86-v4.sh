# shellcheck shell=bash
# Shell functions of the CI jobs that build x86-64 libraries that dispatch at
# run time (.github/workflows/c-cpp.yml): whether the runner's CPU runs the
# variant x86_64_v4 of src/variants/x86_64.cmake, which the runners do or do
# not have, depending on where a job lands. A step sources them:
#
#   . .github/scripts/x86-v4.sh
#
# They set no shell options.

# x86_v4_runs: prints yes if the CPU has what x86_64_v4 requires (AVX-512 F,
# DQ, CD, BW and VL, and VBMI2), as the system lists it (/proc/cpuinfo on
# Linux, sysctl on macOS); no if it lacks one; unknown if the system does not
# say. On Windows, whose MSYS2 and Git for Windows shells list in
# /proc/cpuinfo not every flag of every CPU, it asks gcc's
# __builtin_cpu_supports where gcc is on the path, else x86_v4_cpuid.py.
x86_v4_runs() {
  local flags f dir
  case $(uname -s) in
    MINGW* | MSYS* | CYGWIN*)
      dir=$(mktemp -d)
      printf '%s\n' 'int main(void) { __builtin_cpu_init(); return !(' \
        '__builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512dq") &&' \
        '__builtin_cpu_supports("avx512cd") && __builtin_cpu_supports("avx512bw") &&' \
        '__builtin_cpu_supports("avx512vl") && __builtin_cpu_supports("avx512vbmi2")); }' > "$dir/v4.c"
      if command -v gcc > /dev/null && gcc -o "$dir/v4.exe" "$dir/v4.c" 2> /dev/null; then
        echo "x86_v4_runs: gcc's __builtin_cpu_supports" >&2
        "$dir/v4.exe"
        case $? in 0) echo yes ;; 1) echo no ;; *) echo unknown ;; esac
      else
        echo "x86_v4_runs: CPUID (x86_v4_cpuid.py)" >&2
        python "$(dirname "${BASH_SOURCE[0]}")/x86_v4_cpuid.py" 2> /dev/null
        case $? in 0) echo yes ;; 1) echo no ;; *) echo unknown ;; esac
      fi
      rm -rf "$dir"
      return
      ;;
  esac
  if [ -r /proc/cpuinfo ] && grep -q "^flags" /proc/cpuinfo; then
    flags=$(grep -m1 "^flags" /proc/cpuinfo)
    for f in avx512f avx512dq avx512cd avx512bw avx512vl; do
      echo "$flags" | grep -qw "$f" || { echo no; return; }
    done
    if echo "$flags" | grep -qwE "avx512_?vbmi2"; then echo yes; else echo no; fi
  elif [ "$(uname -s)" = Darwin ]; then
    if [ "$(sysctl -n hw.optional.avx512f 2>/dev/null)" != 1 ]; then
      echo no
    elif sysctl -n machdep.cpu.leaf7_features 2>/dev/null | grep -qw AVX512VBMI2; then
      echo yes
    else
      echo unknown
    fi
  else
    echo unknown
  fi
}

# x86_v4_expect <id of the double-precision variant below x86_64_v4>
# Sets, from x86_v4_runs:
#   V4RUNS  yes, no or unknown
#   DEF64   the variant double precision gets on this CPU, an array of the
#           option of test_simd_variants: --expect-default-f64=AVX/x86_64_v4
#           where the CPU runs x86_64_v4, else of the variant named; empty
#           (no expectation) if the system does not say
#   SKIP    an extended regular expression of the tests the CPU may skip:
#           those of variant 3 (x86_64_v4) and test_fused_rounding of
#           x86_64_v4 where it does not run it, else none (it matches no
#           ctest line)
# shellcheck disable=SC2034 # V4RUNS, DEF64 and SKIP are the caller's
x86_v4_expect() {
  V4RUNS=$(x86_v4_runs)
  case $V4RUNS in
    yes) DEF64=(--expect-default-f64=AVX/x86_64_v4) SKIP="^$" ;;
    no) DEF64=(--expect-default-f64="$1") SKIP="_variant3 |test_fused_rounding_[a-z]+_x86_64_v4 " ;;
    *)
      echo "::notice::the system does not list the CPU's AVX-512 features: the default variant of double is not checked"
      DEF64=() SKIP="_variant3 |test_fused_rounding_[a-z]+_x86_64_v4 " ;;
  esac
  echo "this CPU runs x86_64_v4: $V4RUNS"
}
