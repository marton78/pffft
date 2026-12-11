# shellcheck shell=bash
# Shell functions of the CI jobs that test runtime SIMD dispatch under
# qemu-user (.github/workflows/c-cpp.yml). A step sources them:
#
#   . .github/scripts/qemu-dispatch.sh
#
# They set no shell options. A check that fails prints a GitHub error
# annotation and exits.
#
# variables of the step:
#   QEMU    the emulator and its options, expanded unquoted, e.g.
#           "qemu-arm -L /usr/arm-linux-gnueabihf"; empty: run natively
#   CROSS   an array of cmake options for every configuration, e.g. the
#           cross toolchain (dispatch_configure)
#   BUILD_TYPE, NO_BENCH_FFTS, TESTS_ONLY   the workflow's

# dispatch_configure <build dir> <report for PFFFT> [<cmake option>...]
# Configures the tests in <build dir>, the output also in <build dir>.log,
# and expects the report "Runtime SIMD dispatch for PFFFT: <report>" (the
# start of its text).
dispatch_configure() {
  # shellcheck disable=SC2086 # the workflow's option lists split into options
  cmake -S . -B "$1" -DCMAKE_BUILD_TYPE=$BUILD_TYPE $NO_BENCH_FFTS $TESTS_ONLY "${CROSS[@]}" "${@:3}" | tee "$1.log"
  expect_dispatch "$1" PFFFT "$2"
}

# expect_dispatch <build dir> <PFFFT|PFDSP> <report> [<error>]
# Expects "Runtime SIMD dispatch for <library>: <report>" in <build dir>.log.
expect_dispatch() {
  # shellcheck disable=SC2016 # $3 does expand: the quotes are inside "${...}"
  grep -qF "Runtime SIMD dispatch for $2: $3" "$1.log" \
    || { echo "::error::${4:-$1: expected '$3' for $2}"; exit 1; }
}

# on_cpu <qemu CPU model> <error> <program> [<argument>...]
# Runs the program under $QEMU on the CPU model.
on_cpu() {
  QEMU_CPU="$1" $QEMU "${@:3}" || { echo "::error::$2"; exit 1; }
}

# on_cpu_quiet <qemu CPU model> <log> <error> <program> [<argument>...]
# The same with the output in <log>, whose end it prints if the program fails.
on_cpu_quiet() {
  QEMU_CPU="$1" $QEMU "${@:4}" > "$2" 2>&1 || { tail -30 "$2"; echo "::error::$3"; exit 1; }
}

# check_variants <build dir> <qemu CPU model> [<option of test_simd_variants>...]
# The CPU features the build detects on the CPU model (test_cpu_features),
# then the SIMD variants it has and chooses there (test_simd_variants).
check_variants() {
  on_cpu "$2" "test_cpu_features under -cpu $2" "$1/tests/test_cpu_features"
  on_cpu "$2" "$1 -cpu $2: wrong variant" "$1/tests/test_simd_variants" "${@:3}"
}

# ctest_on_cpu <build dir> <qemu CPU model>
# Every test of the build on the CPU model, through the emulator that the
# build's CMAKE_CROSSCOMPILING_EMULATOR names.
ctest_on_cpu() {
  QEMU_CPU="$2" ctest --test-dir "$1" --output-on-failure --parallel 4 \
    || { echo "::error::$1: ctest under -cpu $2"; exit 1; }
}
