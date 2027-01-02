# check_no_self_test.cmake: a program that links the static library, and does
# not call the self-test of the SIMD operations, must not contain it. The
# self-test has objects of its own (src/selftest/selftest_f32.cpp and the like): the
# linker takes them only if something refers to them, also without
# -ffunction-sections and --gc-sections.
#
# Looks for a message of the self-test (src/selftest/selftest_simd.hpp) in the file
# PROGRAM: this needs no tool that reads the format, and no symbols.
#   cmake -DPROGRAM=<executable> -P check_no_self_test.cmake
file(STRINGS "${PROGRAM}" found NO_HEX_CONVERSION REGEX "the self-test was compiled for")
if (found)
  message(FATAL_ERROR "${PROGRAM} contains the self-test: an object that every program links refers to it")
endif()
message("${PROGRAM}: no self-test")
