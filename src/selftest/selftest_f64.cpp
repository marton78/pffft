/* The self-test of the SIMD operations (selftest/selftest_simd.hpp) of the copy f64,
   in an object of its own: a program that links the static library gets it only
   if it calls the self-test. Compile it like pffft_double.cpp, with the same flags and
   definitions. */
#define PFFFT_VALIDATE_ONLY
#include "../pffft_double.cpp"
