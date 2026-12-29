/* The self-test of the SIMD operations (selftest/selftest_simd.hpp) of the copy f32,
   in an object of its own: a program that links the static library gets it only
   if it calls the self-test. Compile it like pffft_f32.cpp, with the same flags and
   definitions. */
#define PFFFT_VALIDATE_ONLY
#include "../pffft_f32.cpp"
