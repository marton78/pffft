/* pffft compiled together with callers whose buffers are members of their
   own structs or arrays of them. pffft reads and writes the buffers through
   pointers to its vector types, some of which are structs, and single lanes
   through a union. Without the attribute may_alias on these types, GCC (12 to
   16) concludes that pffft touches none of the callers' objects: it removes a
   caller's copy into an input as a dead store, and reads an output's old
   values after the call (src/simd/pf_may_alias.h).

   The library's sources are compiled into the test, without SIMD or with
   the build's backend (tests/CMakeLists.txt): with
   TEST_STRUCT_BUFFERS_UNITY included in this file and in
   test_struct_buffers_double.cpp (a unity build), otherwise as sources of
   their own, which CMake builds with GCC's link-time optimisation. Both
   are wrong only in an optimised build. Both are C++ (the test as well,
   in the unity build), with the C sources of the library on their own.
   test_struct_buffers_c.c has the callers in C. */

#include <cmath>
#include <complex> /* the outputs that are arrays of std::complex */
#ifdef TEST_STRUCT_BUFFERS_UNITY
#  include "pffft_f32.cpp" /* pffft_f64.cpp is in test_struct_buffers_double.cpp */
#else
#  include "pffft.h"
#endif

#include <stdio.h>
#include <string.h>

#include "test_struct_buffers_prelude.h"

#define SB_R float
#define SB_API(name) pffft_##name
#define SB_SETUP PFFFT_Setup
#define SB_NAME(name) name##_f32
#define SB_PREC_NAME "float"
#include "test_struct_buffers_impl.h"

int test_struct_buffers_double(void); /* test_struct_buffers_double.cpp */

int main(void) {
  int errors = sb_run_f32() + test_struct_buffers_double();
  printf("%s\n", errors ? "FAILED" : "passed");
  return errors != 0;
}
