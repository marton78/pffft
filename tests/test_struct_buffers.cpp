/* pffft compiled together with callers whose buffers are members of their
   own structs or arrays of them. The backends whose vector is a struct (the
   four-lane scalar code; double precision with SSE2, NEON and WebAssembly
   SIMD) read and write the buffers through pointers to it, and before their
   types got GCC's may_alias attribute, GCC 12 to 16 concluded that pffft
   touched none of the callers' objects: it removed a caller's copy into an
   input as a dead store, and read an output's old values after the call.
   Every backend reads and writes single lanes of the buffers through its
   v4sf_union, which had the attribute on those backends only: without
   it, GCC read the old values of those lanes back, from arrays of
   std::complex too, and even after a call it did not inline (the cases
   "lanes" in test_struct_buffers_impl.h).

   The library's sources are compiled into the test, without SIMD or with
   the build's backend (tests/CMakeLists.txt): with
   TEST_STRUCT_BUFFERS_UNITY included in this file and in
   test_struct_buffers_double.cpp (a unity build), otherwise as sources of
   their own, which CMake builds with GCC's link-time optimisation. Both
   are wrong only in an optimised build. Both are C++ (the test as well,
   in the unity build), with pffft_common.c, which is C, on its own. */

#include <cmath>
#include <complex> /* the outputs that are arrays of std::complex */
#ifdef TEST_STRUCT_BUFFERS_UNITY
#  include "pffft.cpp" /* pffft_double.cpp is in test_struct_buffers_double.cpp */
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
