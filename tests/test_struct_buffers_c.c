/* The cases of test_struct_buffers_f32.cpp from callers in C, but those with
   std::complex: C code calls pffft's C++ kernels. Both precisions are in this
   file. CMake builds it only with GCC's link-time optimisation, which
   compiles the C callers and the C++ kernels together (a unity build cannot
   mix the two languages). */

#include "pffft.h"
#include "pffft_double.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

#include "test_struct_buffers_prelude.h"

#define SB_R float
#define SB_API(name) pffft_##name
#define SB_SETUP PFFFT_Setup
#define SB_NAME(name) name##_f32
#define SB_PREC_NAME "float"
#include "test_struct_buffers_impl.h"
#undef SB_R
#undef SB_API
#undef SB_SETUP
#undef SB_NAME
#undef SB_PREC_NAME

#define SB_R double
#define SB_API(name) pffftd_##name
#define SB_SETUP PFFFTD_Setup
#define SB_NAME(name) name##_f64
#define SB_PREC_NAME "double"
#include "test_struct_buffers_impl.h"

int main(void) {
  int errors = sb_run_f32() + sb_run_f64();
  printf("%s\n", errors ? "FAILED" : "passed");
  return errors != 0;
}
