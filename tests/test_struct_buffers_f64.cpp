/* test_struct_buffers_f32.cpp for double precision */

#include <cmath>
#include <complex> /* the outputs that are arrays of std::complex */
#ifdef TEST_STRUCT_BUFFERS_UNITY
#  include "pffft_f64.cpp"
#else
#  include "pffft_double.h"
#endif

#include <stdio.h>
#include <string.h>

#include "test_struct_buffers_prelude.h"

#define SB_R double
#define SB_API(name) pffftd_##name
#define SB_SETUP PFFFTD_Setup
#define SB_NAME(name) name##_f64
#define SB_PREC_NAME "double"
#include "test_struct_buffers_impl.h"

int test_struct_buffers_double(void) {
  return sb_run_f64();
}
