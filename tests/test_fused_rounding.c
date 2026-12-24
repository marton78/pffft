/* The rounding of the multiply-adds of a SIMD backend (src/simd/pf_ops.h): VMADD and VMSUB, and
   YFMADD, YFMSUB and YFNMADD of the 256-bit kernels. The backends that use FMA instructions
   promise one rounding, of the final result. The self-test of the operations calculates with small
   integers, which are exact with two roundings too.

   This program tests one precision, with the flags of the baseline or of one SIMD variant:
   - test_fused_rounding_ops.cpp has the operations. It is compiled with these flags.
   - test_fused_rounding_eight.cpp has those of the eight-lane backend, if the flags target one.
   - This file is compiled without the flags of the variant, and skips the test (exit code 77) if
     the CPU cannot run the variant. FUSED_ROUNDING_REQUIRES has the CPU features that the variant
     needs. */
#ifdef FUSED_ROUNDING_REQUIRES
#  define PF_CPU_FEATURES_ARM_DETECT
#  define PF_CPU_FEATURES_RISCV_DETECT
#  define PF_CPU_FEATURES_PPC_DETECT
#  include "pf_cpu_features.h"
#endif

#include <stdio.h>

int fused_rounding_errors(void);
int fused_rounding_errors_eight(void);

int main(void)
{
  int errors;
#ifdef FUSED_ROUNDING_REQUIRES
#  if defined(PF_CPU_DETECTS)
  const unsigned required = FUSED_ROUNDING_REQUIRES;
  if ((pf_cpu_features() & required) != required)
#  endif
  {
    /* not printf(): the C library of Windows defines it inline, and the linker may take the copy
       that was compiled with the flags of the variant */
    puts("SKIPPED: this CPU cannot run the variant");
    return 77;
  }
#endif
  errors = fused_rounding_errors() + fused_rounding_errors_eight();
  printf("%s\n", errors ? "FAILED" : "all tests passed");
  return errors ? 1 : 0;
}
