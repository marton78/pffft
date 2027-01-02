/* benchmarks/code_size/simd.c -- prints the SIMD instructions that a build of
 * pffft uses on this CPU, for code_size.py. Every version of pffft has these
 * functions.
 */
#include <stdio.h>

#include <pffft/pffft.h>
#ifdef FFT_F64
#include <pffft/pffft_double.h>
#endif

int main(void)
{
  printf("%s", pffft_simd_arch());
#ifdef FFT_F64
  printf(" %s", pffftd_simd_arch());
#endif
  printf("\n");
  return 0;
}
