/* The program of the link with link-time optimisation of the library's
   own objects (check_lto_link.cmake): calls each precision built. */
#ifdef PFFFT_ENABLE_FLOAT
#include "pffft.h"
#endif
#ifdef PFFFT_ENABLE_DOUBLE
#include "pffft_double.h"
#endif

int main(void)
{
  int failed = 0;
#ifdef PFFFT_ENABLE_FLOAT
  {
    PFFFT_Setup *s = pffft_new_setup(64, PFFFT_REAL);
    failed |= !s;
    if (s)
      pffft_destroy_setup(s);
  }
#endif
#ifdef PFFFT_ENABLE_DOUBLE
  {
    PFFFTD_Setup *s = pffftd_new_setup(64, PFFFT_COMPLEX);
    failed |= !s;
    if (s)
      pffftd_destroy_setup(s);
  }
#endif
  return failed;
}
