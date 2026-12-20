/* The variant's object of the externally mergeable template fixture
   (fixture_template.hpp). A real variant's object is compiled with other
   instructions; the check reads the symbols, which do not depend on them. */
#include "fixture_template.hpp"

extern "C" float pffft_fixture_variant_energy(const float* x, int n)
{
  return pffft_fixture_scale(x, n);
}
