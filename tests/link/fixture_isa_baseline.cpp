/* The baseline's object of the externally mergeable template fixture
   (fixture_template.hpp). */
#include "fixture_template.hpp"

extern "C" float pffft_fixture_baseline_energy(const float* x, int n)
{
  return pffft_fixture_scale(x, n);
}
