/* A function that the baseline's object and the variant's object
   (fixture_dup_variant.c) both define under one name: which of them a
   program gets depends on the order and the members the linker takes, so
   the check of the variant's objects (check_variant_comdat.cmake) must fail
   on it. */
float pffft_fixture_variant_twice(float x)
{
  return x + x;
}

float pffft_fixture_baseline_triple(float x)
{
  return pffft_fixture_variant_twice(x) + x;
}
