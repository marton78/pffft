/* The variant's copy of the duplicated function (fixture_dup_baseline.c). */
float pffft_fixture_variant_twice(float x)
{
  return 2.0f * x;
}

float pffft_fixture_variant_triple(float x)
{
  return pffft_fixture_variant_twice(x) + x;
}
