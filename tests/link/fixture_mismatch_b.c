/* The other union under the same name (fixture_mismatch_a.c). */
union pffft_fixture_v4sf_union {
  double f[4];
  long long i[4];
};

extern union pffft_fixture_v4sf_union pffft_fixture_lanes[2];

int pffft_fixture_mismatch_b(void)
{
  return (int)pffft_fixture_lanes[1].i[3];
}
