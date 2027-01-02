/* A table of unions defined in one object and declared with another union
   of the same name in a second (fixture_mismatch_b.c), as two copies of C
   code would if their lane unions differed: a link with link-time
   optimisation and -Werror=lto-type-mismatch must fail on it. */
union pffft_fixture_v4sf_union {
  float f[4];
  int i[4];
};

union pffft_fixture_v4sf_union pffft_fixture_lanes[2];

int pffft_fixture_mismatch_a(void)
{
  return pffft_fixture_lanes[0].i[0];
}
