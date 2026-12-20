/* Calls both objects of the conflicting-definition fixture
   (fixture_odr_a.cpp, fixture_odr_b.cpp), so that the link keeps both. */
int pffft_fixture_odr_a(void *p);
int pffft_fixture_odr_b(void *p);

int main(int argc, char **argv)
{
  (void)argv;
  if (argc > 1000)
    return pffft_fixture_odr_a(0) + pffft_fixture_odr_b(0);
  return 0;
}
