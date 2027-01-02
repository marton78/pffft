/* Calls both objects of the mismatched-declaration fixture
   (fixture_mismatch_a.c, fixture_mismatch_b.c). */
int pffft_fixture_mismatch_a(void);
int pffft_fixture_mismatch_b(void);

int main(int argc, char **argv)
{
  (void)argv;
  if (argc > 1000)
    return pffft_fixture_mismatch_a() + pffft_fixture_mismatch_b();
  return 0;
}
