/* The other definition of the setup (fixture_odr_a.cpp). */
struct PFFFT_Setup
{
  int     N;
  int     Ncvec;
  double* data;
};

extern "C" int pffft_fixture_odr_b(void* p)
{
  PFFFT_Setup* s = static_cast<PFFFT_Setup*>(p);
  return s->N + s->Ncvec + static_cast<int>(s->data[0]);
}
