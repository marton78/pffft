/* Two definitions of the setup under one name, one per object
   (fixture_odr_b.cpp), as two copies of the kernel would have if a type of
   theirs were not in an unnamed namespace: a link with link-time
   optimisation and -Werror=odr must fail on it. (A union of the same name
   in two C objects: fixture_mismatch_a.c.) */
struct PFFFT_Setup
{
  int    N;
  float* data;
};

extern "C" int pffft_fixture_odr_a(void* p)
{
  PFFFT_Setup* s = static_cast<PFFFT_Setup*>(p);
  return s->N + static_cast<int>(s->data[0]);
}
