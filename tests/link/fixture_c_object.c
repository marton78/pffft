/* The C object of the C++ runtime fixture (fixture_cxx_runtime.cpp). */
float *pffft_fixture_cxx_alloc(int n);
void pffft_fixture_cxx_free(float *p);

float pffft_fixture_c_first(int n)
{
  float *x = pffft_fixture_cxx_alloc(n);
  float r;
  x[0] = (float)n;
  r = x[0];
  pffft_fixture_cxx_free(x);
  return r;
}
