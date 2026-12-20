/* A C++ object that needs the C++ runtime (operator new and delete), in a
   library otherwise of C: the check of the runtime references
   (check_runtime_refs.cmake) must fail on it. The memory leaves the
   functions, so that the compiler cannot elide the allocation. */
extern "C" float *pffft_fixture_cxx_alloc(int n)
{
  return new float[n];
}

extern "C" void pffft_fixture_cxx_free(float *p)
{
  delete[] p;
}
