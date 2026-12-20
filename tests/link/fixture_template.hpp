/* A function template that two objects instantiate, as a C++ copy of a
   kernel would: the compiler keeps the instance out of line in each object
   as a weak (ELF, Mach-O) or COMDAT (COFF) definition, and the linker keeps
   one of them for both. Compiled with other instructions in the variant's
   object, whichever copy the linker takes runs in both, so the check of the
   variant's objects (check_variant_comdat.cmake) must fail on it. */
#ifndef PFFFT_FIXTURE_TEMPLATE_HPP
#define PFFFT_FIXTURE_TEMPLATE_HPP

#if defined(_MSC_VER) && !defined(__clang__)
#  define PFFFT_FIXTURE_NOINLINE __declspec(noinline)
#else
#  define PFFFT_FIXTURE_NOINLINE __attribute__((noinline))
#endif

template <class T>
PFFFT_FIXTURE_NOINLINE T pffft_fixture_scale(const T* x, int n)
{
  T s = 0;
  for (int i = 0; i < n; ++i) s += x[i] * x[i];
  return s;
}

#endif
