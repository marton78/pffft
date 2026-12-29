/* The C++ program of the link with link-time optimisation of the library's
   own objects (check_lto_link.cmake): through pffft.hpp, whose declarations
   of the C functions must name the types the library's own do. */
#include "pffft.hpp"

int main()
{
  int failed = 0;
#ifdef PFFFT_ENABLE_FLOAT
  {
    pffft::Fft<float>                         fft(64);
    pffft::AlignedVector<float>               x = fft.valueVector();
    pffft::AlignedVector<std::complex<float>> X = fft.spectrumVector();
    for (int i = 0; i < 64; ++i) x[i] = float(i);
    fft.forward(x, X);
    fft.inverse(X, x);
    failed |= !fft.isValid();
  }
#endif

#ifdef PFFFT_ENABLE_DOUBLE
  {
    pffft::Fft<std::complex<double>>           fft(64);
    pffft::AlignedVector<std::complex<double>> x = fft.valueVector();
    pffft::AlignedVector<std::complex<double>> X = fft.spectrumVector();
    fft.forward(x, X);
    fft.inverse(X, x);
    failed |= !fft.isValid();
  }
#endif
  return failed;
}
