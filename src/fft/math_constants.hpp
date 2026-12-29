// The constants M_PI, M_SQRT2 and M_SQRT1_2. math.h has them as an extension of C++, which a
// compiler can turn off. This file defines those that math.h lacks.
//
// License: see pffft_priv_impl.hpp.

#ifndef PFFFT_FFT_MATH_CONSTANTS_HPP
#define PFFFT_FFT_MATH_CONSTANTS_HPP

#include <cmath>  // IWYU pragma: keep

#ifndef M_PI
#  define M_PI 3.14159265358979323846
#endif

#ifndef M_SQRT2
#  define M_SQRT2 1.41421356237309504880
#endif

#ifndef M_SQRT1_2
#  define M_SQRT1_2 0.707106781186547524400844362104849039
#endif

#endif  // PFFFT_FFT_MATH_CONSTANTS_HPP
