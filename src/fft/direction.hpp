// The direction of a transform as a type of the C++ code, and its sign.
//
// License: see pffft_priv_impl.hpp.

#ifndef PFFFT_FFT_DIRECTION_HPP
#define PFFFT_FFT_DIRECTION_HPP

#include "pffft_types.h"  // IWYU pragma: export (the values of Direction)

namespace {
// The direction of a transform: PFFFT_FORWARD or PFFFT_BACKWARD. pffft_direction_t is the
// name of the type in the C interface. The templates call their parameter of this type D.
using Direction = pffft_direction_t;

// The sign of a transform in this direction, which is that of the exponent of its twiddles: -1
// forward, +1 backward. It is not a conditional expression, because the compilers make the drivers
// of the passes longer then.
constexpr int sign_of(Direction direction) { return 2 * int(direction) - 1; }

static_assert(sign_of(PFFFT_FORWARD) == -1 && sign_of(PFFFT_BACKWARD) == +1, "the signs");
}  // namespace

#endif  // PFFFT_FFT_DIRECTION_HPP
