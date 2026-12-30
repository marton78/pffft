// Copyright (c) 2026 Marton Danoczy
// SPDX-License-Identifier: NCL

/**
@file
@brief The type `Direction`, forward or backward, and the sign of a transform in this direction.
*/

#ifndef PFFFT_FFT_DIRECTION_HPP
#define PFFFT_FFT_DIRECTION_HPP

#include "pffft_types.h"  // IWYU pragma: export (the values of Direction)

namespace {
/// The direction of a transform: `PFFFT_FORWARD` or `PFFFT_BACKWARD`. `pffft_direction_t` is the
/// name of the type in the C interface. The templates call their parameter of this type `D`.
using Direction = pffft_direction_t;

/// The sign of a transform: the sign in the exponent of the Fourier sum, and so of the angles of
/// its twiddles.
/// @param direction  forward or backward
/// @returns -1 for the forward transform, +1 for the backward one
///
/// The function computes the sign from the values of the enum, 0 and 1. With a conditional
/// expression instead, the compilers make the drivers of the passes longer.
constexpr int sign_of(Direction direction) { return 2 * int(direction) - 1; }

static_assert(sign_of(PFFFT_FORWARD) == -1 && sign_of(PFFFT_BACKWARD) == +1, "the signs");
}  // namespace

#endif  // PFFFT_FFT_DIRECTION_HPP
