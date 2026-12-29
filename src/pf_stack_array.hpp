// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief The macro `PF_STACK_ARRAY`: an array on the stack whose size is known at run time only.

`PF_STACK_ARRAY(T, name, n, max_n, align)` puts an array of `n` objects of `T` on the stack and
declares `name`, a pointer to the array. C++ has no arrays of variable length. So the macro uses a
builtin function that GCC, Clang and clang-cl have. The transforms use the macro for their work
array if the caller gives none (`fft/transform.hpp`).

`max_n` and `align` must be constants:

- `max_n` is the largest `n` that the caller passes. The compiler checks that an array of `max_n`
  objects fits the address space. An assert checks `n <= max_n`. Without asserts, the compiler
  relies on `n <= max_n`, so a larger `n` is undefined behaviour.
- `align` is the alignment of the array in bytes, at least the alignment of `T`.

The caller names `T` and `align`. A template that deduced them would lose the attributes of the
type, such as a smaller alignment.

Rules for the use:

- `T` must be a type that needs no constructor, because the macro does not initialise the objects.
- The macro must stand in the outermost block of a function. The array may be used until the end of
  its block only, but its memory may stay taken until the function returns. In a loop, each turn
  would take more of the stack.
- The function must never be inlined, because its caller may have a loop.
- An array that is larger than the rest of the stack crashes the program.
*/

#ifndef PF_STACK_ARRAY_H
#define PF_STACK_ARRAY_H

#include "pffft_config.h"

#include <cassert>
#include <cstddef>
#include <cstdint>

namespace {
/// Computes the size of an array, and tells the compiler how large the array can be.
///
/// @tparam Size  the size of an object in bytes
/// @tparam MaxN  the largest number of objects
/// @param n      the number of objects, at most `MaxN`
/// @returns `n * Size`, the size of the array in bytes
template <size_t Size, size_t MaxN>
constexpr ALWAYS_INLINE(size_t) stack_array_bytes(size_t n)
{
  static_assert(MaxN <= PTRDIFF_MAX / Size, "the largest array does not fit the address space");
  assert(n <= MaxN);
  // The caller often has n as an int. This line tells the compiler that the int is not negative, so
  // the compiler does not have to extend its sign.
  if (n > MaxN) __builtin_unreachable();
  return n * Size;
}
}  // namespace

#define PF_STACK_ARRAY(T, name, n, max_n, align)                                               \
  static_assert((align) >= alignof(T) && ((align) & ((align) - 1)) == 0, "a wrong alignment"); \
  T* const name = static_cast<T*>(                                                             \
      __builtin_alloca_with_align(stack_array_bytes<sizeof(T), (max_n)>(n), 8 * (align)))

#endif
