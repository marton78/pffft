// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief `AlignedMemory`: an object that owns a block of aligned memory and frees it at its end.

The block comes from a function of the library, `pffft_aligned_malloc()` or, for double,
`pffftd_aligned_malloc()`. It is aligned to 64 bytes, which is enough for the vectors of every SIMD
backend. A setup keeps its twiddles in such a block (`setup.hpp`).

An `AlignedMemory` can be moved, but not copied. So a block always has one owner, whose destructor
frees it.

**Why not std::unique_ptr?** In a Debug build, GCC compiles the functions of `std::unique_ptr` as
weak symbols: if several objects have such a function, the linker keeps one of them for all. With
runtime dispatch, the library contains the same code several times, for different SIMD instructions.
The linker could then keep a function with instructions that the CPU does not have. So the copies
must not have weak symbols (`tests/check_variant_comdat.cmake`). For the same reason, code that
moves an `AlignedMemory` uses a cast instead of `std::move`:

    AlignedMemory b(static_cast<AlignedMemory&&>(a));
*/

#ifndef PFFFT_FFT_ALIGNED_MEMORY_HPP
#define PFFFT_FFT_ALIGNED_MEMORY_HPP

#include "../pffft_names.h"

#include <cstddef>

namespace {

/// Allocates memory that is aligned to 64 bytes.
/// @param bytes  the size
/// @returns the memory, or a null pointer if there is not enough
void* aligned_malloc(size_t bytes) { return PF_PUBLIC_NAME(aligned_malloc)(bytes); }

/// Frees memory from `aligned_malloc()`.
/// @param memory  the memory, or a null pointer. Then the function does nothing.
void aligned_free(void* memory) { PF_PUBLIC_NAME(aligned_free)(memory); }

/// A block of aligned memory. The object owns the block, or it is empty.
class AlignedMemory
{
public:
  /// Allocates a block. If there is not enough memory, the object is empty.
  /// @param bytes  the size
  explicit AlignedMemory(size_t bytes) : memory(aligned_malloc(bytes)) {}

  AlignedMemory(const AlignedMemory&)            = delete;
  AlignedMemory& operator=(const AlignedMemory&) = delete;

  /// Takes over the block of another object.
  /// @param other  the other object. It is empty afterwards.
  AlignedMemory(AlignedMemory&& other) noexcept : memory(other.memory) { other.memory = nullptr; }

  AlignedMemory& operator=(AlignedMemory&&) = delete;

  /// Frees the block.
  ~AlignedMemory() { aligned_free(memory); }

  /// Says whether the object has a block.
  /// @returns false if the object is empty
  explicit operator bool() const { return memory != nullptr; }

  /// Gives access to the block. The pointer has no type, so the caller casts it to the type of the
  /// elements.
  /// @returns the start of the block, or a null pointer if the object is empty
  void* get() const { return memory; }

private:
  /// The block, or a null pointer.
  void* memory;
};

}  // namespace

#endif  // PFFFT_FFT_ALIGNED_MEMORY_HPP
