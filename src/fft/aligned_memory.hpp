// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

// AlignedMemory: owns a block of the library's aligned memory.
//
// Such a block is aligned for the vectors of every backend. An AlignedMemory allocates it, and
// frees it in the destructor. It can be moved, but not copied. The twiddles of a setup are in one.
//
// std::unique_ptr is no alternative: GCC compiles its functions in a Debug build as weak ones, and
// the copies of a build that dispatches must not have any (tests/check_variant_comdat.cmake). For
// the same reason, code that moves an AlignedMemory uses a cast instead of std::move:
//   AlignedMemory b(static_cast<AlignedMemory&&>(a));

#ifndef PFFFT_FFT_ALIGNED_MEMORY_HPP
#define PFFFT_FFT_ALIGNED_MEMORY_HPP

#include "../pffft_names.h"

#include <cstddef>

namespace {

// Allocates aligned memory. The result is a null pointer if there is no memory.
void* aligned_malloc(size_t bytes) { return PF_PUBLIC_NAME(aligned_malloc)(bytes); }

// Frees the memory of aligned_malloc. A null pointer is allowed.
void aligned_free(void* memory) { PF_PUBLIC_NAME(aligned_free)(memory); }

class AlignedMemory
{
public:
  // If there is no memory, the object is empty, and the conversion to bool gives false.
  explicit AlignedMemory(size_t bytes) : memory(aligned_malloc(bytes)) {}

  AlignedMemory(const AlignedMemory&)            = delete;
  AlignedMemory& operator=(const AlignedMemory&) = delete;

  // `other` is empty after a move.
  AlignedMemory(AlignedMemory&& other) noexcept : memory(other.memory) { other.memory = nullptr; }

  AlignedMemory& operator=(AlignedMemory&&) = delete;

  ~AlignedMemory() { aligned_free(memory); }

  explicit operator bool() const { return memory != nullptr; }

  // The block, without a type. The caller casts it to the type of its elements.
  void* get() const { return memory; }

private:
  void* memory;
};

}  // namespace

#endif  // PFFFT_FFT_ALIGNED_MEMORY_HPP
