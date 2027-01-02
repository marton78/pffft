// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// SPDX-License-Identifier: NCL

/**
@file
@brief `PF_MAY_ALIAS`, an attribute for types: a pointer to such a type may point to data of any
other type.

**The problem.** pffft reads and writes the arrays of its callers through pointers to `Vec`, and
through pointers to `Union` for single lanes. In some backends, `Vec` is a struct. `Union` is always
a union. The aliasing rules of C and C++ then allow the compiler to assume that such an access
touches no object of another struct type. But an array of the caller can be a member of a struct, or
an array of `std::complex<float>`, `float _Complex` or structs `{re, im}`.

**What goes wrong without the attribute.** GCC uses the assumption if it compiles pffft together
with the caller, for example in one translation unit or with link-time optimization (LTO). GCC then
removes the code of the caller that writes the input, because nothing seems to read the input. And
after the call, the caller reads old values of the output. If pffft writes a lane through the union,
this happens even across a call that GCC does not inline, because GCC records what the called
function stores.

**The solution.** With the attribute, an access can touch data of every type, like an access through
a pointer to char. These types have the attribute:

- `Union`, in every backend;
- `Vec`, where it is a struct: the scalar code with four lanes, and double with SSE2, NEON and
  WebAssembly SIMD.

The other backends use vector types of the compiler as `Vec`. An access through such a type may
touch arrays of its scalar type anyway. So whole vectors need nothing there.
*/

#ifndef PF_MAY_ALIAS_H
#define PF_MAY_ALIAS_H

/// The attribute `may_alias` of GCC and Clang.
#define PF_MAY_ALIAS __attribute__((__may_alias__))

#endif
