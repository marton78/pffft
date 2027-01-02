// Copyright (c) 2026 Marton Danoczy
// SPDX-License-Identifier: NCL

/**
@file
@brief The self-test of the SIMD operations, double precision, as an object of its own.

A program that links the static library gets this object only if it calls the self-test. The test is
in selftest_simd.hpp. The build compiles this file like pffft_f64.cpp, with the same flags and
definitions.
*/

#define PFFFT_VALIDATE_ONLY
#include "../pffft_f64.cpp"
