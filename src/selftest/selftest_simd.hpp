// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief The self-test of the SIMD operations: the macros of `src/simd/pf_ops.h`, such as VADD,
INTERLEAVE2 and VTRANSPOSE4. It does not test the transforms.

This file defines the functions `PF_VALIDATE_NAME(simd)` and `PF_VALIDATE_NAME(simd_ex)` for one
copy of the code. `src/pffft_names.h` says what names they have. In a build without runtime
dispatch, `simd_ex` for float is `validate_pffft_simd_ex()`.

The self-test of a copy is a translation unit of its own, such as `src/selftest/selftest_f32.cpp`.
The compiler takes the same flags and definitions as for the transforms of the copy. Nothing in the
other objects of the library refers to the self-test. So if a program links the static library, the
linker adds the self-test only if the program calls one of its functions. `tests/link` tests this.
*/

#ifndef PFFFT_SELFTEST_SELFTEST_SIMD_HPP
#define PFFFT_SELFTEST_SELFTEST_SIMD_HPP

#include "../fft/layout.hpp"
#include "../pffft_config.h"
#include "../pffft_names.h"
#include "../simd/pf_backend.h"
#include "pffft_types.h"
#include "selftest_ops.hpp"

#include <math.h>
#include <cassert>
#include <cstdio>
#include <cstring>

/// `SELF_TEST_API` stands before the functions of the self-test that other files call. With one
/// copy for each precision, a shared library exports them. With several copies, the library exports
/// the functions of `src/dispatch/pffft_dispatch_impl.h` instead.
#ifdef PFFFT_DISPATCH
#  define SELF_TEST_API PF_EXTERN_C
#else
#  define SELF_TEST_API extern "C" PFFFT_EXPORT
#endif

#if !defined(PFFFT_DISPATCH) && PFFFT_HIDDEN_ALIASES
// The function of the transforms that returns the name of their backend. It is in the object of the
// transforms. In a build without runtime dispatch, the library exports the function. A shared
// library for ELF calls it by a second, hidden name (`src/pffft_f32.cpp`).
extern "C" PFFFT_HIDDEN const char* PF_VNAME(priv_simd_arch)(void);

/// Says which backend the transforms of this copy have.
/// @returns  the name of the backend, as `VARCH`
static const char* transforms_arch() { return PF_VNAME(priv_simd_arch)(); }
#else
PF_EXTERN_C const char* PF_VNAME(simd_arch)(void);

static const char* transforms_arch() { return PF_VNAME(simd_arch)(); }
#endif

/// Compares the backend of the transforms with the backend of this file. If the two objects are
/// compiled with different flags, the backends can be different. Then the self-test would say
/// nothing about the transforms.
/// @returns  true if the backends are the same. Otherwise false, after a message on stderr.
static bool same_backend()
{
  if (strcmp(transforms_arch(), VARCH) == 0) return true;
  fprintf(stderr, "the self-test was compiled for %s, the transforms for %s\n", VARCH,
          transforms_arch());
  return false;
}

#if (SIMD_SZ == 4)

// The next three functions call the macros with several results, for unions. Each function writes
// to variables of the type Vec first. Some backends have a packed union, and a reference cannot
// point to a member of such a union.

/// INTERLEAVE2 for unions.
/// @param a, b    the inputs
/// @param lo, hi  the function writes the results to these unions
static void interleave2_u(MainLayout::Union a, MainLayout::Union b, MainLayout::Union* lo,
                          MainLayout::Union* hi)
{
  using Ops = MainLayout::Ops;
  MainLayout::Vec l, h;
  INTERLEAVE2(a.v, b.v, l, h);
  lo->v = l;
  hi->v = h;
}

/// UNINTERLEAVE2 for unions.
/// @param a, b       the inputs
/// @param even, odd  the function writes the results to these unions
static void uninterleave2_u(MainLayout::Union a, MainLayout::Union b, MainLayout::Union* even,
                            MainLayout::Union* odd)
{
  using Ops = MainLayout::Ops;
  MainLayout::Vec e, o;
  UNINTERLEAVE2(a.v, b.v, e, o);
  even->v = e;
  odd->v  = o;
}

/// VTRANSPOSE4 for unions.
/// @param a, b, c, d  the rows of the matrix. The function writes the transposed rows to them.
static void transpose4_u(MainLayout::Union* a, MainLayout::Union* b, MainLayout::Union* c,
                         MainLayout::Union* d)
{
  using Ops          = MainLayout::Ops;
  MainLayout::Vec r0 = a->v, r1 = b->v, r2 = c->v, r3 = d->v;
  VTRANSPOSE4(r0, r1, r2, r3);
  a->v = r0;
  b->v = r1;
  c->v = r2;
  d->v = r3;
}

/// Asserts that the lanes of the union v are f0, f1, f2 and f3.
#  define assertv4(v, f0, f1, f2, f3) \
    assert(v.f[0] == (f0) && v.f[1] == (f1) && v.f[2] == (f2) && v.f[3] == (f3))

/// Tests the macros with assertions, and prints their results on stdout. This test is shorter than
/// `simd_ex`. In a build without assertions (NDEBUG), it only prints.
SELF_TEST_API void PF_VALIDATE_NAME(simd)(void)
{
  using Ops               = MainLayout::Ops;
  Scalar            f[16] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15};
  MainLayout::Union a0, a1, a2, a3, t, u;
  memcpy(a0.f, f, 4 * sizeof(Scalar));
  memcpy(a1.f, f + 4, 4 * sizeof(Scalar));
  memcpy(a2.f, f + 8, 4 * sizeof(Scalar));
  memcpy(a3.f, f + 12, 4 * sizeof(Scalar));

  t   = a0;
  u   = a1;
  t.v = VZERO();
  printf("VZERO=[%2g %2g %2g %2g]\n", t.f[0], t.f[1], t.f[2], t.f[3]);
  assertv4(t, 0, 0, 0, 0);
  t.v = VADD(a1.v, a2.v);
  printf("VADD(4:7,8:11)=[%2g %2g %2g %2g]\n", t.f[0], t.f[1], t.f[2], t.f[3]);
  assertv4(t, 12, 14, 16, 18);
  t.v = VMUL(a1.v, a2.v);
  printf("VMUL(4:7,8:11)=[%2g %2g %2g %2g]\n", t.f[0], t.f[1], t.f[2], t.f[3]);
  assertv4(t, 32, 45, 60, 77);
  t.v = VMADD(a1.v, a2.v, a0.v);
  printf("VMADD(4:7,8:11,0:3)=[%2g %2g %2g %2g]\n", t.f[0], t.f[1], t.f[2], t.f[3]);
  assertv4(t, 32, 46, 62, 80);

  interleave2_u(a1, a2, &t, &u);
  printf("INTERLEAVE2(4:7,8:11)=[%2g %2g %2g %2g] [%2g %2g %2g %2g]\n", t.f[0], t.f[1], t.f[2],
         t.f[3], u.f[0], u.f[1], u.f[2], u.f[3]);
  assertv4(t, 4, 8, 5, 9);
  assertv4(u, 6, 10, 7, 11);
  uninterleave2_u(a1, a2, &t, &u);
  printf("UNINTERLEAVE2(4:7,8:11)=[%2g %2g %2g %2g] [%2g %2g %2g %2g]\n", t.f[0], t.f[1], t.f[2],
         t.f[3], u.f[0], u.f[1], u.f[2], u.f[3]);
  assertv4(t, 4, 6, 8, 10);
  assertv4(u, 5, 7, 9, 11);

  t.v = LD_PS1(f[15]);
  printf("LD_PS1(15)=[%2g %2g %2g %2g]\n", t.f[0], t.f[1], t.f[2], t.f[3]);
  assertv4(t, 15, 15, 15, 15);
  t.v = VSWAPHL(a1.v, a2.v);
  printf("VSWAPHL(4:7,8:11)=[%2g %2g %2g %2g]\n", t.f[0], t.f[1], t.f[2], t.f[3]);
  assertv4(t, 8, 9, 6, 7);
  transpose4_u(&a0, &a1, &a2, &a3);
  printf("VTRANSPOSE4(0:3,4:7,8:11,12:15)=[%2g %2g %2g %2g] [%2g %2g %2g %2g] [%2g %2g %2g %2g] "
         "[%2g %2g %2g %2g]\n",
         a0.f[0], a0.f[1], a0.f[2], a0.f[3], a1.f[0], a1.f[1], a1.f[2], a1.f[3], a2.f[0], a2.f[1],
         a2.f[2], a2.f[3], a3.f[0], a3.f[1], a3.f[2], a3.f[3]);
  assertv4(a0, 0, 4, 8, 12);
  assertv4(a1, 1, 5, 9, 13);
  assertv4(a2, 2, 6, 10, 14);
  assertv4(a3, 3, 7, 11, 15);
}

/// Compares one lane of a result with the expected value. If they differ by 0.01 or more, or if the
/// result is NaN, the function prints a message on stderr and counts an error.
/// @param result   the lane of the result
/// @param ref      the expected value
/// @param vartxt   the number of the lane as text, such as "[0]"
/// @param functxt  the name of the tested macro
/// @param numErrs  the counter of the errors
/// @param f        the source file of the call
/// @param lineNo   the line of the call
static void pffft_assert1(Scalar result, Scalar ref, const char* vartxt, const char* functxt,
                          int* numErrs, const char* f, int lineNo)
{
  // The cast to double chooses the function fabs(double) of the C library. fabs(float) is an inline
  // function of the C++ library. In a build without optimisation, the compiler puts it into the
  // object of each variant, and the linker keeps one of them for all. Then the baseline could run
  // instructions that its CPU does not have.
  if (!(fabs(double(result - ref)) < 0.01F)) {
    fprintf(stderr, "%s: assert for %s at %s(%d)\n  expected %f  value %f\n", functxt, vartxt, f,
            lineNo, ref, result);
    ++(*numErrs);
  }
}

/// Compares the four lanes of a result with the expected values, as `pffft_assert1()`.
/// @param v0, v1, v2, v3  the lanes of the result
/// @param a, b, c, d      the expected values
/// @param functxt, numErrs, f, lineNo  as in `pffft_assert1()`
static void pffft_assert4(Scalar v0, Scalar v1, Scalar v2, Scalar v3, Scalar a, Scalar b, Scalar c,
                          Scalar d, const char* functxt, int* numErrs, const char* f, int lineNo)
{
  pffft_assert1(v0, a, "[0]", functxt, numErrs, f, lineNo);
  pffft_assert1(v1, b, "[1]", functxt, numErrs, f, lineNo);
  pffft_assert1(v2, c, "[2]", functxt, numErrs, f, lineNo);
  pffft_assert1(v3, d, "[3]", functxt, numErrs, f, lineNo);
}

/// Compares the lanes of the union V with a, b, c and d, and counts the errors in the variable
/// `numErrs` of the caller. FUNCTXT is the name of the tested macro.
#  define PFFFT_ASSERT4(V, a, b, c, d, FUNCTXT)                                                    \
    pffft_assert4((V).f[0], (V).f[1], (V).f[2], (V).f[3], a, b, c, d, FUNCTXT, &numErrs, __FILE__, \
                  __LINE__)

/// Tests the macros with fixed numbers, then all operations with `OpsTest`.
/// @param DbgOut  the function prints the inputs and results to this file, if it is not null
/// @returns       the number of errors
static int count_errors(FILE* DbgOut)
{
  using Ops   = MainLayout::Ops;
  int numErrs = 0;

  {
    MainLayout::Union C;
    int               k;
    for (k = 0; k < 4; ++k) C.f[k] = 30 + k + 1;

    if (DbgOut) {
      fprintf(DbgOut, "\ninput: { }\n");
    }
    C.v = VZERO();
    if (DbgOut) {
      fprintf(DbgOut, "VZERO(a) => C) => {\n");
      fprintf(DbgOut, "  Out C:  %f, %f, %f, %f\n", C.f[0], C.f[1], C.f[2], C.f[3]);
      fprintf(DbgOut, "}\n");
    }
    PFFFT_ASSERT4(C, 0.0F, 0.0F, 0.0F, 0.0F, "VZERO() Out C");
  }

  {
    MainLayout::Union C;
    Scalar            a = 42.0F;
    int               k;
    for (k = 0; k < 4; ++k) C.f[k] = 30 + k + 1;

    if (DbgOut) {
      fprintf(DbgOut, "\ninput: a = {\n");
      fprintf(DbgOut, "  Inp a:  %f\n", a);
      fprintf(DbgOut, "}\n");
    }
    C.v = LD_PS1(a);
    if (DbgOut) {
      fprintf(DbgOut, "LD_PS1(a) => C) => {\n");
      fprintf(DbgOut, "  Out C:  %f, %f, %f, %f\n", C.f[0], C.f[1], C.f[2], C.f[3]);
      fprintf(DbgOut, "}\n");
    }
    PFFFT_ASSERT4(C, 42.0F, 42.0F, 42.0F, 42.0F, "LD_PS1() Out C");
  }

  {
    MainLayout::Union C;
    Scalar            a[16];
    int               numAligned = 0, numUnaligned = 0;
    int               k;
    const char*       pUn;
    for (k = 0; k < 16; ++k) a[k] = k + 1;

    for (k = 0; k + 3 < 16; ++k) {
      const Scalar* ptr = &a[k];
      if (DbgOut)
        fprintf(DbgOut, "\ninput: a = [ %f, %f, %f, %f ]\n", ptr[0], ptr[1], ptr[2], ptr[3]);
      if (VALIGNED(ptr)) {
        C.v = VLOAD_ALIGNED(ptr);
        pUn = "";
        ++numAligned;
      } else {
        C.v = VLOAD_UNALIGNED(ptr);
        pUn = "UN";
        ++numUnaligned;
      }
      if (DbgOut) {
        fprintf(DbgOut, "C = VLOAD_%sALIGNED(&a[%d]) => {\n", pUn, k);
        fprintf(DbgOut, "  Out C:  %f, %f, %f, %f\n", C.f[0], C.f[1], C.f[2], C.f[3]);
        fprintf(DbgOut, "}\n");
      }

      if (numAligned >= 1 && numUnaligned >= 4) break;
    }
    if (numAligned < 1) {
      fprintf(stderr, "VALIGNED() should have found at least 1 occurrence!");
      ++numErrs;
    }
    // For float, NEON and WebAssembly can load a vector from the address of any float. Then
    // VALIGNED is always true, and the loop above never calls VLOAD_UNALIGNED.
    if (numUnaligned < 4 && !(VALIGNED(&a[1]) && VALIGNED(&a[2]) && VALIGNED(&a[3]))) {
      fprintf(stderr, "!VALIGNED() should have found at least 4 occurrences!");
      ++numErrs;
    }
  }

  {
    MainLayout::Union A, B, C;
    int               k;
    for (k = 0; k < 4; ++k) A.f[k] = 10 + k + 1;
    for (k = 0; k < 4; ++k) B.f[k] = 20 + k + 1;
    for (k = 0; k < 4; ++k) C.f[k] = 30 + k + 1;

    if (DbgOut) {
      fprintf(DbgOut, "\ninput: A,B = {\n");
      fprintf(DbgOut, "  Inp A:  %f, %f, %f, %f\n", A.f[0], A.f[1], A.f[2], A.f[3]);
      fprintf(DbgOut, "  Inp B:  %f, %f, %f, %f\n", B.f[0], B.f[1], B.f[2], B.f[3]);
      fprintf(DbgOut, "}\n");
    }
    C.v = VADD(A.v, B.v);
    if (DbgOut) {
      fprintf(DbgOut, "C = VADD(A,B) => {\n");
      fprintf(DbgOut, "  Out C:  %f, %f, %f, %f\n", C.f[0], C.f[1], C.f[2], C.f[3]);
      fprintf(DbgOut, "}\n");
    }
    PFFFT_ASSERT4(A, 11.0F, 12.0F, 13.0F, 14.0F, "VADD(): Inp A");
    PFFFT_ASSERT4(B, 21.0F, 22.0F, 23.0F, 24.0F, "VADD(): Inp B");
    PFFFT_ASSERT4(C, 32.0F, 34.0F, 36.0F, 38.0F, "VADD(): Out C");
  }

  {
    MainLayout::Union A, B, C;
    int               k;
    for (k = 0; k < 4; ++k) A.f[k] = 20 + 2 * k + 1;
    for (k = 0; k < 4; ++k) B.f[k] = 10 + k + 1;
    for (k = 0; k < 4; ++k) C.f[k] = 30 + k + 1;

    if (DbgOut) {
      fprintf(DbgOut, "\ninput: A,B = {\n");
      fprintf(DbgOut, "  Inp A:  %f, %f, %f, %f\n", A.f[0], A.f[1], A.f[2], A.f[3]);
      fprintf(DbgOut, "  Inp B:  %f, %f, %f, %f\n", B.f[0], B.f[1], B.f[2], B.f[3]);
      fprintf(DbgOut, "}\n");
    }
    C.v = VSUB(A.v, B.v);
    if (DbgOut) {
      fprintf(DbgOut, "C = VSUB(A,B) => {\n");
      fprintf(DbgOut, "  Out C:  %f, %f, %f, %f\n", C.f[0], C.f[1], C.f[2], C.f[3]);
      fprintf(DbgOut, "}\n");
    }
    PFFFT_ASSERT4(A, 21.0F, 23.0F, 25.0F, 27.0F, "VSUB(): Inp A");
    PFFFT_ASSERT4(B, 11.0F, 12.0F, 13.0F, 14.0F, "VSUB(): Inp B");
    PFFFT_ASSERT4(C, 10.0F, 11.0F, 12.0F, 13.0F, "VSUB(): Out C");
  }

  {
    MainLayout::Union A, B, C;
    int               k;
    for (k = 0; k < 4; ++k) A.f[k] = 10 + k + 1;
    for (k = 0; k < 4; ++k) B.f[k] = k + 1;
    for (k = 0; k < 4; ++k) C.f[k] = 30 + k + 1;

    if (DbgOut) {
      fprintf(DbgOut, "\ninput: A,B = {\n");
      fprintf(DbgOut, "  Inp A:  %f, %f, %f, %f\n", A.f[0], A.f[1], A.f[2], A.f[3]);
      fprintf(DbgOut, "  Inp B:  %f, %f, %f, %f\n", B.f[0], B.f[1], B.f[2], B.f[3]);
      fprintf(DbgOut, "}\n");
    }
    C.v = VMUL(A.v, B.v);
    if (DbgOut) {
      fprintf(DbgOut, "C = VMUL(A,B) => {\n");
      fprintf(DbgOut, "  Out C:  %f, %f, %f, %f\n", C.f[0], C.f[1], C.f[2], C.f[3]);
      fprintf(DbgOut, "}\n");
    }
    PFFFT_ASSERT4(A, 11.0F, 12.0F, 13.0F, 14.0F, "VMUL(): Inp A");
    PFFFT_ASSERT4(B, 1.0F, 2.0F, 3.0F, 4.0F, "VMUL(): Inp B");
    PFFFT_ASSERT4(C, 11.0F, 24.0F, 39.0F, 56.0F, "VMUL(): Out C");
  }

  {
    MainLayout::Union A, B, C, D;
    int               k;
    for (k = 0; k < 4; ++k) A.f[k] = 10 + k + 1;
    for (k = 0; k < 4; ++k) B.f[k] = k + 1;
    for (k = 0; k < 4; ++k) C.f[k] = 10 + k;
    for (k = 0; k < 4; ++k) D.f[k] = 40 + k + 1;

    if (DbgOut) {
      fprintf(DbgOut, "\ninput: A,B,C = {\n");
      fprintf(DbgOut, "  Inp A:  %f, %f, %f, %f\n", A.f[0], A.f[1], A.f[2], A.f[3]);
      fprintf(DbgOut, "  Inp B:  %f, %f, %f, %f\n", B.f[0], B.f[1], B.f[2], B.f[3]);
      fprintf(DbgOut, "  Inp C:  %f, %f, %f, %f\n", C.f[0], C.f[1], C.f[2], C.f[3]);
      fprintf(DbgOut, "}\n");
    }
    D.v = VMADD(A.v, B.v, C.v);
    if (DbgOut) {
      fprintf(DbgOut, "D = VMADD(A,B,C) => {\n");
      fprintf(DbgOut, "  Out D:  %f, %f, %f, %f\n", D.f[0], D.f[1], D.f[2], D.f[3]);
      fprintf(DbgOut, "}\n");
    }
    PFFFT_ASSERT4(A, 11.0F, 12.0F, 13.0F, 14.0F, "VMADD(): Inp A");
    PFFFT_ASSERT4(B, 1.0F, 2.0F, 3.0F, 4.0F, "VMADD(): Inp B");
    PFFFT_ASSERT4(C, 10.0F, 11.0F, 12.0F, 13.0F, "VMADD(): Inp C");
    PFFFT_ASSERT4(D, 21.0F, 35.0F, 51.0F, 69.0F, "VMADD(): Out D");
  }

  {
    MainLayout::Union A, B, C, D;
    int               k;
    for (k = 0; k < 4; ++k) A.f[k] = 10 + k + 1;
    for (k = 0; k < 4; ++k) B.f[k] = 20 + k + 1;
    for (k = 0; k < 4; ++k) C.f[k] = 30 + k + 1;
    for (k = 0; k < 4; ++k) D.f[k] = 40 + k + 1;

    if (DbgOut) {
      fprintf(DbgOut, "\ninput: A,B = {\n");
      fprintf(DbgOut, "  Inp A:  %f, %f, %f, %f\n", A.f[0], A.f[1], A.f[2], A.f[3]);
      fprintf(DbgOut, "  Inp B:  %f, %f, %f, %f\n", B.f[0], B.f[1], B.f[2], B.f[3]);
      fprintf(DbgOut, "}\n");
    }
    interleave2_u(A, B, &C, &D);
    if (DbgOut) {
      fprintf(DbgOut, "INTERLEAVE2(A,B, => C,D) => {\n");
      fprintf(DbgOut, "  Out C:  %f, %f, %f, %f\n", C.f[0], C.f[1], C.f[2], C.f[3]);
      fprintf(DbgOut, "  Out D:  %f, %f, %f, %f\n", D.f[0], D.f[1], D.f[2], D.f[3]);
      fprintf(DbgOut, "}\n");
    }
    PFFFT_ASSERT4(A, 11.0F, 12.0F, 13.0F, 14.0F, "INTERLEAVE2() Inp A");
    PFFFT_ASSERT4(B, 21.0F, 22.0F, 23.0F, 24.0F, "INTERLEAVE2() Inp B");
    PFFFT_ASSERT4(C, 11.0F, 21.0F, 12.0F, 22.0F, "INTERLEAVE2() Out C");
    PFFFT_ASSERT4(D, 13.0F, 23.0F, 14.0F, 24.0F, "INTERLEAVE2() Out D");
  }

  {
    MainLayout::Union A, B, C, D;
    int               k;
    for (k = 0; k < 4; ++k) A.f[k] = 10 + k + 1;
    for (k = 0; k < 4; ++k) B.f[k] = 20 + k + 1;
    for (k = 0; k < 4; ++k) C.f[k] = 30 + k + 1;
    for (k = 0; k < 4; ++k) D.f[k] = 40 + k + 1;

    if (DbgOut) {
      fprintf(DbgOut, "\ninput: A,B = {\n");
      fprintf(DbgOut, "  Inp A:  %f, %f, %f, %f\n", A.f[0], A.f[1], A.f[2], A.f[3]);
      fprintf(DbgOut, "  Inp B:  %f, %f, %f, %f\n", B.f[0], B.f[1], B.f[2], B.f[3]);
      fprintf(DbgOut, "}\n");
    }
    uninterleave2_u(A, B, &C, &D);
    if (DbgOut) {
      fprintf(DbgOut, "UNINTERLEAVE2(A,B, => C,D) => {\n");
      fprintf(DbgOut, "  Out C:  %f, %f, %f, %f\n", C.f[0], C.f[1], C.f[2], C.f[3]);
      fprintf(DbgOut, "  Out D:  %f, %f, %f, %f\n", D.f[0], D.f[1], D.f[2], D.f[3]);
      fprintf(DbgOut, "}\n");
    }
    PFFFT_ASSERT4(A, 11.0F, 12.0F, 13.0F, 14.0F, "UNINTERLEAVE2() Inp A");
    PFFFT_ASSERT4(B, 21.0F, 22.0F, 23.0F, 24.0F, "UNINTERLEAVE2() Inp B");
    PFFFT_ASSERT4(C, 11.0F, 13.0F, 21.0F, 23.0F, "UNINTERLEAVE2() Out C");
    PFFFT_ASSERT4(D, 12.0F, 14.0F, 22.0F, 24.0F, "UNINTERLEAVE2() Out D");
  }

  {
    MainLayout::Union A, B, C, D;
    int               k;
    for (k = 0; k < 4; ++k) A.f[k] = 10 + k + 1;
    for (k = 0; k < 4; ++k) B.f[k] = 20 + k + 1;
    for (k = 0; k < 4; ++k) C.f[k] = 30 + k + 1;
    for (k = 0; k < 4; ++k) D.f[k] = 40 + k + 1;

    if (DbgOut) {
      fprintf(DbgOut, "\ninput: A,B,C,D = {\n");
      fprintf(DbgOut, "  Inp A:  %f, %f, %f, %f\n", A.f[0], A.f[1], A.f[2], A.f[3]);
      fprintf(DbgOut, "  Inp B:  %f, %f, %f, %f\n", B.f[0], B.f[1], B.f[2], B.f[3]);
      fprintf(DbgOut, "  Inp C:  %f, %f, %f, %f\n", C.f[0], C.f[1], C.f[2], C.f[3]);
      fprintf(DbgOut, "  Inp D:  %f, %f, %f, %f\n", D.f[0], D.f[1], D.f[2], D.f[3]);
      fprintf(DbgOut, "}\n");
    }
    transpose4_u(&A, &B, &C, &D);
    if (DbgOut) {
      fprintf(DbgOut, "VTRANSPOSE4(A,B,C,D) => {\n");
      fprintf(DbgOut, "  Out A:  %f, %f, %f, %f\n", A.f[0], A.f[1], A.f[2], A.f[3]);
      fprintf(DbgOut, "  Out B:  %f, %f, %f, %f\n", B.f[0], B.f[1], B.f[2], B.f[3]);
      fprintf(DbgOut, "  Out C:  %f, %f, %f, %f\n", C.f[0], C.f[1], C.f[2], C.f[3]);
      fprintf(DbgOut, "  Out D:  %f, %f, %f, %f\n", D.f[0], D.f[1], D.f[2], D.f[3]);
      fprintf(DbgOut, "}\n");
    }
    PFFFT_ASSERT4(A, 11.0F, 21.0F, 31.0F, 41.0F, "VTRANSPOSE4(): Out A");
    PFFFT_ASSERT4(B, 12.0F, 22.0F, 32.0F, 42.0F, "VTRANSPOSE4(): Out B");
    PFFFT_ASSERT4(C, 13.0F, 23.0F, 33.0F, 43.0F, "VTRANSPOSE4(): Out C");
    PFFFT_ASSERT4(D, 14.0F, 24.0F, 34.0F, 44.0F, "VTRANSPOSE4(): Out D");
  }

  {
    MainLayout::Union A, B, C;
    int               k;
    for (k = 0; k < 4; ++k) A.f[k] = 10 + k + 1;
    for (k = 0; k < 4; ++k) B.f[k] = 20 + k + 1;
    for (k = 0; k < 4; ++k) C.f[k] = 30 + k + 1;

    if (DbgOut) {
      fprintf(DbgOut, "\ninput: A,B = {\n");
      fprintf(DbgOut, "  Inp A:  %f, %f, %f, %f\n", A.f[0], A.f[1], A.f[2], A.f[3]);
      fprintf(DbgOut, "  Inp B:  %f, %f, %f, %f\n", B.f[0], B.f[1], B.f[2], B.f[3]);
      fprintf(DbgOut, "}\n");
    }
    C.v = VSWAPHL(A.v, B.v);
    if (DbgOut) {
      fprintf(DbgOut, "C = VSWAPHL(A,B) => {\n");
      fprintf(DbgOut, "  Out C:  %f, %f, %f, %f\n", C.f[0], C.f[1], C.f[2], C.f[3]);
      fprintf(DbgOut, "}\n");
    }
    PFFFT_ASSERT4(A, 11.0F, 12.0F, 13.0F, 14.0F, "VSWAPHL(): Inp A");
    PFFFT_ASSERT4(B, 21.0F, 22.0F, 23.0F, 24.0F, "VSWAPHL(): Inp B");
    PFFFT_ASSERT4(C, 21.0F, 22.0F, 13.0F, 14.0F, "VSWAPHL(): Out C");
  }

  {
    MainLayout::Union A, C;
    int               k;
    for (k = 0; k < 4; ++k) A.f[k] = 10 + k + 1;
    for (k = 0; k < 4; ++k) C.f[k] = 30 + k + 1;

    if (DbgOut) {
      fprintf(DbgOut, "\ninput: A = {\n");
      fprintf(DbgOut, "  Inp A:  %f, %f, %f, %f\n", A.f[0], A.f[1], A.f[2], A.f[3]);
      fprintf(DbgOut, "}\n");
    }
    C.v = VREV_S(A.v);
    if (DbgOut) {
      fprintf(DbgOut, "C = VREV_S(A) => {\n");
      fprintf(DbgOut, "  Out C:  %f, %f, %f, %f\n", C.f[0], C.f[1], C.f[2], C.f[3]);
      fprintf(DbgOut, "}\n");
    }
    PFFFT_ASSERT4(A, 11.0F, 12.0F, 13.0F, 14.0F, "VREV_S(): Inp A");
    PFFFT_ASSERT4(C, 14.0F, 13.0F, 12.0F, 11.0F, "VREV_S(): Out C");
  }

  {
    MainLayout::Union A, C;
    int               k;
    for (k = 0; k < 4; ++k) A.f[k] = 10 + k + 1;

    if (DbgOut) {
      fprintf(DbgOut, "\ninput: A = {\n");
      fprintf(DbgOut, "  Inp A:  %f, %f, %f, %f\n", A.f[0], A.f[1], A.f[2], A.f[3]);
      fprintf(DbgOut, "}\n");
    }
    C.v = VREV_C(A.v);
    if (DbgOut) {
      fprintf(DbgOut, "C = VREV_C(A) => {\n");
      fprintf(DbgOut, "  Out C:  %f, %f, %f, %f\n", C.f[0], C.f[1], C.f[2], C.f[3]);
      fprintf(DbgOut, "}\n");
    }
    PFFFT_ASSERT4(A, 11.0F, 12.0F, 13.0F, 14.0F, "VREV_C(): Inp A");
    PFFFT_ASSERT4(C, 13.0F, 14.0F, 11.0F, 12.0F, "VREV_C(): Out A");
  }

  numErrs += OpsTest<MainLayout>().errors();
  if constexpr (SimdBackend::has_eight) numErrs += OpsTest<EightLayout>().errors();

  return numErrs;
}

#else  // if ( SIMD_SZ == 4 )

/// With one lane, there is nothing to test.
SELF_TEST_API void PF_VALIDATE_NAME(simd)() {}

/// With one lane, there is nothing to test.
/// @returns  -1
static int count_errors(FILE*) { return -1; }

#endif  // end if ( SIMD_SZ == 4 )

/// Runs the self-test, for the two exported functions below. This is a function of its own, because
/// an exported function should not call another one: in a shared library for ELF, such a call goes
/// through a table (the PLT).
/// @param DbgOut  the function prints the inputs and results to this file, if it is not null
/// @returns       the number of errors. The result is 1 if the transforms have another backend, and
///                -1 if the vectors have one lane, because then there is nothing to test.
static int simd_errors(FILE* DbgOut) { return same_backend() ? count_errors(DbgOut) : 1; }

/// The self-test of this copy.
/// @param DbgOut  the function prints the inputs and results to this file, if it is not null
/// @returns       the number of errors, or -1 if there is nothing to test, as `simd_errors()`
SELF_TEST_API int PF_VALIDATE_NAME(simd_ex)(FILE* DbgOut) { return simd_errors(DbgOut); }

#ifndef PFFFT_DISPATCH
/// The self-test of one variant, for a build without runtime dispatch. Such a build has only one
/// variant. For the other builds, `src/dispatch/pffft_dispatch_impl.h` has this function.
/// @param k       the number of the variant, from 1 on
/// @param DbgOut  the function prints the inputs and results to this file, if it is not null
/// @returns       the number of errors of variant k, as `simd_errors()`. -1 if there is no variant
///                k.
SELF_TEST_API int PF_VALIDATE_NAME(simd_variant_ex)(int k, FILE* DbgOut)
{
  return k == 1 ? simd_errors(DbgOut) : -1;
}
#endif

#endif  // PFFFT_SELFTEST_SELFTEST_SIMD_HPP
