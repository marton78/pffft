/* Copyright (c) 2013  Julien Pommier ( pommier@modartt.com )
   Copyright (c) 2020  Hayati Ayguen ( h_ayguen@web.de )
   Copyright (c) 2020  Dario Mambro ( dario.mambro@gmail.com )

   Based on original fortran 77 code from FFTPACKv4 from NETLIB
   (http://www.netlib.org/fftpack), authored by Dr Paul Swarztrauber
   of NCAR, in 1985.

   As confirmed by the NCAR fftpack software curators, the following
   FFTPACKv5 license applies to FFTPACKv4 sources. My changes are
   released under the same terms.

   FFTPACK license:

   http://www.cisl.ucar.edu/css/software/fftpack5/ftpk.html

   Copyright (c) 2004 the University Corporation for Atmospheric
   Research ("UCAR"). All rights reserved. Developed by NCAR's
   Computational and Information Systems Laboratory, UCAR,
   www.cisl.ucar.edu.

   Redistribution and use of the Software in source and binary forms,
   with or without modification, is permitted provided that the
   following conditions are met:

   - Neither the names of NCAR's Computational and Information Systems
   Laboratory, the University Corporation for Atmospheric Research,
   nor the names of its sponsors or contributors may be used to
   endorse or promote products derived from this Software without
   specific prior written permission.

   - Redistributions of source code must retain the above copyright
   notices, this list of conditions, and the disclaimer below.

   - Redistributions in binary form must reproduce the above copyright
   notice, this list of conditions, and the disclaimer below in the
   documentation and/or other materials provided with the
   distribution.

   THIS SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
   EXPRESS OR IMPLIED, INCLUDING, BUT NOT LIMITED TO THE WARRANTIES OF
   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
   NONINFRINGEMENT. IN NO EVENT SHALL THE CONTRIBUTORS OR COPYRIGHT
   HOLDERS BE LIABLE FOR ANY CLAIM, INDIRECT, INCIDENTAL, SPECIAL,
   EXEMPLARY, OR CONSEQUENTIAL DAMAGES OR OTHER LIABILITY, WHETHER IN AN
   ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
   CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS WITH THE
   SOFTWARE.


   PFFFT : a Pretty Fast FFT.

   This file is largerly based on the original FFTPACK implementation, modified in
   order to take advantage of SIMD instructions of modern CPUs.
*/

/* this file requires architecture specific preprocessor definitions
 * it's only for library internal use
 */


/* define own constants required to turn off g++ extensions .. */
#ifndef M_PI
  #define M_PI    3.14159265358979323846  /* pi */
#endif

#ifndef M_SQRT2
  #define M_SQRT2 1.41421356237309504880  /* sqrt(2) */
#endif

#ifndef M_SQRT1_2
  #define M_SQRT1_2 0.707106781186547524400844362104849039  /* 1/sqrt(2) */
#endif


/* The functions of the API that take no setup. They answer for the four lanes
   (or the one lane) that take every transform, not for the eight. */
extern "C" int FUNC_SIMD_SIZE(void) { return PF_OPS::lanes; }

extern "C" int FUNC_MIN_FFT_SIZE(pffft_transform_t transform) {
  /* unfortunately, the fft size must be a multiple of 16 for complex FFTs
     and 32 for real FFTs -- a lot of stuff would need to be rewritten to
     handle other cases (or maybe just switch to a scalar fft, I don't know..) */
  int simdSz = FUNC_SIMD_SIZE();
  if (transform == PFFFT_REAL)
    return ( 2 * simdSz * simdSz );
  else if (transform == PFFFT_COMPLEX)
    return ( simdSz * simdSz );
  else
    return 1;
}

extern "C" int FUNC_IS_VALID_SIZE(int N, pffft_transform_t cplx) {
  const int N_min = FUNC_MIN_FFT_SIZE(cplx);
  int R = N;
  while (R >= 5*N_min && (R % 5) == 0)  R /= 5;
  while (R >= 3*N_min && (R % 3) == 0)  R /= 3;
  while (R >= 2*N_min && (R % 2) == 0)  R /= 2;
  return (R == N_min) ? 1 : 0;
}

extern "C" int FUNC_NEAREST_SIZE(int N, pffft_transform_t cplx, int higher) {
  int d;
  const int N_min = FUNC_MIN_FFT_SIZE(cplx);
  if (N < N_min)
    N = N_min;
  d = (higher) ? N_min : -N_min;
  if (d > 0)
    N = N_min * ((N+N_min-1) / N_min);  /* round up */
  else
    N = N_min * (N / N_min);  /* round down */

  for (; ; N += d)
    if (FUNC_IS_VALID_SIZE(N, cplx))
      return N;
}

extern "C" const char * FUNC_SIMD_ARCH(void) { return VARCH; }


/*
  a + fsign*b and a - fsign*b, for fsign == -1 or +1, as one VSUB or VADD.
  In the always-inline helpers below fsign is a constant, so the choice is
  made at compile time, with any compiler (MSVC, for one, does not fold a
  multiply by a constant -1 into an addition).
*/
#define VADD_FSIGN(a, b) (fsign < 0 ? VSUB(a, b) : VADD(a, b))
#define VSUB_FSIGN(a, b) (fsign < 0 ? VADD(a, b) : VSUB(a, b))

/*
  Prefetching the output of the radix passes (x86).

  Out of L1 these passes are bound by their stores: each iteration writes to
  2 to 8 output streams. On a Xeon 6975P-C, perf counted 40-50% of the cycles
  of the real transform stalled on a full store buffer, with no more L1/L2
  traffic than without the prefetches; the lines of the store misses
  apparently do not arrive fast enough. Prefetching each output stream
  PF_PREFETCH_DIST bytes ahead made the transforms out of L1 up to 40%
  faster on Intel CPUs (Xeon 6975P-C, Xeon Platinum 8573C, Core i7-8700B);
  docs/benchmarks.md has the numbers. A read prefetch measured as good as one
  for writing (PREFETCHW), and every x86 with SSE has it.

  - Passes over arrays of less than the setup's prefetch_min_real or
    prefetch_min_complex bytes (pffft_tuning_t, half the L1 data cache on
    Intel, 24 KiB on its Xeons) mostly stay in L1, where the
    prefetches cost 0.5-5%. All passes of a transform write the same
    number of vectors, so the transform picks the kernels once, with the
    prefetches or without, both from one loop that takes pf as a constant:
    f<PF_ALL> or f<0> (call(), callf() or callb() of the pass's template).
    Deciding in each kernel instead cost up to 4% at small n.
  - Not in Cplx5, where they cost more than they gave (see there).
  - AMD Zen cores did not gain (up to 6% slower with gcc and 14% with MSVC
    at single lengths), so their prefetch thresholds are "never"
    (pffft_tuning.h). A build whose compiler targets Zen
    (-march=znverN, which -march=native picks on compilers that know the
    CPU) leaves the prefetching code out altogether, as the build option
    PFFFT_DISABLE_PREFETCH does. That changes the layout of the rest, which
    moved single short lengths either way (EPYC 7763 with MSVC: -9.5% to
    +14% at n = 64 and 96).
  - Never on WebAssembly, where Emscripten's _mm_prefetch does nothing.
  - Not with eight lanes in double precision, with a vector per
    cache line: on a Xeon Platinum 8573C its complex transforms of 24 KiB
    to 1 MiB ran 1 to 32% slower with the prefetches than without (and so
    up to 24% slower than four lanes), at any distance from 128 to 512
    bytes; without them they are 1 to 67% faster than four lanes. So the
    struct of that backend (Avx512F64x8) has no prefetch(). Single
    precision with eight lanes (32-byte vectors) gains from them, as four
    lanes do.
*/
namespace {
/* Whether the build has prefetches at all. The option PFFFT_DISABLE_PREFETCH
   leaves them out. */
#if defined(PFFFT_DISABLE_PREFETCH) || defined(__EMSCRIPTEN__) || defined(__wasm__)
constexpr bool prefetch_code = false;
#else
constexpr bool prefetch_code = true;
#endif
/* Whether the compiler targets AMD Zen. The passes then do not prefetch their
   output. Extend the list when compilers add later Zen targets. */
#if defined(__znver1__) || defined(__znver2__) || defined(__znver3__) || \
    defined(__znver4__) || defined(__znver5__) || defined(__znver6__)
constexpr bool zen_target = true;
#else
constexpr bool zen_target = false;
#endif
/* the distance in bytes: a constant, which the compiler folds into the
   instruction */
constexpr int PF_PREFETCH_DIST = 128;
} /* namespace */
/* If pf has PF_ALL, prefetch the line PF_PREFETCH_DIST bytes after (dir = 1) or
   before (dir = -1) p. The comment "Prefetching the output of the radix passes"
   above says where that pays, and which passes and builds leave it out.
   Near the ends of a pass that address lies outside the array. A prefetch
   never faults there. C++ does not allow computing such a pointer, so
   transform_body hides the arrays from the compiler (the comment there says
   how).
   An address computed with integers would be allowed everywhere. But clang
   does not fold the offset into the instruction then, which cost an
   instruction per prefetch and up to 5% on a Core i7-8700B. */
#define PF_PREFETCH(pf, p, dir) do { if constexpr (L::prefetch) { if ((pf) & PF_ALL) \
   Ops::prefetch((const char *)(p) + (dir) * PF_PREFETCH_DIST); } else (void)(pf); } while (0)
/* The flags of the passes (Fft::pf_flags()). The passes of a transform whose
   arrays take `bytes` prefetch, from the setup's prefetch threshold pf_min
   (bytes per array; every pass writes a whole array): PF_ALL in every pass
   from pf_min on, PF_FIRST in the first pass of rfftb1_ps from pf_min/2 on
   (see there). From its threshold ln_min
   on, PF_LINES: the passes that can store whole 64-byte lines at a time
   do. With L::wide, from rows_min up to rows_max, PF_ROWS: the radix-4
   passes with twiddles hold two rows per 256-bit register where they can
   and do not store whole lines; from ri_min up to ri4_max, ri6_max and
   ri8_max, PF_RI4, PF_RI6 and PF_RI8: the last complex pass of that radix
   holds each element [re | im] in a 256-bit register (the [re | im]
   kernels). The flags of a pass are its pf_flags() & Fft::pass_flags. */
namespace {
constexpr int PF_ALL   = 1;
constexpr int PF_FIRST = 2;
constexpr int PF_LINES = 4;
constexpr int PF_ROWS  = 8;
constexpr int PF_RI4   = 16;
constexpr int PF_RI6   = 32;
constexpr int PF_RI8   = 64;
/* the thresholds of a setup (prefetch_min_*, whole_lines_min_* and, with
   L::wide, wide_rows_min_*, wide_rows_max_* and, for complex transforms,
   wide_ri_min_complex and wide_ri*_max_complex of its tuning) */
template <bool Wide>
struct PassThresholds {
  size_t pf_min, ln_min;
  int compose; /* the split transform moves its data in one sweep over all
                  levels (split_level_sweeps_min_*; setup_long_path) */
};
/* written out, not derived from the other: the setup stays a type of
   standard layout */
template <>
struct PassThresholds<true> {
  size_t pf_min, ln_min;
  size_t rows_min, rows_max;
  size_t ri_min, ri4_max, ri6_max, ri8_max;
  int compose;
};
} /* namespace */

/*
  Two four-lane vectors per register (L::wide): where the SIMD backend
  provides them (its struct Wide with the operations YADD, YLOAD, ...; so
  far x86-64 with AVX2 and FMA, see simd/pf_sse1_float.h: the x86-64-v3
  variant of a build that dispatches at run time, or a build whose own flags
  enable them), some passes of single precision hold two four-lane vectors
  in each 256-bit register. The data layout stays the four-lane one, and
  each kernel does the operations of the loop it replaces, element by
  element, so the results are the same bits as there. That holds with
  contraction within one expression (this project's build:
  -ffp-contract=on): with gcc's -ffp-contract=fast, gcc fuses other products into
  FMAs in the four-lane loops of radix 6 than in their [re | im] kernel, and
  the bits differ where that pass runs. Two ways to pair the vectors:

  - Rows k and k+1 of a pass with twiddles: the same element of two rows,
    which share the twiddles. They lie ido or 4*ido vectors apart, so each
    register is loaded as two halves (YLOAD2; on x86 a load and a
    vinsertf128 from memory) and stored as two (YSTORE2; a store and a
    vextractf128 to memory): no shuffles between registers. A pass with
    l1 == 1 has no second row.
  - [re | im], the two vectors of one complex element as they lie in
    memory, in the passes without twiddles (the last complex pass, ido == 1):
    256-bit loads and stores, and in radix 4 one shuffle per butterfly for
    the leg that is multiplied by i (radix 8 and 6 swap halves and blend a
    few more times).

  llvm-mca (on Compiler Explorer) estimated 11 to 43% fewer cycles per
  butterfly than the four-lane loops for prototypes of the radix-4 kernels
  on Skylake and Granite Rapids (on Zen 3, clang's complex rows 10% more). Pairing
  two elements of a row instead needs blended twiddles, and clang turns its
  half-stores into 256-bit stores spliced with vinsertf128/vperm2f128, the
  kind of store that cost f32 complex transforms 2 to 8% on a Xeon 6975P-C
  in an earlier experiment with the stores of the four-lane loop. [re | im]
  with twiddles needs a swap and two blends per complex multiply to keep
  the bits.
  PFFFT_DISABLE_WIDE builds without these kernels.
*/
#define YADD_FSIGN(a, b) (fsign < 0 ? YSUB(a, b) : YADD(a, b))
#define YSUB_FSIGN(a, b) (fsign < 0 ? YADD(a, b) : YSUB(a, b))
/* VCPLXMUL(ar, ai, LD_PS1(*wr), LD_PS1(fsign * *wi)), the sign in the FMA:
   for fsign -1, ar' = ar*wr + ai*wi and ai' = ai*wr - ar*wi with ar*wr and
   ar*wi rounded, as there. WideVec is the register's type in the templates
   that have wide kernels. */
#define YCPLXMUL_FSIGN(ar, ai, Wr, Wi) do {                                    \
    WideVec t_ = YMUL(ar, Wi);                                                 \
    if (fsign < 0) {                                                           \
      ar = YFMADD(ai, Wi, YMUL(ar, Wr)); ai = YFMSUB(ai, Wr, t_);              \
    } else {                                                                   \
      ar = YFNMADD(ai, Wi, YMUL(ar, Wr)); ai = YFMADD(ai, Wr, t_);             \
    }                                                                          \
  } while (0)
/* VCPLXMULCONJ(ar, ai, Wr, Wi) */
#define YCPLXMULCONJ(ar, ai, Wr, Wi) do {                                      \
    WideVec t_ = YMUL(ai, Wi);                                                 \
    ai = YFNMADD(ar, Wi, YMUL(ai, Wr)); ar = YFMADD(ar, Wr, t_);               \
  } while (0)
/* The row kernels step a few pointers and address the rest of their streams
   from them with a stride. Clang's loop strength reduction rewrites that into
   one base register per stream and a shared index, more than x86-64 has:
   it then reloads bases from the stack and rotates them through 20 moves per
   step. An empty asm that takes the stepped pointers as inputs and outputs
   keeps them (gcc and MSVC keep them anyway). */
#if defined(__clang__)
#  define Y_KEEP(p) __asm__("" : "+r"(p))
#else
#  define Y_KEEP(p) ((void)0)
#endif
/* The row kernels run in the transforms whose arrays the setup's
   wide_rows_min_* and wide_rows_max_* take (PF_ROWS; pffft_tuning.h has
   the defaults and why): passf4<F> of Cplx4 and radf4<F> and radb4<F> of
   Real4 whose flags F have PF_ROWS hold the rows two per register, the
   others are the four-lane loops. call(), callf() and callb() pick a row
   kernel where the passes pair rows (PF_ROWS without PF_LINES) and the pass
   has two rows to pair. */
/* The real row kernels (radf4, radb4) are left out with gcc: its code for
   them lost on Intel and AMD alike, where clang's and MSVC's won up to 13%.
   At real N = 256, gcc's radf4 kernel alone was 2.5% slower at every
   function order on a Xeon 6975P-C, and both kernels 4% there and 12% on
   an EPYC 7763. gcc's complex row kernels win, and stay. Without them
   (PFFFT_WIDE_REAL_ROWS 0) radf4 and radb4 have no row variants, and
   wide_rows_min_real and wide_rows_max_real do nothing. */
#ifndef PFFFT_WIDE_REAL_ROWS
#  if defined(__GNUC__) && !defined(__clang__)
#    define PFFFT_WIDE_REAL_ROWS 0
#  else
#    define PFFFT_WIDE_REAL_ROWS 1
#  endif
#endif
/* The [re | im] kernels (the last complex pass) run in the complex
   transforms whose arrays the setup's wide_ri_min_complex and
   wide_ri4_max_complex, wide_ri6_max_complex and wide_ri8_max_complex take
   (PF_RI4, PF_RI6, PF_RI8; pffft_tuning.h has the defaults and why): the
   kernels of Cplx4, Cplx6 and Cplx8 whose flags have PF_RI4, PF_RI6 or
   PF_RI8, and the [re | im] branch of their passb4_il, passb6_il and
   passb8_il. */
/* [re | im] kernels: the leg (x1 - x3) times i of a radix-4 butterfly as
   Cplx4::bfly2 computes it, [x3i - x1i | x1r - x3r], from both
   differences (negating one would give -0 where the other gives +0) */
#define YMULI4(x1, x3) YHILO(YSUB(x3, x1), YSUB(x1, x3))
/* the radix-4 butterfly of Cplx4::ri2 and Cplx4::body_il with PF_LINES,
   without twiddles: one element, its four inputs [re | im] at c, into y0..y3 */
#define YPASSF4_RI(c, y0, y1, y2, y3) do {                                    \
    const Scalar *c_ = (const Scalar *)(c);                                    \
    WideVec c0_ = YLOAD(c_), c1_ = YLOAD(c_ + 8), c2_ = YLOAD(c_ + 16), c3_ = YLOAD(c_ + 24); \
    WideVec t1_ = YSUB(c0_, c2_), t2_ = YADD(c0_, c2_), t3_ = YADD(c1_, c3_), t4_ = YMULI4(c1_, c3_); \
    y0 = YADD(t2_, t3_); y1 = YADD_FSIGN(t1_, t4_); y2 = YSUB(t2_, t3_); y3 = YSUB_FSIGN(t1_, t4_); \
  } while (0)

/*
  Butterfly macros. Where two loops compute the same butterfly (a pass
  kernel and the fused split top pass, or the row kernel and the plain
  loop of a real pass), they share it through a macro (the ones named
  ..._BFLY, and the radix-4 edge ones). Each expands to exactly the
  statements its callers had before, so every compiler gets the same
  program. An always-inline function with the same body (taking element
  addresses, or pointer and stride as Cplx4::bfly does) changed the
  callers' code on almost every compiler: longer inner loops and new
  spills. With MSVC for x64 and AVX2, for example, the inner loops of
  complex radix 3 got 6 to 9 stack accesses per step where they had none.

  The rules for these macros: they work on the caller's locals by name
  (the temporaries, the constants taur, taui, fsign ...), as VADD_FSIGN
  does. They evaluate their operands more than once and do not put them
  in parentheses, so pass array elements and variables, nothing with side
  effects or operators of low precedence. Each is a sequence of
  statements: use it as a whole statement inside braces, and one that
  declares variables at most once per block.
*/

/* the radix-3 butterfly of Cplx3::body and SplitTop::bfly3 for one
   element: input j is (cjr, cji), the twiddles w1[k], w1[k+1] and w2[k],
   w2[k+1] (re, im), output j goes to (djr, dji) */
#define PASSF3_BFLY(c0r, c0i, c1r, c1i, c2r, c2i, w1, w2, k,                   \
                    d0r, d0i, d1r, d1i, d2r, d2i)                              \
  tr2 = VADD(c1r, c2r);                                                        \
  cr2 = SVMADD(taur, tr2, c0r);                                                \
  d0r = VADD(c0r, tr2);                                                        \
  ti2 = VADD(c1i, c2i);                                                        \
  ci2 = SVMADD(taur, ti2, c0i);                                                \
  d0i = VADD(c0i, ti2);                                                        \
  cr3 = SVMUL(taui, VSUB(c1r, c2r));                                           \
  ci3 = SVMUL(taui, VSUB(c1i, c2i));                                           \
  dr2 = VSUB(cr2, ci3);                                                        \
  dr3 = VADD(cr2, ci3);                                                        \
  di2 = VADD(ci2, cr3);                                                        \
  di3 = VSUB(ci2, cr3);                                                        \
  wr1=w1[k]; wi1=fsign*w1[k+1]; wr2=w2[k]; wi2=fsign*w2[k+1];                  \
  VCPLXMUL(dr2, di2, LD_PS1(wr1), LD_PS1(wi1));                                \
  d1r = dr2;                                                                   \
  d1i = di2;                                                                   \
  VCPLXMUL(dr3, di3, LD_PS1(wr2), LD_PS1(wi2));                                \
  d2r = dr3;                                                                   \
  d2i = di3

/* the radix-5 butterfly of Cplx5::body and SplitTop::bfly5 for one
   element: input j (j = 1..5) is (xjr, xji), the twiddles w1[k], w1[k+1]
   .. w4[k], w4[k+1] (re, im), output j goes to (yjr, yji); tr11, ti11,
   tr12, ti12 are the caller's constants */
#define PASSF5_BFLY(x1r, x1i, x2r, x2i, x3r, x3i, x4r, x4i, x5r, x5i,           \
                    w1, w2, w3, w4, k,                                         \
                    y1r, y1i, y2r, y2i, y3r, y3i, y4r, y4i, y5r, y5i)          \
  ti5 = VSUB(x2i, x5i);                                                        \
  ti2 = VADD(x2i, x5i);                                                        \
  ti4 = VSUB(x3i, x4i);                                                        \
  ti3 = VADD(x3i, x4i);                                                        \
  tr5 = VSUB(x2r, x5r);                                                        \
  tr2 = VADD(x2r, x5r);                                                        \
  tr4 = VSUB(x3r, x4r);                                                        \
  tr3 = VADD(x3r, x4r);                                                        \
  y1r = VADD(x1r, VADD(tr2, tr3));                                             \
  y1i = VADD(x1i, VADD(ti2, ti3));                                             \
  cr2 = VADD(x1r, SVMADD(tr11, tr2, SVMUL(tr12, tr3)));                        \
  ci2 = VADD(x1i, SVMADD(tr11, ti2, SVMUL(tr12, ti3)));                        \
  cr3 = VADD(x1r, SVMADD(tr12, tr2, SVMUL(tr11, tr3)));                        \
  ci3 = VADD(x1i, SVMADD(tr12, ti2, SVMUL(tr11, ti3)));                        \
  cr5 = SVMADD(ti11, tr5, SVMUL(ti12, tr4));                                   \
  ci5 = SVMADD(ti11, ti5, SVMUL(ti12, ti4));                                   \
  cr4 = SVMSUB(ti11, tr4, SVMUL(ti12, tr5));                                   \
  ci4 = SVMSUB(ti11, ti4, SVMUL(ti12, ti5));                                   \
  dr3 = VSUB(cr3, ci4);                                                        \
  dr4 = VADD(cr3, ci4);                                                        \
  di3 = VADD(ci3, cr4);                                                        \
  di4 = VSUB(ci3, cr4);                                                        \
  dr5 = VADD(cr2, ci5);                                                        \
  dr2 = VSUB(cr2, ci5);                                                        \
  di5 = VSUB(ci2, cr5);                                                        \
  di2 = VADD(ci2, cr5);                                                        \
  wr1=w1[k]; wi1=fsign*w1[k+1]; wr2=w2[k]; wi2=fsign*w2[k+1];                  \
  wr3=w3[k]; wi3=fsign*w3[k+1]; wr4=w4[k]; wi4=fsign*w4[k+1];                  \
  VCPLXMUL(dr2, di2, LD_PS1(wr1), LD_PS1(wi1));                                \
  y2r = dr2;                                                                   \
  y2i = di2;                                                                   \
  VCPLXMUL(dr3, di3, LD_PS1(wr2), LD_PS1(wi2));                                \
  y3r = dr3;                                                                   \
  y3i = di3;                                                                   \
  VCPLXMUL(dr4, di4, LD_PS1(wr3), LD_PS1(wi3));                                \
  y4r = dr4;                                                                   \
  y4i = di4;                                                                   \
  VCPLXMUL(dr5, di5, LD_PS1(wr4), LD_PS1(wi4));                                \
  y5r = dr5;                                                                   \
  y5i = di5

/* the complex and the real passes and the fused split top, in C++
   (pffft_priv_impl.hpp) */
#include "pffft_priv_impl.hpp"

/* complex radix 8 and 6: Cplx8 and Cplx6 (pffft_priv_impl.hpp),
   instantiated here for their place in the object (see the top of that
   file) */
template Cplx8<SimdLayout>::Kernel Cplx8<SimdLayout>::passf8<0>;
template Cplx8<SimdLayout>::Kernel Cplx8<SimdLayout>::passf8<PF_ALL>;
/* the [re | im] kernel (PF_RI8), with and without the prefetches */
template Cplx8<SimdLayout>::Kernel Cplx8<SimdLayout>::passf8<PF_RI8>;
template Cplx8<SimdLayout>::Kernel Cplx8<SimdLayout>::passf8<PF_ALL | PF_RI8>;
template Cplx6<SimdLayout>::Kernel Cplx6<SimdLayout>::passf6<0>;
template Cplx6<SimdLayout>::Kernel Cplx6<SimdLayout>::passf6<PF_ALL>;
/* the [re | im] kernel (PF_RI6), with and without the prefetches */
template Cplx6<SimdLayout>::Kernel Cplx6<SimdLayout>::passf6<PF_RI6>;
template Cplx6<SimdLayout>::Kernel Cplx6<SimdLayout>::passf6<PF_ALL | PF_RI6>;

/* the backward passes with their output interleaved, for cfftb_il_ps; one
   lane has no interleaved vectors */
#if SIMD_SZ != 1
template Cplx8<SimdLayout>::KernelIl Cplx8<SimdLayout>::passb8_il;
template Cplx6<SimdLayout>::KernelIl Cplx6<SimdLayout>::passb6_il;
template Cplx4<SimdLayout>::KernelIl Cplx4<SimdLayout>::passb4_il;
#endif

#undef VADD_FSIGN
#undef VSUB_FSIGN
#undef YPASSF4_RI


/* real radix 2: Real2 (pffft_priv_impl.hpp), instantiated here for its
   place in the object (see the top of that file) */
template Real2<SimdLayout>::Kernel Real2<SimdLayout>::radf2<0>;
template Real2<SimdLayout>::Kernel Real2<SimdLayout>::radf2<PF_ALL>;
template Real2<SimdLayout>::Kernel Real2<SimdLayout>::radb2<0>;
template Real2<SimdLayout>::Kernel Real2<SimdLayout>::radb2<PF_ALL>;

/* real radix 3: Real3 (pffft_priv_impl.hpp), instantiated here for its
   place in the object (see the top of that file) */
template Real3<SimdLayout>::Kernel Real3<SimdLayout>::radf3<0>;
template Real3<SimdLayout>::Kernel Real3<SimdLayout>::radf3<PF_ALL>;
template Real3<SimdLayout>::Kernel Real3<SimdLayout>::radb3<0>;
template Real3<SimdLayout>::Kernel Real3<SimdLayout>::radb3<PF_ALL>;

/* real radix 4: Real4 (pffft_priv_impl.hpp), instantiated here for its
   place in the object (see the top of that file) */
template Real4<SimdLayout>::Kernel Real4<SimdLayout>::radf4<0>;
template Real4<SimdLayout>::Kernel Real4<SimdLayout>::radf4<PF_ALL>;
template Real4<SimdLayout>::Kernel Real4<SimdLayout>::radf4<PF_LINES>;
template Real4<SimdLayout>::Kernel Real4<SimdLayout>::radf4<PF_ALL | PF_LINES>;
template Real4<SimdLayout>::Kernel Real4<SimdLayout>::radf4<PF_ROWS>;
template Real4<SimdLayout>::Kernel Real4<SimdLayout>::radf4<PF_ALL | PF_ROWS>;
template Real4<SimdLayout>::Kernel Real4<SimdLayout>::radb4<0>;
template Real4<SimdLayout>::Kernel Real4<SimdLayout>::radb4<PF_ALL>;
template Real4<SimdLayout>::Kernel Real4<SimdLayout>::radb4<PF_LINES>;
template Real4<SimdLayout>::Kernel Real4<SimdLayout>::radb4<PF_ALL | PF_LINES>;
template Real4<SimdLayout>::Kernel Real4<SimdLayout>::radb4<PF_ROWS>;
template Real4<SimdLayout>::Kernel Real4<SimdLayout>::radb4<PF_ALL | PF_ROWS>;

/* real radix 5: Real5 (pffft_priv_impl.hpp), instantiated here for its
   place in the object (see the top of that file) */
template Real5<SimdLayout>::Kernel Real5<SimdLayout>::radf5<0>;
template Real5<SimdLayout>::Kernel Real5<SimdLayout>::radf5<PF_ALL>;
template Real5<SimdLayout>::Kernel Real5<SimdLayout>::radb5<0>;
template Real5<SimdLayout>::Kernel Real5<SimdLayout>::radb5<PF_ALL>;

/* real radix 8 and 6 (pffft_priv_impl.hpp), instantiated here for their
   place in the object (see the top of that file) */
template Real8<SimdLayout>::Kernel Real8<SimdLayout>::radf8;
template Real8<SimdLayout>::Kernel Real8<SimdLayout>::radb8<0>;
template Real8<SimdLayout>::Kernel Real8<SimdLayout>::radb8<PF_ALL>;
template Real6<SimdLayout>::Kernel Real6<SimdLayout>::radf6;
template Real6<SimdLayout>::Kernel Real6<SimdLayout>::radb6<0>;
template Real6<SimdLayout>::Kernel Real6<SimdLayout>::radb6<PF_ALL>;

namespace {
/* the size of a list of factors (decompose): the length, the number of factors,
   and at most 23 factors */
constexpr int IFAC_MAX_SIZE = 25;
} /* namespace */

/* The position of element K of a split transform of L levels whose levels
   below the top did not interleave (complex) or deinterleave (real) their
   blocks: with K = j_1 + p_1*(j_2 + p_2*(... + p_L*m)), it is
   j_1*M_1 + ... + j_L*M_L + m (elements of 2 vectors complex, 1 real), M_l
   the length of the blocks of level l. split_pos_next steps from K to K + 1. */
namespace {
typedef struct split_pos {
  int L, p[IFAC_MAX_SIZE], j[IFAC_MAX_SIZE];
  size_t M[IFAC_MAX_SIZE], off;
} split_pos;
} /* namespace */

[[maybe_unused]] static void split_pos_init(split_pos *s, int n, const int *ifac, int levels) {
  int l;
  s->L = levels; s->off = 0;
  for (l = 0; l < levels; ++l) {
    s->p[l] = ifac[2 + l]; s->j[l] = 0;
    n /= s->p[l]; s->M[l] = (size_t)n;
  }
}

[[maybe_unused]] static ALWAYS_INLINE(void) split_pos_next(split_pos *s) {
  int l = 0;
  s->off += s->M[0];
  while (++s->j[l] == s->p[l]) {
    s->j[l] = 0;
    s->off -= (size_t)s->p[l]*s->M[l];
    if (++l == s->L) { s->off += 1; return; }
    s->off += s->M[l];
  }
}

/* the start of a setup (Fft<L>::Setup) */
#include "pffft_setup_head.h"
#if defined(PF_OPS_EIGHT)
#  define PF_SETUP_HEAD pffft_setup_head
#elif defined(PFFFT_DISPATCH)
#  define PF_SETUP_HEAD pffft_variant_head
#endif
/*
  The drivers of the transforms, as templates of the layout L
  (pffft_layout.hpp): its setups, and all functions that depend on the
  number of lanes or on the vector type. Each copy has one instance per
  layout (SimdFft and, with eight lanes, EightFft), which the functions of
  the API at the end of this file call.
  The functions are described where they are defined, below and outside
  the class: inside it they would be implicitly inline, and GCC then inlines
  far more of them (pf_flags(), small and called for whole arrays only, is
  the exception). Whether one is inlined (ALWAYS_INLINE, NEVER_INLINE) is
  said in the class: said at the definition only, it has no effect if
  something has used the class before (a parameter of type SimdFft::Setup
  is enough), and no compiler warns.

  What an instance has depends on its lanes: four, all transforms; eight, the
  complex transforms, which are not split; one (the build without SIMD),
  simpler versions of the functions after the passes. All is declared for
  every layout: a member of a template that nothing uses is not compiled.
*/
namespace {
template <class L>
struct Fft {
  using Ops    = typename L::Ops;
  using Vec    = typename L::Vec;
  using Reg    = typename L::Reg;
  using Union  = typename L::Union;
  using Scalar = typename L::Scalar;
  using Thresholds = PassThresholds<L::wide>;
  static constexpr int lanes = L::lanes;
  /* the transforms besides the complex ones that are not split. Where the
     real ones are one branch of an if, it reads
       if (has_real && transform == PFFFT_REAL) { if constexpr (has_real) ... }
     so that the else stays one: the first has_real drops the test, the second
     the code. */
  static constexpr bool has_real  = lanes != 8;
  static constexpr bool has_split = lanes == 4;
  static constexpr int max_length = 1 << 26; /* of a transform: see new_setup */
  /* those of the flags of pf_flags() that the passes take */
  static constexpr int pass_flags =
      PF_ALL | PF_LINES | (L::wide ? PF_ROWS | PF_RI4 | PF_RI6 | PF_RI8 : 0);
  /* the bits of Setup::top_il */
  static constexpr int TOP_IL_FWD = 1;
  static constexpr int TOP_IL_BWD = 2;
  /* complex transforms of at least this length (N) that are not split run
     cfftf_il_ps (if split_top_fused) and cfftb_il_ps (Setup::top_il). At
     N = 32 the fused sweeps lost 3 to 8% on a Core i7-8700B and a Neoverse
     N2 (and won 6% on a Xeon 6975P and on Cobalt 100 f64); at N = 48 they
     won up to 22% (Core i7-8700B), 15% (Xeon 6975P) and 12% (EPYC 7763). */
  static constexpr int top_il_min_length = 48;
  /* the bits of Setup::ip_compose */
  static constexpr int IP_COMPOSE_FWD = 1;
  static constexpr int IP_COMPOSE_BWD = 2;

  /* one pass of a setup's plan (pass_plan) */
  struct Pass {
    const Scalar *wa; /* the pass's twiddles */
    int ip, l1, ido;
  };

  /* A setup. The public type (SETUP_STRUCT) is never defined: the
     functions of the API take and return pointers to it, and convert them
     to the type of SimdFft (PF_SETUP_OF) or of EightFft. The head of a setup
     says which of the two made it (eight_lanes()). The head
     (pffft_setup_head.h) comes first, before the fields whose types depend on
     the layout. */
  struct Setup {
#ifdef PF_SETUP_HEAD
    PF_SETUP_HEAD head;
#endif
#ifndef PF_OPS_EIGHT
    int     N;      /* in the head if it has lanes (PF_SETUP_N) */
#endif
    /* The array of a transform has S scalars: S = N for a real transform, S = 2*N for a complex one. */
    int     Ncvec;  /* the number of complex vectors in the array, S/(2*lanes) */
    int ifac[IFAC_MAX_SIZE]; /* N/lanes, the number of its factors, and the factors (2, 3, 4, 5, 6 or 8) */
    pffft_transform_t transform;
    Vec *data;       /* the memory for all twiddles, S scalars (2*Ncvec vectors); 'e' and 'twiddle' point into it */
    Scalar *e;       /* the first S - S/lanes scalars: the twiddles between the lanes (none with one lane) */
    Scalar *twiddle; /* the last S/lanes scalars: the twiddles of the passes */
    int split;      /* split levels (split_levels()); if not 0, cfft_split_ps /
                       rfft?_split_ps instead of the drivers of the pass plan
                       (cfftf1_plan_ps / rfft?1_plan_ps) */
    int top_il;     /* a complex transform that is not split: TOP_IL_FWD if
                       the first pass of the forward one reads the interleaved
                       input (cfftf_il_ps), TOP_IL_BWD if the last pass of the
                       backward one writes the interleaved output (cfftb_il_ps) */
    int long_path;  /* split or top_il: transform_long runs the transform */
    int nf_odd;     /* the number of passes (of the blocks if split), odd or even;
                       flipped once per split level below the top of a composed
                       complex transform (setup_long_path) */
    int bwd_flip;   /* split_real_bwd_flip(): the backward real transform ends in the
                       other array than nf_odd says */
    int ip_compose; /* composed (thr.compose): the directions, IP_COMPOSE_FWD and
                       IP_COMPOSE_BWD, that compose in place too; in place, the
                       others sweep per level (thr_lv, nf_odd_lv), which ends in
                       the output there where the composed transform would need
                       the copy at the end (setup_long_path) */
    int nf_odd_lv;  /* nf_odd for a sweep per level */
    int pf;         /* pf_flags() of the arrays of the transform */
    Thresholds thr; /* the thresholds of pf_flags(), for the blocks of split transforms */
    Thresholds thr_lv; /* thr for a sweep per level (compose 0) */
    /* The pass plan (pass_plan), for the transform if it is not split. With
       one lane there is no plan. An array cannot be empty, so one unused
       element remains there. */
    Pass pass[lanes == 1 ? 1 : IFAC_MAX_SIZE - 2];
    /* new (p) Setup starts a setup's lifetime in the memory of malloc()
       (new_setup); with only this one, no other new of it compiles. Always
       inline: called, GCC warns that free() does not match it
       (-Wmismatched-new-delete) */
    static ALWAYS_INLINE(void *) operator new(std::size_t, void *p) noexcept { return p; }
  };
  /* what makes a Setup in malloc()'s memory a C-like object: no
     constructor runs, no destructor is needed (free() releases it), malloc()
     aligns it, and the head is at its start, where eight_lanes() and the
     dispatcher read it (pffft_setup_head.h) */
  static_assert(std::is_standard_layout<Setup>::value, "Setup: standard layout");
  static_assert(std::is_trivially_default_constructible<Setup>::value, "Setup: no constructor");
  static_assert(std::is_trivially_copyable<Setup>::value, "Setup: trivially copyable");
  static_assert(std::is_trivially_destructible<Setup>::value, "Setup: freed without a destructor");
  static_assert(alignof(Setup) <= alignof(std::max_align_t), "Setup: aligned by malloc()");
#ifdef PF_SETUP_HEAD
  static_assert(offsetof(Setup, head) == 0, "Setup: the head first");
#endif

  /* the flags of the passes over arrays of `bytes` */
  static int pf_flags(size_t bytes, Thresholds t) {
    int f = 0;
    if (L::prefetch) f |= (bytes >= t.pf_min ? PF_ALL : 0) | (bytes >= t.pf_min/2 ? PF_FIRST : 0);
    if (L::whole_lines && bytes >= t.ln_min) f |= PF_LINES;
    if constexpr (L::wide) {
      if (bytes >= t.rows_min && bytes <= t.rows_max) f |= PF_ROWS;
      if (bytes >= t.ri_min) f |= (bytes <= t.ri4_max ? PF_RI4 : 0) | (bytes <= t.ri6_max ? PF_RI6 : 0) |
                                  (bytes <= t.ri8_max ? PF_RI8 : 0);
    }
    return f;
  }

  /* the setup */
  static Thresholds pass_thresholds(pffft_transform_t transform, const pffft_tuning_t *t);
  static NEVER_INLINE(void) setup_long_path(Setup *s, size_t level_sweeps_min);
  static NEVER_INLINE(void) destroy_setup(Setup *s);
  static Setup *new_setup(int N, pffft_transform_t transform, const pffft_tuning_t *t);

  /* the factors and the twiddles */
  static void cos_sin_2pi_ps(int m, int n, Scalar *c, Scalar *s);
  static void lane_twiddles(int N, int Ncvec, Scalar *e);
  static bool factorize_real(int n, int *ifac, size_t radix6_max);
  static bool factorize_complex(int n, int *ifac);
  static void pass_twiddles_real(int n, const int *ifac, Scalar *wa);
  static void pass_twiddles_complex(int n, const int *ifac, Scalar *wa);

  /* the passes, one after the other over the whole array */
  static ALWAYS_INLINE(void) rfftf_pass_ps(int ip, int ido, int l1, const Vec *in, Vec *out, const Scalar *wa,
                                           int pf);
  static ALWAYS_INLINE(void) rfftb_pass_ps(int ip, int ido, int l1, const Vec *in, Vec *out, const Scalar *wa,
                                           int pf);
  static ALWAYS_INLINE(void) cfft_pass_ps(int ip, int ido, int l1, const Vec *in, Vec *out, const Scalar *wa,
                                          int isign, int pf);
  static NEVER_INLINE(Vec *) rfftf1_ps(int n, const Vec *input_readonly, Vec *work1, Vec *work2, const Scalar *wa,
                                       const int *ifac, int pf_mask);
  static ALWAYS_INLINE(void) rfftb1_passes(int first, int last, int n, const Scalar *wa, const int *ifac, int pf,
                                           int *l1, int *iw, Vec **in, Vec **out, Vec *work1, Vec *work2);
  static NEVER_INLINE(Vec *) rfftb1_ps(int n, const Vec *input_readonly, Vec *work1, Vec *work2, const Scalar *wa,
                                       const int *ifac, int pf_mask);
  static NEVER_INLINE(Vec *) cfftf1_ps(int n, const Vec *input_readonly, Vec *work1, Vec *work2, const Scalar *wa,
                                       const int *ifac, int isign, int pf_mask);

  /* the split transforms: their blocks one after the other */
  static int split_levels(int n, const int *ifac, size_t vec_per_elem, size_t split_max);
  static NEVER_INLINE(void) split_interleave(int p, int M, int e, const Vec *src, Vec *dst);
  static NEVER_INLINE(void) split_deinterleave(int p, int M, int e, const Vec *src, Vec *dst);
  static Vec *cfft_split_ps(int n, Vec *a, Vec *b, const Scalar *wa, const int *ifac, int isign, int levels,
                            Thresholds thr);
  static Vec *cfft_split_sub_ps(int n, Vec *a, Vec *b, const Scalar *wa, const int *ifac, int isign, int levels,
                                Thresholds thr);
  static Vec *cfft_split_blocks_ps(int n, Vec *a, Vec *b, const Scalar *wa, const int *ifac, int isign, int levels,
                                   Thresholds thr);
  static NEVER_INLINE(void) split_real_dein_composed(int n, const int *ifac, int levels, int r,
                                                     const Vec * RESTRICT in, Vec * RESTRICT dst);
  static NEVER_INLINE(void) split_real_inter_composed(int n, const int *ifac, int levels, int r,
                                                      const Vec * RESTRICT src, Vec * RESTRICT out);
  static NEVER_INLINE(Vec *) rfftf1_from2_ps(int n, Vec *in, Vec *work1, Vec *work2, const Scalar *wa,
                                             const int *ifac, int pf_mask);
  static NEVER_INLINE(Vec *) rfftb1_but_last_ps(int n, const Vec *input_readonly, Vec *work1, Vec *work2,
                                                const Scalar *wa, const int *ifac, int pf_mask);
  static Vec *rfftf_split_up_ps(int n, Vec *x, Vec *y, const Scalar *wa, const int *ifac, int levels,
                                Thresholds thr);
  static Vec *rfftb_split_down_ps(int n, Vec *x, Vec *y, const Scalar *wa, const int *ifac, int levels,
                                  Thresholds thr);
  static Vec *rfftf_split_ps(int n, const Vec *in, Vec *a, Vec *b, const Scalar *wa, const int *ifac, int levels,
                             Thresholds thr);
  static Vec *rfftb_split_ps(int n, Vec *a, Vec *b, const Scalar *wa, const int *ifac, int levels, Thresholds thr);

  /* the first pass of a split complex transform, fused with the sweep before it */
  static int split_top_fused(int p, int M);
  static void split_top_ps(int p, int mode, int M, const Vec *in, Vec *ch, const Scalar *wa, const Vec *e, Vec *tmp,
                           size_t chunk, int pf);
  static NEVER_INLINE(void) split_top_inplace_ps(int p, int mode, int M, Vec *x, Vec *y, const Scalar *wa,
                                                 const Vec *e, int pf);

  /* the passes of a setup that is not split, by its plan */
  static void pass_plan(int n, const int *ifac, const Scalar *wa, int cplx, Pass *pass);
  static NEVER_INLINE(Vec *) cfftf1_plan_ps(int nf, const Pass *pass, const Vec *input_readonly, Vec *work1,
                                            Vec *work2, int isign, int pf_mask);
  static NEVER_INLINE(Vec *) cfftf_il_ps(int nf, const Pass *pass, const Vec *in, Vec *x, Vec *y, int pf_mask);
  static NEVER_INLINE(Vec *) cfftb_il_ps(int nf, const Pass *pass, const Vec *input, Vec *work1, Vec *work2,
                                         int pf_mask);
  static NEVER_INLINE(Vec *) rfftf1_plan_ps(int nf, const Pass *pass, const Vec *input_readonly, Vec *work1,
                                            Vec *work2, int pf_mask);
  static ALWAYS_INLINE(void) rfftb1_plan_passes(int first, int last, const Pass *pass, int pf, Vec **in, Vec **out,
                                                Vec *work1, Vec *work2);
  static NEVER_INLINE(Vec *) rfftb1_plan_ps(int nf, const Pass *pass, const Vec *input_readonly, Vec *work1,
                                            Vec *work2, int pf_mask);

  /* between the order of the passes and the canonical one */
  static ALWAYS_INLINE(void) zreorder(const Setup *setup, const Scalar *in, Scalar *out, pffft_direction_t direction);
  static void reversed_copy(int N, const Vec *in, int in_stride, Vec *out);
  static void unreversed_copy(int N, const Vec *in, Vec *out, int out_stride);

  /* the step after the forward passes (finalize) and before the backward ones
     (preprocess) */
  static void cplx_finalize(int Ncvec, const Vec *in, Vec *out, const Vec *e);
  static void cplx_preprocess(int Ncvec, const Vec *in, Vec *out, const Vec *e);
  static ALWAYS_INLINE(void) real_finalize_4x4(const Vec *in0, const Vec *in1, const Vec *in, const Vec *e, Vec *out);
  static NEVER_INLINE(void) real_finalize(int Ncvec, const Vec *in, Vec *out, const Vec *e);
  static ALWAYS_INLINE(void) real_preprocess_4x4(const Vec *in, const Vec *e, Vec *out, int first);
  static NEVER_INLINE(void) real_preprocess(int Ncvec, const Vec *in, Vec *out, const Vec *e);

  /* the same fused with the reordering */
  static ALWAYS_INLINE(void) store_pairs(Reg a, Reg b, Scalar *p0, Scalar *p1, Scalar *p2, Scalar *p3);
  static ALWAYS_INLINE(void) load_pairs(const Scalar *p0, const Scalar *p1, const Scalar *p2, const Scalar *p3,
                                        Vec *a, Vec *b);
  static NEVER_INLINE(void) cplx_finalize_reorder(int Ncvec, const Vec *in, Vec *out, const Vec *e, int lines);
  static NEVER_INLINE(void) cplx_reorder_preprocess(int Ncvec, const Vec *in, Vec *out, const Vec *e);
  static ALWAYS_INLINE(void) cplx_finalize_block(const Vec *in, const Vec *e, int k, Vec *x);
  static ALWAYS_INLINE(void) cplx_finalize_reorder_loop(int dk, const Vec *in, Vec *out, const Vec *e, const int nb);
  static ALWAYS_INLINE(void) real_finalize_reorder_loop(int dk, const Vec *in, Vec *out, const Vec *e, Vec *o,
                                                        const int nb);
  static NEVER_INLINE(void) real_finalize_reorder(int Ncvec, const Vec *in, Vec *out, const Vec *e, int lines);

  /* the last pass of a split complex transform, fused with the step after it */
  static ALWAYS_INLINE(void) split_cplx_last_block(int p, int M, const Vec *src, const Vec *e, int k, int *j, int *m,
                                                   Vec *x);
  static ALWAYS_INLINE(void) split_cplx_last_loop(int p, int M, const Vec *src, Vec *out, const Vec *e, int reorder,
                                                  const int nb);
  static NEVER_INLINE(void) split_cplx_last(int p, int M, const Vec *src, Vec *out, const Vec *e, int backward,
                                            int reorder, int lines);
  static ALWAYS_INLINE(void) split_cplx_last_cblock(const Vec *src, const Vec *e, int k, split_pos *pos, Vec *x);
  static ALWAYS_INLINE(void) split_cplx_last_cloop(int Ncvec, const Vec *src, Vec *out, const Vec *e, split_pos *pos,
                                                   int reorder, const int nb);
  static NEVER_INLINE(void) split_cplx_last_composed(int Ncvec, const int *ifac, int levels, const Vec *src, Vec *out,
                                                     const Vec *e, int backward, int reorder, int lines);

  /* the reordering fused with the step after it, for real transforms */
  static ALWAYS_INLINE(void) unreversed_pair(int j, int dk, const Vec *in, Vec *o0, Vec *o1);
  static ALWAYS_INLINE(void) zreorder_backward_block(int k, int dk, const Vec *in, Vec *blk);
  static NEVER_INLINE(void) real_reorder_preprocess(int Ncvec, const Vec *in, Vec *out, const Vec *e);

  /* the transforms */
  static ALWAYS_INLINE(void) transform_body_1(const Setup *setup, const Scalar *finput, Scalar *foutput, Vec *scratch,
                                              pffft_direction_t direction, int ordered);
  static ALWAYS_INLINE(void) transform_body_n(const Setup *setup, const Scalar *finput, Scalar *foutput, Vec *scratch,
                                              pffft_direction_t direction, int ordered);
  static ALWAYS_INLINE(void) transform_body(const Setup *setup, const Scalar *finput, Scalar *foutput, Vec *scratch,
                                            pffft_direction_t direction, int ordered);
  static NEVER_INLINE(void) transform_on_stack(const Setup *setup, const Scalar *finput, Scalar *foutput,
                                               pffft_direction_t direction, int ordered);
  static NEVER_INLINE(int) transform_top_il(const Setup *setup, const Vec *vinput, Vec *buff0, Vec *buff1, int ib,
                                            pffft_direction_t direction, int ordered);
  static NEVER_INLINE(int) transform_long(const Setup *setup, const Vec *vinput, Vec *buff0, Vec *buff1, int ib,
                                          pffft_direction_t direction, int ordered);

  /* The products of two transforms. zconvolve_accumulate and zconvolve_scale take the factor by reference: the NEON
     backend reads the factor through a pointer, and GCC's stack protector guards a function that takes the address of
     a local variable. A parameter by value would become such a variable when the function is inlined. */
  static ALWAYS_INLINE(void) zconvolve_accumulate(const Setup *s, const Scalar *a, const Scalar *b, Scalar *ab,
                                                  const Scalar &scaling);
  static ALWAYS_INLINE(void) zconvolve_scale(const Setup *s, const Scalar *a, const Scalar *b, Scalar *ab,
                                             const Scalar &scaling);
  static ALWAYS_INLINE(void) zconvolve(const Setup *s, const Scalar *a, const Scalar *b, Scalar *ab);
  static ALWAYS_INLINE(int) zconvert_zp(const Setup *s, const Scalar *in, Scalar *out, Scalar scaling);
  static ALWAYS_INLINE(int) zconvolve_zp(const Setup *s, const Scalar *x, const Scalar *hzp, Scalar *ab);
};
using SimdFft  = Fft<SimdLayout>;
using EightFft = Fft<EightLayout>;
} /* namespace */

#ifdef PF_OPS_EIGHT
#  define PF_SETUP_N(s) ((s)->head.N)
#else
#  define PF_SETUP_N(s) ((s)->N)
#endif

/* Only this copy calls it, but it stays external: benchmarks/layout.py
   finds the copies by it. Without extern "C", a function with a parameter
   of a type of this copy (SimdFft::Setup, and Vec where it is a struct)
   is as good as static, and no compiler warns. This declaration gives the
   definition C linkage whether or not it says so itself. */
extern "C" void FUNC_TRANSFORM_INTERNAL(const SimdFft::Setup *setup, const Scalar *input, Scalar *output,
                                        SimdFft::Vec *scratch, pffft_direction_t direction, int ordered);

#define PF_SETUP_OF(h) ((SimdFft::Setup *)(h))
#define PF_CSETUP_OF(h) ((const SimdFft::Setup *)(h))

/* Whether s is a setup of EightFft. Only a copy with eight lanes makes such
   setups, and only its setups have the number of lanes in their head
   (pffft_setup_head.h). Elsewhere the answer is a constant, and the compiler
   leaves out the calls of EightApi below. */
static ALWAYS_INLINE(bool) eight_lanes(const SETUP_STRUCT *s) {
  return SimdBackend::has_eight && ((const pffft_setup_head *)s)->lanes != SimdFft::lanes;
}

/* one radix-ip pass of the real forward FFT, as in rfftf1_ps; wa: its twiddles */
template <class L>
void Fft<L>::rfftf_pass_ps(int ip, int ido, int l1, const Vec *in, Vec *out, const Scalar *wa, int pf) {
  (void)pf;
  switch (ip) {
    case 5: {
      int ix2 = ido;
      int ix3 = ix2 + ido;
      int ix4 = ix3 + ido;
      Real5<L>::callf(pf, ido, l1, in, out, &wa[0], &wa[ix2], &wa[ix3], &wa[ix4]);
    } break;
    case 8:
      assert(ido == 1);
      Real8<L>::radf8(l1, in, out);
      break;
    case 6:
      assert(ido == 1);
      Real6<L>::radf6(l1, in, out);
      break;
    case 4: {
      int ix2 = ido;
      int ix3 = ix2 + ido;
      Real4<L>::callf(pf, ido, l1, in, out, &wa[0], &wa[ix2], &wa[ix3]);
    } break;
    case 3: {
      int ix2 = ido;
      Real3<L>::callf(pf, ido, l1, in, out, &wa[0], &wa[ix2]);
    } break;
    case 2:
      Real2<L>::callf(pf, ido, l1, in, out, &wa[0]);
      break;
    default:
      assert(0);
      break;
  }
}

/* one radix-ip pass of the real backward FFT, as in rfftb1_ps */
template <class L>
void Fft<L>::rfftb_pass_ps(int ip, int ido, int l1, const Vec *in, Vec *out, const Scalar *wa, int pf) {
  (void)pf;
  switch (ip) {
    case 5: {
      int ix2 = ido;
      int ix3 = ix2 + ido;
      int ix4 = ix3 + ido;
      Real5<L>::callb(pf, ido, l1, in, out, &wa[0], &wa[ix2], &wa[ix3], &wa[ix4]);
    } break;
    case 8:
      assert(ido == 1);
      Real8<L>::callb(pf, l1, in, out);
      break;
    case 6:
      assert(ido == 1);
      Real6<L>::callb(pf, l1, in, out);
      break;
    case 4: {
      int ix2 = ido;
      int ix3 = ix2 + ido;
      Real4<L>::callb(pf, ido, l1, in, out, &wa[0], &wa[ix2], &wa[ix3]);
    } break;
    case 3: {
      int ix2 = ido;
      Real3<L>::callb(pf, ido, l1, in, out, &wa[0], &wa[ix2]);
    } break;
    case 2:
      Real2<L>::callb(pf, ido, l1, in, out, &wa[0]);
      break;
    default:
      assert(0);
      break;
  }
}

/* pf_mask: pf_flags() of its arrays, of which only pass_flags counts here */
template <class L>
typename Fft<L>::Vec *Fft<L>::rfftf1_ps(int n, const Vec *input_readonly, Vec *work1, Vec *work2, const Scalar *wa,
                                        const int *ifac, int pf_mask) {
  Vec *in  = (Vec*)input_readonly;
  Vec *out = (in == work2 ? work1 : work2);
  int nf = ifac[1], k1;
  int l2 = n;
  int iw = n-1;
  const int pf = pf_mask & pass_flags; /* the same for every pass */
  (void)pf;
  assert(in != out && work1 != work2);
  for (k1 = 1; k1 <= nf; ++k1) {
    int kh = nf - k1;
    int ip = ifac[kh + 2];
    int l1 = l2 / ip;
    int ido = n / l2;
    iw -= (ip - 1)*ido;
    rfftf_pass_ps(ip, ido, l1, in, out, &wa[iw], pf);
    l2 = l1;
    if (out == work2) {
      out = work1; in = work2;
    } else {
      out = work2; in = work1;
    }
  }
  return in; /* this is in fact the output .. */
} /* rfftf1 */

/* the passes first .. last of rfftb1_ps, all with the prefetching pf; l1, iw
   and the buffers carry from one call to the next */
template <class L>
void Fft<L>::rfftb1_passes(int first, int last, int n, const Scalar *wa, const int *ifac, int pf, int *l1, int *iw,
                           Vec **in, Vec **out, Vec *work1, Vec *work2) {
  int k1;
  for (k1 = first; k1 <= last; k1++) {
    int ip = ifac[k1 + 1];
    int l2 = ip * *l1;
    int ido = n / l2;
    rfftb_pass_ps(ip, ido, *l1, *in, *out, &wa[*iw], pf);
    *l1 = l2;
    *iw += (ip - 1)*ido;
    if (*out == work2) {
      *out = work1; *in = work2;
    } else {
      *out = work2; *in = work1;
    }
  }
}

/* pf_mask: pf_flags() of its arrays */
template <class L>
typename Fft<L>::Vec *Fft<L>::rfftb1_ps(int n, const Vec *input_readonly, Vec *work1, Vec *work2, const Scalar *wa,
                                        const int *ifac, int pf_mask) {
  Vec *in  = (Vec*)input_readonly;
  Vec *out = (in == work2 ? work1 : work2);
  int nf = ifac[1];
  int l1 = 1;
  int iw = 0;
  const int pf = pf_mask & pass_flags; /* the same for every pass */
  /* the first pass writes a buffer this transform has not touched yet,
     often out of L1: its stores stall without prefetches already from half
     of the prefetch threshold on (f64 real 1920 to 2560 on Xeons: 2 to 9%) */
  const int pf_first = (pf_mask & PF_FIRST ? PF_ALL : 0) | (pf_mask & PF_LINES);
  (void)pf; (void)pf_first;
  assert(in != out);
  if constexpr (L::prefetch) {
    /* The first pass on its own, the others in a loop. Chosen per pass in
       one loop (k1 == 1 ? pf_first : pf), short real transforms ran 3 to 8%
       slower on a Core i7-8700B with Clang (f32 and f64, n = 64 to 160), at
       every code layout: Clang no longer peeled the first pass, as it had
       while pf_first came from the length. Without L::prefetch, pf_first
       does not matter: one loop, as before. */
    rfftb1_passes(1, 1, n, wa, ifac, pf_first, &l1, &iw, &in, &out, work1, work2);
    rfftb1_passes(2, nf, n, wa, ifac, pf, &l1, &iw, &in, &out, work1, work2);
  } else {
    rfftb1_passes(1, nf, n, wa, ifac, pf, &l1, &iw, &in, &out, work1, work2);
  }
  return in; /* this is in fact the output .. */
}

/*
  The factors of a transform and the twiddles of its passes. n is the length
  in vectors: complex ones for a complex transform, real ones for a real
  transform.

  A list of factors, ifac, has IFAC_MAX_SIZE elements: ifac[0] is n, ifac[1]
  the number of factors, and the factors start at ifac[2]. Each factor is the
  radix of a pass. The complex transforms and the backward real one run the
  passes in the order of the list, the forward real transform in the reverse
  order. The pass of factor ip has
    l1   the product of the factors before ip,
    ido  n / (l1*ip), the product of the factors after ip,
  in all transforms.
*/

/* Divides n by the numbers in ntryh (0 ends them), by each one as often as
   possible, and writes the list ifac. The factors are in the order of ntryh,
   but a 2 goes to the start of the list. Returns false if n has other factors
   too: the list then holds only those found. */
static bool decompose(int n, int *ifac, const int *ntryh) {
  int nl = n, nf = 0, i, j = 0;
  for (j=0; ntryh[j]; ++j) {
    int ntry = ntryh[j];
    while (nl != 1) {
      int nq = nl / ntry;
      int nr = nl - ntry * nq;
      if (nr == 0) {
        assert(2 + nf < IFAC_MAX_SIZE);
        ifac[2+nf++] = ntry;
        nl = nq;
        if (ntry == 2 && nf != 1) {
          for (i = 2; i <= nf; ++i) {
            int ib = nf - i + 2;
            ifac[ib + 1] = ifac[ib];
          }
          ifac[2] = 2;
        }
      } else break;
    }
  }
  ifac[0] = n;
  ifac[1] = nf;
  return nl == 1;
}

/*
  cos and sin of 2*pi*m/n, for every twiddle table of the setup.

  m is reduced exactly, in integers, to the first quadrant and then to an
  angle of at most pi/4, and only that angle is rounded, once, in double
  precision: the twiddles are within about an ulp of double precision (and
  as good as rounded in single). Computing cos(fi*(ld*(2*pi/n))) instead
  rounds the angle three times and leaves an error proportional to it, up
  to several ulps near 2*pi; that error is the same in every transform of
  the setup, so it adds up over the passes rather than averaging out, and
  it was most of the error of the f64 transforms (complex 98304: 7.0e-16
  against an exact transform, 2.7e-16 with these twiddles).
  0 <= m, 0 < n, and 4*m must not overflow (n <= max_length).
*/
template <class L>
void Fft<L>::cos_sin_2pi_ps(int m, int n, Scalar *c, Scalar *s) {
  int q, r, swap = 0;
  double x, cx, sx, t;
  m %= n;
  q = (4*m) / n;               /* the angle is (q + r/n)*pi/2, 0 <= r < n */
  r = 4*m - q*n;
  if (2*r > n) {               /* pi/2*r/n = pi/2 - pi/2*(n - r)/n */
    r = n - r;
    swap = 1;
  }
  x = (0.5*M_PI*r) / n;        /* 0 <= x <= pi/4 */
  cx = cos(x);
  sx = sin(x);
  if (swap) { t = cx; cx = sx; sx = t; }
  switch (q) {
    case 0:  *c = (Scalar)cx;  *s = (Scalar)sx;  break;
    case 1:  *c = (Scalar)-sx; *s = (Scalar)cx;  break;
    case 2:  *c = (Scalar)-cx; *s = (Scalar)-sx; break;
    default: *c = (Scalar)sx;  *s = (Scalar)-cx; break;
  }
}

/* The twiddles that combine the lanes of a transform of length N, for the
   reordering (finalize and preprocess): for k = 0 .. Ncvec-1 and
   m = 1 .. lanes-1 the pair
     cos, sin of -2*pi*m*k/N.
   e holds a block of 2*(lanes-1) vectors for every `lanes` values of k: the
   cosines of m = 1, one k per lane, then the sines of m = 1, the cosines of
   m = 2 and so on. Ncvec is a multiple of lanes. One lane needs none. */
template <class L>
void Fft<L>::lane_twiddles(int N, int Ncvec, Scalar *e) {
  for (int k = 0; k < Ncvec; ++k) {
    int i = k/lanes;
    int j = k%lanes;
    for (int m = 0; m < lanes-1; ++m) {
      Scalar *c = &e[(2*(i*(lanes-1) + m) + 0) * lanes + j], *sn = &e[(2*(i*(lanes-1) + m) + 1) * lanes + j];
      cos_sin_2pi_ps((m+1)*k, N, c, sn);
      *sn = -*sn;
    }
  }
}

/* The factors of a real transform of n vectors, 8, 6, 5, 4, 3 or 2 each. An 8
   or a 6 is always the last factor, and there is at most one of them.
   radix6_max is the largest transform, in bytes per array of n vectors, that
   takes a radix-6 instead of a radix-8 pass where it can (pffft_tuning_t).
   Returns false if n has a prime factor other than 2, 3 and 5. */
template <class L>
bool Fft<L>::factorize_real(int n, int *ifac, size_t radix6_max) {
  static const int ntryh[] = { 4,2,3,5,0 };
  int k1;

  if (!decompose(n, ifac, ntryh)) return false;
  int nf = ifac[1];

  /* decompose() puts the lone factor 2, if there is one, first, then the
     4s, then the 3s and 5s: [2, 4, ..., 3, ..., 5, ...]. Merge the 2 and a
     4 into a radix-8 pass at the end, where ido == 1 and Real8 needs
     no twiddles, as factorize_complex does: [4, ..., 3, ..., 5, ..., 8]. The
     3s and 5s, which {4,2,3,5} puts last so that their ido is odd, then
     get an even ido, which their passes handle (see Real3). The
     twiddle table is filled the same way for an even ido: (ido-1)/2 pairs
     per leg, i.e. none for the element ido-1, which needs none.

     Where there is a 3 and an array of the transform takes at most
     radix6_max (32 KiB by default), merge the 2 and a 3 into a radix-6 pass at the end
     instead: [4, ..., 3 (one fewer), ..., 5, ..., 6]. In cache that was
     faster than the radix-8 merge (transform length N = 384, i.e.
     n = 96: f32 8-10% on two Xeons, 1% on an Apple M2; f64 3-9%), out of
     cache slower (N = 24576, f32 and f64: 1-5%). */
  if (nf >= 2 && ifac[2] == 2 && ifac[3] == 4) {
    int i3 = 0;
    if ((size_t)n * sizeof(Vec) <= radix6_max)
      for (k1 = 4; k1 <= nf+1; ++k1) if (ifac[k1] == 3) { i3 = k1; break; }
    if (i3) {
      for (k1 = 2; k1 < i3-1; ++k1) ifac[k1] = ifac[k1+1];
      for (k1 = i3-1; k1 < nf; ++k1) ifac[k1] = ifac[k1+2];
      ifac[nf] = 6;
    } else {
      for (k1 = 2; k1 < nf; ++k1) ifac[k1] = ifac[k1+2];
      ifac[nf] = 8;
    }
    ifac[1] = --nf;
  }
  return true;
}

/* The factors of a complex transform of n vectors, 8, 6, 5, 4, 3 or 2 each. An
   8 or a 6 is always the last factor, and there is at most one of them.
   Returns false if n has a prime factor other than 2, 3 and 5. */
template <class L>
bool Fft<L>::factorize_complex(int n, int *ifac) {
  static const int ntryh[] = { 5,3,4,2,0 };
  int k1;

  if (!decompose(n, ifac, ntryh)) return false;
  int nf = ifac[1];

  /* decompose() puts the lone factor 2, if there is one, first and the 4s
     last: [2, ..., 4]. Merge the 2 into the last 4 as one radix-8 pass:
     one pass fewer over the data, and the radix-2 pass that goes away is
     one with twiddles. The last pass has ido == 1 (idot == 2 in
     cfftf1_ps), hence no twiddles, so passf8 holds only its 8 inputs
     and temporaries. Factoring by {5,3,8,4,2} instead, which makes all
     but the last radix-8 pass one with twiddles, made complex transforms of
     length N = 16384 with four lanes (n = N/4 = 4096: 8, 8, 8, 8) 15-27%
     slower (2ce8a89), likely because a radix-8 butterfly with 7 twiddle
     multiplies holds about 40 vectors live.
     Where there is also a 3, the 2 and a 3 become a radix-6 pass at the
     end instead, as twiddle-free as the radix-8 one (passf6):
     [2, 5.., 3, 3.., 4..] -> [5.., 3.., 4.., 6]. The radix-2 and a
     radix-3 pass with twiddles go away, and all the 4s stay. The other
     factors keep their order.
     With one lane, n may have no factor 4. Then:
     - a 2 and a 3 still become a 6 at the end: n = 6 is [6], n = 18 is
       [3, 6], n = 30 is [5, 6];
     - a 2 without a 3 stays a radix-2 pass, the first: n = 2 is [2],
       n = 10 is [2, 5];
     - without a 2, the factors stay as they are, and the last pass is a 3
       or a 5: n = 15 is [5, 3].
     pass_twiddles_complex writes only trivial twiddles for the 6 (ido == 1),
     and passf6 does not read them, as for the 8. */
  if constexpr (lanes == 8) {
    /* Eight lanes, where n = N/8 has a 3 but no lone 2 (an even power of 2):
       the last 4 becomes 2*2. One 2 is merged with a 3 below, the other
       stays a radix-2 pass:
       [5.., 3, 3.., 4.., 4] -> [2, 5.., 3, 3.., 4.., 2] ->
       [5.., 3.., 4.., 2, 6]. The number of passes stays the same, and so do
       the other 3s: n = 144 is [3, 3, 4, 4] at first and [3, 4, 2, 6] at the
       end. The radix-3 pass with twiddles that goes away made those lengths
       up to 6% less accurate than four lanes (f64 complex 1920). Four lanes
       keep their factors, and their bits. */
    if (nf >= 2 && ifac[2] != 2 && ifac[nf+1] == 4) {
      int k3 = 0;
      for (k1 = 2; k1 <= nf+1; ++k1)
        if (ifac[k1] == 3) k3 = k1;
      if (k3) {
        assert(nf + 3 <= IFAC_MAX_SIZE);
        for (k1 = nf+1; k1 >= 2; --k1) ifac[k1+1] = ifac[k1];
        ifac[2] = 2;
        ifac[nf+2] = 2;
        ifac[1] = ++nf;
      }
    }
  }
  if (nf >= 2 && ifac[2] == 2) {
    int k3 = 0;
    for (k1 = 3; k1 <= nf+1; ++k1)
      if (ifac[k1] == 3) k3 = k1;
    if (k3) {
      int m = 2;
      for (k1 = 3; k1 <= nf+1; ++k1)
        if (k1 != k3) ifac[m++] = ifac[k1];
      ifac[m] = 6;  /* m == nf */
      ifac[1] = --nf;
    } else if (ifac[nf+1] == 4) {
      for (k1 = 2; k1 <= nf; ++k1) ifac[k1] = ifac[k1+1];
      ifac[nf] = 8;
      ifac[1] = --nf;
    }
  }
  return true;
}

/* The twiddles of the passes of a real transform of n vectors with the
   factors ifac, as rfftf1_ps, rfftb1_ps and pass_plan take them: pass after
   pass in the order of the factors, and for each pass the legs j = 1..ip-1, of
   ido scalars each. A leg holds the pairs
     cos, sin of 2*pi*i*j*l1/n    for i = 1 .. (ido-1)/2.
   One scalar of a leg remains unused if ido is odd, two if ido is even. The
   last pass has ido == 1 and so no twiddles. wa has room for n-1 scalars, the
   sum of (ip-1)*ido over the passes. */
template <class L>
void Fft<L>::pass_twiddles_real(int n, const int *ifac, Scalar *wa) {
  int l1 = 1;
  for (int k = 0; k < ifac[1]; ++k) {
    int ip = ifac[2+k], ido = n / (l1*ip);
    for (int j = 1; j < ip; ++j) {
      for (int i = 1; 2*i < ido; ++i) cos_sin_2pi_ps(i*j*l1, n, &wa[2*i-2], &wa[2*i-1]);
      wa += ido;
    }
    l1 *= ip;
  }
}

/* The twiddles of the passes of a complex transform of n vectors with the
   factors ifac, as cfftf1_ps and pass_plan take them: pass after pass in the
   order of the factors, and for each pass the legs j = 1..ip-1, of ido pairs
   each. A leg holds the pairs
     cos, sin of 2*pi*i*j*l1/n    for i = 0 .. ido-1.
   wa has room for 2*(n-1) scalars, twice the sum of (ip-1)*ido over the
   passes. */
template <class L>
void Fft<L>::pass_twiddles_complex(int n, const int *ifac, Scalar *wa) {
  int l1 = 1;
  for (int k = 0; k < ifac[1]; ++k) {
    int ip = ifac[2+k], ido = n / (l1*ip);
    for (int j = 1; j < ip; ++j) {
      for (int i = 0; i < ido; ++i) cos_sin_2pi_ps(i*j*l1, n, &wa[2*i], &wa[2*i+1]);
      wa += 2*ido;
    }
    l1 *= ip;
  }
}


/* one radix-ip pass of the complex FFT, as in cfftf1_ps; wa: its twiddles */
template <class L>
void Fft<L>::cfft_pass_ps(int ip, int ido, int l1, const Vec *in, Vec *out, const Scalar *wa, int isign, int pf) {
  int idot = ido + ido;
  (void)pf;
  switch (ip) {
    case 8: {
      Cplx8<L>::call(pf, idot, l1, in, out, isign);
    } break;
    case 6: {
      Cplx6<L>::call(pf, idot, l1, in, out, isign);
    } break;
    case 5: {
      int ix2 = idot;
      int ix3 = ix2 + idot;
      int ix4 = ix3 + idot;
      Cplx5<L>::passf5(idot, l1, in, out, &wa[0], &wa[ix2], &wa[ix3], &wa[ix4], isign);
    } break;
    case 4: {
      int ix2 = idot;
      int ix3 = ix2 + idot;
      Cplx4<L>::call(pf, idot, l1, in, out, &wa[0], &wa[ix2], &wa[ix3], isign);
    } break;
    case 2: {
      Cplx2<L>::passf2(idot, l1, in, out, &wa[0], isign);
    } break;
    case 3: {
      int ix2 = idot;
      Cplx3<L>::call(pf, idot, l1, in, out, &wa[0], &wa[ix2], isign);
    } break;
    default:
      assert(0);
  }
}

/* pf_mask: pf_flags() of its arrays, of which only pass_flags counts here.
   Not inlined: the split transforms call it for their blocks, out of line
   as when the transforms that are not split called it too. */
template <class L>
typename Fft<L>::Vec *Fft<L>::cfftf1_ps(int n, const Vec *input_readonly, Vec *work1, Vec *work2, const Scalar *wa,
                                        const int *ifac, int isign, int pf_mask) {
  Vec *in  = (Vec*)input_readonly;
  Vec *out = (in == work2 ? work1 : work2);
  int nf = ifac[1], k1;
  int l1 = 1;
  int iw = 0;
  const int pf = pf_mask & pass_flags; /* the same for every pass */
  (void)pf;
  assert(in != out && work1 != work2);
  for (k1=2; k1<=nf+1; k1++) {
    int ip = ifac[k1];
    int l2 = ip*l1;
    int ido = n / l2;
    cfft_pass_ps(ip, ido, l1, in, out, &wa[iw], isign, pf);
    l1 = l2;
    iw += (ip - 1)*2*ido;
    if (out == work2) {
      out = work1; in = work2;
    } else {
      out = work2; in = work1;
    }
  }

  return in; /* this is in fact the output .. */
}

/*
  Long transforms (issue #130).

  The drivers above run their passes breadth-first: each pass sweeps the
  whole array and ping-pongs between two of them. Once two arrays no longer
  fit in the cache, every pass is a trip through memory, and an f64 complex
  transform of 2^20 points ran at less than half the speed it reached in L1
  on an M2. The split transforms below go through memory three or four times
  instead, and still only in streams: strided access, as the four-step
  algorithm needs, ran at 13-33 GB/s on an M2 against 50-87 for a copy.

  The pass with l1 == 1 splits a DFT of length n into p = ifac[2] DFTs of
  length n/p, each on a contiguous block. In a complex transform, and in
  the real backward one, it is the first pass (decimation in frequency):

    block j [i] = w_n^(i*j) sum_a w_p^(a*j) x[i + a*n/p],   DFT(block j)[m] = X[j + p*m]

  so the blocks' DFTs are followed by a sweep that interleaves them. In the
  real forward transform it is the last pass (decimation in time), and a
  sweep that deinterleaves x[j + p*m] into block j comes first. The blocks
  are transformed one after the other, each while it is in cache, with the
  remaining factors and the twiddles of the full-length plan (those of a
  pass depend only on ip*ido), recursively until a block takes at most
  the setup's split threshold. So the result is bit for bit that of the
  breadth-first drivers. The interleave of the complex transforms is fused
  with the step after it (split_cplx_last), the sweep before the first
  pass with that pass (split_top_ps).

  Arrays of at most split_max_real or split_max_complex bytes
  (pffft_tuning_t) are not split. The best size differs a lot between CPUs,
  and not with their cache sizes alone: about 1 MiB on Intel, 8 MiB on
  Apple and AMD Zen (10 MiB for real transforms on Zen), never (real) or
  8 MiB (complex) on Arm's Neoverse servers, 0.25 MiB on a phone.
  pffft_tuning.h has the values per kind of CPU and the measurements
  behind them.
*/

/* the factors of the DFTs of the blocks: ifac without its first factor */
[[maybe_unused]] static void split_sub_ifac(const int *ifac, int *sub) {
  int k, nf = ifac[1];
  sub[0] = ifac[0] / ifac[2]; sub[1] = nf - 1;
  for (k = 2; k <= nf; ++k) sub[k] = ifac[k + 1];
}

/* How deep a DFT of length n, of elements of vec_per_elem vectors, is split:
   into blocks while an array takes more than split_max bytes and the blocks
   have two passes or more. All blocks of a level have the same length and
   factors, so the setup stores the number and the transforms count it down
   (levels). */
template <class L>
int Fft<L>::split_levels(int n, const int *ifac, size_t vec_per_elem, size_t split_max) {
  int sub[IFAC_MAX_SIZE];
  if (ifac[1] <= 2 || (size_t)n*vec_per_elem*sizeof(Vec) <= split_max) return 0;
  split_sub_ifac(ifac, sub);
  return 1 + split_levels(sub[0], sub, vec_per_elem, split_max);
}

/* x[p*m + j] = blk_j[m]: p blocks of M elements of e vectors (e = 1 or 2) */
template <class L>
void Fft<L>::split_interleave(int p, int M, int e, const Vec *src, Vec *dst) {
  int m, j;
  if (e == 2) {
    for (m = 0; m < M; ++m) {
      for (j = 0; j < p; ++j) {
        dst[0] = src[2*((size_t)j*M + m)];
        dst[1] = src[2*((size_t)j*M + m) + 1];
        dst += 2;
      }
    }
  } else {
    for (m = 0; m < M; ++m) {
      for (j = 0; j < p; ++j) {
        *dst++ = src[(size_t)j*M + m];
      }
    }
  }
}

/* blk_j[m] = x[p*m + j] */
template <class L>
void Fft<L>::split_deinterleave(int p, int M, int e, const Vec *src, Vec *dst) {
  int m, j;
  if (e == 2) {
    for (m = 0; m < M; ++m) {
      for (j = 0; j < p; ++j) {
        dst[2*((size_t)j*M + m)]     = src[0];
        dst[2*((size_t)j*M + m) + 1] = src[1];
        src += 2;
      }
    }
  } else if (sizeof(Vec) >= 16 && M % (int)(64/sizeof(Vec)) == 0) {
    /* vpl consecutive m of a block at a time: a whole 64-byte line of it,
       which cores that read a line before a partial write of it do not read */
    const int vpl = (int)(64/sizeof(Vec));
    for (m = 0; m < M; m += vpl) {
      for (j = 0; j < p; ++j) {
        int k;
        for (k = 0; k < vpl; ++k) dst[(size_t)j*M + m + k] = src[(size_t)k*p + j];
      }
      src += (size_t)vpl*p;
    }
  } else {
    for (m = 0; m < M; ++m) {
      for (j = 0; j < p; ++j) {
        dst[(size_t)j*M + m] = *src++;
      }
    }
  }
}

/* The split transforms take levels, the number of split levels left
   (split_levels(); 0: the blocks' DFTs are not split), and thr, the
   setup's thresholds for the flags of the passes (pf_flags()). */

/* Composed interleave (thr.compose): with 2 split levels or more, the levels
   below the top one do not interleave their blocks (a sweep over the array
   each); the last step of the transform (split_cplx_last_composed) reads
   every element from its leaf block instead. */

/* The complex DFT of length n of a, into a or b (the returned one): a if the
   blocks' DFTs have an even number of passes, as cfftf1_ps(n, a, a, b, ...)
   would. ifac and wa as for cfftf1_ps. With thr.compose and levels > 0 it
   does not interleave: it returns the blocks where cfft_split_blocks_ps
   left them. */
template <class L>
typename Fft<L>::Vec *Fft<L>::cfft_split_ps(int n, Vec *a, Vec *b, const Scalar *wa, const int *ifac, int isign,
                                            int levels, Thresholds thr) {
  Vec *res;
  int p, M;
  if (!levels) return cfftf1_ps(n, a, a, b, wa, ifac, isign, pf_flags(2*(size_t)n*sizeof(Vec), thr));
  p = ifac[2];
  M = n / p;
  res = cfft_split_blocks_ps(n, a, b, wa, ifac, isign, levels, thr);
  /* composed: the last step of the whole transform reads the blocks where
     they are (split_cplx_last_composed) */
  if (thr.compose) return res;
  if (res == b) { split_interleave(p, M, 2, b, a); return a; }
  split_interleave(p, M, 2, a, b); return b;
}

/* the DFTs of the p blocks of b, the output of the first pass of
   cfft_split_blocks_ps: returns a or b, as that */
template <class L>
typename Fft<L>::Vec *Fft<L>::cfft_split_sub_ps(int n, Vec *a, Vec *b, const Scalar *wa, const int *ifac, int isign,
                                                int levels, Thresholds thr) {
  int p = ifac[2], M = n / p, j;
  int sub[IFAC_MAX_SIZE];
  Vec *res = 0;
  split_sub_ifac(ifac, sub);
  for (j = 0; j < p; ++j) {
    res = cfft_split_ps(M, b + 2*(size_t)j*M, a + 2*(size_t)j*M, wa + (p - 1)*2*M, sub, isign,
                        levels - 1, thr);
  }
  /* every block ends in the same array: res is block p-1 of a or b */
  return (res == b + 2*(size_t)(p - 1)*M) ? b : a;
}

/* The first pass and the DFTs of the blocks of cfft_split_ps: returns a or b,
   the array that holds the p results, each a block of n/p; b if the blocks'
   DFTs, cfftf1_ps calls, have an even number of passes. levels > 0. With
   thr.compose the levels below do not interleave, and each of them flips
   that array. */
template <class L>
typename Fft<L>::Vec *Fft<L>::cfft_split_blocks_ps(int n, Vec *a, Vec *b, const Scalar *wa, const int *ifac,
                                                   int isign, int levels, Thresholds thr) {
  cfft_pass_ps(ifac[2], n / ifac[2], 1, a, b, wa, isign,
               pf_flags(2*(size_t)n*sizeof(Vec), thr) & pass_flags);
  return cfft_split_sub_ps(n, a, b, wa, ifac, isign, levels, thr);
}

/*
  The composed real split (thr.compose). With L split levels the
  forward transform deinterleaves once, straight into the leaf blocks (the
  blocks that are not split further): leaf block
  J = j_1 + p_1*(j_2 + p_2*(...)) (j_l its block at level l; P = p_1*...*p_L
  leaf blocks) gets the elements x[J + P*m] at split_pos's offset of
  J + P*m. The backward transform interleaves once, from them. The sweeps
  also do the leaves' first forward pass (their last backward one, ido ==
  1), of radix 8 or 4; where it has another radix the split is not
  composed (setup_long_path).
*/

/* the radix of the leaves' pass the sweeps do, 0 for none */
[[maybe_unused]] static int split_real_fused(const int *ifac, int levels) {
  int r = ifac[ifac[1] + 1];
  return levels && (r == 8 || r == 4) ? r : 0;
}

/* The leaf blocks of the composed sweeps, J = j_1 + p_1*J' in the order of
   the elements: the inner loop takes j_1 (p_1 blocks M_1 apart), the walker
   hi the J' of the levels below (split_pos of the blocks of the top level;
   none with one level). hi.off is the offset of J' plus the element in the
   block (m) that the walker advances by one per row of J'. */
[[maybe_unused]] static void split_real_hi_init(split_pos *hi, int n, const int *ifac, int levels, int *P) {
  int sub[IFAC_MAX_SIZE], l;
  *P = ifac[2];
  split_sub_ifac(ifac, sub);
  split_pos_init(hi, n / ifac[2], sub, levels - 1);
  for (l = 0; l < levels - 1; ++l) *P *= hi->p[l];
}

/* The walk of split_real_dein_composed and split_real_inter_composed, in
   their variables: rows k of the l1 rows of every leaf block, ROWS at a
   time (hi.off is 8*k at row k); per row, the leaf blocks in the order of
   their elements x[J + P*m], P/p1 groups (hi: the levels below the top) of
   p1 blocks M1 apart. LIN, declared by LIN_DECL at a row, steps through the
   linear array, one vector per block; LEAF, declared by LEAF_DECL at a
   group, through the leaf blocks, M1 per block. The last argument is the
   body, a block. */
#define SPLIT_REAL_WALK(ROWS, LIN_DECL, LIN, LEAF_DECL, LEAF, ...) \
  for (k = 0; k < l1; k += ROWS) {                                \
    LIN_DECL;                                                     \
    for (Jh = 0; Jh < P / p1; ++Jh) {                             \
      LEAF_DECL;                                                  \
      for (j = 0; j < p1; ++j, ++LIN, LEAF += M1) __VA_ARGS__     \
      if (levels > 1) split_pos_next(&hi);                        \
    }                                                             \
    hi.off += levels > 1 ? 7 : 8;                                 \
  }

/* forward: the leaf blocks of the n elements of in into dst, through the
   leaves' first pass, of radix r (8 or 4: Real8::radf8, Real4::radf4 of ido == 1) */
template <class L>
void Fft<L>::split_real_dein_composed(int n, const int *ifac, int levels, int r, const Vec * RESTRICT in,
                                      Vec * RESTRICT dst) {
  static const Scalar minus_hsqt2 = (Scalar)-M_SQRT1_2;
  const int p1 = ifac[2];
  const size_t M1 = (size_t)(n / p1);
  split_pos hi;
  int P, k, Jh, j;
  split_real_hi_init(&hi, n, ifac, levels, &P);
  if (r == 8) {
    const int l1 = n / P / 8;
    const size_t ls = (size_t)P*l1; /* the legs' stride */
    SPLIT_REAL_WALK(1, const Vec *cc = in + (size_t)P*k, cc, Vec *ch = dst + hi.off, ch, {
      Reg x0 = cc[0],    x1 = cc[1*ls], x2 = cc[2*ls], x3 = cc[3*ls];
      Reg x4 = cc[4*ls], x5 = cc[5*ls], x6 = cc[6*ls], x7 = cc[7*ls];
      Reg a0 = VADD(x0, x4), a1 = VADD(x1, x5), a2 = VADD(x2, x6), a3 = VADD(x3, x7);
      Reg b0 = VSUB(x0, x4), b1 = VSUB(x1, x5), b2 = VSUB(x2, x6), b3 = VSUB(x3, x7);
      Reg s02 = VADD(a0, a2), s13 = VADD(a1, a3);
      Reg t1 = SVMUL(minus_hsqt2, VSUB(b3, b1));
      Reg t2 = SVMUL(minus_hsqt2, VADD(b1, b3));
      ch[0] = VADD(s02, s13);
      ch[1] = VADD(b0, t1);
      ch[2] = VSUB(t2, b2);
      ch[3] = VSUB(a0, a2);
      ch[4] = VSUB(a3, a1);
      ch[5] = VSUB(b0, t1);
      ch[6] = VADD(b2, t2);
      ch[7] = VSUB(s02, s13);
    })
  } else {
    /* two rows per block at a time: 8 consecutive vectors per block, as
       radix 8 writes */
    const int l1 = n / P / 4;
    const size_t ls = (size_t)P*l1;
    assert(r == 4 && l1 % 2 == 0);
    SPLIT_REAL_WALK(2, const Vec *cc = in + (size_t)P*k, cc, Vec *ch = dst + hi.off, ch, {
      { RADF4_FIRST(cc[0], cc[ls], cc[2*ls], cc[3*ls], ch[0], ch[1], ch[2], ch[3]); }
      { RADF4_FIRST(cc[P], cc[P + ls], cc[P + 2*ls], cc[P + 3*ls], ch[4], ch[5], ch[6], ch[7]); }
    })
  }
}

/* backward: the n elements of out from the leaf blocks in src, through the
   leaves' last pass, of radix r (8 or 4: Real8::radb8, Real4::radb4 of ido == 1) */
template <class L>
void Fft<L>::split_real_inter_composed(int n, const int *ifac, int levels, int r, const Vec * RESTRICT src,
                                       Vec * RESTRICT out) {
  static const Scalar two = 2.f;
  static const Scalar sqrt2 = (Scalar)M_SQRT2;
  const int p1 = ifac[2];
  const size_t M1 = (size_t)(n / p1);
  split_pos hi;
  int P, k, Jh, j;
  split_real_hi_init(&hi, n, ifac, levels, &P);
  if (r == 8) {
    const int l1 = n / P / 8;
    const size_t ls = (size_t)P*l1;
    SPLIT_REAL_WALK(1, Vec *ch = out + (size_t)P*k, ch, const Vec *cc = src + hi.off, cc, {
      Reg x0 = cc[0], r1 = cc[1], i1 = cc[2], r2 = cc[3];
      Reg i2 = cc[4], r3 = cc[5], i3 = cc[6], x4 = cc[7];
      Reg s = VADD(x0, x4), d = VSUB(x0, x4);
      Reg r2x2 = SVMUL(two, r2), i2x2 = SVMUL(two, i2);
      Reg e0 = VADD(s, r2x2), e2 = VSUB(s, r2x2);
      Reg e1 = VSUB(d, i2x2), e3 = VADD(d, i2x2);
      Reg pp = VSUB(r1, r3), qq = VADD(i1, i3);
      Reg o0 = SVMUL(two, VADD(r1, r3));
      Reg o2 = SVMUL(two, VSUB(i3, i1));
      Reg o1 = SVMUL(sqrt2, VSUB(pp, qq));
      Reg o3 = SVMUL(sqrt2, VADD(pp, qq));
      ch[0*ls] = VADD(e0, o0);
      ch[4*ls] = VSUB(e0, o0);
      ch[1*ls] = VADD(e1, o1);
      ch[5*ls] = VSUB(e1, o1);
      ch[2*ls] = VADD(e2, o2);
      ch[6*ls] = VSUB(e2, o2);
      ch[3*ls] = VSUB(e3, o3);
      ch[7*ls] = VADD(e3, o3);
    })
  } else {
    const int l1 = n / P / 4;
    const size_t ls = (size_t)P*l1;
    Reg tr1, tr2, tr3, tr4;
    assert(r == 4 && l1 % 2 == 0);
    SPLIT_REAL_WALK(2, Vec *ch = out + (size_t)P*k, ch, const Vec *cc = src + hi.off, cc, {
      { RADB4_FIRST(cc[0], cc[3], cc[2], cc[1], ch[0], ch[ls], ch[2*ls], ch[3*ls]); }
      { RADB4_FIRST(cc[4], cc[7], cc[6], cc[5], ch[P], ch[P + ls], ch[P + 2*ls], ch[P + 3*ls]); }
    })
  }
}
#undef SPLIT_REAL_WALK

/* rfftf1_ps from its second pass on, the first one (radix ifac[nf+1],
   ido == 1) done: in holds its output */
template <class L>
typename Fft<L>::Vec *Fft<L>::rfftf1_from2_ps(int n, Vec *in, Vec *work1, Vec *work2, const Scalar *wa,
                                              const int *ifac, int pf_mask) {
  Vec *out = work2;
  int nf = ifac[1], k1;
  int l2 = n / ifac[nf + 1];
  int iw = n-1 - (ifac[nf + 1] - 1);
  const int pf = pf_mask & pass_flags;
  (void)pf;
  assert(in == work1 && nf >= 2); /* a split's leaves have 2 passes or more */
  for (k1 = 2; k1 <= nf; ++k1) {
    int kh = nf - k1;
    int ip = ifac[kh + 2];
    int l1 = l2 / ip;
    int ido = n / l2;
    iw -= (ip - 1)*ido;
    rfftf_pass_ps(ip, ido, l1, in, out, &wa[iw], pf);
    l2 = l1;
    if (out == work2) {
      out = work1; in = work2;
    } else {
      out = work2; in = work1;
    }
  }
  return in;
}

/* rfftb1_ps without its last pass (radix ifac[nf+1], ido == 1) */
template <class L>
typename Fft<L>::Vec *Fft<L>::rfftb1_but_last_ps(int n, const Vec *input_readonly, Vec *work1, Vec *work2,
                                                 const Scalar *wa, const int *ifac, int pf_mask) {
  Vec *in  = (Vec*)input_readonly;
  Vec *out = work2;
  int last = ifac[1] - 1;
  int l1 = 1;
  int iw = 0;
  const int pf = pf_mask & pass_flags;
  const int pf_first = (pf_mask & PF_FIRST ? PF_ALL : 0) | (pf_mask & PF_LINES);
  (void)pf; (void)pf_first;
  assert(in == work1 && last >= 1); /* a split's leaves have 2 passes or more */
  if constexpr (L::prefetch) {
    rfftb1_passes(1, 1, n, wa, ifac, pf_first, &l1, &iw, &in, &out, work1, work2);
    rfftb1_passes(2, last, n, wa, ifac, pf, &l1, &iw, &in, &out, work1, work2);
  } else {
    rfftb1_passes(1, last, n, wa, ifac, pf, &l1, &iw, &in, &out, work1, work2);
  }
  return in;
}

/* the composed forward after the sweep: the FFTs of the leaf blocks in x
   (their first pass done) and the passes of the levels above; returns
   x or y, the one with the result */
template <class L>
typename Fft<L>::Vec *Fft<L>::rfftf_split_up_ps(int n, Vec *x, Vec *y, const Scalar *wa, const int *ifac, int levels,
                                                Thresholds thr) {
  int p, M, j, pf = pf_flags((size_t)n*sizeof(Vec), thr);
  int sub[IFAC_MAX_SIZE];
  Vec *res = 0;
  if (!levels) return rfftf1_from2_ps(n, x, x, y, wa, ifac, pf);
  p = ifac[2];
  M = n / p;
  split_sub_ifac(ifac, sub);
  for (j = 0; j < p; ++j) {
    res = rfftf_split_up_ps(M, x + (size_t)j*M, y + (size_t)j*M, wa + (p - 1)*M, sub, levels - 1, thr);
  }
  if (res == y + (size_t)(p - 1)*M) { rfftf_pass_ps(p, M, 1, y, x, wa, pf & pass_flags); return x; }
  rfftf_pass_ps(p, M, 1, x, y, wa, pf & pass_flags); return y;
}

/* the composed backward before the sweep: the passes of the levels and the
   FFTs of the leaf blocks (without their last pass) of x; returns x or
   y, the one with the leaf blocks */
template <class L>
typename Fft<L>::Vec *Fft<L>::rfftb_split_down_ps(int n, Vec *x, Vec *y, const Scalar *wa, const int *ifac,
                                                  int levels, Thresholds thr) {
  int p, M, j, pf = pf_flags((size_t)n*sizeof(Vec), thr);
  int sub[IFAC_MAX_SIZE];
  Vec *res = 0;
  if (!levels) return rfftb1_but_last_ps(n, x, x, y, wa, ifac, pf);
  p = ifac[2];
  M = n / p;
  rfftb_pass_ps(p, M, 1, x, y, wa, pf & pass_flags);
  split_sub_ifac(ifac, sub);
  for (j = 0; j < p; ++j) {
    res = rfftb_split_down_ps(M, y + (size_t)j*M, x + (size_t)j*M, wa + (p - 1)*M, sub, levels - 1, thr);
  }
  return res == y + (size_t)(p - 1)*M ? y : x;
}

/* whether the composed backward real transform ends in the other array than
   the uncomposed one: it moves the data levels + 1 + (the leaves' passes,
   one fewer) times, that one 2*levels + (the leaves' passes) */
[[maybe_unused]] static int split_real_bwd_flip(int composed, int levels) {
  return composed && (levels & 1);
}

/* The real forward FFT of length n of in, into a or b (the returned one): a if
   the blocks' FFTs have an odd number of passes; composed (thr.compose), the
   other one where the sweep would otherwise write over in (in place). in is
   not written unless it is a or b. Uncomposed, in is not a. */
template <class L>
typename Fft<L>::Vec *Fft<L>::rfftf_split_ps(int n, const Vec *in, Vec *a, Vec *b, const Scalar *wa, const int *ifac,
                                             int levels, Thresholds thr) {
  int p, M, j, pf;
  int sub[IFAC_MAX_SIZE];
  const Vec *res = 0;
  pf = pf_flags((size_t)n*sizeof(Vec), thr);
  if (!levels) return rfftf1_ps(n, in, a, b, wa, ifac, pf);
  if (thr.compose) {
    /* the sweep, the leaves' passes (one fewer) and one per level
       move the data: the sweep writes x so that the result ends where the
       uncomposed transform has it, but not over in */
    int r = split_real_fused(ifac, levels), nfl = ifac[1] - levels;
    Vec *want = (nfl & 1) ? a : b;
    Vec *x = ((nfl + levels) & 1) ? want : (want == a ? b : a);
    if (x == in) x = (x == a ? b : a); /* in place: the result ends in the other one */
    split_real_dein_composed(n, ifac, levels, r, in, x);
    return rfftf_split_up_ps(n, x, x == a ? b : a, wa, ifac, levels, thr);
  }
  assert(in != a);
  p = ifac[2];
  M = n / p;
  split_sub_ifac(ifac, sub);
  split_deinterleave(p, M, 1, in, a);
  for (j = 0; j < p; ++j) {
    res = rfftf_split_ps(M, a + (size_t)j*M, b + (size_t)j*M, a + (size_t)j*M, wa + (p - 1)*M,
                         sub, levels - 1, thr);
  }
  if (res == b + (size_t)(p - 1)*M) { rfftf_pass_ps(p, M, 1, b, a, wa, pf & pass_flags); return a; }
  rfftf_pass_ps(p, M, 1, a, b, wa, pf & pass_flags); return b;
}

/* The real backward FFT of length n of a, into a or b (the returned one): a if
   the blocks' FFTs have an even number of passes, uncomposed; composed, the
   other one where split_real_bwd_flip. */
template <class L>
typename Fft<L>::Vec *Fft<L>::rfftb_split_ps(int n, Vec *a, Vec *b, const Scalar *wa, const int *ifac, int levels,
                                             Thresholds thr) {
  int p, M, j, pf;
  int sub[IFAC_MAX_SIZE];
  Vec *res = 0;
  pf = pf_flags((size_t)n*sizeof(Vec), thr);
  if (!levels) return rfftb1_ps(n, a, a, b, wa, ifac, pf);
  if (thr.compose) {
    int r = split_real_fused(ifac, levels);
    Vec *out;
    res = rfftb_split_down_ps(n, a, b, wa, ifac, levels, thr);
    out = res == a ? b : a;
    split_real_inter_composed(n, ifac, levels, r, res, out);
    return out;
  }
  p = ifac[2];
  M = n / p;
  rfftb_pass_ps(p, M, 1, a, b, wa, pf & pass_flags);
  split_sub_ifac(ifac, sub);
  for (j = 0; j < p; ++j) {
    res = rfftb_split_ps(M, b + (size_t)j*M, a + (size_t)j*M, wa + (p - 1)*M, sub, levels - 1, thr);
  }
  if (res == b + (size_t)(p - 1)*M) { split_interleave(p, M, 1, b, a); return a; }
  split_interleave(p, M, 1, a, b); return b;
}

/* the number of passes of the blocks' FFTs after levels split levels, odd or
   even */
[[maybe_unused]] static int split_leaf_odd(const int *ifac, int levels) {
  int sub[IFAC_MAX_SIZE];
  if (!levels) return ifac[1] & 1;
  split_sub_ifac(ifac, sub);
  return split_leaf_odd(sub, levels - 1);
}

/* the first pass of a split complex transform, fused with the sweep before it:
   SplitTop (pffft_priv_impl.hpp), its kernels instantiated here for their place
   in the object (see the top of that file). One lane has no fused first
   pass. */
#if SIMD_SZ != 1
template SplitTop<SimdLayout>::Kernel SplitTop<SimdLayout>::split_top<3, SPLIT_TOP_IL>;
template SplitTop<SimdLayout>::Kernel SplitTop<SimdLayout>::split_top<3, SPLIT_TOP_PRE>;
template SplitTop<SimdLayout>::Kernel SplitTop<SimdLayout>::split_top<3, SPLIT_TOP_RPRE>;
template SplitTop<SimdLayout>::Kernel SplitTop<SimdLayout>::split_top<4, SPLIT_TOP_IL>;
template SplitTop<SimdLayout>::Kernel SplitTop<SimdLayout>::split_top<4, SPLIT_TOP_PRE>;
template SplitTop<SimdLayout>::Kernel SplitTop<SimdLayout>::split_top<4, SPLIT_TOP_RPRE>;
template SplitTop<SimdLayout>::Kernel SplitTop<SimdLayout>::split_top<5, SPLIT_TOP_IL>;
template SplitTop<SimdLayout>::Kernel SplitTop<SimdLayout>::split_top<5, SPLIT_TOP_PRE>;
template SplitTop<SimdLayout>::Kernel SplitTop<SimdLayout>::split_top<5, SPLIT_TOP_RPRE>;
#endif

/* The kernels with eight lanes, after all those with four, so that the kernels
   with four lanes keep their places among each other. Eight lanes run complex
   transforms that are not split. They have no kernels with whole-line stores or
   with two vectors per register, and only the forward one of the fused first
   passes. */
#ifdef PF_OPS_EIGHT
template Cplx2<EightLayout>::Kernel Cplx2<EightLayout>::passf2;
template Cplx3<EightLayout>::Kernel Cplx3<EightLayout>::passf3<0>;
template Cplx3<EightLayout>::Kernel Cplx3<EightLayout>::passf3<PF_ALL>;
template Cplx4<EightLayout>::Kernel Cplx4<EightLayout>::passf4<0>;
template Cplx4<EightLayout>::Kernel Cplx4<EightLayout>::passf4<PF_ALL>;
template Cplx5<EightLayout>::Kernel Cplx5<EightLayout>::passf5;
template Cplx8<EightLayout>::Kernel Cplx8<EightLayout>::passf8<0>;
template Cplx8<EightLayout>::Kernel Cplx8<EightLayout>::passf8<PF_ALL>;
template Cplx6<EightLayout>::Kernel Cplx6<EightLayout>::passf6<0>;
template Cplx6<EightLayout>::Kernel Cplx6<EightLayout>::passf6<PF_ALL>;
template Cplx8<EightLayout>::KernelIl Cplx8<EightLayout>::passb8_il;
template Cplx6<EightLayout>::KernelIl Cplx6<EightLayout>::passb6_il;
template Cplx4<EightLayout>::KernelIl Cplx4<EightLayout>::passb4_il;
template SplitTop<EightLayout>::Kernel SplitTop<EightLayout>::split_top<3, SPLIT_TOP_IL>;
template SplitTop<EightLayout>::Kernel SplitTop<EightLayout>::split_top<4, SPLIT_TOP_IL>;
template SplitTop<EightLayout>::Kernel SplitTop<EightLayout>::split_top<5, SPLIT_TOP_IL>;
#endif

/* whether split_top_ps does the first pass of a split complex transform with
   p = ifac[2] of n = p*M (else the sweep and cfft_pass_ps do) */
template <class L>
int Fft<L>::split_top_fused(int p, int M) {
  return SplitTop<L>::has_radix(p) && M % 4 == 0;
}

/* mode SPLIT_TOP_IL is the forward transform (tmp unused), the others are
   backward: they preprocess chunk bytes of each block at a time into tmp
   (p*chunk bytes, or 2*p*M vectors), which is neither in nor ch */
template <class L>
void Fft<L>::split_top_ps(int p, int mode, int M, const Vec *in, Vec *ch, const Scalar *wa, const Vec *e, Vec *tmp,
                          size_t chunk, int pf) {
  assert(split_top_fused(p, M) && in != ch);
  SplitTop<L>::call(p, mode, M, in, ch, wa, e, tmp, chunk, pf);
}

/* split_top_ps in place, for the backward transform: there is no third array
   for the chunks, so the pass reads a copy of x, made in y, with the chunks on
   the stack, and writes x. It so computes as out of place (a compiler may
   contract a*b + c into an FMA in one code path and not in another, and then
   the results would differ in place). Out of line, so that the stack array is
   not in the frame of every transform (a probe per call, which cost the
   shortest transforms on x86 up to 19%). */
template <class L>
void Fft<L>::split_top_inplace_ps(int p, int mode, int M, Vec *x, Vec *y, const Scalar *wa, const Vec *e, int pf) {
  alignas(Ops::stack_align) Vec stk[SplitTop<L>::stack_bytes / sizeof(Vec)];
  size_t k;
  for (k = 0; k < 2*(size_t)p*M; ++k) y[k] = x[k];
  split_top_ps(p, mode, M, y, x, wa, e, stk,
               SplitTop<L>::stack_bytes / SplitTop<L>::max_radix, pf);
}

/*
  The pass plan of a setup that is not split: for each pass, its radix, l1,
  ido and twiddles, stored by new_setup (pass_plan) in the order of the
  factors, ifac[2] first. The drivers below read them instead of dividing
  per pass, as rfftf1_ps, rfftb1_ps and cfftf1_ps do (l1 = l2/ip and
  ido = n/l2, a division of some 10 to 26 cycles on the way to the
  addresses of each pass). The real forward transform runs the factors last
  to first, the backward one and the complex ones first to last; both real
  directions take the same twiddles per factor (the forward offsets count
  down from n-1, and the passes' twiddles add up to n-1).
*/
/* the passes of the transform of length n (in vectors: n complex ones if
   cplx, else n real ones) with factors ifac and twiddles wa */
template <class L>
void Fft<L>::pass_plan(int n, const int *ifac, const Scalar *wa, int cplx, Pass *pass) {
  int k, nf = ifac[1], l1 = 1, iw = 0;
  for (k = 0; k < nf; ++k) {
    int ip = ifac[k + 2], ido = n / (ip*l1);
    pass[k].wa = wa + iw;
    pass[k].ip = ip;
    pass[k].l1 = l1;
    pass[k].ido = ido;
    iw += (ip - 1)*ido*(cplx ? 2 : 1);
    l1 *= ip;
  }
}

/* rfftf1_ps with the nf passes of pass */
template <class L>
typename Fft<L>::Vec *Fft<L>::rfftf1_plan_ps(int nf, const Pass *pass, const Vec *input_readonly, Vec *work1,
                                             Vec *work2, int pf_mask) {
  Vec *in  = (Vec*)input_readonly;
  Vec *out = (in == work2 ? work1 : work2);
  int k;
  const int pf = pf_mask & pass_flags; /* the same for every pass */
  (void)pf;
  assert(in != out && work1 != work2);
  for (k = nf - 1; k >= 0; --k) {
    rfftf_pass_ps(pass[k].ip, pass[k].ido, pass[k].l1, in, out, pass[k].wa, pf);
    if (out == work2) {
      out = work1; in = work2;
    } else {
      out = work2; in = work1;
    }
  }
  return in;
}

/* the passes first .. last (0 to nf-1) of rfftb1_plan_ps, all with the
   prefetching pf */
template <class L>
void Fft<L>::rfftb1_plan_passes(int first, int last, const Pass *pass, int pf, Vec **in, Vec **out, Vec *work1,
                                Vec *work2) {
  int k;
  for (k = first; k <= last; k++) {
    rfftb_pass_ps(pass[k].ip, pass[k].ido, pass[k].l1, *in, *out, pass[k].wa, pf);
    if (*out == work2) {
      *out = work1; *in = work2;
    } else {
      *out = work2; *in = work1;
    }
  }
}

/* rfftb1_ps with the nf passes of pass */
template <class L>
typename Fft<L>::Vec *Fft<L>::rfftb1_plan_ps(int nf, const Pass *pass, const Vec *input_readonly, Vec *work1,
                                             Vec *work2, int pf_mask) {
  Vec *in  = (Vec*)input_readonly;
  Vec *out = (in == work2 ? work1 : work2);
  const int pf = pf_mask & pass_flags;
  /* as in rfftb1_ps */
  const int pf_first = (pf_mask & PF_FIRST ? PF_ALL : 0) | (pf_mask & PF_LINES);
  (void)pf; (void)pf_first;
  assert(in != out);
  if constexpr (L::prefetch) {
    /* the first pass on its own, as in rfftb1_ps */
    rfftb1_plan_passes(0, 0, pass, pf_first, &in, &out, work1, work2);
    rfftb1_plan_passes(1, nf - 1, pass, pf, &in, &out, work1, work2);
  } else {
    rfftb1_plan_passes(0, nf - 1, pass, pf, &in, &out, work1, work2);
  }
  return in;
}

/* the complex passes K1 to KL of pass (0 to nf-1: all of them), with the
   caller's in, out, work1, work2, k, isign and pf by name. A macro, as the
   loop that cfftf1_ps and cfftf_il_ps shared before the plan was: with an
   always-inline function that both called, gcc for AVX-512 had made the
   loop of cfftf1_ps (f64) one instruction longer. */
#define CFFT_PLAN_PASSES(K1, KL)                                               \
  for (k = K1; k <= KL; k++) {                                                 \
    cfft_pass_ps(pass[k].ip, pass[k].ido, pass[k].l1, in, out, pass[k].wa,     \
                 isign, pf);                                                   \
    if (out == work2) {                                                        \
      out = work1; in = work2;                                                 \
    } else {                                                                   \
      out = work2; in = work1;                                                 \
    }                                                                          \
  }

/* cfftf1_ps with the nf passes of pass */
template <class L>
typename Fft<L>::Vec *Fft<L>::cfftf1_plan_ps(int nf, const Pass *pass, const Vec *input_readonly, Vec *work1,
                                             Vec *work2, int isign, int pf_mask) {
  Vec *in  = (Vec*)input_readonly;
  Vec *out = (in == work2 ? work1 : work2);
  int k;
  const int pf = pf_mask & pass_flags; /* the same for every pass */
  (void)pf;
  assert(in != out && work1 != work2);
  CFFT_PLAN_PASSES(0, nf - 1);
  return in;
}

/* The forward complex transform of a setup that is not split, from the
   interleaved input in: the first pass (radix p = ifac[2], l1 == 1) reads in
   as split_top_ps does, into x, so there is no sweep of its own that
   uninterleaves in first. The other passes then run as in cfftf1_plan_ps,
   from x, with y as the other array. Returns x or y, the one with the
   result: y if the number of passes, nf, is even. pf_mask as for cfftf1_ps.
   in is not x; it may be y (in place, with an odd number of passes), which
   the second pass writes only after the first one has read all of in. */
template <class L>
typename Fft<L>::Vec *Fft<L>::cfftf_il_ps(int nf, const Pass *pass, const Vec *in, Vec *x, Vec *y, int pf_mask) {
  int p = pass[0].ip, M = pass[0].ido, k;
  const int isign = -1, pf = pf_mask & pass_flags;
  Vec *work1 = x, *work2 = y, *out = y;
  assert(in != x && x != y && pass[0].l1 == 1 && split_top_fused(p, M));
  /* not split_top_ps: a call of it here changed the code that compilers made
     of its other modes; nor call(), with which gcc lays out this function
     differently */
  SplitTop<L>::call_il(p, M, in, x, pass[0].wa, pf);
  in = x;
  CFFT_PLAN_PASSES(1, nf - 1);
  return (Vec*)in;
}

/* The backward complex transform of a setup that is not split: as
   cfftf1_plan_ps(nf, pass, input, work1, work2, +1, pf_mask) followed by
   the INTERLEAVE2 sweep over its result, but the last pass writes its
   output interleaved. Returns work1 or work2, the one with the result. */
template <class L>
typename Fft<L>::Vec *Fft<L>::cfftb_il_ps(int nf, const Pass *pass, const Vec *input, Vec *work1, Vec *work2,
                                          int pf_mask) {
  const Vec *in = input;
  Vec *out = (in == work2 ? work1 : work2);
  int k, last;
  const int isign = +1, pf = pf_mask & pass_flags;
  assert(in != out && work1 != work2);
  CFFT_PLAN_PASSES(0, nf - 2);
  last = pass[nf - 1].ip;
  if (last == 8) Cplx8<L>::passb8_il(pass[nf - 1].l1, in, out, pf);
  else if (last == 6) Cplx6<L>::passb6_il(pass[nf - 1].l1, in, out, pf);
  else {
    assert(last == 4); /* factorize_complex puts 8, 6 or 4 last */
    Cplx4<L>::passb4_il(pass[nf - 1].l1, in, out, pf);
  }
  return out;
}

#undef CFFT_PLAN_PASSES
#undef PASSF3_BFLY
#undef PASSF5_BFLY
#undef RADF4_FIRST
#undef RADB4_FIRST
#undef RADF4_LAST
#undef RADB4_LAST
#undef PF_PREFETCH


/* The thresholds that depend on the CPU (pffft_tuning_t, in bytes per
   array): split_max_* for split_levels(), prefetch_min_* and whole_lines_min_*
   for pf_flags(), radix6_max for factorize_real. */
extern "C" void pffft_priv_cpu_tuning(pffft_tuning_t *t); /* pffft_common.c */

static void default_tuning(pffft_tuning_t *t) {
  pffft_priv_cpu_tuning(t);
}

extern "C" void FUNC_DEFAULT_TUNING(pffft_tuning_t *tuning, size_t size) {
  pffft_tuning_t t;
  if (size < sizeof t.size) return;
  default_tuning(&t);
  /* the fields that the caller's struct has room for */
  if (size > sizeof t) size = sizeof t;
  memcpy(tuning, &t, size);
  tuning->size = size;
}


/* The thresholds of pf_flags(): those of the tuning t for real or for complex
   transforms */
template <class L>
typename Fft<L>::Thresholds Fft<L>::pass_thresholds(pffft_transform_t transform, const pffft_tuning_t *t) {
  Thresholds thr;
  thr.pf_min = transform == PFFFT_REAL ? t->prefetch_min_real : t->prefetch_min_complex;
  thr.ln_min = transform == PFFFT_REAL ? t->whole_lines_min_real : t->whole_lines_min_complex;
  thr.compose = 0; /* setup_long_path sets it; pf_flags() copies thr before */
  if constexpr (L::wide) {
    thr.rows_min = transform == PFFFT_REAL ? t->wide_rows_min_real : t->wide_rows_min_complex;
    thr.rows_max = transform == PFFFT_REAL ? t->wide_rows_max_real : t->wide_rows_max_complex;
    /* real transforms have no [re | im] kernels */
    thr.ri_min = transform == PFFFT_REAL ? (size_t)-1 : t->wide_ri_min_complex;
    thr.ri4_max = t->wide_ri4_max_complex;
    thr.ri6_max = t->wide_ri6_max_complex;
    thr.ri8_max = t->wide_ri8_max_complex;
  }
  return thr;
}

/* The fields of the setup for transform_long, from its split and nf_odd;
   level_sweeps_min is split_level_sweeps_min_* of its tuning */
template <class L>
void Fft<L>::setup_long_path(Setup *s, [[maybe_unused]] size_t level_sweeps_min) {
  s->top_il = 0;
  s->bwd_flip = 0;
  s->ip_compose = 0;
  s->thr.compose = 0;
  s->nf_odd_lv = s->nf_odd;
  if constexpr (has_split) {
    size_t leaves = 1;
    for (int l = 0; l < s->split; ++l) leaves *= (size_t)s->ifac[2 + l];
    /* composed: complex transforms from 2 levels on (with one, there is
       nothing to compose), real ones where the sweeps can do the leaves'
       first pass (split_real_fused) */
    if (s->split && leaves < level_sweeps_min)
      s->thr.compose = s->transform == PFFFT_COMPLEX ? s->split >= 2 : split_real_fused(s->ifac, s->split) != 0;
    /* In place, with nf_odd the leaves' passes, odd or even: the per-level
       transform needs the copy at the end where nf_odd is even (real, both
       directions; complex backward) or odd (complex forward, with the fused
       top pass), the composed one where its own parity says so: complex
       transforms flip nf_odd once per level below the top (each leaves its
       result in the other array), real ones once per level. A direction
       composes in place where that adds no copy. */
    if (s->thr.compose && s->transform == PFFFT_COMPLEX) {
      if (!((s->split - 1) & 1)) s->ip_compose = IP_COMPOSE_FWD | IP_COMPOSE_BWD;
      else if (s->nf_odd || !split_top_fused(s->ifac[2], s->Ncvec / s->ifac[2])) s->ip_compose = IP_COMPOSE_FWD;
      else s->ip_compose = IP_COMPOSE_BWD;
      s->nf_odd ^= (s->split - 1) & 1;
    }
    if (s->thr.compose && s->transform == PFFFT_REAL)
      s->ip_compose = (s->split & 1) && s->nf_odd ? 0 : IP_COMPOSE_FWD | IP_COMPOSE_BWD;
    if (s->transform == PFFFT_REAL) s->bwd_flip = split_real_bwd_flip(s->thr.compose, s->split);
  }
  if constexpr (lanes != 1) {
    if (s->transform == PFFFT_COMPLEX && (!has_split || !s->split) && s->Ncvec*lanes >= top_il_min_length)
      s->top_il = TOP_IL_BWD | (split_top_fused(s->ifac[2], s->Ncvec / s->ifac[2]) ? TOP_IL_FWD : 0);
  }
  s->thr_lv = s->thr;
  s->thr_lv.compose = 0;
  s->long_path = s->split || s->top_il;
}

template <class L>
void Fft<L>::destroy_setup(Setup *s) {
  FUNC_ALIGNED_FREE(s->data);
  free(s);
}

template <class L>
typename Fft<L>::Setup *Fft<L>::new_setup(int N, pffft_transform_t transform, const pffft_tuning_t *t) {
  Setup *s = 0;
  size_t array_bytes;
  /* validate N for negative values or potential int overflow */
  if (N < 0) {
    return s;
  }
  if (N > max_length) {
    /* higher values of N will make you enter in the integer overflow world... */
    assert(0);
    return s;
  }
  /* unfortunately, the fft size must be a multiple of 16 for complex FFTs
     and 32 for real FFTs -- a lot of stuff would need to be rewritten to
     handle other cases (or maybe just switch to a scalar fft, I don't know..) */
  if (transform == PFFFT_REAL)    { if ((N%(2*lanes*lanes)) || N<=0) return s; }
  if (transform == PFFFT_COMPLEX) { if ((N%(  lanes*lanes)) || N<=0) return s; }
  if (!has_real && transform == PFFFT_REAL) return s;
  {
    void *mem = malloc(sizeof(Setup));
    if (!mem) return 0;
    s = new (mem) Setup; /* no initialisation: the fields are set below */
  }
  if (!(transform == PFFFT_REAL ? factorize_real(N/lanes, s->ifac, t->radix6_max)
                                : factorize_complex(N/lanes, s->ifac))) {
    free(s);
    return 0;
  }
#ifdef PF_OPS_EIGHT
  s->head.lanes = lanes;
#endif
  /* assert((N % 32) == 0); */
  PF_SETUP_N(s) = N;
  s->transform = transform;
  /* nb of complex simd vectors */
  s->Ncvec = (transform == PFFFT_REAL ? N/2 : N)/lanes;
  s->data = (Vec*)FUNC_ALIGNED_MALLOC(2*s->Ncvec * sizeof(Vec));
  if (!s->data) { free(s); return 0; }
  s->e = (Scalar*)s->data;
  s->twiddle = (Scalar*)(s->data + (2*s->Ncvec*(lanes-1))/lanes);

  lane_twiddles(N, s->Ncvec, s->e);
  if (transform == PFFFT_REAL) pass_twiddles_real(N/lanes, s->ifac, s->twiddle);
  else pass_twiddles_complex(N/lanes, s->ifac, s->twiddle);
  array_bytes = 2*(size_t)s->Ncvec*sizeof(Vec);
  s->thr = pass_thresholds(transform, t);
  s->pf = pf_flags(array_bytes, s->thr);
  s->split = 0;
  s->nf_odd = s->ifac[1] & 1;
  if constexpr (has_split) {
    int vec_per_elem = (transform == PFFFT_REAL ? 1 : 2), n = 2*s->Ncvec/vec_per_elem;
    s->split = split_levels(n, s->ifac, vec_per_elem,
                            transform == PFFFT_REAL ? t->split_max_real : t->split_max_complex);
    s->nf_odd = split_leaf_odd(s->ifac, s->split);
    pass_plan(n, s->ifac, s->twiddle, transform == PFFFT_COMPLEX, s->pass);
  } else if constexpr (lanes != 1) { /* complex */
    pass_plan(s->Ncvec, s->ifac, s->twiddle, 1, s->pass);
  }
  setup_long_path(s, transform == PFFFT_REAL ? t->split_level_sweeps_min_real : t->split_level_sweeps_min_complex);
  return s;
}

/* a setup with eight lanes or with those of SimdFft, for the thresholds t */
static ALWAYS_INLINE(SETUP_STRUCT *) new_setup(int N, pffft_transform_t transform, const pffft_tuning_t *t) {
  if constexpr (SimdBackend::has_eight) {
    /* Eight lanes take the complex transforms
       - whose length is a multiple of 64 (8*8);
       - whose arrays have at most eight_lanes_max_complex bytes;
       - that are not split.
       If this gives no setup, the result is NULL. Either N has a factor other than 2,
       3 and 5, which four lanes do not take either, or an allocation failed. */
    if (transform == PFFFT_COMPLEX && N % 64 == 0) {
      size_t bytes = 2*(size_t)N*sizeof(Scalar);
      if (bytes <= t->eight_lanes_max_complex && bytes <= t->split_max_complex) {
        return (SETUP_STRUCT *)EightFft::new_setup(N, transform, t);
      }
    }
  }
  return (SETUP_STRUCT *)SimdFft::new_setup(N, transform, t);
}

extern "C" SETUP_STRUCT *FUNC_NEW_SETUP(int N, pffft_transform_t transform) {
  pffft_tuning_t t;
  default_tuning(&t);
  return new_setup(N, transform, &t);
}

extern "C" SETUP_STRUCT *FUNC_NEW_SETUP_TUNED(int N, pffft_transform_t transform, const pffft_tuning_t *tuning) {
  pffft_tuning_t t;
  default_tuning(&t);
  if (tuning) {
    if (!tuning->size) return 0;
    /* the fields the caller knows */
#define TUNING_FIELD(f) \
    if (tuning->size >= offsetof(pffft_tuning_t, f) + sizeof t.f) t.f = tuning->f
    TUNING_FIELD(split_max_real);
    TUNING_FIELD(split_max_complex);
    TUNING_FIELD(prefetch_min_real);
    TUNING_FIELD(prefetch_min_complex);
    TUNING_FIELD(radix6_max);
    TUNING_FIELD(whole_lines_min_real);
    TUNING_FIELD(whole_lines_min_complex);
    TUNING_FIELD(split_level_sweeps_min_real);
    TUNING_FIELD(split_level_sweeps_min_complex);
    TUNING_FIELD(wide_rows_min_real);
    TUNING_FIELD(wide_rows_min_complex);
    TUNING_FIELD(wide_rows_max_real);
    TUNING_FIELD(wide_rows_max_complex);
    TUNING_FIELD(wide_ri_min_complex);
    TUNING_FIELD(wide_ri4_max_complex);
    TUNING_FIELD(wide_ri6_max_complex);
    TUNING_FIELD(wide_ri8_max_complex);
    if constexpr (SimdBackend::has_eight) { TUNING_FIELD(eight_lanes_max_complex); }
#undef TUNING_FIELD
  }
  return new_setup(N, transform, &t);
}


/* [0 0 1 2 3 4 5 6 7 8] -> [0 8 7 6 5 4 3 2 1] */
template <class L>
void Fft<L>::reversed_copy(int N, const Vec *in, int in_stride, Vec *out) {
  Reg g0, g1;
  int k;
  INTERLEAVE2(in[0], in[1], g0, g1);

  *--out = VSWAPHL(g0, g1); /* [g0l, g0h], [g1l g1h] -> [g1l, g0h] */
  for (k=1; k < N; ++k) {
    Reg h0, h1;
    in += in_stride; INTERLEAVE2(in[0], in[1], h0, h1);
    *--out = VSWAPHL(g1, h0);
    *--out = VSWAPHL(h0, h1);
    g1 = h1;
  }
  *--out = VSWAPHL(g1, g0);
}

template <class L>
void Fft<L>::unreversed_copy(int N, const Vec *in, Vec *out, int out_stride) {
  Reg g0, g1, h0, h1;
  int k;
  g0 = g1 = in[0]; ++in;
  for (k=1; k < N; ++k) {
    h0 = *in++; h1 = *in++;
    g1 = VSWAPHL(g1, h0);
    h0 = VSWAPHL(h0, h1);
    UNINTERLEAVE2(h0, g1, out[0], out[1]); out += out_stride;
    g1 = h1;
  }
  h0 = *in++; h1 = g0;
  g1 = VSWAPHL(g1, h0);
  h0 = VSWAPHL(h0, h1);
  UNINTERLEAVE2(h0, g1, out[0], out[1]);
}

template <class L>
void Fft<L>::zreorder(const Setup *setup, const Scalar *in, Scalar *out, pffft_direction_t direction) {
  if constexpr (lanes == 1) {
    int k, N = PF_SETUP_N(setup);
    if (setup->transform == PFFFT_COMPLEX) {
      for (k=0; k < 2*N; ++k) out[k] = in[k];
      return;
    }
    else if (direction == PFFFT_FORWARD) {
      Scalar x_N = in[N-1];
      for (k=N-1; k > 1; --k) out[k] = in[k-1];
      out[0] = in[0];
      out[1] = x_N;
    } else {
      Scalar x_N = in[1];
      for (k=1; k < N-1; ++k) out[k] = in[k+1];
      out[0] = in[0];
      out[N-1] = x_N;
    }
  } else {
    int k, Ncvec = setup->Ncvec;
    [[maybe_unused]] const int N = PF_SETUP_N(setup);
    const Vec *vin = (const Vec*)in;
    Vec *vout = (Vec*)out;
    assert(in != out && VALIGNED(in) && VALIGNED(out));
    if (has_real && setup->transform == PFFFT_REAL) {
      if constexpr (has_real) {
        int dk = N/32;
        if (direction == PFFFT_FORWARD) {
          for (k=0; k < dk; ++k) {
            INTERLEAVE2(vin[k*8 + 0], vin[k*8 + 1], vout[2*(0*dk + k) + 0], vout[2*(0*dk + k) + 1]);
            INTERLEAVE2(vin[k*8 + 4], vin[k*8 + 5], vout[2*(2*dk + k) + 0], vout[2*(2*dk + k) + 1]);
          }
          reversed_copy(dk, vin+2, 8, (Vec*)(out + N/2));
          reversed_copy(dk, vin+6, 8, (Vec*)(out + N));
        } else {
          for (k=0; k < dk; ++k) {
            UNINTERLEAVE2(vin[2*(0*dk + k) + 0], vin[2*(0*dk + k) + 1], vout[k*8 + 0], vout[k*8 + 1]);
            UNINTERLEAVE2(vin[2*(2*dk + k) + 0], vin[2*(2*dk + k) + 1], vout[k*8 + 4], vout[k*8 + 5]);
          }
          unreversed_copy(dk, (Vec*)(in + N/4), (Vec*)(out + N - 6*lanes), -8);
          unreversed_copy(dk, (Vec*)(in + 3*N/4), (Vec*)(out + N - 2*lanes), -8);
        }
      }
    } else {
      if (direction == PFFFT_FORWARD) {
        for (k=0; k < Ncvec; ++k) {
          int kk = (k/lanes) + (k%lanes)*(Ncvec/lanes);
          INTERLEAVE2(vin[k*2], vin[k*2+1], vout[kk*2], vout[kk*2+1]);
        }
      } else {
        for (k=0; k < Ncvec; ++k) {
          int kk = (k/lanes) + (k%lanes)*(Ncvec/lanes);
          UNINTERLEAVE2(vin[kk*2], vin[kk*2+1], vout[k*2], vout[k*2+1]);
        }
      }
    }
  }
}

/*
  The 8x8 blocks of the complex finalize and preprocess of the eight-lane
  copy, each shared by its two loops (cplx_finalize and
  cplx_finalize_reorder, cplx_preprocess and cplx_reorder_preprocess).
  Macros on the caller's named vectors r0..r7 and i0..i7, as the 4x4 blocks
  are: with arrays of vectors (and functions that took them), Clang kept
  the block on the stack, 66 to 100 stack accesses per block.

  DFT8_FWD: the forward DFT of length 8 of z_l = r_l + i i_l, in place, in
  natural order; with r and i swapped, the backward one. Two DFTs of length
  4 (even and odd inputs), then the odd ones times w^s, w = exp(-i pi/4), in
  the last butterflies: the products by 1/sqrt(2) are fused into them, one
  rounding fewer (on its own, the product made the eight-lane transforms
  3 to 5% less accurate than the four-lane ones at some lengths).
*/
#define DFT4_FWD_(x0r, x0i, x1r, x1i, x2r, x2i, x3r, x3i, y0r, y0i, y1r, y1i, y2r, y2i, y3r, y3i) { \
    Reg t0r = VADD(x0r, x2r), t0i = VADD(x0i, x2i), t1r = VSUB(x0r, x2r), t1i = VSUB(x0i, x2i);      \
    Reg t2r = VADD(x1r, x3r), t2i = VADD(x1i, x3i), t3r = VSUB(x1r, x3r), t3i = VSUB(x1i, x3i);      \
    y0r = VADD(t0r, t2r); y0i = VADD(t0i, t2i);                                                       \
    y2r = VSUB(t0r, t2r); y2i = VSUB(t0i, t2i);                                                       \
    y1r = VADD(t1r, t3i); y1i = VSUB(t1i, t3r);                                                       \
    y3r = VSUB(t1r, t3i); y3i = VADD(t1i, t3r);                                                       \
  }
#define DFT8_FWD(r0, r1, r2, r3, r4, r5, r6, r7, i0, i1, i2, i3, i4, i5, i6, i7) {                     \
    const Reg h_ = LD_PS1((Scalar)M_SQRT1_2);                                                        \
    Reg er0, ei0, er1, ei1, er2, ei2, er3, ei3, or0, oi0, or1, oi1, or2, oi2, or3, oi3, a_, b_;      \
    DFT4_FWD_(r0, i0, r2, i2, r4, i4, r6, i6, er0, ei0, er1, ei1, er2, ei2, er3, ei3)                \
    DFT4_FWD_(r1, i1, r3, i3, r5, i5, r7, i7, or0, oi0, or1, oi1, or2, oi2, or3, oi3)                \
    r0 = VADD(er0, or0); i0 = VADD(ei0, oi0);                                                         \
    r4 = VSUB(er0, or0); i4 = VSUB(ei0, oi0);                                                         \
    /* s = 1: (a + ib)(1 - i)/sqrt(2) = h(a + b) + ih(b - a) */                                       \
    a_ = VADD(or1, oi1); b_ = VSUB(oi1, or1);                                                         \
    r1 = VMADD(a_, h_, er1); i1 = VMADD(b_, h_, ei1);                                                 \
    r5 = VMSUB(a_, h_, er1); i5 = VMSUB(b_, h_, ei1);                                                 \
    /* s = 2: (a + ib)(-i) = b - ia */                                                                \
    r2 = VADD(er2, oi2); i2 = VSUB(ei2, or2);                                                         \
    r6 = VSUB(er2, oi2); i6 = VADD(ei2, or2);                                                         \
    /* s = 3: (a + ib)(-1 - i)/sqrt(2) = h(b - a) - ih(a + b) */                                      \
    a_ = VSUB(oi3, or3); b_ = VADD(or3, oi3);                                                         \
    r3 = VMADD(a_, h_, er3); i3 = VMSUB(b_, h_, ei3);                                                 \
    r7 = VMSUB(a_, h_, er3); i7 = VMADD(b_, h_, ei3);                                                 \
  }
/* the vectors of a block, for M(s), s = 0..7 */
#define EACH8_(M) M(0) M(1) M(2) M(3) M(4) M(5) M(6) M(7)
/* CPLX_FINALIZE_8X8: the 8x8 block of the 16 vectors at in (re and im of
   elements 8k..8k+7 of the passes' output, lane m the m-th of the 8
   transforms of length Ncvec) with its 14 twiddles at w; afterwards r_s, i_s
   hold elements 8k+q + s*Ncvec in lane q */
#define CPLX_FINALIZE_8X8(in, w)                                                                     \
  VLOAD_TRANSPOSE8((in), 2, r0, r1, r2, r3, r4, r5, r6, r7);                                         \
  VLOAD_TRANSPOSE8((in) + 1, 2, i0, i1, i2, i3, i4, i5, i6, i7);                                     \
  VCPLXMUL(r1, i1, (w)[0], (w)[1]); VCPLXMUL(r2, i2, (w)[2], (w)[3]);                                \
  VCPLXMUL(r3, i3, (w)[4], (w)[5]); VCPLXMUL(r4, i4, (w)[6], (w)[7]);                                \
  VCPLXMUL(r5, i5, (w)[8], (w)[9]); VCPLXMUL(r6, i6, (w)[10], (w)[11]);                              \
  VCPLXMUL(r7, i7, (w)[12], (w)[13]);                                                                \
  DFT8_FWD(r0, r1, r2, r3, r4, r5, r6, r7, i0, i1, i2, i3, i4, i5, i6, i7)
/* CPLX_PREPROCESS_8X8: its inverse up to the factor 8, from r0..i7, with the
   block's 14 twiddles at w, into the 16 vectors at out */
#define CPLX_PREPROCESS_8X8(w, out)                                                                       \
  DFT8_FWD(i0, i1, i2, i3, i4, i5, i6, i7, r0, r1, r2, r3, r4, r5, r6, r7)                           \
  VCPLXMULCONJ(r1, i1, (w)[0], (w)[1]); VCPLXMULCONJ(r2, i2, (w)[2], (w)[3]);                        \
  VCPLXMULCONJ(r3, i3, (w)[4], (w)[5]); VCPLXMULCONJ(r4, i4, (w)[6], (w)[7]);                        \
  VCPLXMULCONJ(r5, i5, (w)[8], (w)[9]); VCPLXMULCONJ(r6, i6, (w)[10], (w)[11]);                      \
  VCPLXMULCONJ(r7, i7, (w)[12], (w)[13]);                                                            \
  VSTORE_TRANSPOSE8((out), 2, r0, r1, r2, r3, r4, r5, r6, r7);                                       \
  VSTORE_TRANSPOSE8((out) + 1, 2, i0, i1, i2, i3, i4, i5, i6, i7)
#define BLOCK8_VARS_ Reg r0, i0, r1, i1, r2, i2, r3, i3, r4, i4, r5, i5, r6, i6, r7, i7
/* r_s, i_s to out[2s], out[2s+1] */
#define STORE8_(s) out[16*k + 2*s] = r##s; out[16*k + 2*s + 1] = i##s;
#define LOAD8_(s) r##s = in[16*k + 2*s]; i##s = in[16*k + 2*s + 1];

/* the step of the complex transforms after the forward passes: dk blocks of
   lanes x lanes complex numbers, twiddles and a DFT of length lanes each */
template <class L>
void Fft<L>::cplx_finalize(int Ncvec, const Vec *in, Vec *out, const Vec *e) {
  int k, dk = Ncvec/lanes; /* number of 4x4 or 8x8 matrix blocks */
  assert(in != out);
  for (k=0; k < dk; ++k) {
    if constexpr (lanes == 4) {
      Reg r0, i0, r1, i1, r2, i2, r3, i3;
      Reg sr0, dr0, sr1, dr1, si0, di0, si1, di1;
      r0 = in[8*k+0]; i0 = in[8*k+1];
      r1 = in[8*k+2]; i1 = in[8*k+3];
      r2 = in[8*k+4]; i2 = in[8*k+5];
      r3 = in[8*k+6]; i3 = in[8*k+7];
      CPLX_FINALIZE_4X4(r0, i0, r1, i1, r2, i2, r3, i3, e, k, r0, i0, r1, i1, r2, i2, r3, i3);

      *out++ = r0; *out++ = i0; *out++ = r1; *out++ = i1;
      *out++ = r2; *out++ = i2; *out++ = r3; *out++ = i3;
    } else { /* eight lanes */
      BLOCK8_VARS_;
      CPLX_FINALIZE_8X8(in + 16*k, e + 14*k);
      EACH8_(STORE8_)
    }
  }
}

/* its inverse, before the backward passes */
template <class L>
void Fft<L>::cplx_preprocess(int Ncvec, const Vec *in, Vec *out, const Vec *e) {
  int k, dk = Ncvec/lanes; /* number of 4x4 or 8x8 matrix blocks */
  assert(in != out);
  for (k=0; k < dk; ++k) {
    if constexpr (lanes == 4) {
      Reg r0, i0, r1, i1, r2, i2, r3, i3;
      Reg sr0, dr0, sr1, dr1, si0, di0, si1, di1;
      r0 = in[8*k+0]; i0 = in[8*k+1];
      r1 = in[8*k+2]; i1 = in[8*k+3];
      r2 = in[8*k+4]; i2 = in[8*k+5];
      r3 = in[8*k+6]; i3 = in[8*k+7];
      CPLX_PREPROCESS_4X4(r0, i0, r1, i1, r2, i2, r3, i3,
                          e[k*6+0], e[k*6+1], e[k*6+2], e[k*6+3], e[k*6+4], e[k*6+5]);
      *out++ = r0; *out++ = i0; *out++ = r1; *out++ = i1;
      *out++ = r2; *out++ = i2; *out++ = r3; *out++ = i3;
    } else { /* eight lanes */
      BLOCK8_VARS_;
      EACH8_(LOAD8_)
      CPLX_PREPROCESS_8X8(e + 14*k, out + 16*k);
    }
  }
}

template <class L>
void Fft<L>::real_finalize_4x4(const Vec *in0, const Vec *in1, const Vec *in, const Vec *e, Vec *out) {
  Reg r0, i0, r1, i1, r2, i2, r3, i3;
  Reg sr0, dr0, sr1, dr1, si0, di0, si1, di1;
  r0 = *in0; i0 = *in1;
  r1 = *in++; i1 = *in++; r2 = *in++; i2 = *in++; r3 = *in++; i3 = *in++;
  VTRANSPOSE4(r0,r1,r2,r3);
  VTRANSPOSE4(i0,i1,i2,i3);

  /*
    transformation for each column is:

    [1   1   1   1   0   0   0   0]   [r0]
    [1   0  -1   0   0  -1   0   1]   [r1]
    [1   0  -1   0   0   1   0  -1]   [r2]
    [1  -1   1  -1   0   0   0   0]   [r3]
    [0   0   0   0   1   1   1   1] * [i0]
    [0  -1   0   1  -1   0   1   0]   [i1]
    [0  -1   0   1   1   0  -1   0]   [i2]
    [0   0   0   0  -1   1  -1   1]   [i3]
  */

  /* cerr << "matrix initial, before e , REAL:\n 1: " << r0 << "\n 1: " << r1 << "\n 1: " << r2 << "\n 1: " << r3 << "\n"; */
  /* cerr << "matrix initial, before e, IMAG :\n 1: " << i0 << "\n 1: " << i1 << "\n 1: " << i2 << "\n 1: " << i3 << "\n"; */

  VCPLXMUL(r1,i1,e[0],e[1]);
  VCPLXMUL(r2,i2,e[2],e[3]);
  VCPLXMUL(r3,i3,e[4],e[5]);

  /* cerr << "matrix initial, real part:\n 1: " << r0 << "\n 1: " << r1 << "\n 1: " << r2 << "\n 1: " << r3 << "\n"; */
  /* cerr << "matrix initial, imag part:\n 1: " << i0 << "\n 1: " << i1 << "\n 1: " << i2 << "\n 1: " << i3 << "\n"; */

  sr0 = VADD(r0,r2); dr0 = VSUB(r0,r2);
  sr1 = VADD(r1,r3); dr1 = VSUB(r3,r1);
  si0 = VADD(i0,i2); di0 = VSUB(i0,i2);
  si1 = VADD(i1,i3); di1 = VSUB(i3,i1);

  r0 = VADD(sr0, sr1);
  r3 = VSUB(sr0, sr1);
  i0 = VADD(si0, si1);
  i3 = VSUB(si1, si0);
  r1 = VADD(dr0, di1);
  r2 = VSUB(dr0, di1);
  i1 = VSUB(dr1, di0);
  i2 = VADD(dr1, di0);

  *out++ = r0;
  *out++ = i0;
  *out++ = r1;
  *out++ = i1;
  *out++ = r2;
  *out++ = i2;
  *out++ = r3;
  *out++ = i3;

}

/* the 8 scalars of block 0 of the real finalize (real_finalize and
   real_finalize_reorder), from cr and ci, the first and the last input
   vector, with s = 1/sqrt(2), in the caller's xr0 .. xi3:

                       [cr0 cr1 cr2 cr3 ci0 ci1 ci2 ci3]

    [xr0 = X(0)      ] [1   1   1   1   0   0   0   0]
    [xr1 = Re X(N/8) ] [0   0   0   0   1   s   0  -s]
    [xr2 = Re X(N/4) ] [1   0  -1   0   0   0   0   0]
    [xr3 = Re X(3N/8)] [0   0   0   0   1  -s   0   s]
    [xi0 = X(N/2)    ] [1  -1   1  -1   0   0   0   0]
    [xi1 = Im X(N/8) ] [0   0   0   0   0  -s  -1  -s]
    [xi2 = Im X(N/4) ] [0  -1   0   1   0   0   0   0]
    [xi3 = Im X(3N/8)] [0   0   0   0   0  -s   1  -s]

   X(k) is coefficient k of the real transform of length N. X(0) and the
   Nyquist coefficient X(N/2) are real, so they share one complex element: xi0
   holds X(N/2), not an imaginary part.

   SET(j, x) puts x into lane 0 of output vector j: through memory in
   real_finalize (REAL_FINALIZE_SET_MEM, which writes the caller's
   uout), in registers in real_finalize_reorder (REAL_FINALIZE_SET_REG, which
   sets the caller's o[]; see there why). A macro for the reason and with
   the rules given above PASSF3_BFLY: an always-inline function that
   returned the 8 scalars made real_finalize_reorder longer (clang for
   x86-64 with SSE, with more stack accesses, and with AVX-512). */
#define REAL_FINALIZE_EDGE(SET)                                                \
  xr0=(cr.f[0]+cr.f[2]) + (cr.f[1]+cr.f[3]); SET(0, xr0);                      \
  xi0=(cr.f[0]+cr.f[2]) - (cr.f[1]+cr.f[3]); SET(1, xi0);                      \
  xr2=(cr.f[0]-cr.f[2]);                     SET(4, xr2);                      \
  xi2=(cr.f[3]-cr.f[1]);                     SET(5, xi2);                      \
  xr1= ci.f[0] + s*(ci.f[1]-ci.f[3]);        SET(2, xr1);                      \
  xi1=-ci.f[2] - s*(ci.f[1]+ci.f[3]);        SET(3, xi1);                      \
  xr3= ci.f[0] - s*(ci.f[1]-ci.f[3]);        SET(6, xr3);                      \
  xi3= ci.f[2] - s*(ci.f[1]+ci.f[3]);        SET(7, xi3)
#define REAL_FINALIZE_SET_MEM(j, x) uout[j].f[0] = x
#define REAL_FINALIZE_SET_REG(j, x) o[j] = VSET_LANE0(o[j], x)

template <class L>
void Fft<L>::real_finalize(int Ncvec, const Vec *in, Vec *out, const Vec *e) {
  int k, dk = Ncvec/lanes; /* number of 4x4 matrix blocks */
  /* fftpack order is f0r f1r f1i f2r f2i ... f(n-1)r f(n-1)i f(n)r */

  Union cr, ci, *uout = (Union*)out;
  Reg save = in[7], zero=VZERO();
  Scalar xr0, xi0, xr1, xi1, xr2, xi2, xr3, xi3;
  static const Scalar s = (Scalar)(M_SQRT1_2);

  cr.v = in[0]; ci.v = in[Ncvec*2-1];
  assert(in != out);
  real_finalize_4x4(&zero, &zero, in+1, e, out);

  REAL_FINALIZE_EDGE(REAL_FINALIZE_SET_MEM);

  for (k=1; k < dk; ++k) {
    Reg save_next = in[8*k+7];
    real_finalize_4x4(&save, &in[8*k+0], in + 8*k+1,
                      e + k*6, out + k*8);
    save = save_next;
  }

}

template <class L>
void Fft<L>::real_preprocess_4x4(const Vec *in, const Vec *e, Vec *out, int first) {
  Reg r0=in[0], i0=in[1], r1=in[2], i1=in[3], r2=in[4], i2=in[5], r3=in[6], i3=in[7];
  /*
    transformation for each column is:

    [1   1   1   1   0   0   0   0]   [r0]
    [1   0   0  -1   0  -1  -1   0]   [r1]
    [1  -1  -1   1   0   0   0   0]   [r2]
    [1   0   0  -1   0   1   1   0]   [r3]
    [0   0   0   0   1  -1   1  -1] * [i0]
    [0  -1   1   0   1   0   0   1]   [i1]
    [0   0   0   0   1   1  -1  -1]   [i2]
    [0   1  -1   0   1   0   0   1]   [i3]
  */

  Reg sr0 = VADD(r0,r3), dr0 = VSUB(r0,r3);
  Reg sr1 = VADD(r1,r2), dr1 = VSUB(r1,r2);
  Reg si0 = VADD(i0,i3), di0 = VSUB(i0,i3);
  Reg si1 = VADD(i1,i2), di1 = VSUB(i1,i2);

  r0 = VADD(sr0, sr1);
  r2 = VSUB(sr0, sr1);
  r1 = VSUB(dr0, si1);
  r3 = VADD(dr0, si1);
  i0 = VSUB(di0, di1);
  i2 = VADD(di0, di1);
  i1 = VSUB(si0, dr1);
  i3 = VADD(si0, dr1);

  VCPLXMULCONJ(r1,i1,e[0],e[1]);
  VCPLXMULCONJ(r2,i2,e[2],e[3]);
  VCPLXMULCONJ(r3,i3,e[4],e[5]);

  VTRANSPOSE4(r0,r1,r2,r3);
  VTRANSPOSE4(i0,i1,i2,i3);

  if (!first) {
    *out++ = r0;
    *out++ = i0;
  }
  *out++ = r1;
  *out++ = i1;
  *out++ = r2;
  *out++ = i2;
  *out++ = r3;
  *out++ = i3;
}

/* the edges of the real preprocess (real_preprocess and
   real_reorder_preprocess), in the caller's Xr, Xi (Union) and scalars
   cr0 .. ci3. REAL_PREPROCESS_GATHER: lane 0 of vectors 2q and 2q+1 of
   block 0, src, before it is preprocessed, for q = 0..3.
   REAL_PREPROCESS_EDGE: from those, with s = sqrt(2), the 4 lanes of the
   first output vector (cr0..cr3) and of the last (ci0..ci3), uout[0] and
   uout[2*Ncvec-1]. The columns are the values that REAL_FINALIZE_EDGE writes:
   Xr0 = X(0), Xi0 = X(N/2), and Xrq and Xiq are the real and the imaginary part
   of X(q*N/8) for q = 1..3.

          [Xr0 Xr1 Xr2 Xr3 Xi0 Xi1 Xi2 Xi3]

    [cr0] [1   0   2   0   1   0   0   0]
    [cr1] [1   0   0   0  -1   0  -2   0]
    [cr2] [1   0  -2   0   1   0   0   0]
    [cr3] [1   0   0   0  -1   0   2   0]
    [ci0] [0   2   0   2   0   0   0   0]
    [ci1] [0   s   0  -s   0  -s   0  -s]
    [ci2] [0   0   0   0   0  -2   0   2]
    [ci3] [0  -s   0   s   0  -s   0  -s]

   Macros for the reason and with the rules given above PASSF3_BFLY: as
   always-inline functions they gave gcc for x86-64 longer entry code, with
   more stack accesses. */
#define REAL_PREPROCESS_GATHER(src, q)                                         \
  Xr.f[q] = ((Scalar*)src)[8*q];                                               \
  Xi.f[q] = ((Scalar*)src)[8*q+4]
#define REAL_PREPROCESS_EDGE(uout, Ncvec)                                      \
  cr0=(Xr.f[0]+Xi.f[0]) + 2*Xr.f[2]; uout[0].f[0] = cr0;                       \
  cr1=(Xr.f[0]-Xi.f[0]) - 2*Xi.f[2]; uout[0].f[1] = cr1;                       \
  cr2=(Xr.f[0]+Xi.f[0]) - 2*Xr.f[2]; uout[0].f[2] = cr2;                       \
  cr3=(Xr.f[0]-Xi.f[0]) + 2*Xi.f[2]; uout[0].f[3] = cr3;                       \
  ci0= 2*(Xr.f[1]+Xr.f[3]);                       uout[2*Ncvec-1].f[0] = ci0;  \
  ci1= s*(Xr.f[1]-Xr.f[3]) - s*(Xi.f[1]+Xi.f[3]); uout[2*Ncvec-1].f[1] = ci1;  \
  ci2= 2*(Xi.f[3]-Xi.f[1]);                       uout[2*Ncvec-1].f[2] = ci2;  \
  ci3=-s*(Xr.f[1]-Xr.f[3]) - s*(Xi.f[1]+Xi.f[3]); uout[2*Ncvec-1].f[3] = ci3

template <class L>
void Fft<L>::real_preprocess(int Ncvec, const Vec *in, Vec *out, const Vec *e) {
  int k, dk = Ncvec/lanes; /* number of 4x4 matrix blocks */
  /* fftpack order is f0r f1r f1i f2r f2i ... f(n-1)r f(n-1)i f(n)r */

  Union Xr, Xi, *uout = (Union*)out;
  Scalar cr0, ci0, cr1, ci1, cr2, ci2, cr3, ci3;
  static const Scalar s = (Scalar)M_SQRT2;
  assert(in != out);
  for (k=0; k < 4; ++k) {
    REAL_PREPROCESS_GATHER(in, k);
  }

  real_preprocess_4x4(in, e, out+1, 1); /* will write only 6 values */

  for (k=1; k < dk; ++k) {
    real_preprocess_4x4(in+8*k, e + k*6, out-1+k*8, 0);
  }

  REAL_PREPROCESS_EDGE(uout, Ncvec);
}


/*
  The ordered transforms: zreorder fused with the step before it
  (forward) or after it (backward), which saves a sweep over the data. Each
  block of the finalize or preprocess step is reordered right away.
*/

/*
  Pair access (L::load_by_pairs and L::store_by_pairs: AVX double,
  simd/pf_avx_double.h). INTERLEAVE2(a, b, ...) makes the
  pairs [a[j], b[j]], j = 0..3, of which each vector holds two; the stores of
  a reordered stream put each pair at its place on its own, and the loads of
  the backward transforms gather them. Pair q of 4x4 block k goes to (comes
  from) pair 4k + q of a forward stream and pair (4dk - 4k - q) mod 4dk of a
  backward one (dk blocks), which the vector code reaches with VSWAPHL and a
  carry from block to block. A pair is two floats (doubles) of the stream.
  Without L::store_by_pairs the stores take whole vectors (INTERLEAVE2, and
  VSWAPHL on the backward streams), without L::load_by_pairs the loads do.
*/
/* [a[j], b[j]] to pj, j = 0..3 */
template <class L>
void Fft<L>::store_pairs(Reg a, Reg b, Scalar *p0, Scalar *p1, Scalar *p2, Scalar *p3) {
  Reg lo, hi;
  Ops::pairs(a, b, lo, hi); /* [a0 b0 a2 b2], [a1 b1 a3 b3] */
  Ops::store_pair_lo(p0, lo);
  Ops::store_pair_lo(p1, hi);
  Ops::store_pair_hi(p2, lo);
  Ops::store_pair_hi(p3, hi);
}

/* the inverse: *a = [p0[0] p1[0] p2[0] p3[0]], *b = [p0[1] p1[1] p2[1] p3[1]] */
template <class L>
void Fft<L>::load_pairs(const Scalar *p0, const Scalar *p1, const Scalar *p2, const Scalar *p3, Vec *a, Vec *b) {
  Reg t0 = Ops::load_pairs(p0, p2), t1 = Ops::load_pairs(p1, p3);
  Ops::pairs(t0, t1, *a, *b);
}

/* INTERLEAVE2(a, b, p[0], p[1]) and UNINTERLEAVE2(p[0], p[1], a, b) */
#define INTERLEAVE2_TO(a, b, p) do {                                           \
    if constexpr (L::store_by_pairs)                                           \
      store_pairs(a, b, (Scalar*)(p), (Scalar*)(p) + 2, (Scalar*)(p) + 4, (Scalar*)(p) + 6); \
    else INTERLEAVE2(a, b, (p)[0], (p)[1]);                                    \
  } while (0)
#define UNINTERLEAVE2_FROM(p, a, b) do {                                       \
    if constexpr (L::load_by_pairs)                                            \
      load_pairs((const Scalar*)(p), (const Scalar*)(p) + 2, (const Scalar*)(p) + 4, (const Scalar*)(p) + 6, &(a), &(b)); \
    else UNINTERLEAVE2((p)[0], (p)[1], a, b);                                  \
  } while (0)

/* the 4x4 block k of cplx_finalize_reorder, with the same arithmetic: element
   4k+q in x[2q], x[2q+1] */
template <class L>
void Fft<L>::cplx_finalize_block(const Vec *in, const Vec *e, int k, Vec *x) {
  Reg r0, i0, r1, i1, r2, i2, r3, i3;
  Reg sr0, dr0, sr1, dr1, si0, di0, si1, di1;
  r0 = in[8*k+0]; i0 = in[8*k+1];
  r1 = in[8*k+2]; i1 = in[8*k+3];
  r2 = in[8*k+4]; i2 = in[8*k+5];
  r3 = in[8*k+6]; i3 = in[8*k+7];
  CPLX_FINALIZE_4X4(r0, i0, r1, i1, r2, i2, r3, i3, e, k, x[0], x[1], x[2], x[3], x[4], x[5], x[6], x[7]);
}

/* the loop of cplx_finalize_reorder, nb blocks per step (a constant) */
template <class L>
void Fft<L>::cplx_finalize_reorder_loop(int dk, const Vec *in, Vec *out, const Vec *e, const int nb) {
  int k, s;
  Reg x[2][8];
  /* element 4k+q goes to k + q*dk; one pointer per q, which gcc stores
     through in pairs (with out + 2*(q*dk + k) it doesn't) */
  Vec *out0 = out, *out1 = out + 2*dk, *out2 = out + 4*dk, *out3 = out + 6*dk;
  for (k=0; k < dk; k += nb) {
    for (s = 0; s < nb; ++s) cplx_finalize_block(in, e, k + s, x[s]);
    for (s = 0; s < nb; ++s) INTERLEAVE2_TO(x[s][0], x[s][1], out0 + 2*(k + s));
    for (s = 0; s < nb; ++s) INTERLEAVE2_TO(x[s][2], x[s][3], out1 + 2*(k + s));
    for (s = 0; s < nb; ++s) INTERLEAVE2_TO(x[s][4], x[s][5], out2 + 2*(k + s));
    for (s = 0; s < nb; ++s) INTERLEAVE2_TO(x[s][6], x[s][7], out3 + 2*(k + s));
  }
}

/* cplx_finalize, then zreorder forward: element lanes*k+q + s*Ncvec to pair
   k + s*dk (stream s). lines (PF_LINES): with 16-byte vectors, two blocks per
   step, so that each of the 4 streams gets a whole 64-byte line (4 vectors) at
   a time rather than half of one. With eight lanes each stream gets a pair of
   32- or 64-byte vectors per block. */
#define INTERLEAVE8_(s) INTERLEAVE2(r##s, i##s, out[2*(k + s*dk)], out[2*(k + s*dk) + 1]);
#define UNINTERLEAVE8_(s) UNINTERLEAVE2(in[2*(k + s*dk)], in[2*(k + s*dk) + 1], r##s, i##s);
template <class L>
void Fft<L>::cplx_finalize_reorder(int Ncvec, const Vec *in, Vec *out, const Vec *e, [[maybe_unused]] int lines) {
  int dk = Ncvec/lanes; /* number of 4x4 or 8x8 matrix blocks */
  assert(in != out);
  if constexpr (lanes == 4) {
    if (lines && sizeof(Vec) == 16 && dk % 2 == 0) cplx_finalize_reorder_loop(dk, in, out, e, 2);
    else cplx_finalize_reorder_loop(dk, in, out, e, 1);
  } else { /* eight lanes */
    for (int k = 0; k < dk; ++k) {
      BLOCK8_VARS_;
      CPLX_FINALIZE_8X8(in + 16*k, e + 14*k);
      EACH8_(INTERLEAVE8_)
    }
  }
}

/* zreorder backward, then cplx_preprocess */
template <class L>
void Fft<L>::cplx_reorder_preprocess(int Ncvec, const Vec *in, Vec *out, const Vec *e) {
  int k, dk = Ncvec/lanes; /* number of 4x4 or 8x8 matrix blocks */
  assert(in != out);
  if constexpr (lanes == 4) {
    Reg r0, i0, r1, i1, r2, i2, r3, i3;
    Reg sr0, dr0, sr1, dr1, si0, di0, si1, di1;
    const Vec *in0 = in, *in1 = in + 2*dk, *in2 = in + 4*dk, *in3 = in + 6*dk;
    for (k=0; k < dk; ++k) {
      UNINTERLEAVE2_FROM(in0 + 2*k, r0, i0);
      UNINTERLEAVE2_FROM(in1 + 2*k, r1, i1);
      UNINTERLEAVE2_FROM(in2 + 2*k, r2, i2);
      UNINTERLEAVE2_FROM(in3 + 2*k, r3, i3);
      CPLX_PREPROCESS_4X4(r0, i0, r1, i1, r2, i2, r3, i3,
                          e[k*6+0], e[k*6+1], e[k*6+2], e[k*6+3], e[k*6+4], e[k*6+5]);
      out[8*k+0] = r0; out[8*k+1] = i0; out[8*k+2] = r1; out[8*k+3] = i1;
      out[8*k+4] = r2; out[8*k+5] = i2; out[8*k+6] = r3; out[8*k+7] = i3;
    }
  } else { /* eight lanes */
    for (k=0; k < dk; ++k) {
      BLOCK8_VARS_;
      EACH8_(UNINTERLEAVE8_)
      CPLX_PREPROCESS_8X8(e + 14*k, out + 16*k);
    }
  }
}
#undef INTERLEAVE8_
#undef UNINTERLEAVE8_
#undef STORE8_
#undef LOAD8_
#undef BLOCK8_VARS_
#undef EACH8_
#undef CPLX_FINALIZE_8X8
#undef CPLX_PREPROCESS_8X8
#undef DFT8_FWD
#undef DFT4_FWD_

/* the loop of real_finalize_reorder without L::store_by_pairs, nb blocks per
   step (a constant); o:
   block 0, which the caller has computed. Each stream gets its vectors in
   ascending order, 2*nb at a time: with nb = 2 (PF_LINES, 16-byte vectors,
   dk even) or 32-byte vectors a whole 64-byte line. The backward streams lie
   a vector off the lines (block 0 writes one vector), so each step writes
   the vector of the block before (carried in ca, cb), its own and the first
   of the next block, or that of the last vector, which comes from block 0
   (fa0, fb0). */
template <class L>
void Fft<L>::real_finalize_reorder_loop(int dk, const Vec *in, Vec *out, const Vec *e, Vec *o, const int nb) {
  Vec *fa = out, *fb = out + 4*dk;            /* forward streams */
  Vec *ra = out + 4*dk, *rb = out + 8*dk;     /* backward streams, filled from the end */
  Reg q[8], ga0, ga1, gb0, gb1, ca, cb, ha, hb, fa0, fb0, a0, a1, b0, b1;
  Reg x0, x1, y0, y1, h0, h1, n0, n1, j0, j1, m0, m1;
  int k;
  INTERLEAVE2(o[2], o[3], ga0, ga1); ca = VSWAPHL(ga0, ga1); ha = ga1; fa0 = ga0;
  INTERLEAVE2(o[6], o[7], gb0, gb1); cb = VSWAPHL(gb0, gb1); hb = gb1; fb0 = gb0;
  INTERLEAVE2(o[0], o[1], a0, a1);
  INTERLEAVE2(o[4], o[5], b0, b1);
  if (nb == 1) {
    fa[0] = a0; fa[1] = a1; fa += 2;
    fb[0] = b0; fb[1] = b1; fb += 2;
    for (k=1; k < dk; ++k) {
      real_finalize_4x4(&in[8*k-1], &in[8*k+0], in + 8*k+1, e + k*6, o);
      INTERLEAVE2(o[0], o[1], x0, x1);
      INTERLEAVE2(o[4], o[5], y0, y1);
      INTERLEAVE2(o[2], o[3], h0, h1);
      INTERLEAVE2(o[6], o[7], n0, n1);
      fa[0] = x0; fa[1] = x1; fa += 2;
      fb[0] = y0; fb[1] = y1; fb += 2;
      ra -= 2; ra[0] = VSWAPHL(ha, h0); ra[1] = ca;
      rb -= 2; rb[0] = VSWAPHL(hb, n0); rb[1] = cb;
      ca = VSWAPHL(h0, h1); ha = h1;
      cb = VSWAPHL(n0, n1); hb = n1;
    }
    ra -= 2; ra[0] = VSWAPHL(ha, fa0); ra[1] = ca;
    rb -= 2; rb[0] = VSWAPHL(hb, fb0); rb[1] = cb;
    return;
  }
  /* the steps take blocks k and k+1 (k odd), the last one block dk-1 */
  for (k=1; k < dk; k += 2) {
    real_finalize_4x4(&in[8*k-1], &in[8*k+0], in + 8*k+1, e + k*6, o);
    INTERLEAVE2(o[0], o[1], x0, x1);
    INTERLEAVE2(o[4], o[5], y0, y1);
    INTERLEAVE2(o[2], o[3], h0, h1);
    INTERLEAVE2(o[6], o[7], n0, n1);
    if (k + 1 < dk) {
      real_finalize_4x4(&in[8*k+7], &in[8*k+8], in + 8*k+9, e + k*6+6, q);
      INTERLEAVE2(q[2], q[3], j0, j1);
      INTERLEAVE2(q[6], q[7], m0, m1);
    } else {
      j0 = fa0; m0 = fb0; j1 = m1 = VZERO(); /* j1, m1 unused */
    }
    fa[0] = a0; fa[1] = a1; fa[2] = x0; fa[3] = x1; fa += 4;
    fb[0] = b0; fb[1] = b1; fb[2] = y0; fb[3] = y1; fb += 4;
    ra -= 4; ra[0] = VSWAPHL(h1, j0); ra[1] = VSWAPHL(h0, h1); ra[2] = VSWAPHL(ha, h0); ra[3] = ca;
    rb -= 4; rb[0] = VSWAPHL(n1, m0); rb[1] = VSWAPHL(n0, n1); rb[2] = VSWAPHL(hb, n0); rb[3] = cb;
    if (k + 1 < dk) {
      INTERLEAVE2(q[0], q[1], a0, a1);
      INTERLEAVE2(q[4], q[5], b0, b1);
      ca = VSWAPHL(j0, j1); ha = j1;
      cb = VSWAPHL(m0, m1); hb = m1;
    }
  }
}

/* real_finalize, then zreorder forward. The finalize writes a
   block of 8 vectors o[0..7] per k; the reorder sends o[0..1] and o[4..5]
   forward from out and out + N/2, o[2..3] and o[6..7] backward from out + N/2
   and out + N, as reversed_copy does (real_finalize_reorder_loop). lines
   (PF_LINES): each stream a whole 64-byte line at a time. */
template <class L>
void Fft<L>::real_finalize_reorder(int Ncvec, const Vec *in, Vec *out, const Vec *e, int lines) {
  int dk = Ncvec/lanes; /* number of 4x4 matrix blocks */
  Reg o[8];
  Reg cr_v = in[0], ci_v = in[Ncvec*2-1], zero = VZERO();
  Scalar xr0, xi0, xr1, xi1, xr2, xi2, xr3, xi3;
  Union cr, ci;
  static const Scalar s = (Scalar)(M_SQRT1_2);
  assert(in != out);
  cr.v = cr_v; ci.v = ci_v;

  /* block 0, as real_finalize, with its lanes 0 set in registers
     (VSET_LANE0): set through memory, GCC and MSVC kept o[] there and loaded
     each vector right after the store of its lane, which store forwarding
     cannot serve, a stall of 10 to 15 cycles per vector */
  real_finalize_4x4(&zero, &zero, in+1, e, o);
  REAL_FINALIZE_EDGE(REAL_FINALIZE_SET_REG);

  if constexpr (L::store_by_pairs) {
    (void)lines; /* each stream gets a whole line per block */
    /* the streams of o[0..1], o[2..3], o[4..5], o[6..7]; m scalars each */
    Scalar *A = (Scalar*)out, *C = (Scalar*)(out + 2*dk), *B = (Scalar*)(out + 4*dk), *D = (Scalar*)(out + 6*dk);
    const int m = 8*dk;
    int k;
    INTERLEAVE2_TO(o[0], o[1], A);
    INTERLEAVE2_TO(o[4], o[5], B);
    store_pairs(o[2], o[3], C, C + m - 2, C + m - 4, C + m - 6);
    store_pairs(o[6], o[7], D, D + m - 2, D + m - 4, D + m - 6);
    for (k=1; k < dk; ++k) {
      Scalar *c = C + m - 8*k, *d = D + m - 8*k;
      real_finalize_4x4(&in[8*k-1], &in[8*k+0], in + 8*k+1, e + k*6, o);
      INTERLEAVE2_TO(o[0], o[1], A + 8*k);
      INTERLEAVE2_TO(o[4], o[5], B + 8*k);
      store_pairs(o[2], o[3], c, c - 2, c - 4, c - 6);
      store_pairs(o[6], o[7], d, d - 2, d - 4, d - 6);
    }
  } else {
    if (lines && sizeof(Vec) == 16 && dk % 2 == 0) real_finalize_reorder_loop(dk, in, out, e, o, 2);
    else real_finalize_reorder_loop(dk, in, out, e, o, 1);
  }
}

/* block k of the forward split_cplx_last, with the same arithmetic, from
   the elements at block *j, index *m on (which it advances): element 4k+q in
   x[2q], x[2q+1] */
template <class L>
void Fft<L>::split_cplx_last_block(int p, int M, const Vec *src, const Vec *e, int k, int *j, int *m, Vec *x) {
  Reg r[4], i[4];
  Reg sr0, dr0, sr1, dr1, si0, di0, si1, di1;
  int q;
  for (q=0; q < 4; ++q) {
    const Vec *s = src + 2*((size_t)*j*M + *m);
    r[q] = s[0]; i[q] = s[1];
    if (++*j == p) { *j = 0; ++*m; }
  }
  CPLX_FINALIZE_4X4(r[0], i[0], r[1], i[1], r[2], i[2], r[3], i[3], e, k,
                    x[0], x[1], x[2], x[3], x[4], x[5], x[6], x[7]);
}

/* The last step of a split complex transform (cfft_split_blocks_ps): the
   interleave of its p blocks of M, fused with cplx_finalize (forward,
   reorder == 0), with that and zreorder (forward, reorder == 1), or with
   the INTERLEAVE2 that ends a backward transform (backward == 1). Element K of
   the DFT is element K / p of block K % p. */
/* the forward loop of split_cplx_last, nb blocks per step (a constant) */
template <class L>
void Fft<L>::split_cplx_last_loop(int p, int M, const Vec *src, Vec *out, const Vec *e, int reorder, const int nb) {
  int k, q, s, dk = p*M/lanes;
  int j = 0, m = 0; /* block and index of element 4k + q */
  Reg x[2][8];
  /* one pointer per q, as in cplx_finalize_reorder_loop */
  Vec *out0 = out, *out1 = out + 2*dk, *out2 = out + 4*dk, *out3 = out + 6*dk;
  for (k=0; k < dk; k += nb) {
    for (s = 0; s < nb; ++s) split_cplx_last_block(p, M, src, e, k + s, &j, &m, x[s]);
    if (reorder) {
      for (s = 0; s < nb; ++s) INTERLEAVE2_TO(x[s][0], x[s][1], out0 + 2*(k + s));
      for (s = 0; s < nb; ++s) INTERLEAVE2_TO(x[s][2], x[s][3], out1 + 2*(k + s));
      for (s = 0; s < nb; ++s) INTERLEAVE2_TO(x[s][4], x[s][5], out2 + 2*(k + s));
      for (s = 0; s < nb; ++s) INTERLEAVE2_TO(x[s][6], x[s][7], out3 + 2*(k + s));
    } else {
      for (q=0; q < 4; ++q) {
        out[8*k + 2*q] = x[0][2*q]; out[8*k + 2*q + 1] = x[0][2*q+1];
      }
    }
  }
}

template <class L>
void Fft<L>::split_cplx_last(int p, int M, const Vec *src, Vec *out, const Vec *e, int backward, int reorder,
                             int lines) {
  int Ncvec = p*M, k, dk = Ncvec/lanes;
  int j = 0, m = 0; /* block and index of element k */
  assert(src != out);
  if (backward) {
    for (k=0; k < Ncvec; ++k) {
      const Vec *y = src + 2*((size_t)j*M + m);
      INTERLEAVE2(y[0], y[1], out[2*k], out[2*k+1]);
      if (++j == p) { j = 0; ++m; }
    }
    return;
  }
  /* with the reorder, PF_LINES and 16-byte vectors two blocks per step, so
     that each of the 4 streams gets a whole 64-byte line at a time */
  if (reorder && lines && sizeof(Vec) == 16 && dk % 2 == 0) split_cplx_last_loop(p, M, src, out, e, 1, 2);
  else split_cplx_last_loop(p, M, src, out, e, reorder, 1);
}

/* block k of the forward split_cplx_last_composed, as split_cplx_last_block */
template <class L>
void Fft<L>::split_cplx_last_cblock(const Vec *src, const Vec *e, int k, split_pos *pos, Vec *x) {
  Reg r[4], i[4];
  Reg sr0, dr0, sr1, dr1, si0, di0, si1, di1;
  int q;
  for (q=0; q < 4; ++q) {
    const Vec *s = src + 2*pos->off;
    r[q] = s[0]; i[q] = s[1];
    split_pos_next(pos);
  }
  CPLX_FINALIZE_4X4(r[0], i[0], r[1], i[1], r[2], i[2], r[3], i[3], e, k,
                    x[0], x[1], x[2], x[3], x[4], x[5], x[6], x[7]);
}

template <class L>
void Fft<L>::split_cplx_last_cloop(int Ncvec, const Vec *src, Vec *out, const Vec *e, split_pos *pos, int reorder,
                                   const int nb) {
  int k, q, s, dk = Ncvec/lanes;
  Reg x[2][8];
  Vec *out0 = out, *out1 = out + 2*dk, *out2 = out + 4*dk, *out3 = out + 6*dk;
  for (k=0; k < dk; k += nb) {
    for (s = 0; s < nb; ++s) split_cplx_last_cblock(src, e, k + s, pos, x[s]);
    if (reorder) {
      for (s = 0; s < nb; ++s) INTERLEAVE2_TO(x[s][0], x[s][1], out0 + 2*(k + s));
      for (s = 0; s < nb; ++s) INTERLEAVE2_TO(x[s][2], x[s][3], out1 + 2*(k + s));
      for (s = 0; s < nb; ++s) INTERLEAVE2_TO(x[s][4], x[s][5], out2 + 2*(k + s));
      for (s = 0; s < nb; ++s) INTERLEAVE2_TO(x[s][6], x[s][7], out3 + 2*(k + s));
    } else {
      for (q=0; q < 4; ++q) {
        out[8*k + 2*q] = x[0][2*q]; out[8*k + 2*q + 1] = x[0][2*q+1];
      }
    }
  }
}

/* split_cplx_last for a transform of levels >= 2 split levels composed
   (thr.compose): Ncvec elements, ifac as in the setup */
template <class L>
void Fft<L>::split_cplx_last_composed(int Ncvec, const int *ifac, int levels, const Vec *src, Vec *out, const Vec *e,
                                      int backward, int reorder, int lines) {
  split_pos pos;
  int k, dk = Ncvec/lanes;
  assert(src != out);
  split_pos_init(&pos, Ncvec, ifac, levels);
  if (backward) {
    for (k=0; k < Ncvec; ++k) {
      const Vec *y = src + 2*pos.off;
      INTERLEAVE2(y[0], y[1], out[2*k], out[2*k+1]);
      split_pos_next(&pos);
    }
    return;
  }
  if (reorder && lines && sizeof(Vec) == 16 && dk % 2 == 0) split_cplx_last_cloop(Ncvec, src, out, e, &pos, 1, 2);
  else split_cplx_last_cloop(Ncvec, src, out, e, &pos, reorder, 1);
}

/* one vector pair of unreversed_copy(dk, in, ...): the pair it writes j-th */
template <class L>
void Fft<L>::unreversed_pair(int j, int dk, const Vec *in, Vec *o0, Vec *o1) {
  Reg a = in[2*j], b = in[2*j+1], c = in[j == dk-1 ? 0 : 2*j+2];
  Reg h0 = VSWAPHL(b, c), g1 = VSWAPHL(a, b);
  UNINTERLEAVE2(h0, g1, *o0, *o1);
}

/* block k of what zreorder backward writes from in, which holds dk
   4x4 blocks */
template <class L>
void Fft<L>::zreorder_backward_block(int k, int dk, const Vec *in, Vec *blk) {
  if constexpr (L::load_by_pairs) {
    /* the streams of blk[0..1], blk[2..3], blk[4..5], blk[6..7]; m scalars each */
    const Scalar *A = (const Scalar*)in, *C = (const Scalar*)(in + 2*dk);
    const Scalar *B = (const Scalar*)(in + 4*dk), *D = (const Scalar*)(in + 6*dk);
    const int m = 8*dk;
    const Scalar *c = C + m - 8*k, *d = D + m - 8*k;
    UNINTERLEAVE2_FROM(A + 8*k, blk[0], blk[1]);
    UNINTERLEAVE2_FROM(B + 8*k, blk[4], blk[5]);
    load_pairs(k ? c : C, c - 2, c - 4, c - 6, &blk[2], &blk[3]);
    load_pairs(k ? d : D, d - 2, d - 4, d - 6, &blk[6], &blk[7]);
  } else {
    UNINTERLEAVE2(in[2*k], in[2*k+1], blk[0], blk[1]);
    UNINTERLEAVE2(in[2*(2*dk+k)], in[2*(2*dk+k)+1], blk[4], blk[5]);
    unreversed_pair(dk-1-k, dk, in + 2*dk, &blk[2], &blk[3]);
    unreversed_pair(dk-1-k, dk, in + 6*dk, &blk[6], &blk[7]);
  }
}

/* zreorder backward, then real_preprocess. Block 0, which also
   gives the scalars of the edges, comes before the loop, which then holds
   nothing but the other blocks. */
template <class L>
void Fft<L>::real_reorder_preprocess(int Ncvec, const Vec *in, Vec *out, const Vec *e) {
  int k, q, dk = Ncvec/lanes; /* number of 4x4 matrix blocks */
  Union Xr, Xi, *uout = (Union*)out;
  Reg blk[8];
  Scalar cr0, ci0, cr1, ci1, cr2, ci2, cr3, ci3;
  static const Scalar s = (Scalar)M_SQRT2;
  assert(in != out);
  zreorder_backward_block(0, dk, in, blk);
  for (q=0; q < 4; ++q) {
    REAL_PREPROCESS_GATHER(blk, q);
  }
  real_preprocess_4x4(blk, e, out+1, 1); /* will write only 6 values */
  for (k=1; k < dk; ++k) {
    zreorder_backward_block(k, dk, in, blk);
    real_preprocess_4x4(blk, e + k*6, out-1+k*8, 0);
  }
  REAL_PREPROCESS_EDGE(uout, Ncvec);
}

#undef CPLX_FINALIZE_4X4
#undef CPLX_PREPROCESS_4X4
#undef REAL_FINALIZE_EDGE
#undef REAL_FINALIZE_SET_MEM
#undef REAL_FINALIZE_SET_REG
#undef REAL_PREPROCESS_GATHER
#undef REAL_PREPROCESS_EDGE

/* The complex transforms of setup->top_il (not split) of transform_long:
   the forward one with cfftf_il_ps where it can, the backward one with
   cfftb_il_ps. Arguments and result as for transform_long. */
template <class L>
int Fft<L>::transform_top_il(const Setup *setup, const Vec *vinput, Vec *buff0, Vec *buff1, int ib,
                             pffft_direction_t direction, int ordered) {
  int k, Ncvec = setup->Ncvec, nf_odd = setup->nf_odd;
  Vec *buff[2];
  buff[0] = buff0;
  buff[1] = buff1;
  if (direction == PFFFT_FORWARD) {
    /* the result of the passes must end in buff[1], for the finalize to
       write buff[0]: the first pass writes buff[nf_odd]. In place with an
       even number of passes, that is the input; then, and where the first
       pass cannot read the interleaved input, the sweep and cfftf1_plan_ps. In
       place, cfftf_il_ps would need a copy at the end, which made short
       transforms (N = 48 to 2048) 2 to 8% slower than the sweep on
       Neoverse N2 and EPYC 7763 and 9V45. The two give the same bits in
       place and out of place, as tested with gcc, clang and MSVC; under
       -ffp-contract=fast they may round differently, as the split
       transforms already may. */
    if ((setup->top_il & TOP_IL_FWD) && vinput != buff[nf_odd]) {
      ib = (cfftf_il_ps(setup->ifac[1], setup->pass, vinput, buff[nf_odd], buff[!nf_odd],
                        setup->pf) == buff[0] ? 0 : 1);
    } else {
      Vec *tmp = buff[!nf_odd];
      for (k=0; k < Ncvec; ++k) {
        UNINTERLEAVE2(vinput[k*2], vinput[k*2+1], tmp[k*2], tmp[k*2+1]);
      }
      ib = (cfftf1_plan_ps(setup->ifac[1], setup->pass, tmp, buff[0], buff[1], -1, setup->pf)
            == buff[0] ? 0 : 1);
    }
    if (ordered) cplx_finalize_reorder(Ncvec, buff[ib], buff[!ib], (Vec*)setup->e, setup->pf & PF_LINES);
    else cplx_finalize(Ncvec, buff[ib], buff[!ib], (Vec*)setup->e);
    return !ib;
  }
  if (vinput == buff[ib]) {
    ib = !ib; /* may happen when finput == foutput */
  }
  if (ordered) cplx_reorder_preprocess(Ncvec, vinput, buff[ib], (Vec*)setup->e);
  else cplx_preprocess(Ncvec, vinput, buff[ib], (Vec*)setup->e);
  return cfftb_il_ps(setup->ifac[1], setup->pass, buff[ib], buff[0], buff[1], setup->pf) == buff[0] ? 0 : 1;
}

/* The transforms of setup->long_path of FUNC_TRANSFORM_INTERNAL: the split
   ones (setup->split) and those of transform_top_il. Out of line, so that
   the driver of all other transforms stays as small as it was before them:
   that path is a large part of the cost of short transforms. buff0 is the
   output, buff1 the work array; ib as in FUNC_TRANSFORM_INTERNAL. Returns
   the index of the array that holds the result. */
template <class L>
int Fft<L>::transform_long(const Setup *setup, const Vec *vinput, Vec *buff0, Vec *buff1, int ib,
                           pffft_direction_t direction, int ordered) {
  int k, Ncvec = setup->Ncvec, nf_odd = setup->nf_odd;
  Vec *buff[2];
  const Thresholds *thr = &setup->thr;
  if (!setup->split) return transform_top_il(setup, vinput, buff0, buff1, ib, direction, ordered);
  buff[0] = buff0;
  buff[1] = buff1;
  /* in place (buff0 is the output), a direction whose composed transform
     would need the copy at the end sweeps per level (setup_long_path) */
  if (vinput == buff0 && !(setup->ip_compose & (direction == PFFFT_FORWARD ? IP_COMPOSE_FWD : IP_COMPOSE_BWD))) {
    thr = &setup->thr_lv;
    nf_odd = setup->nf_odd_lv;
  }
  if (direction == PFFFT_FORWARD) {
    ib = !ib;
    if (setup->transform == PFFFT_REAL) {
      /* as rfftf1_ps, the result is in buff[!ib] if nf_odd */
      Vec *a = buff[!ib], *b = buff[ib];
      /* in place: the copy at the end may be needed (composed, rfftf_split_ps
         picks the arrays) */
      if (!thr->compose && vinput == a) { a = b; b = buff[!ib]; }
      ib = (rfftf_split_ps(Ncvec*2, vinput, a, b, setup->twiddle, setup->ifac, setup->split,
                            *thr) == buff[0] ? 0 : 1);
      if (ordered) real_finalize_reorder(Ncvec, buff[ib], buff[!ib], (Vec*)setup->e, setup->pf & PF_LINES);
      else real_finalize(Ncvec, buff[ib], buff[!ib], (Vec*)setup->e);
    } else {
      /* the result is where the uninterleave writes if nf_odd is 0 */
      Vec *a = buff[nf_odd], *b = buff[!nf_odd], *res;
      int p = setup->ifac[2];
      if (split_top_fused(p, Ncvec/p)) {
        if (vinput == b) { b = a; a = buff[!nf_odd]; } /* in place: the copy at the end is needed */
        split_top_ps(p, SPLIT_TOP_IL, Ncvec/p, vinput, b, setup->twiddle, 0, 0, 0, setup->pf & pass_flags);
        res = cfft_split_sub_ps(Ncvec, a, b, setup->twiddle, setup->ifac, -1, setup->split, *thr);
      } else {
        for (k=0; k < Ncvec; ++k) {
          UNINTERLEAVE2(vinput[k*2], vinput[k*2+1], a[k*2], a[k*2+1]);
        }
        res = cfft_split_blocks_ps(Ncvec, a, b, setup->twiddle, setup->ifac, -1, setup->split, *thr);
      }
      if (thr->compose && setup->split >= 2) /* always 2 or more where composed */
        split_cplx_last_composed(Ncvec, setup->ifac, setup->split, res, res == a ? b : a,
                                 (Vec*)setup->e, 0, ordered, setup->pf & PF_LINES);
      else
        split_cplx_last(setup->ifac[2], Ncvec/setup->ifac[2], res, res == a ? b : a,
                        (Vec*)setup->e, 0, ordered, setup->pf & PF_LINES);
      ib = (res == buff[0]); /* the other one */
    }
    if (setup->transform == PFFFT_REAL) ib = !ib;
  } else {
    if (setup->transform == PFFFT_REAL && thr->compose && setup->bwd_flip) ib = !ib;
    if (vinput == buff[ib]) {
      ib = !ib; /* may happen when finput == foutput */
    }
    if (setup->transform == PFFFT_REAL) {
      if (ordered) real_reorder_preprocess(Ncvec, vinput, buff[ib], (Vec*)setup->e);
      else real_preprocess(Ncvec, vinput, buff[ib], (Vec*)setup->e);
      ib = (rfftb_split_ps(Ncvec*2, buff[ib], buff[!ib], setup->twiddle, setup->ifac, setup->split,
                            *thr) == buff[0] ? 0 : 1);
    } else {
      /* the result is where the preprocess writes if nf_odd is 0 */
      Vec *a = buff[nf_odd], *b = buff[!nf_odd], *res;
      int p = setup->ifac[2];
      if (split_top_fused(p, Ncvec/p)) {
        int mode = ordered ? SPLIT_TOP_RPRE : SPLIT_TOP_PRE;
        if (vinput != a && vinput != b) {
          split_top_ps(p, mode, Ncvec/p, vinput, b, setup->twiddle, (Vec*)setup->e, a,
                       SplitTop<L>::chunk_bytes, setup->pf & pass_flags);
        } else {
          if (vinput == a) { a = b; b = buff[nf_odd]; } /* b is vinput */
          split_top_inplace_ps(p, mode, Ncvec/p, b, a, setup->twiddle, (Vec*)setup->e, setup->pf & pass_flags);
        }
        res = cfft_split_sub_ps(Ncvec, a, b, setup->twiddle, setup->ifac, +1, setup->split, *thr);
      } else {
        if (vinput == a) { a = b; b = buff[nf_odd]; } /* in place: the copy at the end is needed */
        if (ordered) cplx_reorder_preprocess(Ncvec, vinput, a, (Vec*)setup->e);
        else cplx_preprocess(Ncvec, vinput, a, (Vec*)setup->e);
        res = cfft_split_blocks_ps(Ncvec, a, b, setup->twiddle, setup->ifac, +1, setup->split, *thr);
      }
      if (thr->compose && setup->split >= 2) /* always 2 or more where composed */
        split_cplx_last_composed(Ncvec, setup->ifac, setup->split, res, res == a ? b : a,
                                 (Vec*)setup->e, 1, 0, 0);
      else
        split_cplx_last(setup->ifac[2], Ncvec/setup->ifac[2], res, res == a ? b : a,
                        (Vec*)setup->e, 1, 0, 0);
      ib = (res == buff[0]); /* the other one */
    }
  }
  return ib;
}

/* FUNC_TRANSFORM_INTERNAL with the work array scratch (not NULL): with one lane,
   transform_body_1, with more, transform_body_n. They share little: one lane
   has no vectors to interleave and no finalize or preprocess step, and its
   reordering is a step of its own. */
template <class L>
void Fft<L>::transform_body_1(const Setup *setup, const Scalar *input, Scalar *output, Vec *scratch,
                              pffft_direction_t direction, int ordered) {
  int Ncvec   = setup->Ncvec;
  int nf_odd = (setup->ifac[1] & 1);
  Scalar *buff[2];
  int ib;
  buff[0] = output; buff[1] = scratch;

  /* length 1: no pass writes the output. Marked unlikely, or GCC compiles
     this function a second time into transform_on_stack */
  if (__builtin_expect(setup->ifac[1] == 0, 0)) {
    Scalar re = input[0], im = input[1];
    output[0] = re; output[1] = im;
    return;
  }

  if (setup->transform == PFFFT_COMPLEX) ordered = 0; /* it is always ordered. */
  ib = (nf_odd ^ ordered ? 1 : 0);

  if (direction == PFFFT_FORWARD) {
    if (setup->transform == PFFFT_REAL) {
      ib = (rfftf1_ps(Ncvec*2, input, buff[ib], buff[!ib],
                      setup->twiddle, &setup->ifac[0], setup->pf) == buff[0] ? 0 : 1);
    } else {
      ib = (cfftf1_ps(Ncvec, input, buff[ib], buff[!ib],
                      setup->twiddle, &setup->ifac[0], -1, setup->pf) == buff[0] ? 0 : 1);
    }
    if (ordered) {
      zreorder(setup, buff[ib], buff[!ib], PFFFT_FORWARD); ib = !ib;
    }
  } else {
    if (input == buff[ib]) {
      ib = !ib; /* may happen when finput == foutput */
    }
    if (ordered) {
      zreorder(setup, input, buff[!ib], PFFFT_BACKWARD);
      input = buff[!ib];
    }
    if (setup->transform == PFFFT_REAL) {
      ib = (rfftb1_ps(Ncvec*2, input, buff[ib], buff[!ib],
                      setup->twiddle, &setup->ifac[0], setup->pf) == buff[0] ? 0 : 1);
    } else {
      ib = (cfftf1_ps(Ncvec, input, buff[ib], buff[!ib],
                      setup->twiddle, &setup->ifac[0], +1, setup->pf) == buff[0] ? 0 : 1);
    }
  }
  if (buff[ib] != output) {
    int k;
    /* extra copy required -- this situation should happens only when finput == foutput */
    assert(input==output);
    for (k=0; k < Ncvec; ++k) {
      Scalar a = buff[ib][2*k], b = buff[ib][2*k+1];
      output[2*k] = a; output[2*k+1] = b;
    }
    ib = !ib;
  }
  assert(buff[ib] == output);
}

template <class L>
void Fft<L>::transform_body_n(const Setup *setup, const Scalar *finput, Scalar *foutput, Vec *scratch,
                              pffft_direction_t direction, int ordered) {
  int k, Ncvec   = setup->Ncvec;
  int nf_odd = setup->nf_odd;
  const Vec *vinput = (const Vec*)finput;
  Vec *voutput      = (Vec*)foutput;
  Vec *buff[2];
  /* the reordering of the ordered transforms is fused with the step next to
     it, so it takes no step of its own */
  int ib = (nf_odd ? 1 : 0);

  buff[0] = voutput;
  buff[1] = scratch;
  assert(VALIGNED(finput) && VALIGNED(foutput));

  /* assert(finput != foutput); */
  if (setup->long_path) {
    if constexpr (has_split) ib = transform_long(setup, vinput, buff[0], buff[1], ib, direction, ordered);
    else ib = transform_top_il(setup, vinput, buff[0], buff[1], ib, direction, ordered);
  } else if (direction == PFFFT_FORWARD) {
    ib = !ib;
    if (has_real && setup->transform == PFFFT_REAL) {
      if constexpr (has_real) {
        ib = (rfftf1_plan_ps(setup->ifac[1], setup->pass, vinput, buff[ib], buff[!ib],
                             setup->pf) == buff[0] ? 0 : 1);
        if (ordered) real_finalize_reorder(Ncvec, buff[ib], buff[!ib], (Vec*)setup->e, setup->pf & PF_LINES);
        else real_finalize(Ncvec, buff[ib], buff[!ib], (Vec*)setup->e);
        ib = !ib;
      }
    } else {
      Vec *tmp = buff[ib];
      for (k=0; k < Ncvec; ++k) {
        UNINTERLEAVE2(vinput[k*2], vinput[k*2+1], tmp[k*2], tmp[k*2+1]);
      }
      ib = (cfftf1_plan_ps(setup->ifac[1], setup->pass, buff[ib], buff[!ib], buff[ib],
                           -1, setup->pf) == buff[0] ? 0 : 1);
      if (ordered) cplx_finalize_reorder(Ncvec, buff[ib], buff[!ib], (Vec*)setup->e, setup->pf & PF_LINES);
      else cplx_finalize(Ncvec, buff[ib], buff[!ib], (Vec*)setup->e);
      ib = !ib;
    }
  } else {
    if (vinput == buff[ib]) {
      ib = !ib; /* may happen when finput == foutput */
    }
    if (has_real && setup->transform == PFFFT_REAL) {
      if constexpr (has_real) {
        if (ordered) real_reorder_preprocess(Ncvec, vinput, buff[ib], (Vec*)setup->e);
        else real_preprocess(Ncvec, vinput, buff[ib], (Vec*)setup->e);
        ib = (rfftb1_plan_ps(setup->ifac[1], setup->pass, buff[ib], buff[0], buff[1],
                             setup->pf) == buff[0] ? 0 : 1);
      }
    } else {
      if (ordered) cplx_reorder_preprocess(Ncvec, vinput, buff[ib], (Vec*)setup->e);
      else cplx_preprocess(Ncvec, vinput, buff[ib], (Vec*)setup->e);
      ib = (cfftf1_plan_ps(setup->ifac[1], setup->pass, buff[ib], buff[0], buff[1],
                           +1, setup->pf) == buff[0] ? 0 : 1);
      for (k=0; k < Ncvec; ++k) {
        INTERLEAVE2(buff[ib][k*2], buff[ib][k*2+1], buff[ib][k*2], buff[ib][k*2+1]);
      }
    }
  }

  if (buff[ib] != voutput) {
    /* extra copy required -- this situation should only happen when finput == foutput */
    assert(finput==foutput);
    for (k=0; k < Ncvec; ++k) {
      Reg a = buff[ib][2*k], b = buff[ib][2*k+1];
      voutput[2*k] = a; voutput[2*k+1] = b;
    }
    ib = !ib;
  }
  assert(buff[ib] == voutput);
}

template <class L>
void Fft<L>::transform_body(const Setup *setup, const Scalar *finput, Scalar *foutput, Vec *scratch,
                            pffft_direction_t direction, int ordered) {
  /* Some passes compute pointers that lie outside the three arrays (input,
     output and work array):
     - Prefetches point a little before the start or past the end.
     - Real4, Real5, real_preprocess and real_reorder_preprocess count from
       an address before the start.
     - SPLIT_REAL_WALK steps past the end after its last block.
     The passes never read or write through these pointers, but C++ does not
     even allow computing them. A compiler that can see the arrays may assume
     that no such pointer exists, and generate wrong code.

     The empty asm statements below prevent that. The compiler has to assume
     that they change the three pointers, so it no longer knows which arrays
     the pointers belong to.

     Pointers that always stay inside the arrays would need no asm, but they
     made the loops of some passes longer.

     The asm does not help in one case: on a 32-bit target, if the array lies
     near address 0, the start address in Real5 can wrap around below 0.

     Why two statements: a single one made a loop longer with Clang, and
     three added instructions with GCC. */
  __asm__("" : "+r" (finput), "+r" (scratch));
  __asm__("" : "+r" (foutput));
  if constexpr (lanes == 1) transform_body_1(setup, finput, foutput, scratch, direction, ordered);
  else transform_body_n(setup, finput, foutput, scratch, direction, ordered);
}

/* A transform without a work array (scratch NULL), for FUNC_TRANSFORM_INTERNAL
   and EightApi::transform. The work array is on the stack. The function has a
   copy of transform_body of its own (not with one lane, where GCC would compile
   the complex passes twice). It is out of line, so that the
   transform with the caller's work array allocates nothing on the stack at
   run time: the array in its frame, even of one vector, cost a call of
   ___chkstk_darwin on Apple's platforms, stack-clash probes with Ubuntu's
   gcc, __chkstk with MSVC, and a frame pointer on every call. With a call of
   FUNC_TRANSFORM_INTERNAL here instead of the copy, the transforms without a
   work array lost up to 11% on an M2 (f32 real 32). */
template <class L>
void Fft<L>::transform_on_stack(const Setup *setup, const Scalar *finput, Scalar *foutput,
                                pffft_direction_t direction, int ordered) {
  PF_STACK_ARRAY(Vec, scratch, setup->Ncvec*2, max_length/lanes*2, Ops::stack_align);
  if constexpr (lanes == 1) FUNC_TRANSFORM_INTERNAL(setup, finput, foutput, scratch, direction, ordered);
  else transform_body(setup, finput, foutput, scratch, direction, ordered);
}

/* one step of the loop of the three convolutions below: two complex
   vectors of a and b, from vector K on, multiplied, and each product x, for
   vector j of ab, passed to STORE(j, x): ZCONV_ACCUMULATE (ab += x*scaling),
   ZCONV_SCALE (ab = x*scaling) or ZCONV_PLAIN (ab = x). It uses the
   caller's va, vb, vab and vscal by name. A macro for the reason and with
   the rules given above PASSF3_BFLY: one always-inline function for the
   three loops made a loop longer on MSVC (for x64 and arm64) whichever
   loop it took, since the loops count in different ways (the indices 2*i
   or k). */
#define ZCONV_STEP(K, ar, ai, br, bi, STORE)                                   \
  ar = va[K+0]; ai = va[K+1];                                                  \
  br = vb[K+0]; bi = vb[K+1];                                                  \
  VCPLXMUL(ar, ai, br, bi);                                                    \
  STORE(K+0, ar);                                                              \
  STORE(K+1, ai);                                                              \
  ar = va[K+2]; ai = va[K+3];                                                  \
  br = vb[K+2]; bi = vb[K+3];                                                  \
  VCPLXMUL(ar, ai, br, bi);                                                    \
  STORE(K+2, ar);                                                              \
  STORE(K+3, ai)
#define ZCONV_ACCUMULATE(j, x) vab[j] = VMADD(x, vscal, vab[j])
#define ZCONV_SCALE(j, x) vab[j] = VMUL(x, vscal)
#define ZCONV_PLAIN(j, x) vab[j] = x

template <class L>
void Fft<L>::zconvolve_accumulate(const Setup *s, const Scalar *a, const Scalar *b, Scalar *ab, const Scalar &scaling) {
  if constexpr (lanes == 1) {
    int NcvecMulTwo = 2*s->Ncvec;  /* int Ncvec = s->Ncvec; */
    int k; /* was i -- but always used "2*i" - except at for() */

    if (s->transform == PFFFT_REAL) {
      /* take care of the fftpack ordering */
      ab[0] += a[0]*b[0]*scaling;
      ab[NcvecMulTwo-1] += a[NcvecMulTwo-1]*b[NcvecMulTwo-1]*scaling;
      ++ab; ++a; ++b; NcvecMulTwo -= 2;
    }
    for (k=0; k < NcvecMulTwo; k += 2) {
      Scalar ar, ai, br, bi;
      ar = a[k+0]; ai = a[k+1];
      br = b[k+0]; bi = b[k+1];
      VCPLXMUL(ar, ai, br, bi);
      ab[k+0] += ar*scaling;
      ab[k+1] += ai*scaling;
    }
  } else {
    int Ncvec = s->Ncvec;
    const Vec *va = (const Vec*)a;
    const Vec *vb = (const Vec*)b;
    Vec *vab = (Vec*)ab;

    Scalar ar0, ai0, br0, bi0, abr0, abi0;
    Reg vscal = LD_PS1(scaling);
    int i;

    assert(VALIGNED(a) && VALIGNED(b) && VALIGNED(ab));
    ar0 = ((Union*)va)[0].f[0];
    ai0 = ((Union*)va)[1].f[0];
    br0 = ((Union*)vb)[0].f[0];
    bi0 = ((Union*)vb)[1].f[0];
    abr0 = ((Union*)vab)[0].f[0];
    abi0 = ((Union*)vab)[1].f[0];

    for (i=0; i < Ncvec; i += 2) {
      Reg ar, ai, br, bi;
      ZCONV_STEP(2*i, ar, ai, br, bi, ZCONV_ACCUMULATE);
    }
    if (s->transform == PFFFT_REAL) {
      ((Union*)vab)[0].f[0] = abr0 + ar0*br0*scaling;
      ((Union*)vab)[1].f[0] = abi0 + ai0*bi0*scaling;
    }
  }
}

template <class L>
void Fft<L>::zconvolve_scale(const Setup *s, const Scalar *a, const Scalar *b, Scalar *ab, const Scalar &scaling) {
  if constexpr (lanes == 1) {
    int NcvecMulTwo = 2*s->Ncvec;  /* int Ncvec = s->Ncvec; */
    int k; /* was i -- but always used "2*i" - except at for() */

    if (s->transform == PFFFT_REAL) {
      /* take care of the fftpack ordering */
      ab[0] = a[0]*b[0]*scaling;
      ab[NcvecMulTwo-1] = a[NcvecMulTwo-1]*b[NcvecMulTwo-1]*scaling;
      ++ab; ++a; ++b; NcvecMulTwo -= 2;
    }
    for (k=0; k < NcvecMulTwo; k += 2) {
      Scalar ar, ai, br, bi;
      ar = a[k+0]; ai = a[k+1];
      br = b[k+0]; bi = b[k+1];
      VCPLXMUL(ar, ai, br, bi);
      ab[k+0] = ar*scaling;
      ab[k+1] = ai*scaling;
    }
  } else {
    Reg vscal = LD_PS1(scaling);
    const Vec *va = (const Vec*)a;
    const Vec *vb = (const Vec*)b;
    Vec *vab = (Vec*)ab;
    Scalar sar, sai, sbr, sbi;
    int k; /* was i -- but always used "2*i" - except at for() */
    const int NcvecMulTwo = 2*s->Ncvec;

    assert(VALIGNED(a) && VALIGNED(b) && VALIGNED(ab));
    sar = ((Union*)va)[0].f[0];
    sai = ((Union*)va)[1].f[0];
    sbr = ((Union*)vb)[0].f[0];
    sbi = ((Union*)vb)[1].f[0];

    for (k=0; k < NcvecMulTwo; k += 4) {
      Reg var, vai, vbr, vbi;
      ZCONV_STEP(k, var, vai, vbr, vbi, ZCONV_SCALE);
    }

    if (s->transform == PFFFT_REAL) {
      ((Union*)vab)[0].f[0] = sar*sbr*scaling;
      ((Union*)vab)[1].f[0] = sai*sbi*scaling;
    }
  }
}


template <class L>
void Fft<L>::zconvolve(const Setup *s, const Scalar *a, const Scalar *b, Scalar *ab) {
  if constexpr (lanes == 1) {
    int NcvecMulTwo = 2*s->Ncvec;  /* int Ncvec = s->Ncvec; */
    int k; /* was i -- but always used "2*i" - except at for() */

    if (s->transform == PFFFT_REAL) {
      /* take care of the fftpack ordering */
      ab[0] = a[0]*b[0];
      ab[NcvecMulTwo-1] = a[NcvecMulTwo-1]*b[NcvecMulTwo-1];
      ++ab; ++a; ++b; NcvecMulTwo -= 2;
    }
    for (k=0; k < NcvecMulTwo; k += 2) {
      Scalar ar, ai, br, bi;
      ar = a[k+0]; ai = a[k+1];
      br = b[k+0]; bi = b[k+1];
      VCPLXMUL(ar, ai, br, bi);
      ab[k+0] = ar;
      ab[k+1] = ai;
    }
  } else {
    const Vec *va = (const Vec*)a;
    const Vec *vb = (const Vec*)b;
    Vec *vab = (Vec*)ab;
    Scalar sar, sai, sbr, sbi;
    int k; /* was i -- but always used "2*i" - except at for() */
    const int NcvecMulTwo = 2*s->Ncvec;

    assert(VALIGNED(a) && VALIGNED(b) && VALIGNED(ab));
    sar = ((Union*)va)[0].f[0];
    sai = ((Union*)va)[1].f[0];
    sbr = ((Union*)vb)[0].f[0];
    sbi = ((Union*)vb)[1].f[0];

    for (k=0; k < NcvecMulTwo; k += 4) {
      Reg var, vai, vbr, vbi;
      ZCONV_STEP(k, var, vai, vbr, vbi, ZCONV_PLAIN);
    }

    if (s->transform == PFFFT_REAL) {
      ((Union*)vab)[0].f[0] = sar*sbr;
      ((Union*)vab)[1].f[0] = sai*sbi;
    }
  }
}


#undef ZCONV_STEP
#undef ZCONV_ACCUMULATE
#undef ZCONV_SCALE
#undef ZCONV_PLAIN

/* zconvert_zp and zconvolve_zp are for real transforms only, and return -1 for
   the setups of complex ones. */
template <class L>
int Fft<L>::zconvert_zp(const Setup *s, const Scalar *in, Scalar *out, Scalar scaling) {
  if constexpr (lanes == 1) {
    int k, N2 = s->Ncvec * 2;
    Scalar nscaling = scaling / (Scalar)PF_SETUP_N(s);  /* unit-gain normalization */
    if (s->transform != PFFFT_REAL) return -1;
    out[0] = in[0] * nscaling;
    out[N2-1] = in[N2-1] * nscaling;
    for (k = 1; k < s->Ncvec; ++k) {
      out[2*k-1] = in[2*k-1] * nscaling;
      out[2*k] = 0.f;
    }
    return 0;
  } else {
    int j, nv;  /* number of simd vectors: alternating real/imag vector pairs */
    /* no RESTRICT: in may alias out by contract */
    const Vec *vin = (const Vec*)in;
    Vec *vout = (Vec*)out;
    Scalar nscaling;
    Reg vs;
    nv = s->Ncvec * 2;
    nscaling = scaling / (Scalar)PF_SETUP_N(s);  /* unit-gain normalization */
    vs = LD_PS1(nscaling);
    if (s->transform != PFFFT_REAL) return -1;
    assert(VALIGNED(in) && VALIGNED(out));
    /*
      The unordered result of a forward real transform: the vectors with
      even indices hold the real parts of 4 coefficients each, and those with
      odd indices the imaginary parts. The first complex element is the
      exception. F(0) and the Nyquist coefficient F(N/2) are real and share
      this element:
      - lane 0 of vector 0 holds F(0);
      - lane 0 of vector 1 holds F(N/2).
      pffft_zconvolve_accumulate() multiplies these two separately, too.
      The zero-phase form has the real vectors and F(N/2), scaled, and zeros
      in place of the imaginary parts.

      The conversion applies a 1/N factor (times 'scaling'): with
      scaling == 1, transform(x, FORWARD) -> zconvolve_zp() ->
      transform(.., BACKWARD) yields the circular convolution of x
      with the filter at unit gain. */
    vout[0] = VMUL(vin[0], vs);
    {
      /* latch the scaled Nyquist coefficient before zeroing: with
         in == out the vector store below would destroy vin[1].f[0] */
      const Scalar nyquist = ((const Union*)vin)[1].f[0] * nscaling;
      const Reg vz = VZERO();
      vout[1] = vz;
      ((Union*)vout)[1].f[0] = nyquist;
      for (j = 2; j < nv; j += 2) {
        vout[j] = VMUL(vin[j], vs);
        vout[j+1] = vz;
      }
    }
    return 0;
  }
}

template <class L>
int Fft<L>::zconvolve_zp(const Setup *s, const Scalar *x, const Scalar *hzp, Scalar *ab) {
  if constexpr (lanes == 1) {
    int k, N2 = s->Ncvec * 2;
    if (s->transform != PFFFT_REAL) return -1;
    ab[0] = x[0] * hzp[0];
    ab[N2-1] = x[N2-1] * hzp[N2-1];
    for (k = 1; k < N2-1; k += 2) {
      Scalar hr = hzp[k];
      ab[k] = x[k] * hr;
      ab[k+1] = x[k+1] * hr;
    }
    return 0;
  } else {
    int j, np;  /* number of real/imag vector pairs */
    /* no RESTRICT: any pair of pointers may alias by contract */
    const Vec *vx = (const Vec*)x;
    const Vec *vh = (const Vec*)hzp;
    Vec *vab = (Vec*)ab;
    np = s->Ncvec;
    if (s->transform != PFFFT_REAL) return -1;
    assert(VALIGNED(x) && VALIGNED(hzp) && VALIGNED(ab));
    /*
      with a zero-phase filter (imag vectors all zero):
      Y_re = X_re * H_re   and   Y_im = X_im * H_re.
      The first two vectors additionally carry the real DC and Nyquist
      coefficients in their f[0] lanes (see zconvert_zp), so that
      pair is finished scalar-wise, component-wise, exactly like
      zconvolve_accumulate() does. */
    {
      /* note: the Nyquist product reads hv1.f[0], not hv0.f[0] */
      Union xv1, hv0, hv1;
      xv1.v = vx[1];
      hv0.v = vh[0]; hv1.v = vh[1];
      vab[0] = VMUL(vx[0], vh[0]);
      ((Union*)vab)[1].f[0] = xv1.f[0] * hv1.f[0];
      ((Union*)vab)[1].f[1] = xv1.f[1] * hv0.f[1];
      ((Union*)vab)[1].f[2] = xv1.f[2] * hv0.f[2];
      ((Union*)vab)[1].f[3] = xv1.f[3] * hv0.f[3];
    }
    for (j = 1; j < np; ++j) {
      Reg hr = vh[2*j];
      vab[2*j] = VMUL(vx[2*j], hr);
      vab[2*j+1] = VMUL(vx[2*j+1], hr);
    }
    return 0;
  }
}

/* scratch: the work array, or NULL for one on the stack */
extern "C" void FUNC_TRANSFORM_INTERNAL(const SimdFft::Setup *setup, const Scalar *input, Scalar *output,
                                        SimdFft::Vec *scratch, pffft_direction_t direction, int ordered) {
  if (!scratch) SimdFft::transform_on_stack(setup, input, output, direction, ordered);
  else SimdFft::transform_body(setup, input, output, scratch, direction, ordered);
}

/* The functions of the API that compute with a setup of eight lanes. The
   functions below call them if eight_lanes() says so. The compiler must not
   inline them there: the code for the other setups keeps its registers and its
   stack frame. */
namespace {
struct EightApi {
  using Setup = EightFft::Setup;
  static NEVER_INLINE(void) transform(const SETUP_STRUCT *setup, const Scalar *input, Scalar *output, Scalar *work,
                                      pffft_direction_t direction, int ordered) {
    assert(!work || EightFft::Ops::aligned(work));
    if (!work) EightFft::transform_on_stack((const Setup *)setup, input, output, direction, ordered);
    else EightFft::transform_body((const Setup *)setup, input, output, (EightFft::Vec *)work, direction, ordered);
  }
  static NEVER_INLINE(void) zreorder(const SETUP_STRUCT *s, const Scalar *in, Scalar *out,
                                     pffft_direction_t direction) {
    EightFft::zreorder((const Setup *)s, in, out, direction);
  }
  static NEVER_INLINE(void) zconvolve_accumulate(const SETUP_STRUCT *s, const Scalar *a, const Scalar *b, Scalar *ab,
                                                 Scalar scaling) {
    EightFft::zconvolve_accumulate((const Setup *)s, a, b, ab, scaling);
  }
  static NEVER_INLINE(void) zconvolve_scale(const SETUP_STRUCT *s, const Scalar *a, const Scalar *b, Scalar *ab,
                                            Scalar scaling) {
    EightFft::zconvolve_scale((const Setup *)s, a, b, ab, scaling);
  }
  static NEVER_INLINE(void) zconvolve(const SETUP_STRUCT *s, const Scalar *a, const Scalar *b, Scalar *ab) {
    EightFft::zconvolve((const Setup *)s, a, b, ab);
  }
};
} /* namespace */

/* the caller's work array must be aligned as Ops::aligned() asks; the one on the
   stack (transform_on_stack) is aligned to Ops::stack_align, which is less in
   some backends (SSE2 and four scalars for double, RISC-V, ...) */
extern "C" void FUNC_TRANSFORM_UNORDRD(const SETUP_STRUCT *setup, const Scalar *input, Scalar *output, Scalar *work,
                                       pffft_direction_t direction) {
  if (eight_lanes(setup)) return EightApi::transform(setup, input, output, work, direction, 0);
  assert(!work || SimdFft::Ops::aligned(work));
  FUNC_TRANSFORM_INTERNAL(PF_CSETUP_OF(setup), input, output, (SimdFft::Vec*)work, direction, 0);
}

extern "C" void FUNC_TRANSFORM_ORDERED(const SETUP_STRUCT *setup, const Scalar *input, Scalar *output, Scalar *work,
                                       pffft_direction_t direction) {
  if (eight_lanes(setup)) return EightApi::transform(setup, input, output, work, direction, 1);
  assert(!work || SimdFft::Ops::aligned(work));
  FUNC_TRANSFORM_INTERNAL(PF_CSETUP_OF(setup), input, output, (SimdFft::Vec*)work, direction, 1);
}

/* the other functions of the API: the code for the setups of SimdFft is inlined
   here */
extern "C" void FUNC_DESTROY(SETUP_STRUCT *s) {
  if (!s) return;
  if (eight_lanes(s)) return EightFft::destroy_setup((EightFft::Setup *)s);
  SimdFft::destroy_setup(PF_SETUP_OF(s));
}

extern "C" void FUNC_ZREORDER(const SETUP_STRUCT *s, const Scalar *in, Scalar *out, pffft_direction_t direction) {
  if (eight_lanes(s)) return EightApi::zreorder(s, in, out, direction);
  SimdFft::zreorder(PF_CSETUP_OF(s), in, out, direction);
}

/* The three convolutions below also test has_eight. eight_lanes() alone gives the
   same result, but then GCC 14 vectorizes only half of their loops in the
   four-lane scalar code for double. On 64-bit Arm without SIMD, the code of
   zconvolve_accumulate would have 472 bytes instead of 280. */
extern "C" void FUNC_ZCONVOLVE_ACCUMULATE(const SETUP_STRUCT *s, const Scalar *a, const Scalar *b, Scalar *ab,
                                          Scalar scaling) {
  if (SimdBackend::has_eight && eight_lanes(s)) return EightApi::zconvolve_accumulate(s, a, b, ab, scaling);
  SimdFft::zconvolve_accumulate(PF_CSETUP_OF(s), a, b, ab, scaling);
}

extern "C" void FUNC_ZCONVOLVE_SCALE(const SETUP_STRUCT *s, const Scalar *a, const Scalar *b, Scalar *ab,
                                     Scalar scaling) {
  if (SimdBackend::has_eight && eight_lanes(s)) return EightApi::zconvolve_scale(s, a, b, ab, scaling);
  SimdFft::zconvolve_scale(PF_CSETUP_OF(s), a, b, ab, scaling);
}

extern "C" void FUNC_ZCONVOLVE(const SETUP_STRUCT *s, const Scalar *a, const Scalar *b, Scalar *ab) {
  if (SimdBackend::has_eight && eight_lanes(s)) return EightApi::zconvolve(s, a, b, ab);
  /* Keep the converted pointer in a variable of its own. If the call below
     converts the pointer, GCC 14 vectorizes only half of the loop in the
     four-lane scalar code for double. The loop then has 90 instructions
     instead of 49 on PowerPC, and 47 instead of 33 on 64-bit Arm. */
  const SimdFft::Setup *setup = PF_CSETUP_OF(s);
  SimdFft::zconvolve(setup, a, b, ab);
}

/* real transforms only: -1 for the setups with eight lanes, which are complex */
extern "C" int FUNC_ZCONVERT_ZP(const SETUP_STRUCT *s, const Scalar *in, Scalar *out, Scalar scaling) {
  if (eight_lanes(s)) return -1;
  return SimdFft::zconvert_zp(PF_CSETUP_OF(s), in, out, scaling);
}

extern "C" int FUNC_ZCONVOLVE_ZP(const SETUP_STRUCT *s, const Scalar *x, const Scalar *hzp, Scalar *ab) {
  if (eight_lanes(s)) return -1;
  return SimdFft::zconvolve_zp(PF_CSETUP_OF(s), x, hzp, ab);
}

/* the self-test of the SIMD macros: validate_pffft_simd, validate_pffft_simd_ex */
#include "pffft_validate_ops.hpp"
#include "pffft_validate_simd_impl.h"
