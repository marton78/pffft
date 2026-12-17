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


int FUNC_SIMD_SIZE(void) { return SIMD_SZ; }

int FUNC_MIN_FFT_SIZE(pffft_transform_t transform) {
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

int FUNC_IS_VALID_SIZE(int N, pffft_transform_t cplx) {
  const int N_min = FUNC_MIN_FFT_SIZE(cplx);
  int R = N;
  while (R >= 5*N_min && (R % 5) == 0)  R /= 5;
  while (R >= 3*N_min && (R % 3) == 0)  R /= 3;
  while (R >= 2*N_min && (R % 2) == 0)  R /= 2;
  return (R == N_min) ? 1 : 0;
}

int FUNC_NEAREST_SIZE(int N, pffft_transform_t cplx, int higher) {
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

const char * FUNC_SIMD_ARCH(void) { return VARCH; }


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
    number of vectors, so the transform picks the kernels once (PF_CALL):
    f_pf_ps with the prefetches or f_ps without, both from one f_loop_ps
    that takes pf as a constant. Deciding in each kernel instead cost up to
    4% at small n.
  - Not in passf5_ps, where they cost more than they gave (see there).
  - AMD Zen cores did not gain (up to 6% slower with gcc and 14% with MSVC
    at single lengths), so their prefetch thresholds are "never"
    (pffft_tuning.h). A build whose compiler targets Zen
    (-march=znverN, which -march=native picks on compilers that know the
    CPU) leaves the prefetching code out altogether, as the build option
    PFFFT_DISABLE_PREFETCH does. That changes the layout of the rest, which
    moved single short lengths either way (EPYC 7763 with MSVC: -9.5% to
    +14% at n = 64 and 96).
  - Never on WebAssembly, where Emscripten's _mm_prefetch does nothing.
  The x86 SIMD headers have already included pf_fma_x86.h and _mm_prefetch.
*/
/* the distance in bytes: a constant, which the compiler folds into the
   instruction */
#define PF_PREFETCH_DIST 128
/* extend this list when compilers add later Zen targets */
#if defined(__znver1__) || defined(__znver2__) || defined(__znver3__) || \
    defined(__znver4__) || defined(__znver5__) || defined(__znver6__)
#  define PF_NO_PREFETCH
#endif
#if !defined(PFFFT_DISABLE_PREFETCH) && !defined(PF_NO_PREFETCH) && defined(PFFFT_X86_HAVE_SSE) && \
    !defined(PFFFT_SIMD_DISABLE) && !defined(__EMSCRIPTEN__) && !defined(__wasm__)
   /* Prefetch the line PF_PREFETCH_DIST bytes after (dir = 1) or before
      (dir = -1) p if pf. Near the ends of a pass that address lies outside
      the array: a prefetch never faults, and pointer arithmetic (rather than
      integer arithmetic, which cost clang an instruction per prefetch and up
      to 5% on a Core i7-8700B) lets the compiler fold the offset into the
      instruction. */
#  define PF_PREFETCH(pf, p, dir) do { if ((pf) & PF_ALL) \
     _mm_prefetch((const char *)(p) + (dir) * PF_PREFETCH_DIST, _MM_HINT_T0); } while (0)
   /* call the kernel f##_pf_ps, with the prefetches, if pf has PF_ALL, else f##_ps */
#  define PF_CALL(pf, f, args) do { if ((pf) & PF_ALL) f##_pf_ps args; else f##_ps args; } while (0)
#  define PF_ON 1
#else
#  define PF_PREFETCH(pf, p, dir) ((void)(pf))
#  define PF_CALL(pf, f, args) f##_ps args
#  define PF_ON 0
#endif
/* single precision with two four-lane vectors per register, where the SIMD
   backend provides them (PF_V8SF): see PF_WIDE below */
#if !defined(PFFFT_PRECISION_DOUBLE) && defined(PF_V8SF)
#  define PF_WIDE 1
#else
#  define PF_WIDE 0
#endif
/* whole-line stores (PF_LINES, see pf_flags()): built where the vectors are
   16 or 32 bytes, so that 4 or 2 of them make a 64-byte line */
#if SIMD_SZ == 4
#  define LN_ON 1
#else
#  define LN_ON 0
#endif
/* The passes of a transform whose arrays take `bytes` prefetch, from the
   setup's prefetch threshold pf_min (bytes per array; every pass writes a
   whole array): PF_ALL in every pass from pf_min on, PF_FIRST in the first
   pass of rfftb1_ps from pf_min/2 on (see there). From its threshold ln_min
   on, PF_LINES: the passes that can store whole 64-byte lines at a time
   do. With PF_WIDE, from rows_min up to rows_max, PF_ROWS: the radix-4
   passes with twiddles hold two rows per 256-bit register where they can
   and do not store whole lines; from ri_min up to ri4_max, ri6_max and
   ri8_max, PF_RI4, PF_RI6 and PF_RI8: the last complex pass of that radix
   holds each element [re | im] in a 256-bit register (the [re | im]
   kernels). The flags of a pass are its pf_flags() & PF_PASS. */
#define PF_ALL   1
#define PF_FIRST 2
#define PF_LINES 4
#define PF_PASS  (PF_ALL | PF_LINES)
#if PF_WIDE
#  define PF_ROWS 8
#  define PF_RI4  16
#  define PF_RI6  32
#  define PF_RI8  64
#  undef PF_PASS
#  define PF_PASS (PF_ALL | PF_LINES | PF_ROWS | PF_RI4 | PF_RI6 | PF_RI8)
#endif
/* the thresholds of a setup (prefetch_min_*, whole_lines_min_* and, with
   PF_WIDE, wide_rows_min_*, wide_rows_max_* and, for complex transforms,
   wide_ri_min_complex and wide_ri*_max_complex of its tuning) */
typedef struct pf_thresholds {
  size_t pf_min, ln_min;
#if PF_WIDE
  size_t rows_min, rows_max;
  size_t ri_min, ri4_max, ri6_max, ri8_max;
#endif
  int compose; /* the split transform moves its data in one sweep over all
                  levels (split_level_sweeps_min_*; setup_long_path) */
} pf_thresholds;
/* call the kernel of f for the flags pf: f##_ps, f##_pf_ps (PF_ALL),
   f##_ln_ps (PF_LINES) or f##_pfln_ps (both), of those built */
#if PF_ON && LN_ON
#  define LN_CALL(pf, f, args) do { if ((pf) & PF_LINES) { if ((pf) & PF_ALL) f##_pfln_ps args; \
                                        else f##_ln_ps args; } else PF_CALL(pf, f, args); } while (0)
#elif LN_ON
#  define LN_CALL(pf, f, args) do { if ((pf) & PF_LINES) f##_ln_ps args; else f##_ps args; } while (0)
#else
#  define LN_CALL(pf, f, args) PF_CALL(pf, f, args)
#endif
static int pf_flags(size_t bytes, pf_thresholds t) {
  int f = 0;
  if (PF_ON) f |= (bytes >= t.pf_min ? PF_ALL : 0) | (bytes >= t.pf_min/2 ? PF_FIRST : 0);
  if (LN_ON && bytes >= t.ln_min) f |= PF_LINES;
#if PF_WIDE
  if (bytes >= t.rows_min && bytes <= t.rows_max) f |= PF_ROWS;
  if (bytes >= t.ri_min) f |= (bytes <= t.ri4_max ? PF_RI4 : 0) | (bytes <= t.ri6_max ? PF_RI6 : 0) |
                              (bytes <= t.ri8_max ? PF_RI8 : 0);
#endif
  return f;
}

/*
  Two four-lane vectors per register (PF_WIDE): where the SIMD backend
  provides them (PF_V8SF and its primitives YADD, YLOAD, ...; so far x86-64
  with AVX2 and FMA, see simd/pf_sse1_float.h: the x86-64-v3 variant of a
  build that dispatches at run time, or a build whose own flags enable
  them), some passes of single precision hold two four-lane vectors in each
  256-bit register. The data layout stays the
  four-lane one (SIMD_SZ 4), and each kernel does the operations of the loop
  it replaces, element by element, so the results are the same bits as
  there. That holds without floating-point contraction (the default of
  this project's build, -std=c99): with gcc's -ffp-contract=fast, gcc fuses
  other products into FMAs in the four-lane loops of radix 6 than in their
  [re | im] kernel, and the bits differ where that pass runs. Two ways to
  pair the vectors:

  - Rows k and k+1 of a pass with twiddles: the same element of two rows,
    which share the twiddles. They lie ido or 4*ido vectors apart, so each
    register is loaded as two halves (YCOMBINE; on x86 a load and a
    vinsertf128 from memory) and stored as two (YLO, YHI; a store and a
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
#if PF_WIDE
#  define YADD_FSIGN(a, b) (fsign < 0 ? YSUB(a, b) : YADD(a, b))
#  define YSUB_FSIGN(a, b) (fsign < 0 ? YADD(a, b) : YSUB(a, b))
/* VCPLXMUL(ar, ai, LD_PS1(*wr), LD_PS1(fsign * *wi)), the sign in the FMA:
   for fsign -1, ar' = ar*wr + ai*wi and ai' = ai*wr - ar*wi with ar*wr and
   ar*wi rounded, as there */
#  define YCPLXMUL_FSIGN(ar, ai, Wr, Wi) do {                                  \
    v8sf t_ = YMUL(ar, Wi);                                                    \
    if (fsign < 0) {                                                           \
      ar = YFMADD(ai, Wi, YMUL(ar, Wr)); ai = YFMSUB(ai, Wr, t_);              \
    } else {                                                                   \
      ar = YFNMADD(ai, Wi, YMUL(ar, Wr)); ai = YFMADD(ai, Wr, t_);             \
    }                                                                          \
  } while (0)
/* VCPLXMULCONJ(ar, ai, Wr, Wi) */
#  define YCPLXMULCONJ(ar, ai, Wr, Wi) do {                                    \
    v8sf t_ = YMUL(ai, Wi);                                                    \
    ai = YFNMADD(ar, Wi, YMUL(ai, Wr)); ar = YFMADD(ar, Wr, t_);               \
  } while (0)
/* [*lo | *hi], and v to *lo and *hi */
static ALWAYS_INLINE(v8sf) yload2(const v4sf *lo, const v4sf *hi) {
  return YCOMBINE(*lo, *hi);
}
static ALWAYS_INLINE(void) ystore2(v4sf *lo, v4sf *hi, v8sf v) {
  *lo = YLO(v);
  *hi = YHI(v);
}
/* The row kernels step a few pointers and address the rest of their streams
   from them with a stride. Clang's loop strength reduction rewrites that into
   one base register per stream and a shared index, more than x86-64 has:
   it then reloads bases from the stack and rotates them through 20 moves per
   step. An empty asm that takes the stepped pointers as inputs and outputs
   keeps them (gcc and MSVC keep them anyway). */
#  if defined(__clang__)
#    define Y_KEEP(p) __asm__("" : "+r"(p))
#  else
#    define Y_KEEP(p) ((void)0)
#  endif
/* The row kernels run in the transforms whose arrays the setup's
   wide_rows_min_* and wide_rows_max_* take (PF_ROWS; pffft_tuning.h has
   the defaults and why): f##_rw_ps and f##_pfrw_ps (with the prefetches)
   of passf4, radf4 and radb4 hold the rows two per register, f##_ps and
   the others are the four-lane loops. ROWS_CALL(ok, pf, f, args) calls the
   row kernel where the passes pair rows (PF_ROWS without PF_LINES) and ok,
   the pass has two rows to pair; else as LN_CALL. */
#  if PF_ON
#    define ROWS_CALL(ok, pf, f, args) do { if (((pf) & (PF_ROWS | PF_LINES)) == PF_ROWS && (ok)) { \
       if ((pf) & PF_ALL) f##_pfrw_ps args; else f##_rw_ps args; } else LN_CALL(pf, f, args); } while (0)
#  else
#    define ROWS_CALL(ok, pf, f, args) do { if (((pf) & (PF_ROWS | PF_LINES)) == PF_ROWS && (ok)) \
       f##_rw_ps args; else LN_CALL(pf, f, args); } while (0)
#  endif
/* The real row kernels (radf4, radb4) are left out with gcc: its code for
   them lost on Intel and AMD alike, where clang's and MSVC's won up to 13%.
   At real N = 256, gcc's radf4 kernel alone was 2.5% slower at every
   function order on a Xeon 6975P-C, and both kernels 4% there and 12% on
   an EPYC 7763. gcc's complex row kernels win, and stay. Without them
   (PFFFT_WIDE_REAL_ROWS 0) radf4 and radb4 have no row variants, and
   wide_rows_min_real and wide_rows_max_real do nothing. */
#  ifndef PFFFT_WIDE_REAL_ROWS
#    if defined(__GNUC__) && !defined(__clang__)
#      define PFFFT_WIDE_REAL_ROWS 0
#    else
#      define PFFFT_WIDE_REAL_ROWS 1
#    endif
#  endif
/* The [re | im] kernels (the last complex pass) run in the complex
   transforms whose arrays the setup's wide_ri_min_complex and
   wide_ri4_max_complex, wide_ri6_max_complex and wide_ri8_max_complex take
   (PF_RI4, PF_RI6, PF_RI8; pffft_tuning.h has the defaults and why):
   f##_ri_ps and the others of passf8, passf6 and passf4 (RI_CALL,
   PASSF4_CALL), and the [re | im] branch of passb8_il_ps, passb6_il_ps
   and passb4_il_ps. */
/* [re | im] kernels: the leg (x1 - x3) times i of a radix-4 butterfly as
   passf4_bfly2_ps computes it, [x3i - x1i | x1r - x3r], from both
   differences (negating one would give -0 where the other gives +0) */
#  define YMULI4(x1, x3) YHILO(YSUB(x3, x1), YSUB(x1, x3))
/* the radix-4 butterfly of passf4_ri2_ps and passb4_il_loop_ps with PF_LINES,
   without twiddles: one element, its four inputs [re | im] at c, into y0..y3 */
#  define YPASSF4_RI(c, y0, y1, y2, y3) do {                                  \
    const float *c_ = (const float *)(c);                                      \
    v8sf c0_ = YLOAD(c_), c1_ = YLOAD(c_ + 8), c2_ = YLOAD(c_ + 16), c3_ = YLOAD(c_ + 24); \
    v8sf t1_ = YSUB(c0_, c2_), t2_ = YADD(c0_, c2_), t3_ = YADD(c1_, c3_), t4_ = YMULI4(c1_, c3_); \
    y0 = YADD(t2_, t3_); y1 = YADD_FSIGN(t1_, t4_); y2 = YSUB(t2_, t3_); y3 = YSUB_FSIGN(t1_, t4_); \
  } while (0)
/* store [re | im] as the two vectors re, im (YST_PLAIN), or interleaved as
   INTERLEAVE2(re, im) makes them (YST_IL, with il_ = YIL_IDX); output j of
   a pass with l1ido = 2*l1 */
#  define YST_PLAIN(j, X) YSTORE(ch + (j)*l1ido, X)
#  define YST_IL_AT(p, X) YSTORE(p, YIL(X, il_))
#  define YST_IL(j, X) YST_IL_AT(ch + (j)*l1ido, X)
#endif
/* the calls of the radix-4 passes with twiddles: with PF_WIDE, their row
   kernels where the pass has two rows to pair (ROWS_CALL); else LN_CALL */
#if PF_WIDE
#  define PASSF4_CALL(pf, ido, l1, args) do { if ((ido) == 2 && ((pf) & PF_RI4)) LN_CALL(pf, passf4_ri, args); \
     else ROWS_CALL((ido) > 2 && (l1) % 2 == 0, pf, passf4, args); } while (0)
/* the last pass of radix 8 or 6 (flag PF_RI8, PF_RI6): its [re | im] kernel
   f##_ri_ps or f##_ri_pf_ps where pf has the flag, else as PF_CALL */
#  define RI_CALL(pf, flag, f, args) do { if ((pf) & (flag)) PF_CALL(pf, f##_ri, args); \
     else PF_CALL(pf, f, args); } while (0)
#else
#  define PASSF4_CALL(pf, ido, l1, args) LN_CALL(pf, passf4, args)
#  define RI_CALL(pf, flag, f, args) PF_CALL(pf, f, args)
#endif
#if PF_WIDE && PFFFT_WIDE_REAL_ROWS
#  define RADF4_CALL(pf, ido, l1, args) ROWS_CALL((ido) % 2 == 0 && (ido) > 2 && (l1) % 2 == 0, pf, radf4, args)
#  define RADB4_CALL(pf, ido, l1, args) ROWS_CALL((ido) % 2 == 0 && (ido) > 2 && (l1) % 2 == 0, pf, radb4, args)
#else
#  define RADF4_CALL(pf, ido, l1, args) LN_CALL(pf, radf4, args)
#  define RADB4_CALL(pf, ido, l1, args) LN_CALL(pf, radb4, args)
#endif

/*
  passf2 and passb2 has been merged here, fsign = -1 for passf2, +1 for passb2
*/
static NEVER_INLINE(void) passf2_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch, const float *wa1, float fsign) {
  int k, i;
  int l1ido = l1*ido;
  if (ido <= 2) {
    for (k=0; k < l1ido; k += ido, ch += ido, cc+= 2*ido) {
      ch[0]         = VADD(cc[0], cc[ido+0]);
      ch[l1ido]     = VSUB(cc[0], cc[ido+0]);
      ch[1]         = VADD(cc[1], cc[ido+1]);
      ch[l1ido + 1] = VSUB(cc[1], cc[ido+1]);
    }
  } else {
    for (k=0; k < l1ido; k += ido, ch += ido, cc += 2*ido) {
      for (i=0; i<ido-1; i+=2) {
        v4sf tr2 = VSUB(cc[i+0], cc[i+ido+0]);
        v4sf ti2 = VSUB(cc[i+1], cc[i+ido+1]);
        v4sf wr = LD_PS1(wa1[i]), wi = VMUL(LD_PS1(fsign), LD_PS1(wa1[i+1]));
        ch[i]   = VADD(cc[i+0], cc[i+ido+0]);
        ch[i+1] = VADD(cc[i+1], cc[i+ido+1]);
        VCPLXMUL(tr2, ti2, wr, wi);
        ch[i+l1ido]   = tr2;
        ch[i+l1ido+1] = ti2;
      }
    }
  }
}

/*
  Butterfly macros. Where two loops compute the same butterfly (a pass
  kernel and the fused split top pass, or the row kernel and the plain
  loop of a real pass), they share it through a macro (the ones named
  ..._BFLY, and the radix-4 edge ones). Each expands to exactly the
  statements its callers had before, so every compiler gets the same
  program. An always-inline function with the same body (taking element
  addresses, or pointer and stride as passf4_bfly_ps does) changed the
  callers' code on almost every compiler: longer inner loops and new
  spills. With MSVC for x64 and AVX2, for example, the inner loops of
  passf3_ps got 6 to 9 stack accesses per step where they had none.

  The rules for these macros: they work on the caller's locals by name
  (the temporaries, the constants taur, taui, fsign ...), as VADD_FSIGN
  does. They evaluate their operands more than once and do not put them
  in parentheses, so pass array elements and variables, nothing with side
  effects or operators of low precedence. Each is a sequence of
  statements: use it as a whole statement inside braces, and one that
  declares variables at most once per block.
*/

/* the radix-3 butterfly of passf3_loop_ps and split_top_bfly3 for one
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

/*
  passf3 and passb3 has been merged here, fsign = -1 for passf3, +1 for passb3

  The radix-3/5 twiddle constants are written as full-precision double literals
  without an 'f' suffix, for when this file is compiled with '#define float double'.
  In the float build, the values round to the same floats as the old suffixed literals.

  ido == 2 (one complex vector per leg) is the last pass of a complex
  transform whose Ncvec has no factor 4, which is only possible with
  SIMD_SZ == 1 (cffti1_ps). The loop then runs once per k, with the
  twiddles 1 and 0 that cffti1_ps writes for the first element of each leg.
*/
static ALWAYS_INLINE(void) passf3_loop_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                          const float *wa1, const float *wa2, const float fsign,
                                          const int pf) {
  static const float taur = (float)-0.5;                     /* cos(2*pi/3)   */
  float taui = (float)0.86602540378443864676*fsign;          /* sin(2*pi/3) = sqrt(3)/2 */
  int i, k;
  v4sf tr2, ti2, cr2, ci2, cr3, ci3, dr2, di2, dr3, di3;
  int l1ido = l1*ido;
  float wr1, wi1, wr2, wi2;
  assert(ido >= 2);
  for (k=0; k< l1ido; k += ido, cc+= 3*ido, ch +=ido) {
    for (i=0; i<ido-1; i+=2) {
      PF_PREFETCH(pf, ch + i, 1);
      PF_PREFETCH(pf, ch + i + l1ido, 1);
      PF_PREFETCH(pf, ch + i + 2*l1ido, 1);
      PASSF3_BFLY(cc[i], cc[i+1], cc[i+ido], cc[i+ido+1], cc[i+2*ido], cc[i+2*ido+1], wa1, wa2, i,
                  ch[i], ch[i+1], ch[i+l1ido], ch[i+l1ido+1], ch[i+2*l1ido], ch[i+2*l1ido+1]);
    }
  }
}

/*
  fsign goes to passf3_loop_ps as a constant, as in passf4_ps and
  passf8_ps: fsign*wa[i+1] of the twiddles is then a negation or nothing.
*/
static NEVER_INLINE(void) passf3_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                    const float *wa1, const float *wa2, float fsign) {
  if (fsign < 0) {
    passf3_loop_ps(ido, l1, cc, ch, wa1, wa2, -1, 0);
  } else {
    passf3_loop_ps(ido, l1, cc, ch, wa1, wa2, +1, 0);
  }
} /* passf3 */
#if PF_ON
static NEVER_INLINE(void) passf3_pf_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                       const float *wa1, const float *wa2, float fsign) {
  if (fsign < 0) {
    passf3_loop_ps(ido, l1, cc, ch, wa1, wa2, -1, 1);
  } else {
    passf3_loop_ps(ido, l1, cc, ch, wa1, wa2, +1, 1);
  }
}
#endif

/* the radix-4 butterfly of passf4_loop_ps (and split_top_loop) for one element:
   its inputs c[j*s], c[j*s + 1] (j = 0..3), its twiddles w1..w3 (re, im);
   output j to d[j*ds], d[j*ds + 1], each stored as soon as it is computed
   (the plain loops store into ch, the whole-line ones into a local block) */
static ALWAYS_INLINE(void) passf4_bfly_ps(const v4sf * RESTRICT c, int s,
                                          const float *w1, const float *w2, const float *w3,
                                          const float fsign, v4sf * RESTRICT d, int ds) {
  v4sf ci2, ci3, ci4, cr2, cr3, cr4, ti1, ti2, ti3, ti4, tr1, tr2, tr3, tr4;
  float wr1, wi1, wr2, wi2, wr3, wi3;
  tr1 = VSUB(c[0], c[2*s + 0]);
  tr2 = VADD(c[0], c[2*s + 0]);
  ti1 = VSUB(c[1], c[2*s + 1]);
  ti2 = VADD(c[1], c[2*s + 1]);
  tr4 = VSUB(c[3*s + 1], c[1*s + 1]);  /* times fsign below */
  ti4 = VSUB(c[1*s + 0], c[3*s + 0]);
  tr3 = VADD(c[s + 0], c[3*s + 0]);
  ti3 = VADD(c[s + 1], c[3*s + 1]);

  d[0] = VADD(tr2, tr3);
  cr3    = VSUB(tr2, tr3);
  d[1] = VADD(ti2, ti3);
  ci3 = VSUB(ti2, ti3);

  cr2 = VADD_FSIGN(tr1, tr4);
  cr4 = VSUB_FSIGN(tr1, tr4);
  ci2 = VADD_FSIGN(ti1, ti4);
  ci4 = VSUB_FSIGN(ti1, ti4);
  wr1=w1[0]; wi1=fsign*w1[1];
  VCPLXMUL(cr2, ci2, LD_PS1(wr1), LD_PS1(wi1));
  wr2=w2[0]; wi2=fsign*w2[1];
  d[ds] = cr2;
  d[ds + 1] = ci2;

  VCPLXMUL(cr3, ci3, LD_PS1(wr2), LD_PS1(wi2));
  wr3=w3[0]; wi3=fsign*w3[1];
  d[2*ds] = cr3;
  d[2*ds + 1] = ci3;

  VCPLXMUL(cr4, ci4, LD_PS1(wr3), LD_PS1(wi3));
  d[3*ds] = cr4;
  d[3*ds + 1] = ci4;
}

/* the butterfly of passf4_loop_ps with ido == 2 (no twiddles) for the block c:
   output j to d[j*ds], d[j*ds + 1] */
static ALWAYS_INLINE(void) passf4_bfly2_ps(const v4sf * RESTRICT c, const float fsign, v4sf * RESTRICT d, int ds) {
  const int ido = 2;
  v4sf ti1, ti2, ti3, ti4, tr1, tr2, tr3, tr4;
  tr1 = VSUB(c[0], c[2*ido + 0]);
  tr2 = VADD(c[0], c[2*ido + 0]);
  ti1 = VSUB(c[1], c[2*ido + 1]);
  ti2 = VADD(c[1], c[2*ido + 1]);
  ti4 = VSUB(c[1*ido + 0], c[3*ido + 0]);  /* times fsign below */
  tr4 = VSUB(c[3*ido + 1], c[1*ido + 1]);
  tr3 = VADD(c[ido + 0], c[3*ido + 0]);
  ti3 = VADD(c[ido + 1], c[3*ido + 1]);

  d[0] = VADD(tr2, tr3);
  d[1] = VADD(ti2, ti3);
  d[ds] = VADD_FSIGN(tr1, tr4);
  d[ds + 1] = VADD_FSIGN(ti1, ti4);
  d[2*ds] = VSUB(tr2, tr3);
  d[2*ds + 1] = VSUB(ti2, ti3);
  d[3*ds] = VSUB_FSIGN(tr1, tr4);
  d[3*ds + 1] = VSUB_FSIGN(ti1, ti4);
}

/* passf4_loop_ps with e elements per step (a constant): 1, or 2 with PF_LINES
   and 16-byte vectors, so that each output stream gets 4 consecutive vectors,
   a whole 64-byte line, at a time (with 32-byte vectors one element already
   is one). With ido == 2 the elements are those of e consecutive k. */
static ALWAYS_INLINE(void) passf4_steps_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                           const float *wa1, const float *wa2, const float *wa3, const float fsign,
                                           const int pf, const int e) {
  int i, j, k, l1ido = l1*ido;
  v4sf o[8], q[8]; /* with e == 2: the outputs of the step's two elements */
  if (ido == 2) {
    for (k=0; k < l1ido; k += e*ido, ch += e*ido, cc += 4*e*ido) {
      PF_PREFETCH(pf, ch, 1);
      PF_PREFETCH(pf, ch + 1*l1ido, 1);
      PF_PREFETCH(pf, ch + 2*l1ido, 1);
      PF_PREFETCH(pf, ch + 3*l1ido, 1);
      if (e == 1) {
        passf4_bfly2_ps(cc, fsign, ch, l1ido);
        continue;
      }
      passf4_bfly2_ps(cc, fsign, o, 2);
      passf4_bfly2_ps(cc + 4*ido, fsign, q, 2);
      for (j = 0; j < 4; ++j) {
        ch[j*l1ido] = o[2*j]; ch[j*l1ido + 1] = o[2*j+1]; ch[j*l1ido + 2] = q[2*j]; ch[j*l1ido + 3] = q[2*j+1];
      }
    }
    return;
  }
  for (k=0; k < l1ido; k += ido, ch+=ido, cc += 4*ido) {
    for (i=0; i<ido-1; i+=2*e) {
      PF_PREFETCH(pf, ch + i, 1);
      PF_PREFETCH(pf, ch + i + 1*l1ido, 1);
      PF_PREFETCH(pf, ch + i + 2*l1ido, 1);
      PF_PREFETCH(pf, ch + i + 3*l1ido, 1);
      if (e == 1) {
        passf4_bfly_ps(cc + i, ido, wa1 + i, wa2 + i, wa3 + i, fsign, ch + i, l1ido);
        continue;
      }
      passf4_bfly_ps(cc + i, ido, wa1 + i, wa2 + i, wa3 + i, fsign, o, 2);
      passf4_bfly_ps(cc + i + 2, ido, wa1 + i + 2, wa2 + i + 2, wa3 + i + 2, fsign, q, 2);
      for (j = 0; j < 4; ++j) {
        ch[i + j*l1ido] = o[2*j]; ch[i + j*l1ido + 1] = o[2*j+1];
        ch[i + j*l1ido + 2] = q[2*j]; ch[i + j*l1ido + 3] = q[2*j+1];
      }
    }
  }
}

#if PF_WIDE
/* passf4_loop_ps for ido > 2 and an even l1: rows k and k+1 in each register
   (see PF_WIDE). Input j of element i/2 of row k is cc[i + j*ido], of row
   k+1 cc[i + (j+4)*ido]; output j goes to ch[i + j*l1ido], of row k+1 to
   ch[i + j*l1ido + ido]. Three input and four output pointers, stepped
   together, keep the sixteen streams in registers with gcc and MSVC. */
static ALWAYS_INLINE(void) passf4_rows2_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                           const float *wa1, const float *wa2, const float *wa3,
                                           const float fsign, const int pf) {
  int i, k, l1ido = l1*ido;
  for (k = 0; k < l1ido; k += 2*ido, ch += 2*ido, cc += 8*ido) {
    /* block m = 0..7 (input j of row k, then of row k+1) at cc + m*ido */
    const v4sf *b0 = cc, *b3 = cc + 3*ido, *b6 = cc + 6*ido;
    v4sf *o0 = ch, *o1 = ch + l1ido, *o2 = ch + 2*l1ido, *o3 = ch + 3*l1ido;
    for (i = 0; i < ido - 1; i += 2, b0 += 2, b3 += 2, b6 += 2, o0 += 2, o1 += 2, o2 += 2, o3 += 2) {
      v8sf x0r, x0i, x1r, x1i, x2r, x2i, x3r, x3i, wr, wi;
      v8sf ci2, ci3, ci4, cr2, cr3, cr4, ti1, ti2, ti3, ti4, tr1, tr2, tr3, tr4;
      PF_PREFETCH(pf, o0, 1);
      PF_PREFETCH(pf, o0 + ido, 1);
      PF_PREFETCH(pf, o1, 1);
      PF_PREFETCH(pf, o1 + ido, 1);
      PF_PREFETCH(pf, o2, 1);
      PF_PREFETCH(pf, o2 + ido, 1);
      PF_PREFETCH(pf, o3, 1);
      PF_PREFETCH(pf, o3 + ido, 1);
      x0r = yload2(b0, b0 + 4*ido);           x0i = yload2(b0 + 1, b0 + 4*ido + 1);
      x1r = yload2(b0 + ido, b3 + 2*ido);     x1i = yload2(b0 + ido + 1, b3 + 2*ido + 1);
      x2r = yload2(b0 + 2*ido, b6);           x2i = yload2(b0 + 2*ido + 1, b6 + 1);
      x3r = yload2(b3, b3 + 4*ido);           x3i = yload2(b3 + 1, b3 + 4*ido + 1);
      /* passf4_bfly_ps */
      tr1 = YSUB(x0r, x2r);
      tr2 = YADD(x0r, x2r);
      ti1 = YSUB(x0i, x2i);
      ti2 = YADD(x0i, x2i);
      tr4 = YSUB(x3i, x1i);
      ti4 = YSUB(x1r, x3r);
      tr3 = YADD(x1r, x3r);
      ti3 = YADD(x1i, x3i);
      ystore2(o0, o0 + ido, YADD(tr2, tr3));
      ystore2(o0 + 1, o0 + ido + 1, YADD(ti2, ti3));
      cr3 = YSUB(tr2, tr3);
      ci3 = YSUB(ti2, ti3);
      cr2 = YADD_FSIGN(tr1, tr4);
      cr4 = YSUB_FSIGN(tr1, tr4);
      ci2 = YADD_FSIGN(ti1, ti4);
      ci4 = YSUB_FSIGN(ti1, ti4);
      wr = YSET1(wa1 + i); wi = YSET1(wa1 + i + 1);
      YCPLXMUL_FSIGN(cr2, ci2, wr, wi);
      ystore2(o1, o1 + ido, cr2);
      ystore2(o1 + 1, o1 + ido + 1, ci2);
      wr = YSET1(wa2 + i); wi = YSET1(wa2 + i + 1);
      YCPLXMUL_FSIGN(cr3, ci3, wr, wi);
      ystore2(o2, o2 + ido, cr3);
      ystore2(o2 + 1, o2 + ido + 1, ci3);
      wr = YSET1(wa3 + i); wi = YSET1(wa3 + i + 1);
      YCPLXMUL_FSIGN(cr4, ci4, wr, wi);
      ystore2(o3, o3 + ido, cr4);
      ystore2(o3 + 1, o3 + ido + 1, ci4);
      Y_KEEP(b0); Y_KEEP(b3); Y_KEEP(b6);
      Y_KEEP(o0); Y_KEEP(o1); Y_KEEP(o2); Y_KEEP(o3);
    }
  }
}

/* passf4_loop_ps for ido == 2 (no twiddles): each element as [re | im] in one
   register (see PF_WIDE), e of them per step: 2 with PF_LINES, so that each
   output stream gets a whole 64-byte line, its two halves stored one after
   the other, as passf4_steps_ps stores its four vectors. */
static ALWAYS_INLINE(void) passf4_ri2_ps(int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                         const float fsign, const int pf, const int e) {
  int k, s, l1ido = 2*l1;
  if (e == 2) {
    for (k = 0; k < l1ido; k += 4, ch += 4, cc += 16) {
      v8sf y0, y1, y2, y3, z0, z1, z2, z3;
      PF_PREFETCH(pf, ch, 1);
      PF_PREFETCH(pf, ch + 1*l1ido, 1);
      PF_PREFETCH(pf, ch + 2*l1ido, 1);
      PF_PREFETCH(pf, ch + 3*l1ido, 1);
      YPASSF4_RI(cc, y0, y1, y2, y3);
      YPASSF4_RI(cc + 8, z0, z1, z2, z3);
      YSTORE(ch, y0);
      YSTORE(ch + 2, z0);
      YSTORE(ch + l1ido, y1);
      YSTORE(ch + l1ido + 2, z1);
      YSTORE(ch + 2*l1ido, y2);
      YSTORE(ch + 2*l1ido + 2, z2);
      YSTORE(ch + 3*l1ido, y3);
      YSTORE(ch + 3*l1ido + 2, z3);
    }
    return;
  }
  for (k = 0; k < l1ido; k += 2*e, ch += 2*e, cc += 8*e) {
    PF_PREFETCH(pf, ch, 1);
    PF_PREFETCH(pf, ch + 1*l1ido, 1);
    PF_PREFETCH(pf, ch + 2*l1ido, 1);
    PF_PREFETCH(pf, ch + 3*l1ido, 1);
    for (s = 0; s < e; ++s) {
      const float *c = (const float *)(cc + 8*s);
      float *d = (float *)(ch + 2*s);
      v8sf c0 = YLOAD(c), c1 = YLOAD(c + 8), c2 = YLOAD(c + 16), c3 = YLOAD(c + 24);
      v8sf t1 = YSUB(c0, c2), t2 = YADD(c0, c2), t3 = YADD(c1, c3), t4 = YMULI4(c1, c3);
      YSTORE(d, YADD(t2, t3));
      YSTORE(d + 4*l1ido, YADD_FSIGN(t1, t4));
      YSTORE(d + 8*l1ido, YSUB(t2, t3));
      YSTORE(d + 12*l1ido, YSUB_FSIGN(t1, t4));
    }
  }
}
#endif

#if PF_WIDE && defined(_MSC_VER) && !defined(__clang__)
/* MSVC: the radix-4 wide kernels (the row kernels of passf4, radf4 and
   radb4, and passf4's [re | im] kernel) out of line, each called through a
   function that gives it its constants (the direction, the prefetch flag,
   e). The [re | im] loops of radix 8 and 6 and of passb4_il stay inline.
   Inlined into passf4_ps and the other radix-4 pass functions, they made
   MSVC's code for the four-lane loops there worse (passf4's loop with twiddles 6 instructions
   longer, with 10 stack accesses instead of 6), and complex transforms
   beyond the row kernels' limit 2 to 3% slower on an EPYC 7763. */
static NEVER_INLINE(void) passf4_rows2_out(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                           const float *wa1, const float *wa2, const float *wa3, float fsign,
                                           int pf) {
  if (fsign < 0) {
    if (pf & PF_ALL) passf4_rows2_ps(ido, l1, cc, ch, wa1, wa2, wa3, -1.f, PF_ALL);
    else passf4_rows2_ps(ido, l1, cc, ch, wa1, wa2, wa3, -1.f, 0);
  } else {
    if (pf & PF_ALL) passf4_rows2_ps(ido, l1, cc, ch, wa1, wa2, wa3, +1.f, PF_ALL);
    else passf4_rows2_ps(ido, l1, cc, ch, wa1, wa2, wa3, +1.f, 0);
  }
}
static NEVER_INLINE(void) passf4_ri2_out(int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch, float fsign,
                                         int pf, int e) {
#  define RI2_E(sign, pfc)                                                     \
  if (e == 2) passf4_ri2_ps(l1, cc, ch, sign, pfc, 2); else passf4_ri2_ps(l1, cc, ch, sign, pfc, 1)
  if (fsign < 0) {
    if (pf & PF_ALL) { RI2_E(-1.f, PF_ALL); } else { RI2_E(-1.f, 0); }
  } else {
    if (pf & PF_ALL) { RI2_E(+1.f, PF_ALL); } else { RI2_E(+1.f, 0); }
  }
#  undef RI2_E
}
#  define PASSF4_ROWS2 passf4_rows2_out
#  define PASSF4_RI2 passf4_ri2_out
#else
#  define PASSF4_ROWS2 passf4_rows2_ps
#  define PASSF4_RI2 passf4_ri2_ps
#endif

static ALWAYS_INLINE(void) passf4_loop_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                          const float *wa1, const float *wa2, const float *wa3, const float fsign,
                                          const int pf) {
  /* isign == -1 for forward transform and +1 for backward transform */
#if PF_WIDE
  if (pf & PF_RI4) {
    assert(ido == 2);
    if ((pf & PF_LINES) && l1 % 2 == 0) PASSF4_RI2(l1, cc, ch, fsign, pf, 2);
    else PASSF4_RI2(l1, cc, ch, fsign, pf, 1);
    return;
  }
  if ((pf & PF_ROWS) && ido > 2 && l1 % 2 == 0) {
    PASSF4_ROWS2(ido, l1, cc, ch, wa1, wa2, wa3, fsign, pf);
    return;
  }
#endif
  if ((pf & PF_LINES) && sizeof(v4sf) == 16 && (ido == 2 ? l1 % 2 == 0 : ido % 4 == 0))
    passf4_steps_ps(ido, l1, cc, ch, wa1, wa2, wa3, fsign, pf, 2);
  else
    passf4_steps_ps(ido, l1, cc, ch, wa1, wa2, wa3, fsign, pf, 1);
}

/*
  fsign goes to passf4_loop_ps as a constant: VADD_FSIGN and VSUB_FSIGN
  are then one VADD or VSUB. gcc and clang also make the twiddles'
  fsign*wa a negation; MSVC does that only for fsign == +1.
*/
static NEVER_INLINE(void) passf4_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                    const float *wa1, const float *wa2, const float *wa3, float fsign) {
  if (fsign < 0) {
    passf4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, -1, 0);
  } else {
    passf4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, +1, 0);
  }
} /* passf4 */
#if PF_ON
static NEVER_INLINE(void) passf4_pf_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                       const float *wa1, const float *wa2, const float *wa3, float fsign) {
  if (fsign < 0) {
    passf4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, -1, PF_ALL);
  } else {
    passf4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, +1, PF_ALL);
  }
}
#endif
#if LN_ON
static NEVER_INLINE(void) passf4_ln_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                       const float *wa1, const float *wa2, const float *wa3, float fsign) {
  if (fsign < 0) {
    passf4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, -1, PF_LINES);
  } else {
    passf4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, +1, PF_LINES);
  }
}
#endif
#if PF_ON && LN_ON
static NEVER_INLINE(void) passf4_pfln_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                         const float *wa1, const float *wa2, const float *wa3, float fsign) {
  if (fsign < 0) {
    passf4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, -1, PF_ALL | PF_LINES);
  } else {
    passf4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, +1, PF_ALL | PF_LINES);
  }
}
#endif
#if PF_WIDE
/* the row kernels (PF_ROWS), with and without the prefetches */
static NEVER_INLINE(void) passf4_rw_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                       const float *wa1, const float *wa2, const float *wa3, float fsign) {
  if (fsign < 0) {
    passf4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, -1, PF_ROWS);
  } else {
    passf4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, +1, PF_ROWS);
  }
}
#  if PF_ON
static NEVER_INLINE(void) passf4_pfrw_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                         const float *wa1, const float *wa2, const float *wa3, float fsign) {
  if (fsign < 0) {
    passf4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, -1, PF_ALL | PF_ROWS);
  } else {
    passf4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, +1, PF_ALL | PF_ROWS);
  }
}
#  endif
/* the [re | im] kernel of the last pass (PF_RI4; ido == 2), with and
   without the prefetches and whole-line stores */
static NEVER_INLINE(void) passf4_ri_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                      const float *wa1, const float *wa2, const float *wa3, float fsign) {
  if (fsign < 0) {
    passf4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, -1, PF_RI4);
  } else {
    passf4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, +1, PF_RI4);
  }
}
#  if PF_ON
static NEVER_INLINE(void) passf4_ri_pf_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                         const float *wa1, const float *wa2, const float *wa3, float fsign) {
  if (fsign < 0) {
    passf4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, -1, PF_ALL | PF_RI4);
  } else {
    passf4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, +1, PF_ALL | PF_RI4);
  }
}
#  endif
static NEVER_INLINE(void) passf4_ri_ln_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                         const float *wa1, const float *wa2, const float *wa3, float fsign) {
  if (fsign < 0) {
    passf4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, -1, PF_LINES | PF_RI4);
  } else {
    passf4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, +1, PF_LINES | PF_RI4);
  }
}
#  if PF_ON
static NEVER_INLINE(void) passf4_ri_pfln_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                           const float *wa1, const float *wa2, const float *wa3, float fsign) {
  if (fsign < 0) {
    passf4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, -1, PF_ALL | PF_LINES | PF_RI4);
  } else {
    passf4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, +1, PF_ALL | PF_LINES | PF_RI4);
  }
}
#  endif
#endif

/* the radix-5 butterfly of passf5_loop_ps and split_top_bfly5 for one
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

/*
  passf5 and passb5 has been merged here, fsign = -1 for passf5, +1 for passb5

  ido == 2 as for passf3_loop_ps
*/
static ALWAYS_INLINE(void) passf5_loop_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                          const float *wa1, const float *wa2,
                                          const float *wa3, const float *wa4, const float fsign) {
  static const float tr11 = (float)0.30901699437494742410;   /* cos(2*pi/5) = (sqrt(5)-1)/4 */
  const float ti11 = (float)0.95105651629515357212*fsign;    /* sin(2*pi/5) */
  static const float tr12 = (float)-0.80901699437494742410;  /* cos(4*pi/5) = -(sqrt(5)+1)/4 */
  const float ti12 = (float)0.58778525229247312917*fsign;    /* sin(4*pi/5) */

  /* Local variables */
  int i, k;
  v4sf ci2, ci3, ci4, ci5, di3, di4, di5, di2, cr2, cr3, cr5, cr4, ti2, ti3,
    ti4, ti5, dr3, dr4, dr5, dr2, tr2, tr3, tr4, tr5;

  float wr1, wi1, wr2, wi2, wr3, wi3, wr4, wi4;

#define cc_ref(a_1,a_2) cc[(a_2-1)*ido + a_1 + 1]
#define ch_ref(a_1,a_3) ch[(a_3-1)*l1*ido + a_1 + 1]

  assert(ido >= 2);
  for (k = 0; k < l1; ++k, cc += 5*ido, ch += ido) {
    for (i = 0; i < ido-1; i += 2) {
      PASSF5_BFLY(cc_ref(i-1, 1), cc_ref(i, 1), cc_ref(i-1, 2), cc_ref(i, 2), cc_ref(i-1, 3), cc_ref(i, 3),
                  cc_ref(i-1, 4), cc_ref(i, 4), cc_ref(i-1, 5), cc_ref(i, 5), wa1, wa2, wa3, wa4, i,
                  ch_ref(i-1, 1), ch_ref(i, 1), ch_ref(i-1, 2), ch_ref(i, 2), ch_ref(i-1, 3), ch_ref(i, 3),
                  ch_ref(i-1, 4), ch_ref(i, 4), ch_ref(i-1, 5), ch_ref(i, 5));
    }
  }
#undef ch_ref
#undef cc_ref
}

/* fsign as a constant, as in passf3_ps */
static NEVER_INLINE(void) passf5_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                    const float *wa1, const float *wa2,
                                    const float *wa3, const float *wa4, float fsign) {
  /* no prefetches here: with them, single-precision complex lengths with
     radix-5 passes were up to 2.6% slower on a Xeon 6975P-C, about as much as
     double precision gained there */
  if (fsign < 0) {
    passf5_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, wa4, -1);
  } else {
    passf5_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, wa4, +1);
  }
}

/* ST of PASSF8_LOOP and PASSF6_LOOP: output j of a last pass (ido == 1) is
   the vector re of real and the vector im of imaginary parts, stored as two
   (PASS_ST_PLAIN), or interleaved, as the INTERLEAVE2 sweep after the
   backward complex transform makes them (PASS_ST_IL, for cfftb_il_ps) */
#define PASS_ST_PLAIN(j, re, im) ch[j*l1ido + 0] = re; ch[j*l1ido + 1] = im
#define PASS_ST_IL(j, re, im) do {                                             \
    v4sf re_ = re, im_ = im; INTERLEAVE2(re_, im_, ch[j*l1ido + 0], ch[j*l1ido + 1]); \
  } while (0)

/*
  passf8 and passb8 merged here, fsign = -1 for passf8, +1 for passb8

  Radix-8 DFT via two radix-4 DFTs:
    even outputs from DFT-4 of (x0+x4, x1+x5, x2+x6, x3+x7)
    odd  outputs from DFT-4 of (x0-x4, x1-x5, x2-x6, x3-x7)*W8^k

  cffti1_ps puts a factor 8 only last, where its ido is 1 and so the ido
  passed here (idot of cfftf1_ps) is 2: each leg is one complex vector
  and the twiddles are all 1, as in the ido == 2 branch of passf4_ps. So
  this pass takes no twiddles, and the strides are constants.
*/
#define PASSF8_LOOP(ST)                                                               \
  static const float K8 = (float)M_SQRT1_2;   /* cos(pi/4) = sin(pi/4) = 1/sqrt(2) */ \
  const float nK8 = -K8;                                                              \
  const int l1ido = 2*l1;                                                             \
  int k;                                                                              \
                                                                                      \
  for (k = 0; k < l1ido; k += 2, cc += 16, ch += 2) {                                 \
    /* written out: MSVC does not unroll a loop of these */                           \
    PF_PREFETCH(pf, ch, 1);                                                           \
    PF_PREFETCH(pf, ch + 1*l1ido, 1);                                                 \
    PF_PREFETCH(pf, ch + 2*l1ido, 1);                                                 \
    PF_PREFETCH(pf, ch + 3*l1ido, 1);                                                 \
    PF_PREFETCH(pf, ch + 4*l1ido, 1);                                                 \
    PF_PREFETCH(pf, ch + 5*l1ido, 1);                                                 \
    PF_PREFETCH(pf, ch + 6*l1ido, 1);                                                 \
    PF_PREFETCH(pf, ch + 7*l1ido, 1);                                                 \
    /* Load 8 inputs: cc[2*leg + 0] = real, cc[2*leg + 1] = imag */                   \
    v4sf x0r = cc[ 0], x0i = cc[ 1];                                                  \
    v4sf x1r = cc[ 2], x1i = cc[ 3];                                                  \
    v4sf x2r = cc[ 4], x2i = cc[ 5];                                                  \
    v4sf x3r = cc[ 6], x3i = cc[ 7];                                                  \
    v4sf x4r = cc[ 8], x4i = cc[ 9];                                                  \
    v4sf x5r = cc[10], x5i = cc[11];                                                  \
    v4sf x6r = cc[12], x6i = cc[13];                                                  \
    v4sf x7r = cc[14], x7i = cc[15];                                                  \
                                                                                      \
    /* Step 1: sums and diffs at stride 4 */                                          \
    v4sf s0r = VADD(x0r, x4r), s0i = VADD(x0i, x4i);                                  \
    v4sf s1r = VADD(x1r, x5r), s1i = VADD(x1i, x5i);                                  \
    v4sf s2r = VADD(x2r, x6r), s2i = VADD(x2i, x6i);                                  \
    v4sf s3r = VADD(x3r, x7r), s3i = VADD(x3i, x7i);                                  \
    v4sf d0r = VSUB(x0r, x4r), d0i = VSUB(x0i, x4i);                                  \
    v4sf d1r = VSUB(x1r, x5r), d1i = VSUB(x1i, x5i);                                  \
    v4sf d2r = VSUB(x2r, x6r), d2i = VSUB(x2i, x6i);                                  \
    v4sf d3r = VSUB(x3r, x7r), d3i = VSUB(x3i, x7i);                                  \
                                                                                      \
    /* Step 2: twiddle diffs by W8^k */                                               \
    /* d0 *= W8^0 = 1 (no-op) */                                                      \
    /* d1 *= W8^1 = K8*(1 + fsign*j) */                                               \
    { v4sf a = d1r, b = d1i;                                                          \
      d1r = VMUL(LD_PS1(K8), VSUB_FSIGN(a, b));                                       \
      d1i = VMUL(LD_PS1(K8), VADD_FSIGN(b, a)); }                                     \
    /* d2 *= W8^2 = fsign*j: in Step 4 */                                             \
    /* d3 *= W8^3 = K8*(-1 + fsign*j) */                                              \
    { v4sf a = d3r, b = d3i;                                                          \
      d3r = VMUL(LD_PS1(nK8), VADD_FSIGN(a, b));                                      \
      d3i = VMUL(LD_PS1(nK8), VSUB_FSIGN(b, a)); }                                    \
                                                                                      \
    /* Step 3: DFT-4 on sums -> even outputs (0,2,4,6) */                             \
    {                                                                                 \
      v4sf t1r = VSUB(s0r, s2r), t1i = VSUB(s0i, s2i);                                \
      v4sf t2r = VADD(s0r, s2r), t2i = VADD(s0i, s2i);                                \
      v4sf t4i = VSUB(s1r, s3r);  /* times fsign below */                             \
      v4sf t4r = VSUB(s3i, s1i);                                                      \
      v4sf t3r = VADD(s1r, s3r), t3i = VADD(s1i, s3i);                                \
                                                                                      \
      ST(0, VADD(t2r, t3r), VADD(t2i, t3i));                                          \
      ST(2, VADD_FSIGN(t1r, t4r), VADD_FSIGN(t1i, t4i));                              \
      ST(4, VSUB(t2r, t3r), VSUB(t2i, t3i));                                          \
      ST(6, VSUB_FSIGN(t1r, t4r), VSUB_FSIGN(t1i, t4i));                              \
    }                                                                                 \
                                                                                      \
    /* Step 4: DFT-4 on diffs -> odd outputs (1,3,5,7) */                             \
    {                                                                                 \
      /* d2 times fsign*j: d2r' = -fsign*d2i, d2i' = fsign*d2r */                     \
      v4sf t1r = VADD_FSIGN(d0r, d2i), t1i = VSUB_FSIGN(d0i, d2r);                    \
      v4sf t2r = VSUB_FSIGN(d0r, d2i), t2i = VADD_FSIGN(d0i, d2r);                    \
      v4sf t4i = VSUB(d1r, d3r);  /* times fsign below */                             \
      v4sf t4r = VSUB(d3i, d1i);                                                      \
      v4sf t3r = VADD(d1r, d3r), t3i = VADD(d1i, d3i);                                \
                                                                                      \
      ST(1, VADD(t2r, t3r), VADD(t2i, t3i));                                          \
      ST(3, VADD_FSIGN(t1r, t4r), VADD_FSIGN(t1i, t4i));                              \
      ST(5, VSUB(t2r, t3r), VSUB(t2i, t3i));                                          \
      ST(7, VSUB_FSIGN(t1r, t4r), VSUB_FSIGN(t1i, t4i));                              \
    }                                                                                 \
  }

#if PF_WIDE
/* PASSF8_LOOP on [re | im] (see PF_WIDE): each element in one register, the
   same operations per element. A pair of results with opposite signs, such
   as K8*(a + b) and K8*(b - a), takes one half of the sum and one of the
   difference of the element and its halves swapped (YLOHI). */
#define YPASSF8_LOOP(ST, PFW)                                                  \
  static const float K8 = (float)M_SQRT1_2;                                    \
  const v8sf yK8 = YSPLAT(K8), ynK8 = YSPLAT(-K8);                             \
  const int l1ido = 2*l1;                                                      \
  int k;                                                                       \
  for (k = 0; k < l1ido; k += 2, cc += 16, ch += 2) {                          \
    v8sf x0, x1, x2, x3, x4, x5, x6, x7, s0, s1, s2, s3, d0, d1, d2, d3;       \
    PF_PREFETCH(pf, ch, 1);                                                    \
    PF_PREFETCH(pf, ch + 1*l1ido, 1);                                          \
    PF_PREFETCH(pf, ch + 2*l1ido, 1);                                          \
    PF_PREFETCH(pf, ch + 3*l1ido, 1);                                          \
    PF_PREFETCH(pf, ch + 4*l1ido, 1);                                          \
    PF_PREFETCH(pf, ch + 5*l1ido, 1);                                          \
    PF_PREFETCH(pf, ch + 6*l1ido, 1);                                          \
    PF_PREFETCH(pf, ch + 7*l1ido, 1);                                          \
    PFW(ch, l1ido)                                                             \
    x0 = YLOAD(cc); x1 = YLOAD(cc + 2); x2 = YLOAD(cc + 4); x3 = YLOAD(cc + 6); \
    x4 = YLOAD(cc + 8); x5 = YLOAD(cc + 10); x6 = YLOAD(cc + 12); x7 = YLOAD(cc + 14); \
    s0 = YADD(x0, x4); s1 = YADD(x1, x5); s2 = YADD(x2, x6); s3 = YADD(x3, x7); \
    d0 = YSUB(x0, x4); d1 = YSUB(x1, x5); d2 = YSUB(x2, x6); d3 = YSUB(x3, x7); \
    { /* d1 = [a | b] times W8^1: K8*[a + b | b - a] (fsign -1), K8*[a - b | b + a] */ \
      v8sf w = YSWAP(d1), p = YADD(d1, w), q = YSUB(d1, w);                    \
      d1 = YMUL(yK8, fsign < 0 ? YLOHI(p, q) : YLOHI(q, p)); }                 \
    { /* d3 times W8^3: -K8*[a - b | b + a] (fsign -1), -K8*[a + b | b - a] */ \
      v8sf w = YSWAP(d3), p = YADD(d3, w), q = YSUB(d3, w);                    \
      d3 = YMUL(ynK8, fsign < 0 ? YLOHI(q, p) : YLOHI(p, q)); }                \
    { /* DFT-4 of the sums -> outputs 0, 2, 4, 6 */                            \
      v8sf t1 = YSUB(s0, s2), t2 = YADD(s0, s2), t3 = YADD(s1, s3), t4 = YMULI4(s1, s3); \
      ST(0, YADD(t2, t3));                                                     \
      ST(2, YADD_FSIGN(t1, t4));                                               \
      ST(4, YSUB(t2, t3));                                                     \
      ST(6, YSUB_FSIGN(t1, t4));                                               \
    }                                                                          \
    { /* DFT-4 of the differences -> 1, 3, 5, 7; d2 times fsign*i:             \
         d0 + w = [d0r + d2i | d0i + d2r], d0 - w = [d0r - d2i | d0i - d2r] */ \
      v8sf w = YSWAP(d2), p = YADD(d0, w), q = YSUB(d0, w);                    \
      v8sf t1 = fsign < 0 ? YLOHI(q, p) : YLOHI(p, q);                         \
      v8sf t2 = fsign < 0 ? YLOHI(p, q) : YLOHI(q, p);                         \
      v8sf t3 = YADD(d1, d3), t4 = YMULI4(d1, d3);                             \
      ST(1, YADD(t2, t3));                                                     \
      ST(3, YADD_FSIGN(t1, t4));                                               \
      ST(5, YSUB(t2, t3));                                                     \
      ST(7, YSUB_FSIGN(t1, t4));                                               \
    }                                                                          \
  }
#endif

#if PF_WIDE
/* The radix-8 [re | im] loop writes 8 output streams l1ido vectors apart.
   Where that is a multiple of the size of one way of the L1 data cache
   (Y_RI8_ALIASED), the 8 lines it writes in a step fall into one set, and
   with the line it reads they are more than the 8 ways of the L1 of AMD
   Zen 3 and Zen 4 hold. Against the four-lane loop there, the transforms
   whose last pass this is (N = 8192, 32768, 40960, 131072, 163840, 524288,
   655360, 2097152, 2621440) were 1.5 to 5% slower on an EPYC 9V74 (Zen 4)
   with gcc, clang, MSVC and clang-cl, and an EPYC 7763 (Zen 3) gained
   nothing, where both gained 4 to 7% at the other lengths (2048, 10240,
   12800, 16000); CPUs whose L1 has 12 ways (EPYC 9V45, Xeon 6975P-C and
   8573C) gained 1 to 8% at both. Storing each output as two 128-bit halves
   won it back on the 9V74, but cost 2 to 3 points at the other lengths and
   1 to 2 points on the 9V45 at these. So at these strides the loop
   prefetches each output line for writing one line ahead (YPFW_LINES): against
   the four-lane loop the 9V74 then -1.5 to +0.4% (gcc, clang, clang-cl),
   the 7763 +0.5 to +1.6%, the 9V45 and 6975P-C as without, the 8573C up to
   2 points more. PFFFT_DISABLE_PREFETCH leaves these prefetches out too; a
   build that targets Zen keeps them (PF_NO_PREFETCH is about the output
   prefetches of the other passes, and Zen 4 is where these pay). Backends
   that do not define YPREFETCHW (MSVC, see pf_sse1_float.h) run the loop
   without them, as one loop. */
#  define YPFW_NONE(ch, l1ido)
#  if defined(YPREFETCHW) && !defined(PFFFT_DISABLE_PREFETCH)
#    define Y_RI8_ALIASED(l1ido) ((size_t)(l1ido)*sizeof(v4sf) % Y_L1_WAY_BYTES == 0)
#    define YPFW_LINES(ch, l1ido)                                                \
      YPREFETCHW(ch + 4); YPREFETCHW(ch + 1*l1ido + 4);                          \
      YPREFETCHW(ch + 2*l1ido + 4); YPREFETCHW(ch + 3*l1ido + 4);                \
      YPREFETCHW(ch + 4*l1ido + 4); YPREFETCHW(ch + 5*l1ido + 4);                \
      YPREFETCHW(ch + 6*l1ido + 4); YPREFETCHW(ch + 7*l1ido + 4);
#    define YPASSF8_RI(ST)                                                       \
      if (Y_RI8_ALIASED(2*l1)) {                                                 \
        YPASSF8_LOOP(ST, YPFW_LINES)                                             \
      } else {                                                                   \
        YPASSF8_LOOP(ST, YPFW_NONE)                                              \
      }
#  else
#    define YPASSF8_RI(ST) YPASSF8_LOOP(ST, YPFW_NONE)
#  endif
#endif

static ALWAYS_INLINE(void) passf8_loop_ps(int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch, const float fsign,
                                          const int pf) {
#if PF_WIDE
  if (pf & PF_RI8) {
    YPASSF8_RI(YST_PLAIN)
    return;
  }
#endif
  PASSF8_LOOP(PASS_ST_PLAIN)
}

/*
  fsign goes to passf8_loop_ps as a constant: VADD_FSIGN and VSUB_FSIGN
  are then one VADD or VSUB, and each multiply by W8^1 or W8^3 takes 2
  vector multiplies instead of 4.
*/
static NEVER_INLINE(void) passf8_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch, float fsign) {
  assert(ido == 2);
  (void)ido;
  if (fsign < 0) {
    passf8_loop_ps(l1, cc, ch, -1, 0);
  } else {
    passf8_loop_ps(l1, cc, ch, +1, 0);
  }
} /* passf8 */
#if PF_ON
static NEVER_INLINE(void) passf8_pf_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch, float fsign) {
  assert(ido == 2);
  (void)ido;
  if (fsign < 0) {
    passf8_loop_ps(l1, cc, ch, -1, 1);
  } else {
    passf8_loop_ps(l1, cc, ch, +1, 1);
  }
}
#endif
#if PF_WIDE
/* the [re | im] kernel (PF_RI8), with and without the prefetches */
static NEVER_INLINE(void) passf8_ri_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch, float fsign) {
  assert(ido == 2);
  (void)ido;
  if (fsign < 0) {
    passf8_loop_ps(l1, cc, ch, -1, PF_RI8);
  } else {
    passf8_loop_ps(l1, cc, ch, +1, PF_RI8);
  }
}
#  if PF_ON
static NEVER_INLINE(void) passf8_ri_pf_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                          float fsign) {
  assert(ido == 2);
  (void)ido;
  if (fsign < 0) {
    passf8_loop_ps(l1, cc, ch, -1, PF_ALL | PF_RI8);
  } else {
    passf8_loop_ps(l1, cc, ch, +1, PF_ALL | PF_RI8);
  }
}
#  endif
#endif

/*
  passf6 and passb6 merged here, fsign = -1 for passf6, +1 for passb6

  cffti1_ps puts a factor 6 only last, in place of the lone 2 and a 3, so
  as for passf8_ps the ido passed here is 2: each leg is one complex
  vector, and no twiddles. As 2 and 3 are coprime, the 6-point DFT needs
  no twiddles inside either (Good-Thomas): with the input index
  n = 3*n1 + 2*n2 mod 6 and the output index m = m1 mod 2, m = m2 mod 3,
  w6^(n*m) = (-1)^(n1*m1) * w3^(n2*m2). So a DFT-2 of each pair (x0, x3),
  (x2, x5), (x4, x1) (n1 = 0, 1 for n2 = 0, 1, 2), then a DFT-3 of the
  sums (m1 = 0) gives y0, y4, y2 and one of the differences (m1 = 1)
  y3, y1, y5 (m2 = 0, 1, 2). That is 32 vector adds, 4 multiply-adds and
  4 multiplies per k, for 6 legs; passf8_ps takes 52 adds and 4
  multiplies for its 8.
*/
#define PASSF6_LOOP(ST)                                                                   \
  static const float taur = (float)-0.5;                    /* cos(2*pi/3) */             \
  static const float taui = (float)0.86602540378443864676;  /* sin(2*pi/3) = sqrt(3)/2 */ \
  const int l1ido = 2*l1;                                                                 \
  int k;                                                                                  \
                                                                                          \
  for (k = 0; k < l1ido; k += 2, cc += 12, ch += 2) {                                     \
    PF_PREFETCH(pf, ch, 1);                                                               \
    PF_PREFETCH(pf, ch + 1*l1ido, 1);                                                     \
    PF_PREFETCH(pf, ch + 2*l1ido, 1);                                                     \
    PF_PREFETCH(pf, ch + 3*l1ido, 1);                                                     \
    PF_PREFETCH(pf, ch + 4*l1ido, 1);                                                     \
    PF_PREFETCH(pf, ch + 5*l1ido, 1);                                                     \
    /* Load 6 inputs: cc[2*leg + 0] = real, cc[2*leg + 1] = imag */                       \
    v4sf x0r = cc[ 0], x0i = cc[ 1];                                                      \
    v4sf x1r = cc[ 2], x1i = cc[ 3];                                                      \
    v4sf x2r = cc[ 4], x2i = cc[ 5];                                                      \
    v4sf x3r = cc[ 6], x3i = cc[ 7];                                                      \
    v4sf x4r = cc[ 8], x4i = cc[ 9];                                                      \
    v4sf x5r = cc[10], x5i = cc[11];                                                      \
                                                                                          \
    /* DFT-2 of (x0, x3), (x2, x5), (x4, x1) */                                           \
    v4sf s0r = VADD(x0r, x3r), s0i = VADD(x0i, x3i);                                      \
    v4sf s1r = VADD(x2r, x5r), s1i = VADD(x2i, x5i);                                      \
    v4sf s2r = VADD(x4r, x1r), s2i = VADD(x4i, x1i);                                      \
    v4sf d0r = VSUB(x0r, x3r), d0i = VSUB(x0i, x3i);                                      \
    v4sf d1r = VSUB(x2r, x5r), d1i = VSUB(x2i, x5i);                                      \
    v4sf d2r = VSUB(x4r, x1r), d2i = VSUB(x4i, x1i);                                      \
                                                                                          \
    /* DFT-3 of the sums -> y0, y4, y2. With c = s0 + taur*(s1 + s2) and                  \
       u = taui*(s1 - s2): Y1 = c + fsign*j*u, Y2 = c - fsign*j*u */                      \
    {                                                                                     \
      v4sf tr = VADD(s1r, s2r), ti = VADD(s1i, s2i);                                      \
      v4sf cr = SVMADD(taur, tr, s0r), ci = SVMADD(taur, ti, s0i);                        \
      v4sf ur = SVMUL(taui, VSUB(s1r, s2r)), ui = SVMUL(taui, VSUB(s1i, s2i));            \
      ST(0, VADD(s0r, tr), VADD(s0i, ti));                                                \
      ST(4, VSUB_FSIGN(cr, ui), VADD_FSIGN(ci, ur));                                      \
      ST(2, VADD_FSIGN(cr, ui), VSUB_FSIGN(ci, ur));                                      \
    }                                                                                     \
                                                                                          \
    /* DFT-3 of the differences -> y3, y1, y5 */                                          \
    {                                                                                     \
      v4sf tr = VADD(d1r, d2r), ti = VADD(d1i, d2i);                                      \
      v4sf cr = SVMADD(taur, tr, d0r), ci = SVMADD(taur, ti, d0i);                        \
      v4sf ur = SVMUL(taui, VSUB(d1r, d2r)), ui = SVMUL(taui, VSUB(d1i, d2i));            \
      ST(3, VADD(d0r, tr), VADD(d0i, ti));                                                \
      ST(1, VSUB_FSIGN(cr, ui), VADD_FSIGN(ci, ur));                                      \
      ST(5, VADD_FSIGN(cr, ui), VSUB_FSIGN(ci, ur));                                      \
    }                                                                                     \
  }

#if PF_WIDE
/* PASSF6_LOOP on [re | im], as YPASSF8_LOOP: of a DFT-3, with c and u as
   there and w = u with its halves swapped, c + w = [cr + ui | ci + ur] and
   c - w = [cr - ui | ci - ur] give Y1 and Y2 */
#define YPASSF6_LOOP(ST)                                                       \
  static const float taur = (float)-0.5;                                       \
  static const float taui = (float)0.86602540378443864676;                     \
  const v8sf ytaur = YSPLAT(taur), ytaui = YSPLAT(taui);                       \
  const int l1ido = 2*l1;                                                      \
  int k;                                                                       \
  for (k = 0; k < l1ido; k += 2, cc += 12, ch += 2) {                          \
    v8sf x0, x1, x2, x3, x4, x5, s0, s1, s2, d0, d1, d2;                       \
    PF_PREFETCH(pf, ch, 1);                                                    \
    PF_PREFETCH(pf, ch + 1*l1ido, 1);                                          \
    PF_PREFETCH(pf, ch + 2*l1ido, 1);                                          \
    PF_PREFETCH(pf, ch + 3*l1ido, 1);                                          \
    PF_PREFETCH(pf, ch + 4*l1ido, 1);                                          \
    PF_PREFETCH(pf, ch + 5*l1ido, 1);                                          \
    x0 = YLOAD(cc); x1 = YLOAD(cc + 2); x2 = YLOAD(cc + 4);                    \
    x3 = YLOAD(cc + 6); x4 = YLOAD(cc + 8); x5 = YLOAD(cc + 10);               \
    s0 = YADD(x0, x3); s1 = YADD(x2, x5); s2 = YADD(x4, x1);                   \
    d0 = YSUB(x0, x3); d1 = YSUB(x2, x5); d2 = YSUB(x4, x1);                   \
    { /* DFT-3 of the sums -> 0, 4, 2 */                                       \
      v8sf t = YADD(s1, s2), c = YFMADD(ytaur, t, s0), u = YMUL(ytaui, YSUB(s1, s2)); \
      v8sf w = YSWAP(u), p = YADD(c, w), q = YSUB(c, w);                       \
      ST(0, YADD(s0, t));                                                      \
      ST(4, fsign < 0 ? YLOHI(p, q) : YLOHI(q, p));                            \
      ST(2, fsign < 0 ? YLOHI(q, p) : YLOHI(p, q));                            \
    }                                                                          \
    { /* DFT-3 of the differences -> 3, 1, 5 */                                \
      v8sf t = YADD(d1, d2), c = YFMADD(ytaur, t, d0), u = YMUL(ytaui, YSUB(d1, d2)); \
      v8sf w = YSWAP(u), p = YADD(c, w), q = YSUB(c, w);                       \
      ST(3, YADD(d0, t));                                                      \
      ST(1, fsign < 0 ? YLOHI(p, q) : YLOHI(q, p));                            \
      ST(5, fsign < 0 ? YLOHI(q, p) : YLOHI(p, q));                            \
    }                                                                          \
  }
#endif

static ALWAYS_INLINE(void) passf6_loop_ps(int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch, const float fsign,
                                          const int pf) {
#if PF_WIDE
  if (pf & PF_RI6) {
    YPASSF6_LOOP(YST_PLAIN)
    return;
  }
#endif
  PASSF6_LOOP(PASS_ST_PLAIN)
}

/* fsign as a constant, as in passf8_ps */
static NEVER_INLINE(void) passf6_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch, float fsign) {
  assert(ido == 2);
  (void)ido;
  if (fsign < 0) {
    passf6_loop_ps(l1, cc, ch, -1, 0);
  } else {
    passf6_loop_ps(l1, cc, ch, +1, 0);
  }
} /* passf6 */
#if PF_ON
static NEVER_INLINE(void) passf6_pf_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch, float fsign) {
  assert(ido == 2);
  (void)ido;
  if (fsign < 0) {
    passf6_loop_ps(l1, cc, ch, -1, 1);
  } else {
    passf6_loop_ps(l1, cc, ch, +1, 1);
  }
}
#endif
#if PF_WIDE
/* the [re | im] kernel (PF_RI6), with and without the prefetches */
static NEVER_INLINE(void) passf6_ri_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch, float fsign) {
  assert(ido == 2);
  (void)ido;
  if (fsign < 0) {
    passf6_loop_ps(l1, cc, ch, -1, PF_RI6);
  } else {
    passf6_loop_ps(l1, cc, ch, +1, PF_RI6);
  }
}
#  if PF_ON
static NEVER_INLINE(void) passf6_ri_pf_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                          float fsign) {
  assert(ido == 2);
  (void)ido;
  if (fsign < 0) {
    passf6_loop_ps(l1, cc, ch, -1, PF_ALL | PF_RI6);
  } else {
    passf6_loop_ps(l1, cc, ch, +1, PF_ALL | PF_RI6);
  }
}
#  endif
#endif

#if SIMD_SZ == 4 /* for cfftb_il_ps */
/*
  The last pass of the backward complex transform (ido == 1, radix 8, 6 or
  4, as cffti1_ps puts them last) with its output interleaved
  (PASS_ST_IL), for cfftb_il_ps: the INTERLEAVE2 sweep after the
  transform, fused with the pass. The same butterflies, so the same bits.
  pf as for the pass in cfft_pass_ps.
*/
/* e elements per step: 1, or 2 with PF_LINES and 16-byte vectors, so that
   each output stream gets a whole 64-byte line at a time, as passf4_steps_ps
   stores them */
static ALWAYS_INLINE(void) passb4_il_loop_ps(int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch, const int pf,
                                             const int e) {
  const float fsign = +1;
  const int l1ido = 2*l1;
#if PF_WIDE
  if (pf & PF_RI4) {
    /* passf4_ri2_ps with the outputs interleaved */
    const v8si il_ = YIL_IDX;
    int k, s;
    if (e == 2) {
      for (k = 0; k < l1ido; k += 4, ch += 4, cc += 16) {
        v8sf y0, y1, y2, y3, z0, z1, z2, z3;
        PF_PREFETCH(pf, ch, 1);
        PF_PREFETCH(pf, ch + 1*l1ido, 1);
        PF_PREFETCH(pf, ch + 2*l1ido, 1);
        PF_PREFETCH(pf, ch + 3*l1ido, 1);
        YPASSF4_RI(cc, y0, y1, y2, y3);
        YPASSF4_RI(cc + 8, z0, z1, z2, z3);
        YST_IL_AT(ch, y0);
        YST_IL_AT(ch + 2, z0);
        YST_IL_AT(ch + l1ido, y1);
        YST_IL_AT(ch + l1ido + 2, z1);
        YST_IL_AT(ch + 2*l1ido, y2);
        YST_IL_AT(ch + 2*l1ido + 2, z2);
        YST_IL_AT(ch + 3*l1ido, y3);
        YST_IL_AT(ch + 3*l1ido + 2, z3);
      }
      return;
    }
    for (k = 0; k < l1ido; k += 2*e, ch += 2*e, cc += 8*e) {
      PF_PREFETCH(pf, ch, 1);
      PF_PREFETCH(pf, ch + 1*l1ido, 1);
      PF_PREFETCH(pf, ch + 2*l1ido, 1);
      PF_PREFETCH(pf, ch + 3*l1ido, 1);
      for (s = 0; s < e; ++s) {
        const v4sf *c = cc + 8*s;
        v8sf c0 = YLOAD(c), c1 = YLOAD(c + 2), c2 = YLOAD(c + 4), c3 = YLOAD(c + 6);
        v8sf t1 = YSUB(c0, c2), t2 = YADD(c0, c2), t3 = YADD(c1, c3), t4 = YMULI4(c1, c3);
        YST_IL_AT(ch + 2*s, YADD(t2, t3));
        YST_IL_AT(ch + 2*s + l1ido, YADD_FSIGN(t1, t4));
        YST_IL_AT(ch + 2*s + 2*l1ido, YSUB(t2, t3));
        YST_IL_AT(ch + 2*s + 3*l1ido, YSUB_FSIGN(t1, t4));
      }
    }
    return;
  }
#endif
  v4sf o[8], q[8];
  int k, j;
  for (k=0; k < l1ido; k += 2*e, ch += 2*e, cc += 8*e) {
    PF_PREFETCH(pf, ch, 1);
    PF_PREFETCH(pf, ch + 1*l1ido, 1);
    PF_PREFETCH(pf, ch + 2*l1ido, 1);
    PF_PREFETCH(pf, ch + 3*l1ido, 1);
    passf4_bfly2_ps(cc, fsign, o, 2);
    if (e == 1) {
      for (j = 0; j < 4; ++j) PASS_ST_IL(j, o[2*j], o[2*j+1]);
      continue;
    }
    passf4_bfly2_ps(cc + 8, fsign, q, 2);
    for (j = 0; j < 4; ++j) {
      v4sf a0, a1, a2, a3;
      INTERLEAVE2(o[2*j], o[2*j+1], a0, a1);
      INTERLEAVE2(q[2*j], q[2*j+1], a2, a3);
      ch[j*l1ido] = a0; ch[j*l1ido + 1] = a1; ch[j*l1ido + 2] = a2; ch[j*l1ido + 3] = a3;
    }
  }
}

/* the loops of passf8_ps and passf6_ps (PASSF8_LOOP, PASSF6_LOOP, above),
   storing with PASS_ST_IL */
static ALWAYS_INLINE(void) passb8_il_loop_ps(int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch, const int pf) {
  const float fsign = +1;
#if PF_WIDE
  if (pf & PF_RI8) {
    const v8si il_ = YIL_IDX;
    YPASSF8_RI(YST_IL)
    return;
  }
#endif
  PASSF8_LOOP(PASS_ST_IL)
}
static ALWAYS_INLINE(void) passb6_il_loop_ps(int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch, const int pf) {
  const float fsign = +1;
#if PF_WIDE
  if (pf & PF_RI6) {
    const v8si il_ = YIL_IDX;
    YPASSF6_LOOP(YST_IL)
    return;
  }
#endif
  PASSF6_LOOP(PASS_ST_IL)
}

/* the loop with its flags as constants: PF_ALL where pf has it, plus the
   rest of the arguments (and, with PF_WIDE, the [re | im] loop where pf has
   PF_RI8, PF_RI6 or PF_RI4) */
#define PASSB_IL_CALL(loop, ...)                                                \
  do {                                                                         \
    if (PF_ON && (pf & PF_ALL)) loop(l1, cc, ch, PF_ALL | __VA_ARGS__);        \
    else loop(l1, cc, ch, __VA_ARGS__);                                        \
  } while (0)
static NEVER_INLINE(void) passb8_il_ps(int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch, int pf) {
#if PF_WIDE
  if (pf & PF_RI8) { PASSB_IL_CALL(passb8_il_loop_ps, PF_RI8); return; }
#endif
  PASSB_IL_CALL(passb8_il_loop_ps, 0);
}
static NEVER_INLINE(void) passb6_il_ps(int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch, int pf) {
#if PF_WIDE
  if (pf & PF_RI6) { PASSB_IL_CALL(passb6_il_loop_ps, PF_RI6); return; }
#endif
  PASSB_IL_CALL(passb6_il_loop_ps, 0);
}
static NEVER_INLINE(void) passb4_il_ps(int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch, int pf) {
  /* two elements per step (the last argument) for whole-line stores */
#if PF_WIDE
  if (pf & PF_RI4) {
    if ((pf & PF_LINES) && l1 % 2 == 0) PASSB_IL_CALL(passb4_il_loop_ps, PF_RI4, 2);
    else PASSB_IL_CALL(passb4_il_loop_ps, PF_RI4, 1);
    return;
  }
#endif
  if (LN_ON && (pf & PF_LINES) && sizeof(v4sf) == 16 && l1 % 2 == 0) PASSB_IL_CALL(passb4_il_loop_ps, 0, 2);
  else PASSB_IL_CALL(passb4_il_loop_ps, 0, 1);
}
#undef PASSB_IL_CALL
#endif

#undef PASS_ST_IL
#undef PASS_ST_PLAIN
#undef PASSF8_LOOP
#undef PASSF6_LOOP
#undef VADD_FSIGN
#undef VSUB_FSIGN
#undef YPASSF8_LOOP
#undef YPASSF8_RI
#undef YPFW_LINES
#undef YPFW_NONE
#undef Y_RI8_ALIASED
#undef YPASSF4_RI
#undef YPASSF6_LOOP


static ALWAYS_INLINE(void) radf2_loop_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch, const float *wa1,
                                         const int pf) {
  static const float minus_one = -1.f;
  int i, k, l1ido = l1*ido;
  for (k=0; k < l1ido; k += ido) {
    v4sf a = cc[k], b = cc[k + l1ido];
    ch[2*k] = VADD(a, b);
    ch[2*(k+ido)-1] = VSUB(a, b);
  }
  if (ido < 2) return;
  if (ido != 2) {
    for (k=0; k < l1ido; k += ido) {
      for (i=2; i<ido; i+=2) {
        v4sf tr2, ti2, br, bi;
        PF_PREFETCH(pf, ch + i - 1 + 2*k, 1);
        PF_PREFETCH(pf, ch + 2*(k+ido) - i - 1, -1);
        tr2 = cc[i - 1 + k + l1ido]; ti2 = cc[i + k + l1ido];
        br = cc[i - 1 + k]; bi = cc[i + k];
        VCPLXMULCONJ(tr2, ti2, LD_PS1(wa1[i - 2]), LD_PS1(wa1[i - 1]));
        ch[i + 2*k] = VADD(bi, ti2);
        ch[2*(k+ido) - i] = VSUB(ti2, bi);
        ch[i - 1 + 2*k] = VADD(br, tr2);
        ch[2*(k+ido) - i -1] = VSUB(br, tr2);
      }
    }
    if (ido % 2 == 1) return;
  }
  for (k=0; k < l1ido; k += ido) {
    ch[2*k + ido] = SVMUL(minus_one, cc[ido-1 + k + l1ido]);
    ch[2*k + ido-1] = cc[k + ido-1];
  }
}

static NEVER_INLINE(void) radf2_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch, const float *wa1) {
  radf2_loop_ps(ido, l1, cc, ch, wa1, 0);
} /* radf2 */
#if PF_ON
static NEVER_INLINE(void) radf2_pf_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch, const float *wa1) {
  radf2_loop_ps(ido, l1, cc, ch, wa1, 1);
}
#endif


static ALWAYS_INLINE(void) radb2_loop_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch, const float *wa1,
                                         const int pf) {
  static const float minus_two=-2;
  int i, k, l1ido = l1*ido;
  v4sf a,b,c,d, tr2, ti2;
  for (k=0; k < l1ido; k += ido) {
    a = cc[2*k]; b = cc[2*(k+ido) - 1];
    ch[k] = VADD(a, b);
    ch[k + l1ido] =VSUB(a, b);
  }
  if (ido < 2) return;
  if (ido != 2) {
    for (k = 0; k < l1ido; k += ido) {
      for (i = 2; i < ido; i += 2) {
        PF_PREFETCH(pf, ch + i - 1 + k, 1);
        PF_PREFETCH(pf, ch + i - 1 + k + l1ido, 1);
        a = cc[i-1 + 2*k]; b = cc[2*(k + ido) - i - 1];
        c = cc[i+0 + 2*k]; d = cc[2*(k + ido) - i + 0];
        ch[i-1 + k] = VADD(a, b);
        tr2 = VSUB(a, b);
        ch[i+0 + k] = VSUB(c, d);
        ti2 = VADD(c, d);
        VCPLXMUL(tr2, ti2, LD_PS1(wa1[i - 2]), LD_PS1(wa1[i - 1]));
        ch[i-1 + k + l1ido] = tr2;
        ch[i+0 + k + l1ido] = ti2;
      }
    }
    if (ido % 2 == 1) return;
  }
  for (k = 0; k < l1ido; k += ido) {
    a = cc[2*k + ido-1]; b = cc[2*k + ido];
    ch[k + ido-1] = VADD(a,a);
    ch[k + ido-1 + l1ido] = SVMUL(minus_two, b);
  }
}

static NEVER_INLINE(void) radb2_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch, const float *wa1) {
  radb2_loop_ps(ido, l1, cc, ch, wa1, 0);
} /* radb2 */
#if PF_ON
static NEVER_INLINE(void) radb2_pf_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch, const float *wa1) {
  radb2_loop_ps(ido, l1, cc, ch, wa1, 1);
}
#endif

/* the real radix-3 forward butterfly of radf3_rows_ps and of the ido == 3
   path of radf3_loop_ps for one pair (i-1, i), after its twiddle
   multiplications: from the leg-0 pair (c0r, c0i) and the caller's
   twiddled pairs (dr2, di2), (dr3, di3) of legs 1 and 2, the outputs
   (d0r, d0i) and (d2r, d2i) of rows 0 and 2 (at i-1, i) and (d1r, d1i) of
   row 1 (at ic-1, ic) */
#define RADF3_BFLY(c0r, c0i, d0r, d0i, d1r, d1i, d2r, d2i)                     \
  cr2 = VADD(dr2, dr3);                                                        \
  ci2 = VADD(di2, di3);                                                        \
  d0r = VADD(c0r, cr2);                                                        \
  d0i = VADD(c0i, ci2);                                                        \
  tr2 = SVMADD(taur, cr2, c0r);                                                \
  ti2 = SVMADD(taur, ci2, c0i);                                                \
  tr3 = SVMUL(taui, VSUB(di2, di3));                                           \
  ti3 = SVMUL(taui, VSUB(dr3, dr2));                                           \
  d2r = VADD(tr2, tr3);                                                        \
  d1r = VSUB(tr2, tr3);                                                        \
  d2i = VADD(ti2, ti3);                                                        \
  d1i = VSUB(ti3, ti2)

/*
  The odd-radix passes, radf3/radb3 and radf5/radb5, take an even ido
  too, so that rffti1_ps can put a radix-8 or radix-6 pass last, after
  the 3s and 5s. The i-loop handles the complex pairs (i-1, i) of each leg; with ido
  even, that leaves the last element, ido-1: the leg's Nyquist term, a
  real x_j at frequency ido/2. Its twiddle is exp(-i*pi*j/p), the table's
  exp(-2*i*pi*j*f/(p*ido)) at f = ido/2, so it needs no table entry. For
  a radix p pass, the p of them make the output frequencies (2m+1)*ido/2:
    X_m = sum_j x_j exp(-i*pi*j*(2m+1)/p),  m = 0 .. (p-1)/2,
  the rest being their conjugates. Re X_m goes to ch(ido-1, 2m) and
  Im X_m to ch(0, 2m+1), the half-complex places of frequency
  (2m+1)*ido/2 in the output block of p*ido, and the real
  X_(p-1)/2 = x0 - x1 + x2 - ... is the block's Nyquist term, at
  ch(ido-1, p-1). Backward, unnormalized like the rest,
    x_j = 2 Re sum_{m < (p-1)/2} X_m exp(i*pi*j*(2m+1)/p) + (-1)^j X_(p-1)/2.
  radf4/radb4 do the same in their ido % 2 == 0 tails.
*/
/* the i-loop of radf3_loop_ps over all k; with even (ido even), each k
   ends with its Nyquist terms, while its blocks are still in cache.
   even is a constant, as pf is, so the odd-ido loop compiles as if
   the tail were not there. */
static ALWAYS_INLINE(void) radf3_rows_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                       const float *wa1, const float *wa2,
                                       const int pf, const int even)
{
  static const float taur = (float)-0.5;                     /* cos(2*pi/3)   */
  static const float taui = (float)0.86602540378443864676;   /* sin(2*pi/3) = sqrt(3)/2 */
  static const float minus_taui = (float)-0.86602540378443864676;
  int i, k, ic;
  v4sf ci2, di2, di3, cr2, dr2, dr3, ti2, ti3, tr2, tr3, wr1, wi1, wr2, wi2;
  for (k=0; k<l1; k++) {
    for (i=2; i<ido; i+=2) {
      ic = ido - i;
      PF_PREFETCH(pf, ch + i - 1 + 3*k*ido, 1);
      PF_PREFETCH(pf, ch + i - 1 + (3*k + 2)*ido, 1);
      PF_PREFETCH(pf, ch + ic - 1 + (3*k + 1)*ido, -1);
      wr1 = LD_PS1(wa1[i - 2]); wi1 = LD_PS1(wa1[i - 1]);
      dr2 = cc[i - 1 + (k + l1)*ido]; di2 = cc[i + (k + l1)*ido];
      VCPLXMULCONJ(dr2, di2, wr1, wi1);

      wr2 = LD_PS1(wa2[i - 2]); wi2 = LD_PS1(wa2[i - 1]);
      dr3 = cc[i - 1 + (k + l1*2)*ido]; di3 = cc[i + (k + l1*2)*ido];
      VCPLXMULCONJ(dr3, di3, wr2, wi2);

      RADF3_BFLY(cc[i - 1 + k*ido], cc[i + k*ido],
                 ch[i - 1 + 3*k*ido], ch[i + 3*k*ido],
                 ch[ic - 1 + (3*k + 1)*ido], ch[ic + (3*k + 1)*ido],
                 ch[i - 1 + (3*k + 2)*ido], ch[i + (3*k + 2)*ido]);
    }
    if (even) {
      /* the Nyquist terms x_j (see above): with W = exp(-i*pi/3),
         X0 = x0 + x1 W + x2 W^2 = x0 + (x1 - x2)/2 - i sin(pi/3) (x1 + x2)
         and X1 = x0 - x1 + x2 */
      v4sf x0 = cc[ido-1 + k*ido], x1 = cc[ido-1 + (k + l1)*ido], x2 = cc[ido-1 + (k + 2*l1)*ido];
      v4sf d = VSUB(x2, x1);
      ch[ido-1 + 3*k*ido] = SVMADD(taur, d, x0);                /* Re X0 */
      ch[(3*k + 1)*ido] = SVMUL(minus_taui, VADD(x1, x2));      /* Im X0 */
      ch[ido-1 + (3*k + 2)*ido] = VADD(x0, d);                  /* X1 */
    }
  }
}

static ALWAYS_INLINE(void) radf3_loop_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                     const float *wa1, const float *wa2, const int pf) {
  static const float taur = (float)-0.5;                     /* cos(2*pi/3)   */
  static const float taui = (float)0.86602540378443864676;   /* sin(2*pi/3) = sqrt(3)/2 */
  int k;
  v4sf ci2, di2, di3, cr2, dr2, dr3, ti2, ti3, tr2, tr3, wr1, wi1, wr2, wi2;
  for (k=0; k<l1; k++) {
    cr2 = VADD(cc[(k + l1)*ido], cc[(k + 2*l1)*ido]);
    ch[3*k*ido] = VADD(cc[k*ido], cr2);
    ch[(3*k+2)*ido] = SVMUL(taui, VSUB(cc[(k + l1*2)*ido], cc[(k + l1)*ido]));
    ch[ido-1 + (3*k + 1)*ido] = SVMADD(taur, cr2, cc[k*ido]);
  }
  if (ido == 1) return;
  if (ido == 3) {
    /* Fast path: inner loop executes exactly once with i=2, ic=1 */
    wr1 = LD_PS1(wa1[0]); wi1 = LD_PS1(wa1[1]);
    wr2 = LD_PS1(wa2[0]); wi2 = LD_PS1(wa2[1]);
    for (k=0; k<l1; k++) {
      dr2 = cc[1 + (k + l1)*ido]; di2 = cc[2 + (k + l1)*ido];
      VCPLXMULCONJ(dr2, di2, wr1, wi1);
      dr3 = cc[1 + (k + l1*2)*ido]; di3 = cc[2 + (k + l1*2)*ido];
      VCPLXMULCONJ(dr3, di3, wr2, wi2);
      RADF3_BFLY(cc[1 + k*ido], cc[2 + k*ido],
                 ch[1 + 3*k*ido], ch[2 + 3*k*ido],
                 ch[0 + (3*k + 1)*ido], ch[1 + (3*k + 1)*ido],
                 ch[1 + (3*k + 2)*ido], ch[2 + (3*k + 2)*ido]);
    }
    return;
  }
  if (ido & 1) {
    radf3_rows_ps(ido, l1, cc, ch, wa1, wa2, pf, 0);
  } else {
    radf3_rows_ps(ido, l1, cc, ch, wa1, wa2, pf, 1);
  }
}

static NEVER_INLINE(void) radf3_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                     const float *wa1, const float *wa2) {
  radf3_loop_ps(ido, l1, cc, ch, wa1, wa2, 0);
} /* radf3 */
#if PF_ON
static NEVER_INLINE(void) radf3_pf_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                     const float *wa1, const float *wa2) {
  radf3_loop_ps(ido, l1, cc, ch, wa1, wa2, 1);
}
#endif

/* the real radix-3 backward butterfly of radb3_rows_ps and of the ido == 3
   path of radb3_loop_ps for one pair (i-1, i): inputs (a0r, a0i) of row
   3k, (a1r, a1i) of row 3k+1 (the mirrored pair ic-1, ic) and (a2r, a2i)
   of row 3k+2, the twiddles (w1r, w1i), (w2r, w2i) as vectors the caller
   loaded; output j goes to (djr, dji) */
#define RADB3_BFLY(a0r, a0i, a1r, a1i, a2r, a2i, w1r, w1i, w2r, w2i,           \
                   d0r, d0i, d1r, d1i, d2r, d2i)                               \
  tr2 = VADD(a2r, a1r);                                                        \
  cr2 = SVMADD(taur, tr2, a0r);                                                \
  d0r = VADD(a0r, tr2);                                                        \
  ti2 = VSUB(a2i, a1i);                                                        \
  ci2 = SVMADD(taur, ti2, a0i);                                                \
  d0i = VADD(a0i, ti2);                                                        \
  cr3 = SVMUL(taui, VSUB(a2r, a1r));                                           \
  ci3 = SVMUL(taui, VADD(a2i, a1i));                                           \
  dr2 = VSUB(cr2, ci3);                                                        \
  dr3 = VADD(cr2, ci3);                                                        \
  di2 = VADD(ci2, cr3);                                                        \
  di3 = VSUB(ci2, cr3);                                                        \
  VCPLXMUL(dr2, di2, w1r, w1i);                                                \
  d1r = dr2;                                                                   \
  d1i = di2;                                                                   \
  VCPLXMUL(dr3, di3, w2r, w2i);                                                \
  d2r = dr3;                                                                   \
  d2i = di3

/* the i-loop of radb3_loop_ps over all k; with even (ido even), each k
   ends with its Nyquist terms, while its blocks are still in cache.
   even is a constant, as pf is, so the odd-ido loop compiles as if
   the tail were not there. */
static ALWAYS_INLINE(void) radb3_rows_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                       const float *wa1, const float *wa2,
                                       const int pf, const int even)
{
  static const float taur = (float)-0.5;                     /* cos(2*pi/3)   */
  static const float taui = (float)0.86602540378443864676;   /* sin(2*pi/3) = sqrt(3)/2 */
  static const float minus_taui_2 = (float)-1.7320508075688772935;
  int i, k, ic;
  v4sf ci2, ci3, di2, di3, cr2, cr3, dr2, dr3, ti2, tr2;
  for (k=0; k<l1; k++) {
    for (i=2; i<ido; i+=2) {
      ic = ido - i;
      PF_PREFETCH(pf, ch + i - 1 + k*ido, 1);
      PF_PREFETCH(pf, ch + i - 1 + (k + l1)*ido, 1);
      PF_PREFETCH(pf, ch + i - 1 + (k + 2*l1)*ido, 1);
      RADB3_BFLY(cc[i - 1 + 3*k*ido], cc[i + 3*k*ido],
                 cc[ic - 1 + (3*k + 1)*ido], cc[ic + (3*k + 1)*ido],
                 cc[i - 1 + (3*k + 2)*ido], cc[i + (3*k + 2)*ido],
                 LD_PS1(wa1[i-2]), LD_PS1(wa1[i-1]), LD_PS1(wa2[i-2]), LD_PS1(wa2[i-1]),
                 ch[i - 1 + k*ido], ch[i + k*ido],
                 ch[i - 1 + (k + l1)*ido], ch[i + (k + l1)*ido],
                 ch[i - 1 + (k + 2*l1)*ido], ch[i + (k + 2*l1)*ido]);
    }
    if (even) {
      /* the Nyquist terms, from Re X0, Im X0 and X1 (see above radf3_loop_ps):
         x0 = 2 Re X0 + X1, x1, x2 = +-(Re X0 - X1) - sqrt(3) Im X0 */
      v4sf r = cc[ido-1 + 3*k*ido], im = cc[(3*k + 1)*ido], q = cc[ido-1 + (3*k + 2)*ido];
      v4sf d = VSUB(r, q), w = SVMUL(minus_taui_2, im);
      ch[ido-1 + k*ido] = VADD(VADD(r, r), q);
      ch[ido-1 + (k + l1)*ido] = VADD(d, w);
      ch[ido-1 + (k + 2*l1)*ido] = VSUB(w, d);
    }
  }
}

static ALWAYS_INLINE(void) radb3_loop_ps(int ido, int l1, const v4sf *RESTRICT cc, v4sf *RESTRICT ch,
                     const float *wa1, const float *wa2, const int pf)
{
  static const float taur = (float)-0.5;                     /* cos(2*pi/3)   */
  static const float taui = (float)0.86602540378443864676;   /* sin(2*pi/3) = sqrt(3)/2 */
  static const float taui_2 = (float)1.7320508075688772935;  /* 2*sin(2*pi/3) = sqrt(3) */
  int k;
  v4sf ci2, ci3, di2, di3, cr2, cr3, dr2, dr3, ti2, tr2;
  for (k=0; k<l1; k++) {
    tr2 = cc[ido-1 + (3*k + 1)*ido]; tr2 = VADD(tr2,tr2);
    cr2 = SVMADD(taur, tr2, cc[3*k*ido]);
    ch[k*ido] = VADD(cc[3*k*ido], tr2);
    ci3 = SVMUL(taui_2, cc[(3*k + 2)*ido]);
    ch[(k + l1)*ido] = VSUB(cr2, ci3);
    ch[(k + 2*l1)*ido] = VADD(cr2, ci3);
  }
  if (ido == 1) return;
  if (ido == 3) {
    /* Fast path: inner loop executes exactly once with i=2, ic=1 */
    v4sf wa1_r = LD_PS1(wa1[0]), wa1_i = LD_PS1(wa1[1]);
    v4sf wa2_r = LD_PS1(wa2[0]), wa2_i = LD_PS1(wa2[1]);
    for (k=0; k<l1; k++) {
      RADB3_BFLY(cc[1 + 3*k*ido], cc[2 + 3*k*ido],
                 cc[0 + (3*k + 1)*ido], cc[1 + (3*k + 1)*ido],
                 cc[1 + (3*k + 2)*ido], cc[2 + (3*k + 2)*ido],
                 wa1_r, wa1_i, wa2_r, wa2_i,
                 ch[1 + k*ido], ch[2 + k*ido],
                 ch[1 + (k + l1)*ido], ch[2 + (k + l1)*ido],
                 ch[1 + (k + 2*l1)*ido], ch[2 + (k + 2*l1)*ido]);
    }
    return;
  }
  if (ido & 1) {
    radb3_rows_ps(ido, l1, cc, ch, wa1, wa2, pf, 0);
  } else {
    radb3_rows_ps(ido, l1, cc, ch, wa1, wa2, pf, 1);
  }
}

static NEVER_INLINE(void) radb3_ps(int ido, int l1, const v4sf *RESTRICT cc, v4sf *RESTRICT ch,
                     const float *wa1, const float *wa2) {
  radb3_loop_ps(ido, l1, cc, ch, wa1, wa2, 0);
} /* radb3 */
#if PF_ON
static NEVER_INLINE(void) radb3_pf_ps(int ido, int l1, const v4sf *RESTRICT cc, v4sf *RESTRICT ch,
                     const float *wa1, const float *wa2) {
  radb3_loop_ps(ido, l1, cc, ch, wa1, wa2, 1);
}
#endif

/*
  radf4 and radb4 with an even ido, one row k at a time.

  FFTPACK's radf4/radb4 loop over k three times: for i = 0, for the pairs
  (i-1, i) and, with ido even, for the last element. Each loop walks the
  whole arrays, so where a row is short, the pass reads and writes them
  two or three times: three times at ido = 4, 1.5 times at ido = 16 (f32).
  The *_rows_ps kernels do the three parts of a row before the next, with
  the same arithmetic, so the results are the same bits. Where the rows
  are long, the edge loops touch few lines, so radf4_loop_ps/radb4_loop_ps
  take these kernels for rows of up to RADIX4_ROWS_MAX_BYTES: against
  1 KiB and 512 bytes, 2 KiB was up to 3.4% faster at 8192 and 16384
  points (EPYC 7763 and 9V45) and never consistently slower.

  On 64-bit Arm they take them only for passes over arrays of at least
  RADIX4_ROWS_MIN_BYTES, 64 KiB, the L1 data cache of most of its cores:
  in the L1 the kernels cost f32 real transforms 1 to 3.4% with clang
  (Neoverse N2 and V3, a MediaTek phone at 256 to 8192 points) and f64
  ones 1 to 5% on Apple's cores (they gained up to 3.2% there with gcc on
  f64 on the Neoverses, 1.7% on f32 on an Apple M2, 2.9% on the phone
  below 256 points), while beyond it they gained 2 to 10% on a Neoverse
  V3 with gcc and clang alike. On x86 they paid in the cache
  too (up to 11% with gcc on an EPYC 7763 at 64 to 512 points).
*/
#ifndef RADIX4_ROWS_MAX_BYTES
#define RADIX4_ROWS_MAX_BYTES 2048
#endif
#ifndef RADIX4_ROWS_MIN_BYTES
#  if defined(__aarch64__) || defined(_M_ARM64)
#    define RADIX4_ROWS_MIN_BYTES (64 * 1024)
#  else
#    define RADIX4_ROWS_MIN_BYTES 0
#  endif
#endif
/* whether radf4_loop_ps/radb4_loop_ps take the rows kernel for the pass,
   whose input and output are 4*l1*ido vectors each; with a minimum of 0
   without the size test, which gcc's -Wtype-limits flags as always true */
#if RADIX4_ROWS_MIN_BYTES > 0
#  define RADIX4_ROWS_LARGE(ido, l1) ((size_t)4*(l1)*(ido)*sizeof(v4sf) >= RADIX4_ROWS_MIN_BYTES)
#else
#  define RADIX4_ROWS_LARGE(ido, l1) 1
#endif
#define RADIX4_ROWS(ido, l1) ((ido) % 2 == 0 && (size_t)(ido)*sizeof(v4sf) <= RADIX4_ROWS_MAX_BYTES && \
                              RADIX4_ROWS_LARGE(ido, l1))

/* the butterfly of radf4 for the pair (i-1, i) of a row, pc = cc + 1 + k + i - 2:
   d0[0..1] are ch(i-1), ch(i) of output block 0, d2[0..1] those of block 2,
   d1[0..1] and d3[0..1] ch(ic-1), ch(ic) of blocks 1 and 3 (ic = ido - i). Each
   is stored as soon as it is computed (the three-loop pass stores into ch; the
   rows kernel into a local block o: d0, d1, d2, d3 = o, o+4, o+2, o+6) */
static ALWAYS_INLINE(void) radf4_bfly_ps(const v4sf * RESTRICT pc, int l1ido, int i,
                                         const float * RESTRICT wa1, const float * RESTRICT wa2,
                                         const float * RESTRICT wa3, v4sf * RESTRICT d0, v4sf * RESTRICT d1,
                                         v4sf * RESTRICT d2, v4sf * RESTRICT d3)
{
  v4sf wr, wi, cr2, ci2, cr3, ci3, cr4, ci4;
  v4sf tr1, ti1, tr2, ti2, tr3, ti3, tr4, ti4;
  cr2 = pc[1*l1ido+0];
  ci2 = pc[1*l1ido+1];
  wr = LD_PS1(wa1[i - 2]);
  wi = LD_PS1(wa1[i - 1]);
  VCPLXMULCONJ(cr2, ci2, wr, wi);
  cr3 = pc[2*l1ido+0];
  ci3 = pc[2*l1ido+1];
  wr = LD_PS1(wa2[i - 2]);
  wi = LD_PS1(wa2[i - 1]);
  VCPLXMULCONJ(cr3, ci3, wr, wi);
  cr4 = pc[3*l1ido];
  ci4 = pc[3*l1ido+1];
  wr = LD_PS1(wa3[i - 2]);
  wi = LD_PS1(wa3[i - 1]);
  VCPLXMULCONJ(cr4, ci4, wr, wi);
  tr1 = VADD(cr2, cr4);
  tr4 = VSUB(cr4, cr2);
  tr2 = VADD(pc[0], cr3);
  tr3 = VSUB(pc[0], cr3);
  d0[0] = VADD(tr1, tr2);
  d3[0] = VSUB(tr2, tr1);
  ti1 = VADD(ci2, ci4);
  ti4 = VSUB(ci2, ci4);
  d2[0] = VADD(ti4, tr3);
  d1[0] = VSUB(tr3, ti4);
  ti2 = VADD(pc[1], ci3);
  ti3 = VSUB(pc[1], ci3);
  d0[1] = VADD(ti1, ti2);
  d3[1] = VSUB(ti1, ti2);
  d2[1] = VADD(tr4, ti3);
  d1[1] = VSUB(tr4, ti3);
}

/* the radf4 butterfly of element i = 0 of a row (radf4_rows_ps and the
   plain loop of radf4_loop_ps): c0..c3 are cc(0) of input blocks 0..3;
   o0 and o2 get ch(0) of output blocks 0 and 2, o1 and o3 ch(ido-1) of
   blocks 1 and 3. It declares a0..a3, tr1 and tr2 in the caller's block. */
#define RADF4_FIRST(c0, c1, c2, c3, o0, o1, o2, o3)                            \
  v4sf a0 = c0, a1 = c1;                                                       \
  v4sf a2 = c2, a3 = c3;                                                       \
  v4sf tr1 = VADD(a1, a3);                                                     \
  v4sf tr2 = VADD(a0, a2);                                                     \
  o1 = VSUB(a0, a2);                                                           \
  o2 = VSUB(a3, a1);                                                           \
  o0 = VADD(tr1, tr2);                                                         \
  o3 = VSUB(tr2, tr1)

/* the radb4 butterfly of element i = 0 of a row (radb4_rows_ps and the
   plain loop of radb4_loop_ps): a_ and c_ are cc(0) of input blocks 0
   and 2, b_ and d_ cc(ido-1) of blocks 3 and 1; o0..o3 get ch(0) of output
   blocks 0..3. It declares a, b, c and d in the caller's block, uses its
   constant two and sets its tr1..tr4 (radb4_loop_ps declares them for the
   whole function, and moving them into the loop changed its code with
   MSVC). */
#define RADB4_FIRST(a_, b_, c_, d_, o0, o1, o2, o3)                            \
  v4sf a = a_, b = b_;                                                         \
  v4sf c = c_, d = d_;                                                         \
  tr3 = SVMUL(two, d);                                                         \
  tr2 = VADD(a, b);                                                            \
  tr1 = VSUB(a, b);                                                            \
  tr4 = SVMUL(two, c);                                                         \
  o0 = VADD(tr2, tr3);                                                         \
  o2 = VSUB(tr2, tr3);                                                         \
  o1 = VSUB(tr1, tr4);                                                         \
  o3 = VADD(tr1, tr4)

/* the radf4 butterfly of element i = ido-1 of a row, ido even (radf4_rows_ps
   and the plain loop of radf4_loop_ps): a_ and b_ are cc(ido-1) of input
   blocks 1 and 3, c_ and d_ of blocks 0 and 2; o0 and o2 get ch(ido-1) of
   output blocks 0 and 2, o1 and o3 ch(0) of blocks 1 and 3. It declares a,
   b, c, d, ti1 and tr1 in the caller's block and uses its minus_hsqt2. */
#define RADF4_LAST(a_, b_, c_, d_, o0, o1, o2, o3)                             \
  v4sf a = a_, b = b_;                                                         \
  v4sf c = c_, d = d_;                                                         \
  v4sf ti1 = SVMUL(minus_hsqt2, VADD(a, b));                                   \
  v4sf tr1 = SVMUL(minus_hsqt2, VSUB(b, a));                                   \
  o0 = VADD(tr1, c);                                                           \
  o2 = VSUB(c, tr1);                                                           \
  o1 = VSUB(ti1, d);                                                           \
  o3 = VADD(ti1, d)

/* the radb4 butterfly of element i = ido-1 of a row, ido even (radb4_rows_ps
   and the plain loop of radb4_loop_ps): a_ and b_ are cc(0) of input blocks
   1 and 3, c_ and d_ cc(ido-1) of blocks 0 and 2; o0..o3 get ch(ido-1) of
   output blocks 0..3. It declares a, b, c and d in the caller's block, sets
   its tr1, tr2, ti1 and ti2 (as RADB4_FIRST does) and uses its
   minus_sqrt2. */
#define RADB4_LAST(a_, b_, c_, d_, o0, o1, o2, o3)                             \
  v4sf c = c_, d = d_;                                                         \
  v4sf a = a_, b = b_;                                                         \
  tr1 = VSUB(c, d);                                                            \
  tr2 = VADD(c, d);                                                            \
  ti1 = VADD(b, a);                                                            \
  ti2 = VSUB(b, a);                                                            \
  o0 = VADD(tr2, tr2);                                                         \
  o1 = SVMUL(minus_sqrt2, VSUB(ti1, tr1));                                     \
  o2 = VADD(ti2, ti2);                                                         \
  o3 = SVMUL(minus_sqrt2, VADD(ti1, tr1))

/* radf4 for an even ido, row by row. Output block j of row k is
   s_j = ch + 4*k + j*ido; s_0 and s_2 fill from the front, s_1 and s_3
   (at ic = ido - i) from the back.
   vpl 0: the stores of each butterfly as they come. vpl 4 (16-byte vectors,
   ido % 4 == 0) or 2 (32-byte vectors): each block in whole 64-byte lines,
   one line per block per two pairs (vpl 4) or per pair (vpl 2), from the
   vector carried over from the step before (the first, s_0[0], s_2[0],
   s_1[ido-1] and s_3[ido-1], from i = 0), so that the last line ends with
   the row's last element. The lines are aligned where ch is and ido is a
   multiple of vpl. */
static ALWAYS_INLINE(void) radf4_rows_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                         const float * RESTRICT wa1, const float * RESTRICT wa2,
                                         const float * RESTRICT wa3, const int pf, const int vpl)
{
  static const float minus_hsqt2 = (float)-M_SQRT1_2;  /* -sin(pi/4) = -1/sqrt(2) */
  int i, k, l1ido = l1*ido;
  for (k = 0; k < l1ido; k += ido) {
    v4sf * RESTRICT s0 = ch + 4*k, * RESTRICT s1 = s0 + ido, * RESTRICT s2 = s0 + 2*ido, * RESTRICT s3 = s0 + 3*ido;
    v4sf o[8], q[8], x0, x1, x2, x3, y0, y1, y2, y3;
    {
      /* i = 0: s0[0], s2[0], s1[ido-1], s3[ido-1] */
      RADF4_FIRST(cc[k], cc[k + l1ido], cc[k + 2*l1ido], cc[k + 3*l1ido], x0, x1, x2, x3);
    }
    if (vpl == 4) {
      /* the lines s0[i-2 .. i+1], s2[i-2 .. i+1], s1[ic-2 .. ic+1], s3[ic-2 .. ic+1]
         from the pairs i and i+2 */
      for (i = 2; i < ido - 2; i += 4) {
        int ic = ido - i;
        PF_PREFETCH(pf, s0 + i - 2, 1);
        PF_PREFETCH(pf, s2 + i - 2, 1);
        PF_PREFETCH(pf, s1 + ic - 2, -1);
        PF_PREFETCH(pf, s3 + ic - 2, -1);
        radf4_bfly_ps(cc + 1 + k + i - 2, l1ido, i, wa1, wa2, wa3, o, o + 4, o + 2, o + 6);
        radf4_bfly_ps(cc + 1 + k + i, l1ido, i + 2, wa1, wa2, wa3, q, q + 4, q + 2, q + 6);
        s0[i-2] = x0; s0[i-1] = o[0]; s0[i] = o[1]; s0[i+1] = q[0]; x0 = q[1];
        s2[i-2] = x2; s2[i-1] = o[2]; s2[i] = o[3]; s2[i+1] = q[2]; x2 = q[3];
        s1[ic-2] = q[5]; s1[ic-1] = o[4]; s1[ic] = o[5]; s1[ic+1] = x1; x1 = q[4];
        s3[ic-2] = q[7]; s3[ic-1] = o[6]; s3[ic] = o[7]; s3[ic+1] = x3; x3 = q[6];
      }
      /* the pair i = ido-2 (ic = 2), with the last elements */
      radf4_bfly_ps(cc + 1 + k + ido - 4, l1ido, ido - 2, wa1, wa2, wa3, o, o + 4, o + 2, o + 6);
    } else if (vpl == 2) {
      /* the lines s0[i-2 .. i-1], s2[i-2 .. i-1], s1[ic .. ic+1], s3[ic .. ic+1] */
      for (i = 2; i < ido; i += 2) {
        int ic = ido - i;
        PF_PREFETCH(pf, s0 + i - 2, 1);
        PF_PREFETCH(pf, s2 + i - 2, 1);
        PF_PREFETCH(pf, s1 + ic, -1);
        PF_PREFETCH(pf, s3 + ic, -1);
        radf4_bfly_ps(cc + 1 + k + i - 2, l1ido, i, wa1, wa2, wa3, o, o + 4, o + 2, o + 6);
        s0[i-2] = x0; s0[i-1] = o[0]; x0 = o[1];
        s2[i-2] = x2; s2[i-1] = o[2]; x2 = o[3];
        s1[ic] = o[5]; s1[ic+1] = x1; x1 = o[4];
        s3[ic] = o[7]; s3[ic+1] = x3; x3 = o[6];
      }
    } else {
      s0[0] = x0; s2[0] = x2; s1[ido-1] = x1; s3[ido-1] = x3;
      for (i = 2; i < ido; i += 2) {
        int ic = ido - i;
        PF_PREFETCH(pf, s0 + i - 1, 1);
        PF_PREFETCH(pf, s2 + i - 1, 1);
        PF_PREFETCH(pf, s1 + ic - 1, -1);
        PF_PREFETCH(pf, s3 + ic - 1, -1);
        radf4_bfly_ps(cc + 1 + k + i - 2, l1ido, i, wa1, wa2, wa3, o, o + 4, o + 2, o + 6);
        s0[i-1] = o[0]; s3[ic-1] = o[6]; s2[i-1] = o[2]; s1[ic-1] = o[4];
        s0[i] = o[1]; s3[ic] = o[7]; s2[i] = o[3]; s1[ic] = o[5];
      }
    }
    {
      /* i = ido-1: s0[ido-1], s2[ido-1], s1[0], s3[0] */
      RADF4_LAST(cc[ido-1 + k + l1ido], cc[ido-1 + k + 3*l1ido], cc[ido-1 + k], cc[ido-1 + k + 2*l1ido],
                 y0, y1, y2, y3);
    }
    if (vpl == 4) {
      s0[ido-4] = x0; s0[ido-3] = o[0]; s0[ido-2] = o[1]; s0[ido-1] = y0;
      s2[ido-4] = x2; s2[ido-3] = o[2]; s2[ido-2] = o[3]; s2[ido-1] = y2;
      s1[0] = y1; s1[1] = o[4]; s1[2] = o[5]; s1[3] = x1;
      s3[0] = y3; s3[1] = o[6]; s3[2] = o[7]; s3[3] = x3;
    } else if (vpl == 2) {
      s0[ido-2] = x0; s0[ido-1] = y0;
      s2[ido-2] = x2; s2[ido-1] = y2;
      s1[0] = y1; s1[1] = x1;
      s3[0] = y3; s3[1] = x3;
    } else {
      s0[ido-1] = y0; s2[ido-1] = y2; s1[0] = y1; s3[0] = y3;
    }
  }
}

/* the butterfly of radb4 for the pair (i-1, i) of row k, pc = cc - 1 + 4*k:
   d[j*ds], d[j*ds + 1] are ch(i-1), ch(i) of output block j, each stored as
   soon as it is computed (into ch, or a local block o with ds = 2) */
static ALWAYS_INLINE(void) radb4_bfly_ps(const v4sf * RESTRICT pc, int ido, int i,
                                         const float * RESTRICT wa1, const float * RESTRICT wa2,
                                         const float * RESTRICT wa3, v4sf * RESTRICT d, int ds)
{
  v4sf ci2, ci3, ci4, cr2, cr3, cr4, ti1, ti2, ti3, ti4, tr1, tr2, tr3, tr4;
  tr1 = VSUB(pc[i], pc[4*ido - i]);
  tr2 = VADD(pc[i], pc[4*ido - i]);
  ti4 = VSUB(pc[2*ido + i], pc[2*ido - i]);
  tr3 = VADD(pc[2*ido + i], pc[2*ido - i]);
  d[0] = VADD(tr2, tr3);
  cr3 = VSUB(tr2, tr3);
  ti3 = VSUB(pc[2*ido + i + 1], pc[2*ido - i + 1]);
  tr4 = VADD(pc[2*ido + i + 1], pc[2*ido - i + 1]);
  cr2 = VSUB(tr1, tr4);
  cr4 = VADD(tr1, tr4);
  ti1 = VADD(pc[i + 1], pc[4*ido - i + 1]);
  ti2 = VSUB(pc[i + 1], pc[4*ido - i + 1]);
  d[1] = VADD(ti2, ti3);
  ci3 = VSUB(ti2, ti3);
  ci2 = VADD(ti1, ti4);
  ci4 = VSUB(ti1, ti4);
  VCPLXMUL(cr2, ci2, LD_PS1(wa1[i-2]), LD_PS1(wa1[i-1]));
  d[ds] = cr2; d[ds + 1] = ci2;
  VCPLXMUL(cr3, ci3, LD_PS1(wa2[i-2]), LD_PS1(wa2[i-1]));
  d[2*ds] = cr3; d[2*ds + 1] = ci3;
  VCPLXMUL(cr4, ci4, LD_PS1(wa3[i-2]), LD_PS1(wa3[i-1]));
  d[3*ds] = cr4; d[3*ds + 1] = ci4;
}

/* radb4 for an even ido, row by row. Output block j of row k is
   s_j = ch + k + j*l1ido; all four fill from the front. vpl as for
   radf4_rows_ps: each block in whole lines, the first vector from i = 0,
   the last line ending with the row's last element. */
static ALWAYS_INLINE(void) radb4_rows_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                         const float * RESTRICT wa1, const float * RESTRICT wa2,
                                         const float * RESTRICT wa3, const int pf, const int vpl)
{
  static const float minus_sqrt2 = (float)-M_SQRT2;     /* -2*sin(pi/4) = -sqrt(2) */
  static const float two = 2.f;
  int i, k, l1ido = l1*ido;
  for (k = 0; k < l1ido; k += ido) {
    const v4sf * RESTRICT pc = cc - 1 + 4*k;
    v4sf * RESTRICT s0 = ch + k, * RESTRICT s1 = s0 + l1ido, * RESTRICT s2 = s0 + 2*l1ido, * RESTRICT s3 = s0 + 3*l1ido;
    v4sf o[8], q[8], x0, x1, x2, x3, y0, y1, y2, y3;
    {
      /* i = 0 */
      v4sf tr1, tr2, tr3, tr4;
      RADB4_FIRST(cc[4*k], cc[4*k + 4*ido-1], cc[4*k + 2*ido], cc[4*k + 2*ido-1], x0, x1, x2, x3);
    }
    if (vpl == 4) {
      for (i = 2; i < ido - 2; i += 4) {
        PF_PREFETCH(pf, s0 + i - 2, 1);
        PF_PREFETCH(pf, s1 + i - 2, 1);
        PF_PREFETCH(pf, s2 + i - 2, 1);
        PF_PREFETCH(pf, s3 + i - 2, 1);
        radb4_bfly_ps(pc, ido, i, wa1, wa2, wa3, o, 2);
        radb4_bfly_ps(pc, ido, i + 2, wa1, wa2, wa3, q, 2);
        s0[i-2] = x0; s0[i-1] = o[0]; s0[i] = o[1]; s0[i+1] = q[0]; x0 = q[1];
        s1[i-2] = x1; s1[i-1] = o[2]; s1[i] = o[3]; s1[i+1] = q[2]; x1 = q[3];
        s2[i-2] = x2; s2[i-1] = o[4]; s2[i] = o[5]; s2[i+1] = q[4]; x2 = q[5];
        s3[i-2] = x3; s3[i-1] = o[6]; s3[i] = o[7]; s3[i+1] = q[6]; x3 = q[7];
      }
      radb4_bfly_ps(pc, ido, ido - 2, wa1, wa2, wa3, o, 2);
    } else if (vpl == 2) {
      for (i = 2; i < ido; i += 2) {
        PF_PREFETCH(pf, s0 + i - 2, 1);
        PF_PREFETCH(pf, s1 + i - 2, 1);
        PF_PREFETCH(pf, s2 + i - 2, 1);
        PF_PREFETCH(pf, s3 + i - 2, 1);
        radb4_bfly_ps(pc, ido, i, wa1, wa2, wa3, o, 2);
        s0[i-2] = x0; s0[i-1] = o[0]; x0 = o[1];
        s1[i-2] = x1; s1[i-1] = o[2]; x1 = o[3];
        s2[i-2] = x2; s2[i-1] = o[4]; x2 = o[5];
        s3[i-2] = x3; s3[i-1] = o[6]; x3 = o[7];
      }
    } else {
      s0[0] = x0; s1[0] = x1; s2[0] = x2; s3[0] = x3;
      for (i = 2; i < ido; i += 2) {
        PF_PREFETCH(pf, s0 + i - 1, 1);
        PF_PREFETCH(pf, s1 + i - 1, 1);
        PF_PREFETCH(pf, s2 + i - 1, 1);
        PF_PREFETCH(pf, s3 + i - 1, 1);
        radb4_bfly_ps(pc, ido, i, wa1, wa2, wa3, o, 2);
        s0[i-1] = o[0]; s0[i] = o[1];
        s1[i-1] = o[2]; s1[i] = o[3];
        s2[i-1] = o[4]; s2[i] = o[5];
        s3[i-1] = o[6]; s3[i] = o[7];
      }
    }
    {
      /* i = ido-1 */
      int i0 = 4*k + ido;
      v4sf tr1, tr2, ti1, ti2;
      RADB4_LAST(cc[i0+0], cc[i0 + 2*ido+0], cc[i0-1], cc[i0 + 2*ido-1], y0, y1, y2, y3);
    }
    if (vpl == 4) {
      s0[ido-4] = x0; s0[ido-3] = o[0]; s0[ido-2] = o[1]; s0[ido-1] = y0;
      s1[ido-4] = x1; s1[ido-3] = o[2]; s1[ido-2] = o[3]; s1[ido-1] = y1;
      s2[ido-4] = x2; s2[ido-3] = o[4]; s2[ido-2] = o[5]; s2[ido-1] = y2;
      s3[ido-4] = x3; s3[ido-3] = o[6]; s3[ido-2] = o[7]; s3[ido-1] = y3;
    } else if (vpl == 2) {
      s0[ido-2] = x0; s0[ido-1] = y0;
      s1[ido-2] = x1; s1[ido-1] = y1;
      s2[ido-2] = x2; s2[ido-1] = y2;
      s3[ido-2] = x3; s3[ido-1] = y3;
    } else {
      s0[ido-1] = y0; s1[ido-1] = y1; s2[ido-1] = y2; s3[ido-1] = y3;
    }
  }
}

#if PF_WIDE
/* radb4_loop_ps for an even ido > 2 and an even l1: rows k and k+1 at a time,
   the pairs (i-1, i) of both in each register (see PF_WIDE), the first and
   the last element of each row four-lane, with RADB4_FIRST and RADB4_LAST as
   radb4_rows_ps does them. Row k+1 lies 4*ido vectors after row k in cc and
   ido after it in ch. */
static ALWAYS_INLINE(void) radb4_rows2_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                          const float * RESTRICT wa1, const float * RESTRICT wa2,
                                          const float * RESTRICT wa3, const int pf)
{
  static const float minus_sqrt2 = (float)-M_SQRT2;     /* -2*sin(pi/4) = -sqrt(2) */
  static const float two = 2.f;
  const float fsign = +1; /* YCPLXMUL_FSIGN as VCPLXMUL with the twiddles as they are */
  int i, k, r, l1ido = l1*ido;
  for (k = 0; k < l1ido; k += 2*ido) {
    /* radb4_bfly_ps reads pc[i], pc[2*ido + i] (from the front) and
       pc[4*ido - i], pc[2*ido - i] (from the back), pc = cc - 1 + 4*k */
    const v4sf *pc = cc - 1 + 4*k;
    const v4sf *fa = pc + 2, *fb = pc + 2*ido + 2, *rc = pc + 4*ido - 2, *rd = pc + 2*ido - 2;
    /* output block j of row k at ch + k + j*l1ido, of row k+1 at + ido; i - 1 = 1 */
    v4sf *o0 = ch + k + 1, *o1 = o0 + l1ido, *o2 = o0 + 2*l1ido, *o3 = o0 + 3*l1ido;
    for (r = 0; r < 2; ++r) {
      const v4sf *p = cc + 4*(k + r*ido);
      v4sf *o = ch + k + r*ido;
      v4sf tr1, tr2, tr3, tr4;
      RADB4_FIRST(p[0], p[4*ido-1], p[2*ido], p[2*ido-1], o[0], o[l1ido], o[2*l1ido], o[3*l1ido]);
    }
    for (i = 2; i < ido; i += 2, fa += 2, fb += 2, rc -= 2, rd -= 2, o0 += 2, o1 += 2, o2 += 2, o3 += 2) {
      v8sf a0, a1, b0, b1, c0, c1, d0, d1, wr, wi;
      v8sf ci2, ci3, ci4, cr2, cr3, cr4, ti1, ti2, ti3, ti4, tr1, tr2, tr3, tr4;
      PF_PREFETCH(pf, o0, 1);
      PF_PREFETCH(pf, o0 + ido, 1);
      PF_PREFETCH(pf, o1, 1);
      PF_PREFETCH(pf, o1 + ido, 1);
      PF_PREFETCH(pf, o2, 1);
      PF_PREFETCH(pf, o2 + ido, 1);
      PF_PREFETCH(pf, o3, 1);
      PF_PREFETCH(pf, o3 + ido, 1);
      a0 = yload2(fa, fa + 4*ido); a1 = yload2(fa + 1, fa + 4*ido + 1);
      b0 = yload2(fb, fb + 4*ido); b1 = yload2(fb + 1, fb + 4*ido + 1);
      c0 = yload2(rc, rc + 4*ido); c1 = yload2(rc + 1, rc + 4*ido + 1);
      d0 = yload2(rd, rd + 4*ido); d1 = yload2(rd + 1, rd + 4*ido + 1);
      /* radb4_bfly_ps */
      tr1 = YSUB(a0, c0);
      tr2 = YADD(a0, c0);
      ti4 = YSUB(b0, d0);
      tr3 = YADD(b0, d0);
      ystore2(o0, o0 + ido, YADD(tr2, tr3));
      cr3 = YSUB(tr2, tr3);
      ti3 = YSUB(b1, d1);
      tr4 = YADD(b1, d1);
      cr2 = YSUB(tr1, tr4);
      cr4 = YADD(tr1, tr4);
      ti1 = YADD(a1, c1);
      ti2 = YSUB(a1, c1);
      ystore2(o0 + 1, o0 + ido + 1, YADD(ti2, ti3));
      ci3 = YSUB(ti2, ti3);
      ci2 = YADD(ti1, ti4);
      ci4 = YSUB(ti1, ti4);
      wr = YSET1(wa1 + i - 2); wi = YSET1(wa1 + i - 1);
      YCPLXMUL_FSIGN(cr2, ci2, wr, wi);
      ystore2(o1, o1 + ido, cr2);
      ystore2(o1 + 1, o1 + ido + 1, ci2);
      wr = YSET1(wa2 + i - 2); wi = YSET1(wa2 + i - 1);
      YCPLXMUL_FSIGN(cr3, ci3, wr, wi);
      ystore2(o2, o2 + ido, cr3);
      ystore2(o2 + 1, o2 + ido + 1, ci3);
      wr = YSET1(wa3 + i - 2); wi = YSET1(wa3 + i - 1);
      YCPLXMUL_FSIGN(cr4, ci4, wr, wi);
      ystore2(o3, o3 + ido, cr4);
      ystore2(o3 + 1, o3 + ido + 1, ci4);
      Y_KEEP(fa); Y_KEEP(fb); Y_KEEP(rc); Y_KEEP(rd);
      Y_KEEP(o0); Y_KEEP(o1); Y_KEEP(o2); Y_KEEP(o3);
    }
    for (r = 0; r < 2; ++r) {
      int i0 = 4*(k + r*ido) + ido;
      v4sf *o = ch + k + r*ido;
      v4sf tr1, tr2, ti1, ti2;
      RADB4_LAST(cc[i0+0], cc[i0 + 2*ido+0], cc[i0-1], cc[i0 + 2*ido-1],
                 o[ido-1], o[ido-1 + l1ido], o[ido-1 + 2*l1ido], o[ido-1 + 3*l1ido]);
    }
  }
}
#endif

/* The butterflies of radf4_loop_ps read from pc = cc + 1 + k + i - 2. MSVC
   computes that address afresh from i at every step (on arm64 three integer
   adds a load, 3% of a small real transform on the Cobalt 100), so for it pc
   steps by 2; GCC and clang keep the code they were measured with (even an
   unused pc changes their register allocation). */
#if defined(_MSC_VER) && !defined(__clang__)
#  define RADF4_PC_STEP
#  define RADF4_PC(k, i) pc
#else
#  define RADF4_PC(k, i) (cc + 1 + (k) + (i) - 2)
#endif

#if PF_WIDE
/* radf4_loop_ps for an even ido > 2 and an even l1: rows k and k+1 at a time,
   the pairs (i-1, i) of both in each register (see PF_WIDE), the first and
   the last element of each row four-lane, with RADF4_FIRST and RADF4_LAST as
   radf4_rows_ps does them. Row k+1 lies ido vectors after row k in cc and
   4*ido after it in ch. */
static ALWAYS_INLINE(void) radf4_rows2_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                          const float * RESTRICT wa1, const float * RESTRICT wa2,
                                          const float * RESTRICT wa3, const int pf)
{
  static const float minus_hsqt2 = (float)-M_SQRT1_2;  /* -sin(pi/4) = -1/sqrt(2) */
  int i, k, r, l1ido = l1*ido;
  for (k = 0; k < l1ido; k += 2*ido) {
    /* output block j of row k at s + j*ido, of row k+1 at s + (j+4)*ido */
    v4sf * RESTRICT s = ch + 4*k;
    const v4sf *b0 = cc + 1 + k, *b2 = b0 + 2*l1ido; /* input blocks 0, 1 at b0, b0 + l1ido; 2, 3 at b2, b2 + l1ido */
    v4sf *f0 = s + 1, *f2 = s + 2*ido + 1;           /* blocks 0 and 2 at i-1 */
    v4sf *r1 = s + 2*ido - 3, *r3 = s + 4*ido - 3;   /* blocks 1 and 3 at ic-1, ic = ido - i */
    for (r = 0; r < 2; ++r) {
      const v4sf *p = cc + k + r*ido; /* not c: RADF4_LAST declares one */
      v4sf *o = s + 4*r*ido;
      RADF4_FIRST(p[0], p[l1ido], p[2*l1ido], p[3*l1ido], o[0], o[2*ido-1], o[2*ido], o[4*ido-1]);
    }
    for (i = 2; i < ido; i += 2, b0 += 2, b2 += 2, f0 += 2, f2 += 2, r1 -= 2, r3 -= 2) {
      v8sf wr, wi, xr0, xi0, cr2, ci2, cr3, ci3, cr4, ci4, tr1, ti1, tr2, ti2, tr3, ti3, tr4, ti4;
      PF_PREFETCH(pf, f0, 1);
      PF_PREFETCH(pf, f0 + 4*ido, 1);
      PF_PREFETCH(pf, f2, 1);
      PF_PREFETCH(pf, f2 + 4*ido, 1);
      PF_PREFETCH(pf, r1, -1);
      PF_PREFETCH(pf, r1 + 4*ido, -1);
      PF_PREFETCH(pf, r3, -1);
      PF_PREFETCH(pf, r3 + 4*ido, -1);
      /* radf4_bfly_ps */
      cr2 = yload2(b0 + l1ido, b0 + l1ido + ido);
      ci2 = yload2(b0 + l1ido + 1, b0 + l1ido + ido + 1);
      wr = YSET1(wa1 + i - 2); wi = YSET1(wa1 + i - 1);
      YCPLXMULCONJ(cr2, ci2, wr, wi);
      cr3 = yload2(b2, b2 + ido);
      ci3 = yload2(b2 + 1, b2 + ido + 1);
      wr = YSET1(wa2 + i - 2); wi = YSET1(wa2 + i - 1);
      YCPLXMULCONJ(cr3, ci3, wr, wi);
      cr4 = yload2(b2 + l1ido, b2 + l1ido + ido);
      ci4 = yload2(b2 + l1ido + 1, b2 + l1ido + ido + 1);
      wr = YSET1(wa3 + i - 2); wi = YSET1(wa3 + i - 1);
      YCPLXMULCONJ(cr4, ci4, wr, wi);
      xr0 = yload2(b0, b0 + ido);
      xi0 = yload2(b0 + 1, b0 + ido + 1);
      tr1 = YADD(cr2, cr4);
      tr4 = YSUB(cr4, cr2);
      tr2 = YADD(xr0, cr3);
      tr3 = YSUB(xr0, cr3);
      ystore2(f0, f0 + 4*ido, YADD(tr1, tr2));
      ystore2(r3, r3 + 4*ido, YSUB(tr2, tr1));
      ti1 = YADD(ci2, ci4);
      ti4 = YSUB(ci2, ci4);
      ystore2(f2, f2 + 4*ido, YADD(ti4, tr3));
      ystore2(r1, r1 + 4*ido, YSUB(tr3, ti4));
      ti2 = YADD(xi0, ci3);
      ti3 = YSUB(xi0, ci3);
      ystore2(f0 + 1, f0 + 4*ido + 1, YADD(ti1, ti2));
      ystore2(r3 + 1, r3 + 4*ido + 1, YSUB(ti1, ti2));
      ystore2(f2 + 1, f2 + 4*ido + 1, YADD(tr4, ti3));
      ystore2(r1 + 1, r1 + 4*ido + 1, YSUB(tr4, ti3));
      Y_KEEP(b0); Y_KEEP(b2);
      Y_KEEP(f0); Y_KEEP(f2); Y_KEEP(r1); Y_KEEP(r3);
    }
    for (r = 0; r < 2; ++r) {
      const v4sf *p = cc + k + r*ido;
      v4sf *o = s + 4*r*ido;
      RADF4_LAST(p[ido-1 + l1ido], p[ido-1 + 3*l1ido], p[ido-1], p[ido-1 + 2*l1ido],
                 o[ido-1], o[ido], o[3*ido-1], o[3*ido]);
    }
  }
}
#endif

#if PF_WIDE && defined(_MSC_VER) && !defined(__clang__)
/* MSVC: out of line, as passf4_rows2_out */
static NEVER_INLINE(void) radf4_rows2_out(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                          const float * RESTRICT wa1, const float * RESTRICT wa2,
                                          const float * RESTRICT wa3, int pf) {
  if (pf & PF_ALL) radf4_rows2_ps(ido, l1, cc, ch, wa1, wa2, wa3, PF_ALL);
  else radf4_rows2_ps(ido, l1, cc, ch, wa1, wa2, wa3, 0);
}
static NEVER_INLINE(void) radb4_rows2_out(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                          const float * RESTRICT wa1, const float * RESTRICT wa2,
                                          const float * RESTRICT wa3, int pf) {
  if (pf & PF_ALL) radb4_rows2_ps(ido, l1, cc, ch, wa1, wa2, wa3, PF_ALL);
  else radb4_rows2_ps(ido, l1, cc, ch, wa1, wa2, wa3, 0);
}
#  define RADF4_ROWS2 radf4_rows2_out
#  define RADB4_ROWS2 radb4_rows2_out
#else
#  define RADF4_ROWS2 radf4_rows2_ps
#  define RADB4_ROWS2 radb4_rows2_ps
#endif

static ALWAYS_INLINE(void) radf4_loop_ps(int ido, int l1, const v4sf *RESTRICT cc, v4sf * RESTRICT ch,
                                   const float * RESTRICT wa1, const float * RESTRICT wa2, const float * RESTRICT wa3,
                                   const int pf)
{
  static const float minus_hsqt2 = (float)-M_SQRT1_2;  /* -sin(pi/4) = -1/sqrt(2) */
  int i, k, l1ido = l1*ido;
#if PF_WIDE
  if (PFFFT_WIDE_REAL_ROWS && (pf & PF_ROWS) && ido % 2 == 0 && ido > 2 && l1 % 2 == 0) {
    RADF4_ROWS2(ido, l1, cc, ch, wa1, wa2, wa3, pf);
    return;
  }
#endif
  if (ido % 2 == 0 && (pf & PF_LINES)) {
    if (sizeof(v4sf) == 16 && ido % 4 == 0) radf4_rows_ps(ido, l1, cc, ch, wa1, wa2, wa3, pf, 4);
    else if (sizeof(v4sf) == 32) radf4_rows_ps(ido, l1, cc, ch, wa1, wa2, wa3, pf, 2);
    else radf4_rows_ps(ido, l1, cc, ch, wa1, wa2, wa3, pf, 0);
    return;
  }
  if (RADIX4_ROWS(ido, l1)) {
    radf4_rows_ps(ido, l1, cc, ch, wa1, wa2, wa3, pf, 0);
    return;
  }
  {
    const v4sf *RESTRICT cc_ = cc, * RESTRICT cc_end = cc + l1ido;
    v4sf * RESTRICT ch_ = ch;
    while (cc < cc_end) {
      /* this loop represents between 25% and 40% of total radf4_ps cost ! */
      RADF4_FIRST(cc[0], cc[l1ido], cc[2*l1ido], cc[3*l1ido],
                  ch[0], ch[2*ido-1], ch[2*ido], ch[4*ido-1]);
      cc += ido; ch += 4*ido;
    }
    cc = cc_; ch = ch_;
  }
  if (ido < 2) return;
  if (ido == 3) {
    /* Fast path: inner loop executes exactly once with i=2, ic=ido-i=1 */
    /* 3, not ido: MSVC would compute the offsets from ido at every step */
    for (k = 0; k < l1ido; k += 3) {
      radf4_bfly_ps(cc + 1 + k, l1ido, 2, wa1, wa2, wa3,
                    ch + 1 + 4*k, ch + 4*k + 3, ch + 1 + 4*k + 6, ch + 4*k + 9);
    }
    return;
  }
  if (ido != 2) {
    for (k = 0; k < l1ido; k += ido) {
#ifdef RADF4_PC_STEP
      const v4sf * RESTRICT pc = cc + 1 + k;
      for (i=2; i<ido; i += 2, pc += 2) {
#else
      for (i=2; i<ido; i += 2) {
#endif
        int ic = ido - i;
        PF_PREFETCH(pf, ch + i - 1 + 4*k, 1);
        PF_PREFETCH(pf, ch + i - 1 + 4*k + 2*ido, 1);
        PF_PREFETCH(pf, ch + ic - 1 + 4*k + 1*ido, -1);
        PF_PREFETCH(pf, ch + ic - 1 + 4*k + 3*ido, -1);
        radf4_bfly_ps(RADF4_PC(k, i), l1ido, i, wa1, wa2, wa3, ch + i - 1 + 4*k,
                      ch + ic - 1 + 4*k + 1*ido, ch + i - 1 + 4*k + 2*ido, ch + ic - 1 + 4*k + 3*ido);
      }
    }
    if (ido % 2 == 1) return;
  }
  for (k=0; k<l1ido; k += ido) {
    RADF4_LAST(cc[ido-1 + k + l1ido], cc[ido-1 + k + 3*l1ido], cc[ido-1 + k], cc[ido-1 + k + 2*l1ido],
               ch[ido-1 + 4*k], ch[4*k + 1*ido], ch[ido-1 + 4*k + 2*ido], ch[4*k + 3*ido]);
  }
}

static NEVER_INLINE(void) radf4_ps(int ido, int l1, const v4sf *RESTRICT cc, v4sf * RESTRICT ch,
                                   const float * RESTRICT wa1, const float * RESTRICT wa2, const float * RESTRICT wa3) {
  radf4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, 0);
} /* radf4 */
#if PF_ON
static NEVER_INLINE(void) radf4_pf_ps(int ido, int l1, const v4sf *RESTRICT cc, v4sf * RESTRICT ch,
                                      const float * RESTRICT wa1, const float * RESTRICT wa2, const float * RESTRICT wa3) {
  radf4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, PF_ALL);
}
#endif
#if LN_ON
static NEVER_INLINE(void) radf4_ln_ps(int ido, int l1, const v4sf *RESTRICT cc, v4sf * RESTRICT ch,
                                      const float * RESTRICT wa1, const float * RESTRICT wa2, const float * RESTRICT wa3) {
  radf4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, PF_LINES);
}
#endif
#if PF_ON && LN_ON
static NEVER_INLINE(void) radf4_pfln_ps(int ido, int l1, const v4sf *RESTRICT cc, v4sf * RESTRICT ch,
                                        const float * RESTRICT wa1, const float * RESTRICT wa2, const float * RESTRICT wa3) {
  radf4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, PF_ALL | PF_LINES);
}
#endif
#if PF_WIDE && PFFFT_WIDE_REAL_ROWS
/* the row kernels (PF_ROWS), with and without the prefetches */
static NEVER_INLINE(void) radf4_rw_ps(int ido, int l1, const v4sf *RESTRICT cc, v4sf * RESTRICT ch,
                                      const float * RESTRICT wa1, const float * RESTRICT wa2, const float * RESTRICT wa3) {
  radf4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, PF_ROWS);
}
#  if PF_ON
static NEVER_INLINE(void) radf4_pfrw_ps(int ido, int l1, const v4sf *RESTRICT cc, v4sf * RESTRICT ch,
                                        const float * RESTRICT wa1, const float * RESTRICT wa2, const float * RESTRICT wa3) {
  radf4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, PF_ALL | PF_ROWS);
}
#  endif
#endif


static ALWAYS_INLINE(void) radb4_loop_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                   const float * RESTRICT wa1, const float * RESTRICT wa2, const float *RESTRICT wa3,
                                   const int pf)
{
  static const float minus_sqrt2 = (float)-M_SQRT2;     /* -2*sin(pi/4) = -sqrt(2) */
  static const float two = 2.f;
  int i, k, l1ido = l1*ido;
  v4sf ti1, ti2, tr1, tr2, tr3, tr4;
#if PF_WIDE
  if (PFFFT_WIDE_REAL_ROWS && (pf & PF_ROWS) && ido % 2 == 0 && ido > 2 && l1 % 2 == 0) {
    RADB4_ROWS2(ido, l1, cc, ch, wa1, wa2, wa3, pf);
    return;
  }
#endif
  if (ido % 2 == 0 && (pf & PF_LINES)) {
    if (sizeof(v4sf) == 16 && ido % 4 == 0) radb4_rows_ps(ido, l1, cc, ch, wa1, wa2, wa3, pf, 4);
    else if (sizeof(v4sf) == 32) radb4_rows_ps(ido, l1, cc, ch, wa1, wa2, wa3, pf, 2);
    else radb4_rows_ps(ido, l1, cc, ch, wa1, wa2, wa3, pf, 0);
    return;
  }
  if (RADIX4_ROWS(ido, l1)) {
    radb4_rows_ps(ido, l1, cc, ch, wa1, wa2, wa3, pf, 0);
    return;
  }
  {
    const v4sf *RESTRICT cc_ = cc, * RESTRICT ch_end = ch + l1ido;
    v4sf *ch_ = ch;
    while (ch < ch_end) {
      RADB4_FIRST(cc[0], cc[4*ido-1], cc[2*ido], cc[2*ido-1],
                  ch[0*l1ido], ch[1*l1ido], ch[2*l1ido], ch[3*l1ido]);
      cc += 4*ido; ch += ido;
    }
    cc = cc_; ch = ch_;
  }
  if (ido < 2) return;
  if (ido == 3) {
    /* Fast path: inner loop executes exactly once with i=2, ic=ido-i=1 */
    /* 3, not ido: MSVC would compute the offsets from ido at every step */
    for (k = 0; k < l1ido; k += 3) {
      radb4_bfly_ps(cc - 1 + 4*k, 3, 2, wa1, wa2, wa3, ch + k + 1, l1ido);
    }
    return;
  }
  if (ido != 2) {
    for (k = 0; k < l1ido; k += ido) {
      const v4sf * RESTRICT pc = (v4sf*)(cc - 1 + 4*k);
      v4sf * RESTRICT ph = (v4sf*)(ch + k + 1);
      for (i = 2; i < ido; i += 2, ph += 2) {
        PF_PREFETCH(pf, ph, 1);
        PF_PREFETCH(pf, ph + l1ido, 1);
        PF_PREFETCH(pf, ph + 2*l1ido, 1);
        PF_PREFETCH(pf, ph + 3*l1ido, 1);
        radb4_bfly_ps(pc, ido, i, wa1, wa2, wa3, ph, l1ido);
      }
    }
    if (ido % 2 == 1) return;
  }
  for (k=0; k < l1ido; k+=ido) {
    int i0 = 4*k + ido;
    RADB4_LAST(cc[i0+0], cc[i0 + 2*ido+0], cc[i0-1], cc[i0 + 2*ido-1],
               ch[ido-1 + k + 0*l1ido], ch[ido-1 + k + 1*l1ido], ch[ido-1 + k + 2*l1ido], ch[ido-1 + k + 3*l1ido]);
  }
}

static NEVER_INLINE(void) radb4_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                   const float * RESTRICT wa1, const float * RESTRICT wa2, const float *RESTRICT wa3) {
  radb4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, 0);
} /* radb4 */
#if PF_ON
static NEVER_INLINE(void) radb4_pf_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                      const float * RESTRICT wa1, const float * RESTRICT wa2, const float *RESTRICT wa3) {
  radb4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, PF_ALL);
}
#endif
#if LN_ON
static NEVER_INLINE(void) radb4_ln_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                      const float * RESTRICT wa1, const float * RESTRICT wa2, const float *RESTRICT wa3) {
  radb4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, PF_LINES);
}
#endif
#if PF_ON && LN_ON
static NEVER_INLINE(void) radb4_pfln_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                        const float * RESTRICT wa1, const float * RESTRICT wa2, const float *RESTRICT wa3) {
  radb4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, PF_ALL | PF_LINES);
}
#endif
#if PF_WIDE && PFFFT_WIDE_REAL_ROWS
/* the row kernels (PF_ROWS), with and without the prefetches */
static NEVER_INLINE(void) radb4_rw_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                      const float * RESTRICT wa1, const float * RESTRICT wa2, const float *RESTRICT wa3) {
  radb4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, PF_ROWS);
}
#  if PF_ON
static NEVER_INLINE(void) radb4_pfrw_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                        const float * RESTRICT wa1, const float * RESTRICT wa2, const float *RESTRICT wa3) {
  radb4_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, PF_ALL | PF_ROWS);
}
#  endif
#endif

/* the i-loop of radf5_loop_ps over all k; with even (ido even), each k
   ends with its Nyquist terms, while its blocks are still in cache.
   even is a constant, as pf is, so the odd-ido loop compiles as if
   the tail were not there. */
static ALWAYS_INLINE(void) radf5_rows_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                       const float *wa1, const float *wa2,
                                       const float *wa3, const float *wa4,
                                       const int pf, const int even)
{
  static const float tr11 = (float)0.30901699437494742410;   /* cos(2*pi/5) = (sqrt(5)-1)/4 */
  static const float ti11 = (float)0.95105651629515357212;   /* sin(2*pi/5) */
  static const float tr12 = (float)-0.80901699437494742410;  /* cos(4*pi/5) = -(sqrt(5)+1)/4 */
  static const float ti12 = (float)0.58778525229247312917;   /* sin(4*pi/5) */
  static const float minus_ti11 = (float)-0.95105651629515357212;

  /* System generated locals */
  int cc_offset, ch_offset;

  /* Local variables */
  int i, k, ic;
  v4sf ci2, di2, ci4, ci5, di3, di4, di5, ci3, cr2, cr3, dr2, dr3, dr4, dr5,
    cr5, cr4, ti2, ti3, ti5, ti4, tr2, tr3, tr4, tr5;
  int idp2;


#define cc_ref(a_1,a_2,a_3) cc[((a_3)*l1 + (a_2))*ido + a_1]
#define ch_ref(a_1,a_2,a_3) ch[((a_3)*5 + (a_2))*ido + a_1]

  /* Parameter adjustments */
  ch_offset = 1 + ido * 6;
  ch -= ch_offset;
  cc_offset = 1 + ido * (1 + l1);
  cc -= cc_offset;

  idp2 = ido + 2;
  for (k = 1; k <= l1; ++k) {
    for (i = 3; i <= ido; i += 2) {
      ic = idp2 - i;
      PF_PREFETCH(pf, &ch_ref(i - 1, 1, k), 1);
      PF_PREFETCH(pf, &ch_ref(i - 1, 3, k), 1);
      PF_PREFETCH(pf, &ch_ref(i - 1, 5, k), 1);
      PF_PREFETCH(pf, &ch_ref(ic - 1, 2, k), -1);
      PF_PREFETCH(pf, &ch_ref(ic - 1, 4, k), -1);
      dr2 = LD_PS1(wa1[i-3]); di2 = LD_PS1(wa1[i-2]);
      dr3 = LD_PS1(wa2[i-3]); di3 = LD_PS1(wa2[i-2]);
      dr4 = LD_PS1(wa3[i-3]); di4 = LD_PS1(wa3[i-2]);
      dr5 = LD_PS1(wa4[i-3]); di5 = LD_PS1(wa4[i-2]);
      VCPLXMULCONJ(dr2, di2, cc_ref(i-1, k, 2), cc_ref(i, k, 2));
      VCPLXMULCONJ(dr3, di3, cc_ref(i-1, k, 3), cc_ref(i, k, 3));
      VCPLXMULCONJ(dr4, di4, cc_ref(i-1, k, 4), cc_ref(i, k, 4));
      VCPLXMULCONJ(dr5, di5, cc_ref(i-1, k, 5), cc_ref(i, k, 5));
      cr2 = VADD(dr2, dr5);
      ci5 = VSUB(dr5, dr2);
      cr5 = VSUB(di2, di5);
      ci2 = VADD(di2, di5);
      cr3 = VADD(dr3, dr4);
      ci4 = VSUB(dr4, dr3);
      cr4 = VSUB(di3, di4);
      ci3 = VADD(di3, di4);
      ch_ref(i - 1, 1, k) = VADD(cc_ref(i - 1, k, 1), VADD(cr2, cr3));
      ch_ref(i, 1, k) = VSUB(cc_ref(i, k, 1), VADD(ci2, ci3));
      tr2 = VADD(cc_ref(i - 1, k, 1), SVMADD(tr11, cr2, SVMUL(tr12, cr3)));
      ti2 = VSUB(cc_ref(i, k, 1), SVMADD(tr11, ci2, SVMUL(tr12, ci3)));
      tr3 = VADD(cc_ref(i - 1, k, 1), SVMADD(tr12, cr2, SVMUL(tr11, cr3)));
      ti3 = VSUB(cc_ref(i, k, 1), SVMADD(tr12, ci2, SVMUL(tr11, ci3)));
      tr5 = SVMADD(ti11, cr5, SVMUL(ti12, cr4));
      ti5 = SVMADD(ti11, ci5, SVMUL(ti12, ci4));
      tr4 = SVMSUB(ti11, cr4, SVMUL(ti12, cr5));
      ti4 = SVMSUB(ti11, ci4, SVMUL(ti12, ci5));
      ch_ref(i - 1, 3, k) = VSUB(tr2, tr5);
      ch_ref(ic - 1, 2, k) = VADD(tr2, tr5);
      ch_ref(i, 3, k) = VADD(ti2, ti5);
      ch_ref(ic, 2, k) = VSUB(ti5, ti2);
      ch_ref(i - 1, 5, k) = VSUB(tr3, tr4);
      ch_ref(ic - 1, 4, k) = VADD(tr3, tr4);
      ch_ref(i, 5, k) = VADD(ti3, ti4);
      ch_ref(ic, 4, k) = VSUB(ti4, ti3);
    }
    if (even) {
      /* the Nyquist terms x_j (see above radf3_loop_ps): with
         W = exp(-i*pi/5), X0 = sum_j x_j W^j and X1 = sum_j x_j W^(3j) are
           Re X0 = x0 - cos(pi/5) (x4 - x1) + cos(2*pi/5) (x2 - x3),
           Im X0 = -sin(pi/5) (x1 + x4) - sin(2*pi/5) (x2 + x3),
           Re X1 = x0 + cos(2*pi/5) (x4 - x1) - cos(pi/5) (x2 - x3),
           Im X1 = sin(pi/5) (x2 + x3) - sin(2*pi/5) (x1 + x4),
         and X2 = x0 - x1 + x2 - x3 + x4. cos(pi/5) = -tr12, sin(pi/5) = ti12. */
      v4sf x0 = cc_ref(ido, k, 1);
      v4sf a = VSUB(cc_ref(ido, k, 5), cc_ref(ido, k, 2));   /* x4 - x1 */
      v4sf b = VSUB(cc_ref(ido, k, 3), cc_ref(ido, k, 4));   /* x2 - x3 */
      v4sf c = VADD(cc_ref(ido, k, 2), cc_ref(ido, k, 5));   /* x1 + x4 */
      v4sf d = VADD(cc_ref(ido, k, 3), cc_ref(ido, k, 4));   /* x2 + x3 */
      ch_ref(ido, 1, k) = VADD(x0, SVMADD(tr12, a, SVMUL(tr11, b)));
      ch_ref(1, 2, k) = SVMSUB(ti12, c, SVMUL(minus_ti11, d));
      ch_ref(ido, 3, k) = VADD(x0, SVMADD(tr11, a, SVMUL(tr12, b)));
      ch_ref(1, 4, k) = SVMSUB(ti11, c, SVMUL(ti12, d));
      ch_ref(ido, 5, k) = VADD(x0, VADD(a, b));
    }
  }
#undef cc_ref
#undef ch_ref
}

static ALWAYS_INLINE(void) radf5_loop_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                     const float *wa1, const float *wa2, const float *wa3, const float *wa4,
                     const int pf)
{
  static const float tr11 = (float)0.30901699437494742410;   /* cos(2*pi/5) = (sqrt(5)-1)/4 */
  static const float ti11 = (float)0.95105651629515357212;   /* sin(2*pi/5) */
  static const float tr12 = (float)-0.80901699437494742410;  /* cos(4*pi/5) = -(sqrt(5)+1)/4 */
  static const float ti12 = (float)0.58778525229247312917;   /* sin(4*pi/5) */

  /* System generated locals */
  int cc_offset, ch_offset;

  /* Local variables */
  int k;
  v4sf ci4, ci5, cr2, cr3;


#define cc_ref(a_1,a_2,a_3) cc[((a_3)*l1 + (a_2))*ido + a_1]
#define ch_ref(a_1,a_2,a_3) ch[((a_3)*5 + (a_2))*ido + a_1]

  /* Parameter adjustments */
  ch_offset = 1 + ido * 6;
  ch -= ch_offset;
  cc_offset = 1 + ido * (1 + l1);
  cc -= cc_offset;

  /* Function Body */
  for (k = 1; k <= l1; ++k) {
    cr2 = VADD(cc_ref(1, k, 5), cc_ref(1, k, 2));
    ci5 = VSUB(cc_ref(1, k, 5), cc_ref(1, k, 2));
    cr3 = VADD(cc_ref(1, k, 4), cc_ref(1, k, 3));
    ci4 = VSUB(cc_ref(1, k, 4), cc_ref(1, k, 3));
    ch_ref(1, 1, k) = VADD(cc_ref(1, k, 1), VADD(cr2, cr3));
    ch_ref(ido, 2, k) = VADD(cc_ref(1, k, 1), SVMADD(tr11, cr2, SVMUL(tr12, cr3)));
    ch_ref(1, 3, k) = SVMADD(ti11, ci5, SVMUL(ti12, ci4));
    ch_ref(ido, 4, k) = VADD(cc_ref(1, k, 1), SVMADD(tr12, cr2, SVMUL(tr11, cr3)));
    ch_ref(1, 5, k) = SVMSUB(ti11, ci4, SVMUL(ti12, ci5));
    /* printf("pffft: radf5, k=%d ch_ref=%f, ci4=%f\n", k, ch_ref(1, 5, k), ci4); */
  }
  if (ido == 1) {
    return;
  }
  if (ido & 1) {
    radf5_rows_ps(ido, l1, cc + cc_offset, ch + ch_offset, wa1, wa2, wa3, wa4, pf, 0);
  } else {
    radf5_rows_ps(ido, l1, cc + cc_offset, ch + ch_offset, wa1, wa2, wa3, wa4, pf, 1);
  }
#undef cc_ref
#undef ch_ref
}

static NEVER_INLINE(void) radf5_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                     const float *wa1, const float *wa2, const float *wa3, const float *wa4) {
  radf5_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, wa4, 0);
} /* radf5 */
#if PF_ON
static NEVER_INLINE(void) radf5_pf_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                     const float *wa1, const float *wa2, const float *wa3, const float *wa4) {
  radf5_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, wa4, 1);
}
#endif

/* the i-loop of radb5_loop_ps over all k; with even (ido even), each k
   ends with its Nyquist terms, while its blocks are still in cache.
   even is a constant, as pf is, so the odd-ido loop compiles as if
   the tail were not there. */
static ALWAYS_INLINE(void) radb5_rows_ps(int ido, int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch,
                                       const float *wa1, const float *wa2,
                                       const float *wa3, const float *wa4,
                                       const int pf, const int even)
{
  static const float tr11 = (float)0.30901699437494742410;   /* cos(2*pi/5) = (sqrt(5)-1)/4 */
  static const float ti11 = (float)0.95105651629515357212;   /* sin(2*pi/5) */
  static const float tr12 = (float)-0.80901699437494742410;  /* cos(4*pi/5) = -(sqrt(5)+1)/4 */
  static const float ti12 = (float)0.58778525229247312917;   /* sin(4*pi/5) */
  static const float minus_ti11 = (float)-0.95105651629515357212;

  int cc_offset, ch_offset;

  /* Local variables */
  int i, k, ic;
  v4sf ci2, ci3, ci4, ci5, di3, di4, di5, di2, cr2, cr3, cr5, cr4, ti2, ti3,
    ti4, ti5, dr3, dr4, dr5, dr2, tr2, tr3, tr4, tr5;
  int idp2;

#define cc_ref(a_1,a_2,a_3) cc[((a_3)*5 + (a_2))*ido + a_1]
#define ch_ref(a_1,a_2,a_3) ch[((a_3)*l1 + (a_2))*ido + a_1]

  /* Parameter adjustments */
  ch_offset = 1 + ido * (1 + l1);
  ch -= ch_offset;
  cc_offset = 1 + ido * 6;
  cc -= cc_offset;

  idp2 = ido + 2;
  for (k = 1; k <= l1; ++k) {
    for (i = 3; i <= ido; i += 2) {
      ic = idp2 - i;
      PF_PREFETCH(pf, &ch_ref(i - 1, k, 1), 1);
      PF_PREFETCH(pf, &ch_ref(i - 1, k, 2), 1);
      PF_PREFETCH(pf, &ch_ref(i - 1, k, 3), 1);
      PF_PREFETCH(pf, &ch_ref(i - 1, k, 4), 1);
      PF_PREFETCH(pf, &ch_ref(i - 1, k, 5), 1);
      ti5 = VADD(cc_ref(i  , 3, k), cc_ref(ic  , 2, k));
      ti2 = VSUB(cc_ref(i  , 3, k), cc_ref(ic  , 2, k));
      ti4 = VADD(cc_ref(i  , 5, k), cc_ref(ic  , 4, k));
      ti3 = VSUB(cc_ref(i  , 5, k), cc_ref(ic  , 4, k));
      tr5 = VSUB(cc_ref(i-1, 3, k), cc_ref(ic-1, 2, k));
      tr2 = VADD(cc_ref(i-1, 3, k), cc_ref(ic-1, 2, k));
      tr4 = VSUB(cc_ref(i-1, 5, k), cc_ref(ic-1, 4, k));
      tr3 = VADD(cc_ref(i-1, 5, k), cc_ref(ic-1, 4, k));
      ch_ref(i - 1, k, 1) = VADD(cc_ref(i-1, 1, k), VADD(tr2, tr3));
      ch_ref(i, k, 1) = VADD(cc_ref(i, 1, k), VADD(ti2, ti3));
      cr2 = VADD(cc_ref(i-1, 1, k), SVMADD(tr11, tr2, SVMUL(tr12, tr3)));
      ci2 = VADD(cc_ref(i  , 1, k), SVMADD(tr11, ti2, SVMUL(tr12, ti3)));
      cr3 = VADD(cc_ref(i-1, 1, k), SVMADD(tr12, tr2, SVMUL(tr11, tr3)));
      ci3 = VADD(cc_ref(i  , 1, k), SVMADD(tr12, ti2, SVMUL(tr11, ti3)));
      cr5 = SVMADD(ti11, tr5, SVMUL(ti12, tr4));
      ci5 = SVMADD(ti11, ti5, SVMUL(ti12, ti4));
      cr4 = SVMSUB(ti11, tr4, SVMUL(ti12, tr5));
      ci4 = SVMSUB(ti11, ti4, SVMUL(ti12, ti5));
      dr3 = VSUB(cr3, ci4);
      dr4 = VADD(cr3, ci4);
      di3 = VADD(ci3, cr4);
      di4 = VSUB(ci3, cr4);
      dr5 = VADD(cr2, ci5);
      dr2 = VSUB(cr2, ci5);
      di5 = VSUB(ci2, cr5);
      di2 = VADD(ci2, cr5);
      VCPLXMUL(dr2, di2, LD_PS1(wa1[i-3]), LD_PS1(wa1[i-2]));
      VCPLXMUL(dr3, di3, LD_PS1(wa2[i-3]), LD_PS1(wa2[i-2]));
      VCPLXMUL(dr4, di4, LD_PS1(wa3[i-3]), LD_PS1(wa3[i-2]));
      VCPLXMUL(dr5, di5, LD_PS1(wa4[i-3]), LD_PS1(wa4[i-2]));

      ch_ref(i-1, k, 2) = dr2; ch_ref(i, k, 2) = di2;
      ch_ref(i-1, k, 3) = dr3; ch_ref(i, k, 3) = di3;
      ch_ref(i-1, k, 4) = dr4; ch_ref(i, k, 4) = di4;
      ch_ref(i-1, k, 5) = dr5; ch_ref(i, k, 5) = di5;
    }
    if (even) {
      /* the Nyquist terms, from X0, X1 and X2 (see above radf3_loop_ps):
           x0 = 2 Re X0 + 2 Re X1 + X2,
           x1, x4 = -+(X2 - 2 cos(pi/5) Re X0 + 2 cos(2*pi/5) Re X1)
                    - 2 sin(pi/5) Im X0 - 2 sin(2*pi/5) Im X1,
           x2, x3 = +-(X2 + 2 cos(2*pi/5) Re X0 - 2 cos(pi/5) Re X1)
                    - 2 sin(2*pi/5) Im X0 + 2 sin(pi/5) Im X1 */
      v4sf q  = cc_ref(ido, 5, k);
      v4sf r0 = VADD(cc_ref(ido, 1, k), cc_ref(ido, 1, k));
      v4sf i0 = VADD(cc_ref(1, 2, k), cc_ref(1, 2, k));
      v4sf r1 = VADD(cc_ref(ido, 3, k), cc_ref(ido, 3, k));
      v4sf i1 = VADD(cc_ref(1, 4, k), cc_ref(1, 4, k));
      v4sf p1 = VADD(q, SVMADD(tr12, r0, SVMUL(tr11, r1)));
      v4sf p2 = VADD(q, SVMADD(tr11, r0, SVMUL(tr12, r1)));
      v4sf s1 = SVMSUB(ti12, i0, SVMUL(minus_ti11, i1));
      v4sf s2 = SVMSUB(ti11, i0, SVMUL(ti12, i1));
      ch_ref(ido, k, 1) = VADD(q, VADD(r0, r1));
      ch_ref(ido, k, 2) = VSUB(s1, p1);
      ch_ref(ido, k, 3) = VADD(s2, p2);
      ch_ref(ido, k, 4) = VSUB(s2, p2);
      ch_ref(ido, k, 5) = VADD(s1, p1);
    }
  }
#undef cc_ref
#undef ch_ref
}

static ALWAYS_INLINE(void) radb5_loop_ps(int ido, int l1, const v4sf *RESTRICT cc, v4sf *RESTRICT ch,
                  const float *wa1, const float *wa2, const float *wa3, const float *wa4,
                  const int pf)
{
  static const float tr11 = (float)0.30901699437494742410;   /* cos(2*pi/5) = (sqrt(5)-1)/4 */
  static const float ti11 = (float)0.95105651629515357212;   /* sin(2*pi/5) */
  static const float tr12 = (float)-0.80901699437494742410;  /* cos(4*pi/5) = -(sqrt(5)+1)/4 */
  static const float ti12 = (float)0.58778525229247312917;   /* sin(4*pi/5) */

  int cc_offset, ch_offset;

  /* Local variables */
  int k;
  v4sf ci4, ci5, cr2, cr3, ti4, ti5, tr2, tr3;

#define cc_ref(a_1,a_2,a_3) cc[((a_3)*5 + (a_2))*ido + a_1]
#define ch_ref(a_1,a_2,a_3) ch[((a_3)*l1 + (a_2))*ido + a_1]

  /* Parameter adjustments */
  ch_offset = 1 + ido * (1 + l1);
  ch -= ch_offset;
  cc_offset = 1 + ido * 6;
  cc -= cc_offset;

  /* Function Body */
  for (k = 1; k <= l1; ++k) {
    ti5 = VADD(cc_ref(1, 3, k), cc_ref(1, 3, k));
    ti4 = VADD(cc_ref(1, 5, k), cc_ref(1, 5, k));
    tr2 = VADD(cc_ref(ido, 2, k), cc_ref(ido, 2, k));
    tr3 = VADD(cc_ref(ido, 4, k), cc_ref(ido, 4, k));
    ch_ref(1, k, 1) = VADD(cc_ref(1, 1, k), VADD(tr2, tr3));
    cr2 = VADD(cc_ref(1, 1, k), SVMADD(tr11, tr2, SVMUL(tr12, tr3)));
    cr3 = VADD(cc_ref(1, 1, k), SVMADD(tr12, tr2, SVMUL(tr11, tr3)));
    ci5 = SVMADD(ti11, ti5, SVMUL(ti12, ti4));
    ci4 = SVMSUB(ti11, ti4, SVMUL(ti12, ti5));
    ch_ref(1, k, 2) = VSUB(cr2, ci5);
    ch_ref(1, k, 3) = VSUB(cr3, ci4);
    ch_ref(1, k, 4) = VADD(cr3, ci4);
    ch_ref(1, k, 5) = VADD(cr2, ci5);
  }
  if (ido == 1) {
    return;
  }
  if (ido & 1) {
    radb5_rows_ps(ido, l1, cc + cc_offset, ch + ch_offset, wa1, wa2, wa3, wa4, pf, 0);
  } else {
    radb5_rows_ps(ido, l1, cc + cc_offset, ch + ch_offset, wa1, wa2, wa3, wa4, pf, 1);
  }
#undef cc_ref
#undef ch_ref
}

static NEVER_INLINE(void) radb5_ps(int ido, int l1, const v4sf *RESTRICT cc, v4sf *RESTRICT ch,
                  const float *wa1, const float *wa2, const float *wa3, const float *wa4) {
  radb5_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, wa4, 0);
} /* radb5 */
#if PF_ON
static NEVER_INLINE(void) radb5_pf_ps(int ido, int l1, const v4sf *RESTRICT cc, v4sf *RESTRICT ch,
                  const float *wa1, const float *wa2, const float *wa3, const float *wa4) {
  radb5_loop_ps(ido, l1, cc, ch, wa1, wa2, wa3, wa4, 1);
}
#endif

/*
  Real radix-8 passes, forward and backward, only for ido == 1.

  rffti1_ps puts a factor 8 only last, in place of the lone 2 and a 4.
  That factor's pass is the first of rfftf1_ps and the last of rfftb1_ps,
  where ido == 1, so it takes no twiddles: one pass fewer over the data,
  and the radix-2 pass that goes away is the one with the largest ido,
  with twiddles. For each k, the 8 legs are the real vectors cc[k + j*l1]
  (forward input, backward output), and the half-complex block
  X0, Re X1, Im X1, Re X2, Im X2, Re X3, Im X3, X4 at 8*k (forward
  output, backward input), as radf4_ps lays out X0, Re X1, Im X1, X2.
*/
static NEVER_INLINE(void) radf8_ps(int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch) {
  static const float minus_hsqt2 = (float)-M_SQRT1_2;  /* -sin(pi/4) = -1/sqrt(2) */
  const v4sf * RESTRICT cc_end = cc + l1;
  while (cc < cc_end) {
    v4sf x0 = cc[0],    x1 = cc[1*l1], x2 = cc[2*l1], x3 = cc[3*l1];
    v4sf x4 = cc[4*l1], x5 = cc[5*l1], x6 = cc[6*l1], x7 = cc[7*l1];
    /* the even outputs are the DFT-4 of the sums at stride 4 */
    v4sf a0 = VADD(x0, x4), a1 = VADD(x1, x5), a2 = VADD(x2, x6), a3 = VADD(x3, x7);
    /* the odd ones that of the differences times W8^j */
    v4sf b0 = VSUB(x0, x4), b1 = VSUB(x1, x5), b2 = VSUB(x2, x6), b3 = VSUB(x3, x7);
    v4sf s02 = VADD(a0, a2), s13 = VADD(a1, a3);
    v4sf t1 = SVMUL(minus_hsqt2, VSUB(b3, b1));
    v4sf t2 = SVMUL(minus_hsqt2, VADD(b1, b3));
    ch[0] = VADD(s02, s13);   /* X0 */
    ch[1] = VADD(b0, t1);     /* Re X1 */
    ch[2] = VSUB(t2, b2);     /* Im X1 */
    ch[3] = VSUB(a0, a2);     /* Re X2 */
    ch[4] = VSUB(a3, a1);     /* Im X2 */
    ch[5] = VSUB(b0, t1);     /* Re X3 */
    ch[6] = VADD(b2, t2);     /* Im X3 */
    ch[7] = VSUB(s02, s13);   /* X4 */
    cc += 1; ch += 8;
  }
}

/* The backward passes write 8 (radb6: 6) output streams, l1 vectors
   apart, which they prefetch on x86 as passf8_ps does (see PF_PREFETCH);
   the forward ones write a single stream, 8 (6) vectors per k, and read
   the 8 (6), which the hardware prefetchers follow. */
static ALWAYS_INLINE(void) radb8_loop_ps(int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch, const int pf) {
  static const float two = 2.f;
  static const float sqrt2 = (float)M_SQRT2;
  v4sf * RESTRICT ch_end = ch + l1;
  while (ch < ch_end) {
    PF_PREFETCH(pf, ch + 0*l1, 1);
    PF_PREFETCH(pf, ch + 1*l1, 1);
    PF_PREFETCH(pf, ch + 2*l1, 1);
    PF_PREFETCH(pf, ch + 3*l1, 1);
    PF_PREFETCH(pf, ch + 4*l1, 1);
    PF_PREFETCH(pf, ch + 5*l1, 1);
    PF_PREFETCH(pf, ch + 6*l1, 1);
    PF_PREFETCH(pf, ch + 7*l1, 1);
    v4sf x0 = cc[0], r1 = cc[1], i1 = cc[2], r2 = cc[3];
    v4sf i2 = cc[4], r3 = cc[5], i3 = cc[6], x4 = cc[7];
    /* x_j = e_j + o_j, x_{j+4} = e_j - o_j: e_j from X0, X2, X4 and
       o_j from X1, X3 */
    v4sf s = VADD(x0, x4), d = VSUB(x0, x4);
    v4sf r2x2 = SVMUL(two, r2), i2x2 = SVMUL(two, i2);
    v4sf e0 = VADD(s, r2x2), e2 = VSUB(s, r2x2);
    v4sf e1 = VSUB(d, i2x2), e3 = VADD(d, i2x2);
    v4sf p = VSUB(r1, r3), q = VADD(i1, i3);
    v4sf o0 = SVMUL(two, VADD(r1, r3));
    v4sf o2 = SVMUL(two, VSUB(i3, i1));
    v4sf o1 = SVMUL(sqrt2, VSUB(p, q));
    v4sf o3 = SVMUL(sqrt2, VADD(p, q));   /* minus o_3 */
    ch[0*l1] = VADD(e0, o0);
    ch[4*l1] = VSUB(e0, o0);
    ch[1*l1] = VADD(e1, o1);
    ch[5*l1] = VSUB(e1, o1);
    ch[2*l1] = VADD(e2, o2);
    ch[6*l1] = VSUB(e2, o2);
    ch[3*l1] = VSUB(e3, o3);
    ch[7*l1] = VADD(e3, o3);
    cc += 8; ch += 1;
  }
}
static NEVER_INLINE(void) radb8_ps(int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch) {
  radb8_loop_ps(l1, cc, ch, 0);
}
#if PF_ON
static NEVER_INLINE(void) radb8_pf_ps(int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch) {
  radb8_loop_ps(l1, cc, ch, 1);
}
#endif

/*
  Real radix-6 passes, forward and backward, only for ido == 1.

  rffti1_ps puts a factor 6 only last, in place of the lone 2 and a 3,
  where the transform is small (see there). The layout is that of the 8
  above: legs cc[k + j*l1], half-complex block X0, Re X1, Im X1, Re X2,
  Im X2, X3 at 6*k.

  2 and 3 are coprime, so the 6-point DFT is a 2-point DFT on each of the
  pairs (x0, x3), (x2, x5), (x4, x1) followed by a 3-point DFT on the
  sums and one on the differences, with no twiddles in between (Good-Thomas:
  input index 3*j1 + 2*j2, output index 3*k1 + 4*k2, mod 6). The sums give
  X0, X4, X2 and the differences X3, X1, X5, of which only X0..X3 are
  stored. That is 12 adds, 2 multiply-adds and 2 multiplies each way. The
  direct real 6-point DFT with the symmetric sums x_j +- x_{6-j} costs the
  same; the Cooley-Tukey 2x3 split would add twiddles by W6^j.
*/
static NEVER_INLINE(void) radf6_ps(int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch) {
  static const float taur = (float)-0.5;                     /* cos(2*pi/3) */
  static const float taui = (float)0.86602540378443864676;   /* sin(2*pi/3) = sqrt(3)/2 */
  const v4sf * RESTRICT cc_end = cc + l1;
  while (cc < cc_end) {
    v4sf x0 = cc[0],    x1 = cc[1*l1], x2 = cc[2*l1];
    v4sf x3 = cc[3*l1], x4 = cc[4*l1], x5 = cc[5*l1];
    /* the 2-point DFTs, in Good-Thomas order */
    v4sf u0 = VADD(x0, x3), u1 = VADD(x2, x5), u2 = VADD(x4, x1);
    v4sf v0 = VSUB(x0, x3), v1 = VSUB(x2, x5), v2 = VSUB(x4, x1);
    /* the 3-point DFTs: of u into X0, X4 = conj(X2); of v into X3, X1 */
    v4sf su = VADD(u1, u2), sv = VADD(v1, v2);
    ch[0] = VADD(u0, su);                      /* X0 */
    ch[1] = SVMADD(taur, sv, v0);              /* Re X1 */
    ch[2] = SVMUL(taui, VSUB(v2, v1));         /* Im X1 */
    ch[3] = SVMADD(taur, su, u0);              /* Re X2 */
    ch[4] = SVMUL(taui, VSUB(u1, u2));         /* Im X2 */
    ch[5] = VADD(v0, sv);                      /* X3 */
    cc += 1; ch += 6;
  }
}

static ALWAYS_INLINE(void) radb6_loop_ps(int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch, const int pf) {
  static const float two = 2.f;
  static const float sqrt3 = (float)1.7320508075688772935;  /* 2*sin(2*pi/3) = sqrt(3) */
  v4sf * RESTRICT ch_end = ch + l1;
  while (ch < ch_end) {
    PF_PREFETCH(pf, ch + 0*l1, 1);
    PF_PREFETCH(pf, ch + 1*l1, 1);
    PF_PREFETCH(pf, ch + 2*l1, 1);
    PF_PREFETCH(pf, ch + 3*l1, 1);
    PF_PREFETCH(pf, ch + 4*l1, 1);
    PF_PREFETCH(pf, ch + 5*l1, 1);
    v4sf x0 = cc[0], r1 = cc[1], i1 = cc[2];
    v4sf r2 = cc[3], i2 = cc[4], x3 = cc[5];
    /* the inverse 3-point DFTs, of X0, X4, X2 into u and of X3, X1, X5
       into v, then the 2-point ones into the legs in Good-Thomas order */
    v4sf u0 = SVMADD(two, r2, x0), a = VSUB(x0, r2), b = SVMUL(sqrt3, i2);
    v4sf v0 = SVMADD(two, r1, x3), c = VSUB(x3, r1), d = SVMUL(sqrt3, i1);
    v4sf u1 = VADD(a, b), u2 = VSUB(a, b);
    v4sf v1 = VSUB(c, d), v2 = VADD(c, d);
    ch[0*l1] = VADD(u0, v0);
    ch[3*l1] = VSUB(u0, v0);
    ch[2*l1] = VADD(u1, v1);
    ch[5*l1] = VSUB(u1, v1);
    ch[4*l1] = VADD(u2, v2);
    ch[1*l1] = VSUB(u2, v2);
    cc += 6; ch += 1;
  }
}
static NEVER_INLINE(void) radb6_ps(int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch) {
  radb6_loop_ps(l1, cc, ch, 0);
}
#if PF_ON
static NEVER_INLINE(void) radb6_pf_ps(int l1, const v4sf * RESTRICT cc, v4sf * RESTRICT ch) {
  radb6_loop_ps(l1, cc, ch, 1);
}
#endif

/* one radix-ip pass of the real forward FFT, as in rfftf1_ps; wa: its twiddles */
static ALWAYS_INLINE(void) rfftf_pass_ps(int ip, int ido, int l1, const v4sf *in, v4sf *out,
                                         const float *wa, int pf) {
  (void)pf;
  switch (ip) {
    case 5: {
      int ix2 = ido;
      int ix3 = ix2 + ido;
      int ix4 = ix3 + ido;
      PF_CALL(pf, radf5, (ido, l1, in, out, &wa[0], &wa[ix2], &wa[ix3], &wa[ix4]));
    } break;
    case 8:
      assert(ido == 1);
      radf8_ps(l1, in, out);
      break;
    case 6:
      assert(ido == 1);
      radf6_ps(l1, in, out);
      break;
    case 4: {
      int ix2 = ido;
      int ix3 = ix2 + ido;
      RADF4_CALL(pf, ido, l1, (ido, l1, in, out, &wa[0], &wa[ix2], &wa[ix3]));
    } break;
    case 3: {
      int ix2 = ido;
      PF_CALL(pf, radf3, (ido, l1, in, out, &wa[0], &wa[ix2]));
    } break;
    case 2:
      PF_CALL(pf, radf2, (ido, l1, in, out, &wa[0]));
      break;
    default:
      assert(0);
      break;
  }
}

/* one radix-ip pass of the real backward FFT, as in rfftb1_ps */
static ALWAYS_INLINE(void) rfftb_pass_ps(int ip, int ido, int l1, const v4sf *in, v4sf *out,
                                         const float *wa, int pf) {
  (void)pf;
  switch (ip) {
    case 5: {
      int ix2 = ido;
      int ix3 = ix2 + ido;
      int ix4 = ix3 + ido;
      PF_CALL(pf, radb5, (ido, l1, in, out, &wa[0], &wa[ix2], &wa[ix3], &wa[ix4]));
    } break;
    case 8:
      assert(ido == 1);
      PF_CALL(pf, radb8, (l1, in, out));
      break;
    case 6:
      assert(ido == 1);
      PF_CALL(pf, radb6, (l1, in, out));
      break;
    case 4: {
      int ix2 = ido;
      int ix3 = ix2 + ido;
      RADB4_CALL(pf, ido, l1, (ido, l1, in, out, &wa[0], &wa[ix2], &wa[ix3]));
    } break;
    case 3: {
      int ix2 = ido;
      PF_CALL(pf, radb3, (ido, l1, in, out, &wa[0], &wa[ix2]));
    } break;
    case 2:
      PF_CALL(pf, radb2, (ido, l1, in, out, &wa[0]));
      break;
    default:
      assert(0);
      break;
  }
}

/* pf_mask: pf_flags() of its arrays, of which only PF_PASS counts here */
static NEVER_INLINE(v4sf *) rfftf1_ps(int n, const v4sf *input_readonly, v4sf *work1, v4sf *work2,
                                      const float *wa, const int *ifac, int pf_mask) {
  v4sf *in  = (v4sf*)input_readonly;
  v4sf *out = (in == work2 ? work1 : work2);
  int nf = ifac[1], k1;
  int l2 = n;
  int iw = n-1;
  const int pf = pf_mask & PF_PASS; /* the same for every pass */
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
static ALWAYS_INLINE(void) rfftb1_passes(int first, int last, int n, const float *wa, const int *ifac, int pf,
                                       int *l1, int *iw, v4sf **in, v4sf **out, v4sf *work1, v4sf *work2) {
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
static NEVER_INLINE(v4sf *) rfftb1_ps(int n, const v4sf *input_readonly, v4sf *work1, v4sf *work2,
                                      const float *wa, const int *ifac, int pf_mask) {
  v4sf *in  = (v4sf*)input_readonly;
  v4sf *out = (in == work2 ? work1 : work2);
  int nf = ifac[1];
  int l1 = 1;
  int iw = 0;
  const int pf = pf_mask & PF_PASS; /* the same for every pass */
  /* the first pass writes a buffer this transform has not touched yet,
     often out of L1: its stores stall without prefetches already from half
     of the prefetch threshold on (f64 real 1920 to 2560 on Xeons: 2 to 9%) */
  const int pf_first = (pf_mask & PF_FIRST ? PF_ALL : 0) | (pf_mask & PF_LINES);
  (void)pf; (void)pf_first;
  assert(in != out);
#if PF_ON
  /* The first pass on its own, the others in a loop. Chosen per pass in
     one loop (k1 == 1 ? pf_first : pf), short real transforms ran 3 to 8%
     slower on a Core i7-8700B with Clang (f32 and f64, n = 64 to 160), at
     every code layout: Clang no longer peeled the first pass, as it had
     while pf_first came from the length. Without prefetching (PF_ON 0)
     pf_first does not matter: one loop, as before. */
  rfftb1_passes(1, 1, n, wa, ifac, pf_first, &l1, &iw, &in, &out, work1, work2);
  rfftb1_passes(2, nf, n, wa, ifac, pf, &l1, &iw, &in, &out, work1, work2);
#else
  rfftb1_passes(1, nf, n, wa, ifac, pf, &l1, &iw, &in, &out, work1, work2);
#endif
  return in; /* this is in fact the output .. */
}

#define IFAC_MAX_SIZE 25 /* max number of integer factors for the decomposition, +2 */
static int decompose(int n, int *ifac, const int *ntryh) {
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
  return nf;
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
  0 <= m, 0 < n, and 4*m must not overflow (n <= 2^26 in FUNC_NEW_SETUP).
*/
static void cos_sin_2pi_ps(int m, int n, float *c, float *s) {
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
    case 0:  *c = (float)cx;  *s = (float)sx;  break;
    case 1:  *c = (float)-sx; *s = (float)cx;  break;
    case 2:  *c = (float)-cx; *s = (float)-sx; break;
    default: *c = (float)sx;  *s = (float)-cx; break;
  }
}

/* radix6_max: the largest transform, in bytes per array of n vectors, that
   takes a radix-6 instead of a radix-8 pass where it can (pffft_tuning_t) */
static void rffti1_ps(int n, float *wa, int *ifac, size_t radix6_max)
{
  static const int ntryh[] = { 4,2,3,5,0 };
  int k1, j, ii;

  int nf = decompose(n,ifac,ntryh);

  /* decompose() puts the lone factor 2, if there is one, first, then the
     4s, then the 3s and 5s: [2, 4, ..., 3, ..., 5, ...]. Merge the 2 and a
     4 into a radix-8 pass at the end, where ido == 1 and radf8_ps/radb8_ps
     need no twiddles, as cffti1_ps does: [4, ..., 3, ..., 5, ..., 8]. The
     3s and 5s, which {4,2,3,5} puts last so that their ido is odd, then
     get an even ido, which their passes handle (see radf3_loop_ps). The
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
    if ((size_t)n * sizeof(v4sf) <= radix6_max)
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

  int is = 0;
  int nfm1 = nf - 1;
  int l1 = 1;
  for (k1 = 1; k1 <= nfm1; k1++) {
    int ip = ifac[k1 + 1];
    int ld = 0;
    int l2 = l1*ip;
    int ido = n / l2;
    int ipm = ip - 1;
    for (j = 1; j <= ipm; ++j) {
      int i = is, fi=0;
      ld += l1;
      for (ii = 3; ii <= ido; ii += 2) {
        i += 2;
        fi += 1;
        cos_sin_2pi_ps(fi*ld, n, &wa[i - 2], &wa[i - 1]);
      }
      is += ido;
    }
    l1 = l2;
  }
} /* rffti1 */

static void cffti1_ps(int n, float *wa, int *ifac)
{
  static const int ntryh[] = { 5,3,4,2,0 };
  int k1, j, ii;

  int nf = decompose(n,ifac,ntryh);

  /* decompose() puts the lone factor 2, if there is one, first and the 4s
     last: [2, ..., 4]. Merge the 2 into the last 4 as one radix-8 pass:
     one pass fewer over the data, and the radix-2 pass that goes away is
     one with twiddles. The last pass has ido == 1 (idot == 2 in
     cfftf1_ps), hence no twiddles, so passf8_ps holds only its 8 inputs
     and temporaries. Factoring by {5,3,8,4,2} instead, which makes all
     but the last radix-8 pass one with twiddles (n = 16384: 8, 8, 8, 8),
     made n = 16384 15-27% slower (2ce8a89), likely because a radix-8
     butterfly with 7 twiddle multiplies holds about 40 vectors live.
     Where there is also a 3, the 2 and a 3 become a radix-6 pass at the
     end instead, as twiddle-free as the radix-8 one (passf6_ps):
     [2, 5.., 3, 3.., 4..] -> [5.., 3.., 4.., 6]. The radix-2 and a
     radix-3 pass with twiddles go away, and all the 4s stay. The other
     factors keep their order. Without a 4, which is only possible with
     SIMD_SZ == 1, the last pass is a 3 or a 5 at ido == 1 (idot == 2),
     and a lone 2 with only 5s stays a radix-2 pass. The loop
     below writes the 6 (ido == 1) only trivial twiddles, which passf6_ps
     does not read, as for the 8; the twiddles of all passes still take
     2*n floats, as sum (ip-1)*ido = n-1 for any order of the factors. */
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

  int i = 1;
  int l1 = 1;
  for (k1=1; k1<=nf; k1++) {
    int ip = ifac[k1+1];
    int ld = 0;
    int l2 = l1*ip;
    int ido = n / l2;
    int idot = ido + ido + 2;
    int ipm = ip - 1;
    for (j=1; j<=ipm; j++) {
      int i1 = i, fi = 0;
      wa[i-1] = 1;
      wa[i] = 0;
      ld += l1;
      for (ii = 4; ii <= idot; ii += 2) {
        i += 2;
        fi += 1;
        cos_sin_2pi_ps(fi*ld, n, &wa[i-1], &wa[i]);
      }
      if (ip > 16) {
        wa[i1-1] = wa[i-1];
        wa[i1] = wa[i];
      }
    }
    l1 = l2;
  }
} /* cffti1 */


/* one radix-ip pass of the complex FFT, as in cfftf1_ps; wa: its twiddles */
static ALWAYS_INLINE(void) cfft_pass_ps(int ip, int ido, int l1, const v4sf *in, v4sf *out,
                                        const float *wa, int isign, int pf) {
  int idot = ido + ido;
  (void)pf;
  switch (ip) {
    case 8: {
      RI_CALL(pf, PF_RI8, passf8, (idot, l1, in, out, isign));
    } break;
    case 6: {
      RI_CALL(pf, PF_RI6, passf6, (idot, l1, in, out, isign));
    } break;
    case 5: {
      int ix2 = idot;
      int ix3 = ix2 + idot;
      int ix4 = ix3 + idot;
      passf5_ps(idot, l1, in, out, &wa[0], &wa[ix2], &wa[ix3], &wa[ix4], isign);
    } break;
    case 4: {
      int ix2 = idot;
      int ix3 = ix2 + idot;
      PASSF4_CALL(pf, idot, l1, (idot, l1, in, out, &wa[0], &wa[ix2], &wa[ix3], isign));
    } break;
    case 2: {
      passf2_ps(idot, l1, in, out, &wa[0], isign);
    } break;
    case 3: {
      int ix2 = idot;
      PF_CALL(pf, passf3, (idot, l1, in, out, &wa[0], &wa[ix2], isign));
    } break;
    default:
      assert(0);
  }
}

/* pf_mask: pf_flags() of its arrays, of which only PF_PASS counts here.
   Not inlined: the split transforms call it for their blocks, out of line
   as when the transforms that are not split called it too. */
static NEVER_INLINE(v4sf *) cfftf1_ps(int n, const v4sf *input_readonly, v4sf *work1, v4sf *work2, const float *wa,
                       const int *ifac, int isign, int pf_mask) {
  v4sf *in  = (v4sf*)input_readonly;
  v4sf *out = (in == work2 ? work1 : work2);
  int nf = ifac[1], k1;
  int l1 = 1;
  int iw = 0;
  const int pf = pf_mask & PF_PASS; /* the same for every pass */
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

#if SIMD_SZ == 4 /* the split transforms need split_cplx_last */
/* the factors of the DFTs of the blocks: ifac without its first factor */
static void split_sub_ifac(const int *ifac, int *sub) {
  int k, nf = ifac[1];
  sub[0] = ifac[0] / ifac[2]; sub[1] = nf - 1;
  for (k = 2; k <= nf; ++k) sub[k] = ifac[k + 1];
}

/* How deep a DFT of length n, of elements of vec_per_elem vectors, is split:
   into blocks while an array takes more than split_max bytes and the blocks
   have two passes or more. All blocks of a level have the same length and
   factors, so the setup stores the number and the transforms count it down
   (levels). */
static int split_levels(int n, const int *ifac, size_t vec_per_elem, size_t split_max) {
  int sub[IFAC_MAX_SIZE];
  if (ifac[1] <= 2 || (size_t)n*vec_per_elem*sizeof(v4sf) <= split_max) return 0;
  split_sub_ifac(ifac, sub);
  return 1 + split_levels(sub[0], sub, vec_per_elem, split_max);
}

/* x[p*m + j] = blk_j[m]: p blocks of M elements of e vectors (e = 1 or 2) */
static NEVER_INLINE(void) split_interleave(int p, int M, int e, const v4sf *src, v4sf *dst) {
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
static NEVER_INLINE(void) split_deinterleave(int p, int M, int e, const v4sf *src, v4sf *dst) {
  int m, j;
  if (e == 2) {
    for (m = 0; m < M; ++m) {
      for (j = 0; j < p; ++j) {
        dst[2*((size_t)j*M + m)]     = src[0];
        dst[2*((size_t)j*M + m) + 1] = src[1];
        src += 2;
      }
    }
  } else if (sizeof(v4sf) >= 16 && M % (int)(64/sizeof(v4sf)) == 0) {
    /* vpl consecutive m of a block at a time: a whole 64-byte line of it,
       which cores that read a line before a partial write of it do not read */
    const int vpl = (int)(64/sizeof(v4sf));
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

/* The position of element K of a split transform of L levels whose levels
   below the top did not interleave (complex) or deinterleave (real) their
   blocks: with K = j_1 + p_1*(j_2 + p_2*(... + p_L*m)), it is
   j_1*M_1 + ... + j_L*M_L + m (elements of 2 vectors complex, 1 real), M_l
   the length of the blocks of level l. split_pos_next steps from K to K + 1. */
typedef struct split_pos {
  int L, p[IFAC_MAX_SIZE], j[IFAC_MAX_SIZE];
  size_t M[IFAC_MAX_SIZE], off;
} split_pos;

static void split_pos_init(split_pos *s, int n, const int *ifac, int levels) {
  int l;
  s->L = levels; s->off = 0;
  for (l = 0; l < levels; ++l) {
    s->p[l] = ifac[2 + l]; s->j[l] = 0;
    n /= s->p[l]; s->M[l] = (size_t)n;
  }
}

static ALWAYS_INLINE(void) split_pos_next(split_pos *s) {
  int l = 0;
  s->off += s->M[0];
  while (++s->j[l] == s->p[l]) {
    s->j[l] = 0;
    s->off -= (size_t)s->p[l]*s->M[l];
    if (++l == s->L) { s->off += 1; return; }
    s->off += s->M[l];
  }
}

/* The first pass and the DFTs of the blocks of cfft_split_ps: returns a or b,
   the array that holds the p results, each a block of n/p; b if the blocks'
   DFTs, cfftf1_ps calls, have an even number of passes. levels > 0. With
   thr.compose the levels below do not interleave, and each of them flips
   that array. */
static v4sf *cfft_split_blocks_ps(int n, v4sf *a, v4sf *b, const float *wa, const int *ifac,
                                  int isign, int levels, pf_thresholds thr);

/* The complex DFT of length n of a, into a or b (the returned one): a if the
   blocks' DFTs have an even number of passes, as cfftf1_ps(n, a, a, b, ...)
   would. ifac and wa as for cfftf1_ps. With thr.compose and levels > 0 it
   does not interleave: it returns the blocks where cfft_split_blocks_ps
   left them. */
static v4sf *cfft_split_ps(int n, v4sf *a, v4sf *b, const float *wa, const int *ifac, int isign,
                           int levels, pf_thresholds thr) {
  v4sf *res;
  int p, M;
  if (!levels) return cfftf1_ps(n, a, a, b, wa, ifac, isign, pf_flags(2*(size_t)n*sizeof(v4sf), thr));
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
static v4sf *cfft_split_sub_ps(int n, v4sf *a, v4sf *b, const float *wa, const int *ifac,
                               int isign, int levels, pf_thresholds thr) {
  int p = ifac[2], M = n / p, j;
  int sub[IFAC_MAX_SIZE];
  v4sf *res = 0;
  split_sub_ifac(ifac, sub);
  for (j = 0; j < p; ++j) {
    res = cfft_split_ps(M, b + 2*(size_t)j*M, a + 2*(size_t)j*M, wa + (p - 1)*2*M, sub, isign,
                        levels - 1, thr);
  }
  /* every block ends in the same array: res is block p-1 of a or b */
  return (res == b + 2*(size_t)(p - 1)*M) ? b : a;
}

static v4sf *cfft_split_blocks_ps(int n, v4sf *a, v4sf *b, const float *wa, const int *ifac,
                                  int isign, int levels, pf_thresholds thr) {
  cfft_pass_ps(ifac[2], n / ifac[2], 1, a, b, wa, isign,
               pf_flags(2*(size_t)n*sizeof(v4sf), thr) & PF_PASS);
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
static int split_real_fused(const int *ifac, int levels) {
  int r = ifac[ifac[1] + 1];
  return levels && (r == 8 || r == 4) ? r : 0;
}

/* The leaf blocks of the composed sweeps, J = j_1 + p_1*J' in the order of
   the elements: the inner loop takes j_1 (p_1 blocks M_1 apart), the walker
   hi the J' of the levels below (split_pos of the blocks of the top level;
   none with one level). hi.off is the offset of J' plus the element in the
   block (m) that the walker advances by one per row of J'. */
static void split_real_hi_init(split_pos *hi, int n, const int *ifac, int levels, int *P) {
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
   leaves' first pass, of radix r (8 or 4: radf8_ps, radf4_ps of ido == 1) */
static NEVER_INLINE(void) split_real_dein_composed(int n, const int *ifac, int levels, int r,
                                                   const v4sf * RESTRICT in, v4sf * RESTRICT dst) {
  static const float minus_hsqt2 = (float)-M_SQRT1_2;
  const int p1 = ifac[2];
  const size_t M1 = (size_t)(n / p1);
  split_pos hi;
  int P, k, Jh, j;
  split_real_hi_init(&hi, n, ifac, levels, &P);
  if (r == 8) {
    const int l1 = n / P / 8;
    const size_t ls = (size_t)P*l1; /* the legs' stride */
    SPLIT_REAL_WALK(1, const v4sf *cc = in + (size_t)P*k, cc, v4sf *ch = dst + hi.off, ch, {
      v4sf x0 = cc[0],    x1 = cc[1*ls], x2 = cc[2*ls], x3 = cc[3*ls];
      v4sf x4 = cc[4*ls], x5 = cc[5*ls], x6 = cc[6*ls], x7 = cc[7*ls];
      v4sf a0 = VADD(x0, x4), a1 = VADD(x1, x5), a2 = VADD(x2, x6), a3 = VADD(x3, x7);
      v4sf b0 = VSUB(x0, x4), b1 = VSUB(x1, x5), b2 = VSUB(x2, x6), b3 = VSUB(x3, x7);
      v4sf s02 = VADD(a0, a2), s13 = VADD(a1, a3);
      v4sf t1 = SVMUL(minus_hsqt2, VSUB(b3, b1));
      v4sf t2 = SVMUL(minus_hsqt2, VADD(b1, b3));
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
    SPLIT_REAL_WALK(2, const v4sf *cc = in + (size_t)P*k, cc, v4sf *ch = dst + hi.off, ch, {
      { RADF4_FIRST(cc[0], cc[ls], cc[2*ls], cc[3*ls], ch[0], ch[1], ch[2], ch[3]); }
      { RADF4_FIRST(cc[P], cc[P + ls], cc[P + 2*ls], cc[P + 3*ls], ch[4], ch[5], ch[6], ch[7]); }
    })
  }
}

/* backward: the n elements of out from the leaf blocks in src, through the
   leaves' last pass, of radix r (radb8_ps, radb4_ps of ido == 1) */
static NEVER_INLINE(void) split_real_inter_composed(int n, const int *ifac, int levels, int r,
                                                    const v4sf * RESTRICT src, v4sf * RESTRICT out) {
  static const float two = 2.f;
  static const float sqrt2 = (float)M_SQRT2;
  const int p1 = ifac[2];
  const size_t M1 = (size_t)(n / p1);
  split_pos hi;
  int P, k, Jh, j;
  split_real_hi_init(&hi, n, ifac, levels, &P);
  if (r == 8) {
    const int l1 = n / P / 8;
    const size_t ls = (size_t)P*l1;
    SPLIT_REAL_WALK(1, v4sf *ch = out + (size_t)P*k, ch, const v4sf *cc = src + hi.off, cc, {
      v4sf x0 = cc[0], r1 = cc[1], i1 = cc[2], r2 = cc[3];
      v4sf i2 = cc[4], r3 = cc[5], i3 = cc[6], x4 = cc[7];
      v4sf s = VADD(x0, x4), d = VSUB(x0, x4);
      v4sf r2x2 = SVMUL(two, r2), i2x2 = SVMUL(two, i2);
      v4sf e0 = VADD(s, r2x2), e2 = VSUB(s, r2x2);
      v4sf e1 = VSUB(d, i2x2), e3 = VADD(d, i2x2);
      v4sf pp = VSUB(r1, r3), qq = VADD(i1, i3);
      v4sf o0 = SVMUL(two, VADD(r1, r3));
      v4sf o2 = SVMUL(two, VSUB(i3, i1));
      v4sf o1 = SVMUL(sqrt2, VSUB(pp, qq));
      v4sf o3 = SVMUL(sqrt2, VADD(pp, qq));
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
    v4sf tr1, tr2, tr3, tr4;
    assert(r == 4 && l1 % 2 == 0);
    SPLIT_REAL_WALK(2, v4sf *ch = out + (size_t)P*k, ch, const v4sf *cc = src + hi.off, cc, {
      { RADB4_FIRST(cc[0], cc[3], cc[2], cc[1], ch[0], ch[ls], ch[2*ls], ch[3*ls]); }
      { RADB4_FIRST(cc[4], cc[7], cc[6], cc[5], ch[P], ch[P + ls], ch[P + 2*ls], ch[P + 3*ls]); }
    })
  }
}
#undef SPLIT_REAL_WALK

/* rfftf1_ps from its second pass on, the first one (radix ifac[nf+1],
   ido == 1) done: in holds its output */
static NEVER_INLINE(v4sf *) rfftf1_from2_ps(int n, v4sf *in, v4sf *work1, v4sf *work2,
                                            const float *wa, const int *ifac, int pf_mask) {
  v4sf *out = work2;
  int nf = ifac[1], k1;
  int l2 = n / ifac[nf + 1];
  int iw = n-1 - (ifac[nf + 1] - 1);
  const int pf = pf_mask & PF_PASS;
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
static NEVER_INLINE(v4sf *) rfftb1_but_last_ps(int n, const v4sf *input_readonly, v4sf *work1, v4sf *work2,
                                               const float *wa, const int *ifac, int pf_mask) {
  v4sf *in  = (v4sf*)input_readonly;
  v4sf *out = work2;
  int last = ifac[1] - 1;
  int l1 = 1;
  int iw = 0;
  const int pf = pf_mask & PF_PASS;
  const int pf_first = (pf_mask & PF_FIRST ? PF_ALL : 0) | (pf_mask & PF_LINES);
  (void)pf; (void)pf_first;
  assert(in == work1 && last >= 1); /* a split's leaves have 2 passes or more */
#if PF_ON
  rfftb1_passes(1, 1, n, wa, ifac, pf_first, &l1, &iw, &in, &out, work1, work2);
  rfftb1_passes(2, last, n, wa, ifac, pf, &l1, &iw, &in, &out, work1, work2);
#else
  rfftb1_passes(1, last, n, wa, ifac, pf, &l1, &iw, &in, &out, work1, work2);
#endif
  return in;
}

/* the composed forward after the sweep: the FFTs of the leaf blocks in x
   (their first pass done) and the passes of the levels above; returns
   x or y, the one with the result */
static v4sf *rfftf_split_up_ps(int n, v4sf *x, v4sf *y, const float *wa, const int *ifac, int levels,
                               pf_thresholds thr) {
  int p, M, j, pf = pf_flags((size_t)n*sizeof(v4sf), thr);
  int sub[IFAC_MAX_SIZE];
  v4sf *res = 0;
  if (!levels) return rfftf1_from2_ps(n, x, x, y, wa, ifac, pf);
  p = ifac[2];
  M = n / p;
  split_sub_ifac(ifac, sub);
  for (j = 0; j < p; ++j) {
    res = rfftf_split_up_ps(M, x + (size_t)j*M, y + (size_t)j*M, wa + (p - 1)*M, sub, levels - 1, thr);
  }
  if (res == y + (size_t)(p - 1)*M) { rfftf_pass_ps(p, M, 1, y, x, wa, pf & PF_PASS); return x; }
  rfftf_pass_ps(p, M, 1, x, y, wa, pf & PF_PASS); return y;
}

/* the composed backward before the sweep: the passes of the levels and the
   FFTs of the leaf blocks (without their last pass) of x; returns x or
   y, the one with the leaf blocks */
static v4sf *rfftb_split_down_ps(int n, v4sf *x, v4sf *y, const float *wa, const int *ifac, int levels,
                                 pf_thresholds thr) {
  int p, M, j, pf = pf_flags((size_t)n*sizeof(v4sf), thr);
  int sub[IFAC_MAX_SIZE];
  v4sf *res = 0;
  if (!levels) return rfftb1_but_last_ps(n, x, x, y, wa, ifac, pf);
  p = ifac[2];
  M = n / p;
  rfftb_pass_ps(p, M, 1, x, y, wa, pf & PF_PASS);
  split_sub_ifac(ifac, sub);
  for (j = 0; j < p; ++j) {
    res = rfftb_split_down_ps(M, y + (size_t)j*M, x + (size_t)j*M, wa + (p - 1)*M, sub, levels - 1, thr);
  }
  return res == y + (size_t)(p - 1)*M ? y : x;
}

/* whether the composed backward real transform ends in the other array than
   the uncomposed one: it moves the data levels + 1 + (the leaves' passes,
   one fewer) times, that one 2*levels + (the leaves' passes) */
static int split_real_bwd_flip(int composed, int levels) {
  return composed && (levels & 1);
}

/* The real forward FFT of length n of in, into a or b (the returned one): a if
   the blocks' FFTs have an odd number of passes; composed (thr.compose), the
   other one where the sweep would otherwise write over in (in place). in is
   not written unless it is a or b. Uncomposed, in is not a. */
static v4sf *rfftf_split_ps(int n, const v4sf *in, v4sf *a, v4sf *b, const float *wa,
                            const int *ifac, int levels, pf_thresholds thr) {
  int p, M, j, pf;
  int sub[IFAC_MAX_SIZE];
  const v4sf *res = 0;
  pf = pf_flags((size_t)n*sizeof(v4sf), thr);
  if (!levels) return rfftf1_ps(n, in, a, b, wa, ifac, pf);
  if (thr.compose) {
    /* the sweep, the leaves' passes (one fewer) and one per level
       move the data: the sweep writes x so that the result ends where the
       uncomposed transform has it, but not over in */
    int r = split_real_fused(ifac, levels), nfl = ifac[1] - levels;
    v4sf *want = (nfl & 1) ? a : b;
    v4sf *x = ((nfl + levels) & 1) ? want : (want == a ? b : a);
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
  if (res == b + (size_t)(p - 1)*M) { rfftf_pass_ps(p, M, 1, b, a, wa, pf & PF_PASS); return a; }
  rfftf_pass_ps(p, M, 1, a, b, wa, pf & PF_PASS); return b;
}

/* The real backward FFT of length n of a, into a or b (the returned one): a if
   the blocks' FFTs have an even number of passes, uncomposed; composed, the
   other one where split_real_bwd_flip. */
static v4sf *rfftb_split_ps(int n, v4sf *a, v4sf *b, const float *wa, const int *ifac, int levels,
                            pf_thresholds thr) {
  int p, M, j, pf;
  int sub[IFAC_MAX_SIZE];
  v4sf *res = 0;
  pf = pf_flags((size_t)n*sizeof(v4sf), thr);
  if (!levels) return rfftb1_ps(n, a, a, b, wa, ifac, pf);
  if (thr.compose) {
    int r = split_real_fused(ifac, levels);
    v4sf *out;
    res = rfftb_split_down_ps(n, a, b, wa, ifac, levels, thr);
    out = res == a ? b : a;
    split_real_inter_composed(n, ifac, levels, r, res, out);
    return out;
  }
  p = ifac[2];
  M = n / p;
  rfftb_pass_ps(p, M, 1, a, b, wa, pf & PF_PASS);
  split_sub_ifac(ifac, sub);
  for (j = 0; j < p; ++j) {
    res = rfftb_split_ps(M, b + (size_t)j*M, a + (size_t)j*M, wa + (p - 1)*M, sub, levels - 1, thr);
  }
  if (res == b + (size_t)(p - 1)*M) { split_interleave(p, M, 1, b, a); return a; }
  split_interleave(p, M, 1, a, b); return b;
}

/* the number of passes of the blocks' FFTs after levels split levels, odd or
   even */
static int split_leaf_odd(const int *ifac, int levels) {
  int sub[IFAC_MAX_SIZE];
  if (!levels) return ifac[1] & 1;
  split_sub_ifac(ifac, sub);
  return split_leaf_odd(sub, levels - 1);
}

/*
  The 4x4 blocks of the complex finalize (after the forward passes) and
  preprocess (before the backward ones), each shared by its three loops:
  FUNC_CPLX_FINALIZE, cplx_finalize_block and split_cplx_last_block, and
  FUNC_CPLX_PREPROCESS, cplx_reorder_preprocess and split_top_pre_group.
  Macros, for the reason and with the rules given above PASSF3_BFLY: an
  always-inline function that took the 8 loaded vectors changed the code
  of its callers (with clang for x86-64 SSE, an inner loop of
  split_cplx_last went from 21 to 30 instructions, with more stack
  accesses; with clang for Windows on x64, the loop of
  cplx_reorder_preprocess got longer). They use the caller's temporaries
  sr0, dr0, sr1, dr1, si0, di0, si1 and di1 by name. They are defined
  here, under the SIMD_SZ == 4 of the split transforms, for
  split_top_pre_group, and also used under the later SIMD_SZ == 4 of the
  finalize and preprocess functions: the two conditions must stay the
  same.

  CPLX_FINALIZE_4X4: r0..i3 are the block's 8 vectors, which it transposes
  in place, and w[k*6+0] to w[k*6+5] the twiddles of block k. The real part
  of element 4k+q goes to d0, d2, d4 or d6 (q = 0..3), its imaginary part
  to d1, d3, d5 or d7. After the twiddles, each column is

      [1   1   1   1   0   0   0   0]   [r0]
      [1   0  -1   0   0  -1   0   1]   [r1]
      [1  -1   1  -1   0   0   0   0]   [r2]
      [1   0  -1   0   0   1   0  -1]   [r3]
      [0   0   0   0   1   1   1   1] * [i0]
      [0   1   0  -1   1   0  -1   0]   [i1]
      [0   0   0   0   1  -1   1  -1]   [i2]
      [0  -1   0   1   1   0  -1   0]   [i3]

  CPLX_PREPROCESS_4X4, its inverse, works in place on r0..i3; w0 to w5 are
  the twiddles of the block.
*/
#define CPLX_FINALIZE_4X4(r0, i0, r1, i1, r2, i2, r3, i3, w, k,                \
                          d0, d1, d2, d3, d4, d5, d6, d7)                      \
  VTRANSPOSE4(r0,r1,r2,r3);                                                    \
  VTRANSPOSE4(i0,i1,i2,i3);                                                    \
  VCPLXMUL(r1,i1,w[k*6+0],w[k*6+1]);                                           \
  VCPLXMUL(r2,i2,w[k*6+2],w[k*6+3]);                                           \
  VCPLXMUL(r3,i3,w[k*6+4],w[k*6+5]);                                           \
  sr0 = VADD(r0,r2); dr0 = VSUB(r0, r2);                                       \
  sr1 = VADD(r1,r3); dr1 = VSUB(r1, r3);                                       \
  si0 = VADD(i0,i2); di0 = VSUB(i0, i2);                                       \
  si1 = VADD(i1,i3); di1 = VSUB(i1, i3);                                       \
  d0 = VADD(sr0, sr1); d1 = VADD(si0, si1);                                    \
  d2 = VADD(dr0, di1); d3 = VSUB(di0, dr1);                                    \
  d4 = VSUB(sr0, sr1); d5 = VSUB(si0, si1);                                    \
  d6 = VSUB(dr0, di1); d7 = VADD(di0, dr1)

#define CPLX_PREPROCESS_4X4(r0, i0, r1, i1, r2, i2, r3, i3,                    \
                            w0, w1, w2, w3, w4, w5)                            \
  sr0 = VADD(r0,r2); dr0 = VSUB(r0, r2);                                       \
  sr1 = VADD(r1,r3); dr1 = VSUB(r1, r3);                                       \
  si0 = VADD(i0,i2); di0 = VSUB(i0, i2);                                       \
  si1 = VADD(i1,i3); di1 = VSUB(i1, i3);                                       \
  r0 = VADD(sr0, sr1); i0 = VADD(si0, si1);                                    \
  r1 = VSUB(dr0, di1); i1 = VADD(di0, dr1);                                    \
  r2 = VSUB(sr0, sr1); i2 = VSUB(si0, si1);                                    \
  r3 = VADD(dr0, di1); i3 = VSUB(di0, dr1);                                    \
  VCPLXMULCONJ(r1,i1,w0,w1);                                                   \
  VCPLXMULCONJ(r2,i2,w2,w3);                                                   \
  VCPLXMULCONJ(r3,i3,w4,w5);                                                   \
  VTRANSPOSE4(r0,r1,r2,r3);                                                    \
  VTRANSPOSE4(i0,i1,i2,i3)

/*
  The first pass of a split complex transform (cfft_split_blocks_ps) fused
  with the sweep before it: the UNINTERLEAVE2 of the forward transform
  (SPLIT_TOP_IL), or the FUNC_CPLX_PREPROCESS (SPLIT_TOP_PRE) or
  cplx_reorder_preprocess (SPLIT_TOP_RPRE) of the backward one. That saves
  a sweep over the array, which out of cache made 4 to 7% of a transform.
  The butterflies are those of passf3/4/5_loop_ps with l1 == 1, for the
  same results bit for bit (PASSF3_BFLY, passf4_bfly_ps, PASSF5_BFLY), in
  a loop of their own rather than a load option of those loops: that cost
  double-precision complex transforms in cache up to 3.4% on an M2.

  The p inputs of element m of the pass are elements m + j*M (block j) of
  what the sweep writes. The preprocess makes 4 elements, 4G to 4G+3, from
  the 8 vectors of its group G, so the backward pass needs M % 4 == 0
  (split_top_fused). It preprocesses SPLIT_TOP_CHUNK_BYTES of each block
  into tmp, the scratch array of the blocks' DFTs, then runs the pass over
  them. Read group by group, the 4p streams of the reorder (4 per block)
  made the ordered backward transform up to 12% slower than the two sweeps
  on an M2, and chunks of 2 KiB were still slower. Chunks of 64 to 512 KiB
  were about equally fast on the M2, of 16 to 256 KiB on a MediaTek MT6878.
*/
#define SPLIT_TOP_IL   0
#define SPLIT_TOP_PRE  1
#define SPLIT_TOP_RPRE 2
#ifndef SPLIT_TOP_CHUNK_BYTES
#  define SPLIT_TOP_CHUNK_BYTES 131072 /* of each block */
#endif
#define SPLIT_TOP_STACK_BYTES 16384 /* the chunks of all blocks, in place */

/* x[0..7]: elements 4G to 4G+3 (real and imaginary vectors) of the output of
   FUNC_CPLX_PREPROCESS (mode SPLIT_TOP_PRE) or of cplx_reorder_preprocess
   (SPLIT_TOP_RPRE) of in; dk = Ncvec/4 */
static ALWAYS_INLINE(void) split_top_pre_group(int mode, const v4sf *in, size_t G, size_t dk,
                                                const v4sf *e, v4sf *x) {
  v4sf r0, i0, r1, i1, r2, i2, r3, i3;
  v4sf sr0, dr0, sr1, dr1, si0, di0, si1, di1;
  if (mode == SPLIT_TOP_PRE) {
    const v4sf *g = in + 8*G;
    r0 = g[0]; i0 = g[1]; r1 = g[2]; i1 = g[3];
    r2 = g[4]; i2 = g[5]; r3 = g[6]; i3 = g[7];
  } else {
    const v4sf *g = in + 2*G;
    UNINTERLEAVE2(g[0], g[1], r0, i0);
    UNINTERLEAVE2(g[2*dk], g[2*dk+1], r1, i1);
    UNINTERLEAVE2(g[4*dk], g[4*dk+1], r2, i2);
    UNINTERLEAVE2(g[6*dk], g[6*dk+1], r3, i3);
  }
  e += 6*G;
  CPLX_PREPROCESS_4X4(r0, i0, r1, i1, r2, i2, r3, i3, e[0], e[1], e[2], e[3], e[4], e[5]);
  x[0] = r0; x[1] = i0; x[2] = r1; x[3] = i1;
  x[4] = r2; x[5] = i2; x[6] = r3; x[7] = i3;
}

/* the butterflies of passf3_loop_ps, passf4_loop_ps and passf5_loop_ps for
   element i/2: input j is x[2j], x[2j+1], output j goes to ch[i + j*ido] */
static ALWAYS_INLINE(void) split_top_bfly3(const v4sf *x, v4sf *ch, int i, int ido,
                                            const float *wa1, const float *wa2,
                                            const float fsign, const int pf) {
  static const float taur = (float)-0.5;
  float taui = (float)0.86602540378443864676*fsign;
  v4sf tr2, ti2, cr2, ci2, cr3, ci3, dr2, di2, dr3, di3;
  float wr1, wi1, wr2, wi2;
  PF_PREFETCH(pf, ch + i, 1);
  PF_PREFETCH(pf, ch + i + ido, 1);
  PF_PREFETCH(pf, ch + i + 2*ido, 1);
  PASSF3_BFLY(x[0], x[1], x[2], x[3], x[4], x[5], wa1, wa2, i,
              ch[i], ch[i+1], ch[i+ido], ch[i+ido+1], ch[i+2*ido], ch[i+2*ido+1]);
}

/* the radix-4 butterflies of split_top_loop for e elements (x[8s..8s+7]:
   element s) at i: passf4_bfly_ps; with e = 2 each output stream gets its two
   elements, a whole 64-byte line with 16-byte vectors, at a time */
static ALWAYS_INLINE(void) split_top_bfly4(const v4sf *x, v4sf *ch, int i, int ido, const float *wa,
                                            const float fsign, const int pf, const int e) {
  v4sf o[8], q[8];
  int j;
  PF_PREFETCH(pf, ch + i, 1);
  PF_PREFETCH(pf, ch + i + 1*ido, 1);
  PF_PREFETCH(pf, ch + i + 2*ido, 1);
  PF_PREFETCH(pf, ch + i + 3*ido, 1);
  if (e == 1) {
    passf4_bfly_ps(x, 2, wa + i, wa + ido + i, wa + 2*ido + i, fsign, ch + i, ido);
    return;
  }
  passf4_bfly_ps(x, 2, wa + i, wa + ido + i, wa + 2*ido + i, fsign, o, 2);
  passf4_bfly_ps(x + 8, 2, wa + i + 2, wa + ido + i + 2, wa + 2*ido + i + 2, fsign, q, 2);
  for (j = 0; j < 4; ++j) {
    ch[i + j*ido] = o[2*j]; ch[i + j*ido + 1] = o[2*j+1]; ch[i + j*ido + 2] = q[2*j]; ch[i + j*ido + 3] = q[2*j+1];
  }
}

static ALWAYS_INLINE(void) split_top_bfly5(const v4sf *x, v4sf *ch, int i, int ido,
                                            const float *wa1, const float *wa2,
                                            const float *wa3, const float *wa4, const float fsign) {
  static const float tr11 = (float)0.30901699437494742410;
  const float ti11 = (float)0.95105651629515357212*fsign;
  static const float tr12 = (float)-0.80901699437494742410;
  const float ti12 = (float)0.58778525229247312917*fsign;
  v4sf ci2, ci3, ci4, ci5, di3, di4, di5, di2, cr2, cr3, cr5, cr4, ti2, ti3,
    ti4, ti5, dr3, dr4, dr5, dr2, tr2, tr3, tr4, tr5;
  float wr1, wi1, wr2, wi2, wr3, wi3, wr4, wi4;
  /* passf5_loop_ps's cc_ref(i-1, j) and cc_ref(i, j) */
#define xr(j) x[2*((j)-1)]
#define xi(j) x[2*((j)-1)+1]
  PASSF5_BFLY(xr(1), xi(1), xr(2), xi(2), xr(3), xi(3), xr(4), xi(4), xr(5), xi(5),
              wa1, wa2, wa3, wa4, i,
              ch[i], ch[i + 1], ch[i + ido], ch[i + ido + 1], ch[i + 2*ido], ch[i + 2*ido + 1],
              ch[i + 3*ido], ch[i + 3*ido + 1], ch[i + 4*ido], ch[i + 4*ido + 1]);
#undef xr
#undef xi
}

/* e elements at i (x[2p*s..]: element s); e > 1 only with p == 4 */
static ALWAYS_INLINE(void) split_top_bfly(const int p, const v4sf *x, v4sf *ch, int i, int ido,
                                           const float *wa, const float fsign, const int pf, const int e) {
  if (p == 3) split_top_bfly3(x, ch, i, ido, wa, wa + ido, fsign, pf);
  else if (p == 4) split_top_bfly4(x, ch, i, ido, wa, fsign, pf, e);
  else split_top_bfly5(x, ch, i, ido, wa, wa + ido, wa + 2*ido, wa + 3*ido, fsign);
}

/* the radix-p pass with l1 == 1 over the p blocks of M elements of what the
   sweep of mode would write from in, into ch; wa, fsign as for passfp_ps */
static ALWAYS_INLINE(void) split_top_loop(const int p, const int mode, int M, const v4sf *in,
                                           v4sf *ch, const float *wa, const v4sf *e, v4sf *tmp,
                                           size_t chunk, const float fsign, const int pf) {
  const int ido = 2*M;
  /* elements per step: 2 with PF_LINES, p == 4 and 16-byte vectors, so that
     each output stream gets a whole 64-byte line at a time (ido = 2M, a
     multiple of 8: split_top_fused) */
  const int ne = (pf & PF_LINES) && p == 4 && sizeof(v4sf) == 16 ? 2 : 1;
  v4sf x[2*5*2];
  int i, j, s;
  if (mode == SPLIT_TOP_IL) {
    for (i = 0; i < ido; i += 2*ne) {
      for (s = 0; s < ne; ++s) {
        for (j = 0; j < p; ++j) {
          UNINTERLEAVE2(in[i + 2*s + j*ido], in[i + 2*s + j*ido + 1], x[2*p*s + 2*j], x[2*p*s + 2*j+1]);
        }
      }
      split_top_bfly(p, x, ch, i, ido, wa, fsign, pf, ne);
    }
  } else {
    /* the preprocess of SPLIT_TOP_CHUNK_BYTES of each block into tmp, then
       the pass over them: reading the 4p streams of the reorder group by
       group, or in chunks of 2 KiB, took more time than the sweep it saves */
    size_t dk = (size_t)p*M/4, Mg = M/4, g0, g, gn;
    size_t C = chunk / (8*sizeof(v4sf)); /* groups; tmp holds p*8*C vectors */
    if (C > Mg) C = Mg;
    if (C < 1) C = 1;
    for (g0 = 0; g0 < Mg; g0 += gn) {
      gn = Mg - g0 < C ? Mg - g0 : C;
      for (j = 0; j < p; ++j) {
        for (g = 0; g < gn; ++g) {
          split_top_pre_group(mode, in, j*Mg + g0 + g, dk, e, tmp + 8*(j*C + g));
        }
      }
      for (i = 0; i < (int)(8*gn); i += 2*ne) {
        for (s = 0; s < ne; ++s) {
          for (j = 0; j < p; ++j) {
            x[2*p*s + 2*j] = tmp[8*j*C + i + 2*s]; x[2*p*s + 2*j+1] = tmp[8*j*C + i + 2*s + 1];
          }
        }
        split_top_bfly(p, x, ch, (int)(8*g0) + i, ido, wa, fsign, pf, ne);
      }
    }
  }
}

/* whether split_top_ps does the first pass of a split complex transform with
   p = ifac[2] of n = p*M (else the sweep and cfft_pass_ps do) */
static int split_top_fused(int p, int M) {
  return (p == 3 || p == 4 || p == 5) && M % 4 == 0;
}

/* the pass for radix P and mode MODE (fsign FS) with the flags pf: only P == 4
   has a PF_LINES version. One function per radix and mode: with all of them
   in split_top_ps, MSVC's x64 code generator took 388 s on it with SSE2's
   two-vector f64 type, and hours once radix 4 had its PF_LINES versions */
#define SPLIT_TOP_FN(NAME, P, MODE, FS) \
  static NEVER_INLINE(void) NAME(int M, const v4sf *in, v4sf *ch, const float *wa, const v4sf *e, \
                                 v4sf *tmp, size_t chunk, int pf) { \
    (void)pf; \
    if (PF_ON && (pf & PF_ALL)) { \
      if (LN_ON && P == 4 && (pf & PF_LINES)) split_top_loop(P, MODE, M, in, ch, wa, e, tmp, chunk, FS, PF_ALL | PF_LINES); \
      else split_top_loop(P, MODE, M, in, ch, wa, e, tmp, chunk, FS, PF_ALL); \
    } else { \
      if (LN_ON && P == 4 && (pf & PF_LINES)) split_top_loop(P, MODE, M, in, ch, wa, e, tmp, chunk, FS, PF_LINES); \
      else split_top_loop(P, MODE, M, in, ch, wa, e, tmp, chunk, FS, 0); \
    } \
  }
SPLIT_TOP_FN(split_top3_il_ps, 3, SPLIT_TOP_IL, -1)
SPLIT_TOP_FN(split_top3_pre_ps, 3, SPLIT_TOP_PRE, +1)
SPLIT_TOP_FN(split_top3_rpre_ps, 3, SPLIT_TOP_RPRE, +1)
SPLIT_TOP_FN(split_top4_il_ps, 4, SPLIT_TOP_IL, -1)
SPLIT_TOP_FN(split_top4_pre_ps, 4, SPLIT_TOP_PRE, +1)
SPLIT_TOP_FN(split_top4_rpre_ps, 4, SPLIT_TOP_RPRE, +1)
SPLIT_TOP_FN(split_top5_il_ps, 5, SPLIT_TOP_IL, -1)
SPLIT_TOP_FN(split_top5_pre_ps, 5, SPLIT_TOP_PRE, +1)
SPLIT_TOP_FN(split_top5_rpre_ps, 5, SPLIT_TOP_RPRE, +1)
#undef SPLIT_TOP_FN

/* mode SPLIT_TOP_IL is the forward transform (tmp unused), the others are
   backward: they preprocess chunk bytes of each block at a time into tmp
   (p*chunk bytes, or 2*p*M vectors), which is neither in nor ch */
static void split_top_ps(int p, int mode, int M, const v4sf *in, v4sf *ch, const float *wa,
                         const v4sf *e, v4sf *tmp, size_t chunk, int pf) {
  assert(split_top_fused(p, M) && in != ch);
#define SPLIT_TOP_P(P) do { \
    if (mode == SPLIT_TOP_IL) split_top##P##_il_ps(M, in, ch, wa, e, tmp, chunk, pf); \
    else if (mode == SPLIT_TOP_PRE) split_top##P##_pre_ps(M, in, ch, wa, e, tmp, chunk, pf); \
    else split_top##P##_rpre_ps(M, in, ch, wa, e, tmp, chunk, pf); \
  } while (0)
  if (p == 3) SPLIT_TOP_P(3);
  else if (p == 4) SPLIT_TOP_P(4);
  else SPLIT_TOP_P(5);
#undef SPLIT_TOP_P
}

/* split_top_ps in place, for the backward transform: there is no third array
   for the chunks, so the pass reads a copy of x, made in y, with the chunks on
   the stack, and writes x. It so computes as out of place (a compiler may
   contract a*b + c into an FMA in one code path and not in another, and then
   the results would differ in place). Out of line, so that the stack array is
   not in the frame of every transform (a probe per call, which cost the
   shortest transforms on x86 up to 19%). */
static NEVER_INLINE(void) split_top_inplace_ps(int p, int mode, int M, v4sf *x, v4sf *y,
                                                const float *wa, const v4sf *e, int pf) {
  v4sf stk[SPLIT_TOP_STACK_BYTES / sizeof(v4sf)] PF_STACK_ARRAY_ALIGN;
  size_t k;
  for (k = 0; k < 2*(size_t)p*M; ++k) y[k] = x[k];
  split_top_ps(p, mode, M, y, x, wa, e, stk, SPLIT_TOP_STACK_BYTES / 5, pf);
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
typedef struct {
  const float *wa; /* the pass's twiddles */
  int ip, l1, ido;
} pass_geom;

/* the passes of the transform of length n (in vectors: n complex ones if
   cplx, else n real ones) with factors ifac and twiddles wa */
static void pass_plan(int n, const int *ifac, const float *wa, int cplx, pass_geom *pass) {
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
static NEVER_INLINE(v4sf *) rfftf1_plan_ps(int nf, const pass_geom *pass, const v4sf *input_readonly,
                                           v4sf *work1, v4sf *work2, int pf_mask) {
  v4sf *in  = (v4sf*)input_readonly;
  v4sf *out = (in == work2 ? work1 : work2);
  int k;
  const int pf = pf_mask & PF_PASS; /* the same for every pass */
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
static ALWAYS_INLINE(void) rfftb1_plan_passes(int first, int last, const pass_geom *pass, int pf,
                                              v4sf **in, v4sf **out, v4sf *work1, v4sf *work2) {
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
static NEVER_INLINE(v4sf *) rfftb1_plan_ps(int nf, const pass_geom *pass, const v4sf *input_readonly,
                                           v4sf *work1, v4sf *work2, int pf_mask) {
  v4sf *in  = (v4sf*)input_readonly;
  v4sf *out = (in == work2 ? work1 : work2);
  const int pf = pf_mask & PF_PASS;
  /* as in rfftb1_ps */
  const int pf_first = (pf_mask & PF_FIRST ? PF_ALL : 0) | (pf_mask & PF_LINES);
  (void)pf; (void)pf_first;
  assert(in != out);
#if PF_ON
  /* the first pass on its own, as in rfftb1_ps */
  rfftb1_plan_passes(0, 0, pass, pf_first, &in, &out, work1, work2);
  rfftb1_plan_passes(1, nf - 1, pass, pf, &in, &out, work1, work2);
#else
  rfftb1_plan_passes(0, nf - 1, pass, pf, &in, &out, work1, work2);
#endif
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
static NEVER_INLINE(v4sf *) cfftf1_plan_ps(int nf, const pass_geom *pass, const v4sf *input_readonly,
                                           v4sf *work1, v4sf *work2, int isign, int pf_mask) {
  v4sf *in  = (v4sf*)input_readonly;
  v4sf *out = (in == work2 ? work1 : work2);
  int k;
  const int pf = pf_mask & PF_PASS; /* the same for every pass */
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
static NEVER_INLINE(v4sf *) cfftf_il_ps(int nf, const pass_geom *pass, const v4sf *in, v4sf *x, v4sf *y,
                                        int pf_mask) {
  int p = pass[0].ip, M = pass[0].ido, k;
  const int isign = -1, pf = pf_mask & PF_PASS;
  v4sf *work1 = x, *work2 = y, *out = y;
  assert(in != x && x != y && pass[0].l1 == 1 && split_top_fused(p, M));
  /* the functions of split_top_ps, called directly: a call of split_top_ps
     here changed the code that compilers made of its other modes */
  if (p == 3) split_top3_il_ps(M, in, x, pass[0].wa, 0, 0, 0, pf);
  else if (p == 4) split_top4_il_ps(M, in, x, pass[0].wa, 0, 0, 0, pf);
  else split_top5_il_ps(M, in, x, pass[0].wa, 0, 0, 0, pf);
  in = x;
  CFFT_PLAN_PASSES(1, nf - 1);
  return (v4sf*)in;
}

/* The backward complex transform of a setup that is not split: as
   cfftf1_plan_ps(nf, pass, input, work1, work2, +1, pf_mask) followed by
   the INTERLEAVE2 sweep over its result, but the last pass writes its
   output interleaved. Returns work1 or work2, the one with the result. */
static NEVER_INLINE(v4sf *) cfftb_il_ps(int nf, const pass_geom *pass, const v4sf *input, v4sf *work1,
                                        v4sf *work2, int pf_mask) {
  const v4sf *in = input;
  v4sf *out = (in == work2 ? work1 : work2);
  int k, last;
  const int isign = +1, pf = pf_mask & PF_PASS;
  assert(in != out && work1 != work2);
  CFFT_PLAN_PASSES(0, nf - 2);
  last = pass[nf - 1].ip;
  if (last == 8) passb8_il_ps(pass[nf - 1].l1, in, out, pf);
  else if (last == 6) passb6_il_ps(pass[nf - 1].l1, in, out, pf);
  else {
    assert(last == 4); /* cffti1_ps puts 8, 6 or 4 last */
    passb4_il_ps(pass[nf - 1].l1, in, out, pf);
  }
  return out;
}

/* complex transforms of at least this length (N) that are not split run
   cfftf_il_ps (if split_top_fused) and cfftb_il_ps (setup->top_il). At
   N = 32 the fused sweeps lost 3 to 8% on a Core i7-8700B and a Neoverse
   N2 (and won 6% on a Xeon 6975P and on Cobalt 100 f64); at N = 48 they
   won up to 22% (Core i7-8700B), 15% (Xeon 6975P) and 12% (EPYC 7763). */
#define TOP_IL_FWD 1
#define TOP_IL_BWD 2
#ifndef PFFFT_TOP_IL_MIN_N
#  define PFFFT_TOP_IL_MIN_N 48
#endif

#endif /* SIMD_SZ == 4 */

#undef CFFT_PLAN_PASSES
#undef PASSF3_BFLY
#undef PASSF5_BFLY
#undef RADF3_BFLY
#undef RADB3_BFLY
#undef RADF4_FIRST
#undef RADB4_FIRST
#undef RADF4_LAST
#undef RADB4_LAST
#undef PF_PREFETCH
#undef PF_CALL
#undef PF_ON
#undef PF_PREFETCH_DIST
#undef PF_NO_PREFETCH


struct SETUP_STRUCT { PFFFT_SETUP_EXTRA /* a build that dispatches: the table of its variant, first */
  int     N;
  int     Ncvec;  /* nb of complex simd vectors (N/4 if PFFFT_COMPLEX, N/8 if PFFFT_REAL) */
  /* hold the decomposition into small integers of N */
  int ifac[IFAC_MAX_SIZE]; /* N, number of factors, factors (admitted values: 2, 3, 4, 5, 6 or 8) */
  pffft_transform_t transform;
  v4sf *data;     /* allocated room for twiddle coefs */
  float *e;       /* points into 'data', N/4*3 elements */
  float *twiddle; /* points into 'data', N/4 elements */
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
  pf_thresholds thr; /* the thresholds of pf_flags(), for the blocks of split transforms */
  pf_thresholds thr_lv; /* thr for a sweep per level (compose 0) */
#if SIMD_SZ == 4
  pass_geom pass[IFAC_MAX_SIZE - 2]; /* the pass plan (pass_plan), for the transform if it is not split */
#endif
};

/* The thresholds that depend on the CPU (pffft_tuning_t, in bytes per
   array): split_max_* for split_levels(), prefetch_min_* and whole_lines_min_*
   for pf_flags(), radix6_max for rffti1_ps. */
void pffft_priv_cpu_tuning(pffft_tuning_t *t); /* pffft_common.c */

static void default_tuning(pffft_tuning_t *t) {
  pffft_priv_cpu_tuning(t);
}

void FUNC_DEFAULT_TUNING(pffft_tuning_t *tuning, size_t size) {
  pffft_tuning_t t;
  if (size < sizeof t.size) return;
  default_tuning(&t);
  /* the fields that the caller's struct has room for */
  if (size > sizeof t) size = sizeof t;
  memcpy(tuning, &t, size);
  tuning->size = size;
}


/* The fields of the setup for transform_long, from its split and nf_odd;
   level_sweeps_min is split_level_sweeps_min_* of its tuning */
#define IP_COMPOSE_FWD 1
#define IP_COMPOSE_BWD 2

static NEVER_INLINE(void) setup_long_path(SETUP_STRUCT *s, size_t level_sweeps_min) {
  size_t leaves = 1;
  int l;
  s->top_il = 0;
  s->bwd_flip = 0;
  s->ip_compose = 0;
  s->thr.compose = 0;
  s->nf_odd_lv = s->nf_odd;
#if SIMD_SZ == 4
  for (l = 0; l < s->split; ++l) leaves *= (size_t)s->ifac[2 + l];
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
  if (s->transform == PFFFT_COMPLEX && !s->split && s->Ncvec*SIMD_SZ >= PFFFT_TOP_IL_MIN_N)
    s->top_il = TOP_IL_BWD | (split_top_fused(s->ifac[2], s->Ncvec / s->ifac[2]) ? TOP_IL_FWD : 0);
#else
  (void)level_sweeps_min; (void)leaves; (void)l;
#endif
  s->thr_lv = s->thr;
  s->thr_lv.compose = 0;
  s->long_path = s->split || s->top_il;
}

static SETUP_STRUCT *new_setup(int N, pffft_transform_t transform, const pffft_tuning_t *t) {
  SETUP_STRUCT *s = 0;
  int k, m;
  size_t array_bytes;
  /* validate N for negative values or potential int overflow */
  if (N < 0) {
    return s;
  }
  if (N > (1<<26)) {
    /* higher values of N will make you enter in the integer overflow world... */
    assert(0);
    return s;
  }
  /* unfortunately, the fft size must be a multiple of 16 for complex FFTs
     and 32 for real FFTs -- a lot of stuff would need to be rewritten to
     handle other cases (or maybe just switch to a scalar fft, I don't know..) */
  if (transform == PFFFT_REAL)    { if ((N%(2*SIMD_SZ*SIMD_SZ)) || N<=0) return s; }
  if (transform == PFFFT_COMPLEX) { if ((N%(  SIMD_SZ*SIMD_SZ)) || N<=0) return s; }
  s = (SETUP_STRUCT*)malloc(sizeof(SETUP_STRUCT));
  if (!s) return 0;
  /* assert((N % 32) == 0); */
  s->N = N;
  s->transform = transform;
  /* nb of complex simd vectors */
  s->Ncvec = (transform == PFFFT_REAL ? N/2 : N)/SIMD_SZ;
  s->data = (v4sf*)FUNC_ALIGNED_MALLOC(2*s->Ncvec * sizeof(v4sf));
  if (!s->data) { free(s); return 0; }
  s->e = (float*)s->data;
  s->twiddle = (float*)(s->data + (2*s->Ncvec*(SIMD_SZ-1))/SIMD_SZ);

  for (k=0; k < s->Ncvec; ++k) {
    int i = k/SIMD_SZ;
    int j = k%SIMD_SZ;
    for (m=0; m < SIMD_SZ-1; ++m) {
      /* cos and sin of -2*pi*(m+1)*k/N */
      float *c = &s->e[(2*(i*3 + m) + 0) * SIMD_SZ + j], *sn = &s->e[(2*(i*3 + m) + 1) * SIMD_SZ + j];
      cos_sin_2pi_ps((m+1)*k, N, c, sn);
      *sn = -*sn;
    }
  }

  if (transform == PFFFT_REAL) {
    rffti1_ps(N/SIMD_SZ, s->twiddle, s->ifac, t->radix6_max);
  } else {
    cffti1_ps(N/SIMD_SZ, s->twiddle, s->ifac);
  }
  array_bytes = 2*(size_t)s->Ncvec*sizeof(v4sf);
  s->thr.pf_min = transform == PFFFT_REAL ? t->prefetch_min_real : t->prefetch_min_complex;
  s->thr.ln_min = transform == PFFFT_REAL ? t->whole_lines_min_real : t->whole_lines_min_complex;
#if PF_WIDE
  s->thr.rows_min = transform == PFFFT_REAL ? t->wide_rows_min_real : t->wide_rows_min_complex;
  s->thr.rows_max = transform == PFFFT_REAL ? t->wide_rows_max_real : t->wide_rows_max_complex;
  /* real transforms have no [re | im] kernels */
  s->thr.ri_min = transform == PFFFT_REAL ? (size_t)-1 : t->wide_ri_min_complex;
  s->thr.ri4_max = t->wide_ri4_max_complex;
  s->thr.ri6_max = t->wide_ri6_max_complex;
  s->thr.ri8_max = t->wide_ri8_max_complex;
#endif
  s->pf = pf_flags(array_bytes, s->thr);
  s->split = 0;
  s->nf_odd = s->ifac[1] & 1;
#if SIMD_SZ == 4 /* the split transforms need SIMD_SZ == 4 (split_cplx_last) */
  {
    int vec_per_elem = (transform == PFFFT_REAL ? 1 : 2), n = 2*s->Ncvec/vec_per_elem;
    s->split = split_levels(n, s->ifac, vec_per_elem,
                            transform == PFFFT_REAL ? t->split_max_real : t->split_max_complex);
    s->nf_odd = split_leaf_odd(s->ifac, s->split);
    pass_plan(n, s->ifac, s->twiddle, transform == PFFFT_COMPLEX, s->pass);
  }
#endif
  setup_long_path(s, transform == PFFFT_REAL ? t->split_level_sweeps_min_real : t->split_level_sweeps_min_complex);

  /* check that N is decomposable with allowed prime factors */
  for (k=0, m=1; k < s->ifac[1]; ++k) { m *= s->ifac[2+k]; }
  if (m != N/SIMD_SZ) {
    FUNC_DESTROY(s); s = 0;
  }

  return s;
}

SETUP_STRUCT *FUNC_NEW_SETUP(int N, pffft_transform_t transform) {
  pffft_tuning_t t;
  default_tuning(&t);
  return new_setup(N, transform, &t);
}

SETUP_STRUCT *FUNC_NEW_SETUP_TUNED(int N, pffft_transform_t transform, const pffft_tuning_t *tuning) {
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
#undef TUNING_FIELD
  }
  return new_setup(N, transform, &t);
}


void FUNC_DESTROY(SETUP_STRUCT *s) {
  if (!s)
    return;
  FUNC_ALIGNED_FREE(s->data);
  free(s);
}

#if ( SIMD_SZ == 4 )    /* !defined(PFFFT_SIMD_DISABLE) */

/* [0 0 1 2 3 4 5 6 7 8] -> [0 8 7 6 5 4 3 2 1] */
static void reversed_copy(int N, const v4sf *in, int in_stride, v4sf *out) {
  v4sf g0, g1;
  int k;
  INTERLEAVE2(in[0], in[1], g0, g1); in += in_stride;

  *--out = VSWAPHL(g0, g1); /* [g0l, g0h], [g1l g1h] -> [g1l, g0h] */
  for (k=1; k < N; ++k) {
    v4sf h0, h1;
    INTERLEAVE2(in[0], in[1], h0, h1); in += in_stride;
    *--out = VSWAPHL(g1, h0);
    *--out = VSWAPHL(h0, h1);
    g1 = h1;
  }
  *--out = VSWAPHL(g1, g0);
}

static void unreversed_copy(int N, const v4sf *in, v4sf *out, int out_stride) {
  v4sf g0, g1, h0, h1;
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

void FUNC_ZREORDER(const SETUP_STRUCT *setup, const float *in, float *out, pffft_direction_t direction) {
  int k, N = setup->N, Ncvec = setup->Ncvec;
  const v4sf *vin = (const v4sf*)in;
  v4sf *vout = (v4sf*)out;
  assert(in != out && VALIGNED(in) && VALIGNED(out));
  if (setup->transform == PFFFT_REAL) {
    int dk = N/32;
    if (direction == PFFFT_FORWARD) {
      for (k=0; k < dk; ++k) {
        INTERLEAVE2(vin[k*8 + 0], vin[k*8 + 1], vout[2*(0*dk + k) + 0], vout[2*(0*dk + k) + 1]);
        INTERLEAVE2(vin[k*8 + 4], vin[k*8 + 5], vout[2*(2*dk + k) + 0], vout[2*(2*dk + k) + 1]);
      }
      reversed_copy(dk, vin+2, 8, (v4sf*)(out + N/2));
      reversed_copy(dk, vin+6, 8, (v4sf*)(out + N));
    } else {
      for (k=0; k < dk; ++k) {
        UNINTERLEAVE2(vin[2*(0*dk + k) + 0], vin[2*(0*dk + k) + 1], vout[k*8 + 0], vout[k*8 + 1]);
        UNINTERLEAVE2(vin[2*(2*dk + k) + 0], vin[2*(2*dk + k) + 1], vout[k*8 + 4], vout[k*8 + 5]);
      }
      unreversed_copy(dk, (v4sf*)(in + N/4), (v4sf*)(out + N - 6*SIMD_SZ), -8);
      unreversed_copy(dk, (v4sf*)(in + 3*N/4), (v4sf*)(out + N - 2*SIMD_SZ), -8);
    }
  } else {
    if (direction == PFFFT_FORWARD) {
      for (k=0; k < Ncvec; ++k) {
        int kk = (k/4) + (k%4)*(Ncvec/4);
        INTERLEAVE2(vin[k*2], vin[k*2+1], vout[kk*2], vout[kk*2+1]);
      }
    } else {
      for (k=0; k < Ncvec; ++k) {
        int kk = (k/4) + (k%4)*(Ncvec/4);
        UNINTERLEAVE2(vin[kk*2], vin[kk*2+1], vout[k*2], vout[k*2+1]);
      }
    }
  }
}

void FUNC_CPLX_FINALIZE(int Ncvec, const v4sf *in, v4sf *out, const v4sf *e) {
  int k, dk = Ncvec/SIMD_SZ; /* number of 4x4 matrix blocks */
  v4sf r0, i0, r1, i1, r2, i2, r3, i3;
  v4sf sr0, dr0, sr1, dr1, si0, di0, si1, di1;
  assert(in != out);
  for (k=0; k < dk; ++k) {
    r0 = in[8*k+0]; i0 = in[8*k+1];
    r1 = in[8*k+2]; i1 = in[8*k+3];
    r2 = in[8*k+4]; i2 = in[8*k+5];
    r3 = in[8*k+6]; i3 = in[8*k+7];
    CPLX_FINALIZE_4X4(r0, i0, r1, i1, r2, i2, r3, i3, e, k, r0, i0, r1, i1, r2, i2, r3, i3);

    *out++ = r0; *out++ = i0; *out++ = r1; *out++ = i1;
    *out++ = r2; *out++ = i2; *out++ = r3; *out++ = i3;
  }
}

void FUNC_CPLX_PREPROCESS(int Ncvec, const v4sf *in, v4sf *out, const v4sf *e) {
  int k, dk = Ncvec/SIMD_SZ; /* number of 4x4 matrix blocks */
  v4sf r0, i0, r1, i1, r2, i2, r3, i3;
  v4sf sr0, dr0, sr1, dr1, si0, di0, si1, di1;
  assert(in != out);
  for (k=0; k < dk; ++k) {
    r0 = in[8*k+0]; i0 = in[8*k+1];
    r1 = in[8*k+2]; i1 = in[8*k+3];
    r2 = in[8*k+4]; i2 = in[8*k+5];
    r3 = in[8*k+6]; i3 = in[8*k+7];
    CPLX_PREPROCESS_4X4(r0, i0, r1, i1, r2, i2, r3, i3,
                        e[k*6+0], e[k*6+1], e[k*6+2], e[k*6+3], e[k*6+4], e[k*6+5]);
    *out++ = r0; *out++ = i0; *out++ = r1; *out++ = i1;
    *out++ = r2; *out++ = i2; *out++ = r3; *out++ = i3;
  }
}


static ALWAYS_INLINE(void) FUNC_REAL_FINALIZE_4X4(const v4sf *in0, const v4sf *in1, const v4sf *in,
                            const v4sf *e, v4sf *out) {
  v4sf r0, i0, r1, i1, r2, i2, r3, i3;
  v4sf sr0, dr0, sr1, dr1, si0, di0, si1, di1;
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

/* the 8 scalars of block 0 of the real finalize (FUNC_REAL_FINALIZE and
   real_finalize_reorder), from cr and ci, the first and the last input
   vector, with s = 1/sqrt(2), in the caller's floats xr0 .. xi3:

    [cr0 cr1 cr2 cr3 ci0 ci1 ci2 ci3]

    [Xr(1)]  ] [1   1   1   1   0   0   0   0]
    [Xr(N/4) ] [0   0   0   0   1   s   0  -s]
    [Xr(N/2) ] [1   0  -1   0   0   0   0   0]
    [Xr(3N/4)] [0   0   0   0   1  -s   0   s]
    [Xi(1)   ] [1  -1   1  -1   0   0   0   0]
    [Xi(N/4) ] [0   0   0   0   0  -s  -1  -s]
    [Xi(N/2) ] [0  -1   0   1   0   0   0   0]
    [Xi(3N/4)] [0   0   0   0   0  -s   1  -s]

   SET(j, x) puts x into lane 0 of output vector j: through memory in
   FUNC_REAL_FINALIZE (REAL_FINALIZE_SET_MEM, which writes the caller's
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

static NEVER_INLINE(void) FUNC_REAL_FINALIZE(int Ncvec, const v4sf *in, v4sf *out, const v4sf *e) {
  int k, dk = Ncvec/SIMD_SZ; /* number of 4x4 matrix blocks */
  /* fftpack order is f0r f1r f1i f2r f2i ... f(n-1)r f(n-1)i f(n)r */

  v4sf_union cr, ci, *uout = (v4sf_union*)out;
  v4sf save = in[7], zero=VZERO();
  float xr0, xi0, xr1, xi1, xr2, xi2, xr3, xi3;
  static const float s = (float)(M_SQRT1_2);

  cr.v = in[0]; ci.v = in[Ncvec*2-1];
  assert(in != out);
  FUNC_REAL_FINALIZE_4X4(&zero, &zero, in+1, e, out);

  REAL_FINALIZE_EDGE(REAL_FINALIZE_SET_MEM);

  for (k=1; k < dk; ++k) {
    v4sf save_next = in[8*k+7];
    FUNC_REAL_FINALIZE_4X4(&save, &in[8*k+0], in + 8*k+1,
                           e + k*6, out + k*8);
    save = save_next;
  }

}

static ALWAYS_INLINE(void) FUNC_REAL_PREPROCESS_4X4(const v4sf *in,
                                             const v4sf *e, v4sf *out, int first) {
  v4sf r0=in[0], i0=in[1], r1=in[2], i1=in[3], r2=in[4], i2=in[5], r3=in[6], i3=in[7];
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

  v4sf sr0 = VADD(r0,r3), dr0 = VSUB(r0,r3);
  v4sf sr1 = VADD(r1,r2), dr1 = VSUB(r1,r2);
  v4sf si0 = VADD(i0,i3), di0 = VSUB(i0,i3);
  v4sf si1 = VADD(i1,i2), di1 = VSUB(i1,i2);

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

/* the edges of the real preprocess (FUNC_REAL_PREPROCESS and
   real_reorder_preprocess), in the caller's Xr, Xi (v4sf_union) and floats
   cr0 .. ci3. REAL_PREPROCESS_GATHER: lane 0 of vectors 2q and 2q+1 of
   block 0, src, before it is preprocessed, for q = 0..3.
   REAL_PREPROCESS_EDGE: from those, with s = sqrt(2), the 4 lanes of the
   first output vector (cr0..cr3) and of the last (ci0..ci3), uout[0] and
   uout[2*Ncvec-1]:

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
  Xr.f[q] = ((float*)src)[8*q];                                                \
  Xi.f[q] = ((float*)src)[8*q+4]
#define REAL_PREPROCESS_EDGE(uout, Ncvec)                                      \
  cr0=(Xr.f[0]+Xi.f[0]) + 2*Xr.f[2]; uout[0].f[0] = cr0;                       \
  cr1=(Xr.f[0]-Xi.f[0]) - 2*Xi.f[2]; uout[0].f[1] = cr1;                       \
  cr2=(Xr.f[0]+Xi.f[0]) - 2*Xr.f[2]; uout[0].f[2] = cr2;                       \
  cr3=(Xr.f[0]-Xi.f[0]) + 2*Xi.f[2]; uout[0].f[3] = cr3;                       \
  ci0= 2*(Xr.f[1]+Xr.f[3]);                       uout[2*Ncvec-1].f[0] = ci0;  \
  ci1= s*(Xr.f[1]-Xr.f[3]) - s*(Xi.f[1]+Xi.f[3]); uout[2*Ncvec-1].f[1] = ci1;  \
  ci2= 2*(Xi.f[3]-Xi.f[1]);                       uout[2*Ncvec-1].f[2] = ci2;  \
  ci3=-s*(Xr.f[1]-Xr.f[3]) - s*(Xi.f[1]+Xi.f[3]); uout[2*Ncvec-1].f[3] = ci3

static NEVER_INLINE(void) FUNC_REAL_PREPROCESS(int Ncvec, const v4sf *in, v4sf *out, const v4sf *e) {
  int k, dk = Ncvec/SIMD_SZ; /* number of 4x4 matrix blocks */
  /* fftpack order is f0r f1r f1i f2r f2i ... f(n-1)r f(n-1)i f(n)r */

  v4sf_union Xr, Xi, *uout = (v4sf_union*)out;
  float cr0, ci0, cr1, ci1, cr2, ci2, cr3, ci3;
  static const float s = (float)M_SQRT2;
  assert(in != out);
  for (k=0; k < 4; ++k) {
    REAL_PREPROCESS_GATHER(in, k);
  }

  FUNC_REAL_PREPROCESS_4X4(in, e, out+1, 1); /* will write only 6 values */

  for (k=1; k < dk; ++k) {
    FUNC_REAL_PREPROCESS_4X4(in+8*k, e + k*6, out-1+k*8, 0);
  }

  REAL_PREPROCESS_EDGE(uout, Ncvec);
}


/*
  The ordered transforms: FUNC_ZREORDER fused with the step before it
  (forward) or after it (backward), which saves a sweep over the data. Each
  4x4 block of the finalize or preprocess step is reordered right away.
*/

#ifdef VPAIRS
/*
  Pair access (AVX double, see VPAIRS). INTERLEAVE2(a, b, ...) makes the
  pairs [a[j], b[j]], j = 0..3, of which each vector holds two; the stores of
  a reordered stream put each pair at its place on its own, and the loads of
  the backward transforms gather them. Pair q of 4x4 block k goes to (comes
  from) pair 4k + q of a forward stream and pair (4dk - 4k - q) mod 4dk of a
  backward one (dk blocks), which the vector code reaches with VSWAPHL and a
  carry from block to block. A pair is two floats (doubles) of the stream.
*/
/* [a[j], b[j]] to pj, j = 0..3 */
static ALWAYS_INLINE(void) store_pairs(v4sf a, v4sf b, float *p0, float *p1, float *p2, float *p3) {
  v4sf lo, hi;
  VPAIRS(a, b, lo, hi); /* [a0 b0 a2 b2], [a1 b1 a3 b3] */
  VSTORE_PAIR_LO(p0, lo);
  VSTORE_PAIR_LO(p1, hi);
  VSTORE_PAIR_HI(p2, lo);
  VSTORE_PAIR_HI(p3, hi);
}

/* the inverse: *a = [p0[0] p1[0] p2[0] p3[0]], *b = [p0[1] p1[1] p2[1] p3[1]] */
static ALWAYS_INLINE(void) load_pairs(const float *p0, const float *p1, const float *p2, const float *p3,
                                      v4sf *a, v4sf *b) {
  v4sf t0 = VLOAD_PAIRS(p0, p2), t1 = VLOAD_PAIRS(p1, p3);
  VPAIRS(t0, t1, *a, *b);
}

/* INTERLEAVE2(a, b, p[0], p[1]) and UNINTERLEAVE2(p[0], p[1], a, b) */
#  define INTERLEAVE2_TO(a, b, p) store_pairs(a, b, (float*)(p), (float*)(p) + 2, (float*)(p) + 4, (float*)(p) + 6)
#  define UNINTERLEAVE2_FROM(p, a, b) \
     load_pairs((const float*)(p), (const float*)(p) + 2, (const float*)(p) + 4, (const float*)(p) + 6, &(a), &(b))
#else
#  define INTERLEAVE2_TO(a, b, p) INTERLEAVE2(a, b, (p)[0], (p)[1])
#  define UNINTERLEAVE2_FROM(p, a, b) UNINTERLEAVE2((p)[0], (p)[1], a, b)
#endif

/* the 4x4 block k of cplx_finalize_reorder, with the same arithmetic: element
   4k+q in x[2q], x[2q+1] */
static ALWAYS_INLINE(void) cplx_finalize_block(const v4sf *in, const v4sf *e, int k, v4sf *x) {
  v4sf r0, i0, r1, i1, r2, i2, r3, i3;
  v4sf sr0, dr0, sr1, dr1, si0, di0, si1, di1;
  r0 = in[8*k+0]; i0 = in[8*k+1];
  r1 = in[8*k+2]; i1 = in[8*k+3];
  r2 = in[8*k+4]; i2 = in[8*k+5];
  r3 = in[8*k+6]; i3 = in[8*k+7];
  CPLX_FINALIZE_4X4(r0, i0, r1, i1, r2, i2, r3, i3, e, k, x[0], x[1], x[2], x[3], x[4], x[5], x[6], x[7]);
}

/* the loop of cplx_finalize_reorder, nb blocks per step (a constant) */
static ALWAYS_INLINE(void) cplx_finalize_reorder_loop(int dk, const v4sf *in, v4sf *out, const v4sf *e,
                                                       const int nb) {
  int k, s;
  v4sf x[2][8];
  /* element 4k+q goes to k + q*dk; one pointer per q, which gcc stores
     through in pairs (with out + 2*(q*dk + k) it doesn't) */
  v4sf *out0 = out, *out1 = out + 2*dk, *out2 = out + 4*dk, *out3 = out + 6*dk;
  for (k=0; k < dk; k += nb) {
    for (s = 0; s < nb; ++s) cplx_finalize_block(in, e, k + s, x[s]);
    for (s = 0; s < nb; ++s) INTERLEAVE2_TO(x[s][0], x[s][1], out0 + 2*(k + s));
    for (s = 0; s < nb; ++s) INTERLEAVE2_TO(x[s][2], x[s][3], out1 + 2*(k + s));
    for (s = 0; s < nb; ++s) INTERLEAVE2_TO(x[s][4], x[s][5], out2 + 2*(k + s));
    for (s = 0; s < nb; ++s) INTERLEAVE2_TO(x[s][6], x[s][7], out3 + 2*(k + s));
  }
}

/* FUNC_CPLX_FINALIZE, then FUNC_ZREORDER forward. lines (PF_LINES): with
   16-byte vectors, two blocks per step, so that each of the 4 streams gets
   a whole 64-byte line (4 vectors) at a time rather than half of one */
static NEVER_INLINE(void) cplx_finalize_reorder(int Ncvec, const v4sf *in, v4sf *out, const v4sf *e,
                                                int lines) {
  int dk = Ncvec/SIMD_SZ; /* number of 4x4 matrix blocks */
  assert(in != out);
  if (lines && sizeof(v4sf) == 16 && dk % 2 == 0) cplx_finalize_reorder_loop(dk, in, out, e, 2);
  else cplx_finalize_reorder_loop(dk, in, out, e, 1);
}

/* FUNC_ZREORDER backward, then FUNC_CPLX_PREPROCESS */
static NEVER_INLINE(void) cplx_reorder_preprocess(int Ncvec, const v4sf *in, v4sf *out, const v4sf *e) {
  int k, dk = Ncvec/SIMD_SZ; /* number of 4x4 matrix blocks */
  v4sf r0, i0, r1, i1, r2, i2, r3, i3;
  v4sf sr0, dr0, sr1, dr1, si0, di0, si1, di1;
  const v4sf *in0 = in, *in1 = in + 2*dk, *in2 = in + 4*dk, *in3 = in + 6*dk;
  assert(in != out);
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
}

#ifndef VPAIRS
/* the loop of real_finalize_reorder, nb blocks per step (a constant); o:
   block 0, which the caller has computed. Each stream gets its vectors in
   ascending order, 2*nb at a time: with nb = 2 (PF_LINES, 16-byte vectors,
   dk even) or 32-byte vectors a whole 64-byte line. The backward streams lie
   a vector off the lines (block 0 writes one vector), so each step writes
   the vector of the block before (carried in ca, cb), its own and the first
   of the next block, or that of the last vector, which comes from block 0
   (fa0, fb0). */
static ALWAYS_INLINE(void) real_finalize_reorder_loop(int dk, const v4sf *in, v4sf *out, const v4sf *e,
                                                       v4sf *o, const int nb) {
  v4sf *fa = out, *fb = out + 4*dk;            /* forward streams */
  v4sf *ra = out + 4*dk, *rb = out + 8*dk;     /* backward streams, filled from the end */
  v4sf q[8], ga0, ga1, gb0, gb1, ca, cb, ha, hb, fa0, fb0, a0, a1, b0, b1;
  v4sf x0, x1, y0, y1, h0, h1, n0, n1, j0, j1, m0, m1;
  int k;
  INTERLEAVE2(o[2], o[3], ga0, ga1); ca = VSWAPHL(ga0, ga1); ha = ga1; fa0 = ga0;
  INTERLEAVE2(o[6], o[7], gb0, gb1); cb = VSWAPHL(gb0, gb1); hb = gb1; fb0 = gb0;
  INTERLEAVE2(o[0], o[1], a0, a1);
  INTERLEAVE2(o[4], o[5], b0, b1);
  if (nb == 1) {
    fa[0] = a0; fa[1] = a1; fa += 2;
    fb[0] = b0; fb[1] = b1; fb += 2;
    for (k=1; k < dk; ++k) {
      FUNC_REAL_FINALIZE_4X4(&in[8*k-1], &in[8*k+0], in + 8*k+1, e + k*6, o);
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
    FUNC_REAL_FINALIZE_4X4(&in[8*k-1], &in[8*k+0], in + 8*k+1, e + k*6, o);
    INTERLEAVE2(o[0], o[1], x0, x1);
    INTERLEAVE2(o[4], o[5], y0, y1);
    INTERLEAVE2(o[2], o[3], h0, h1);
    INTERLEAVE2(o[6], o[7], n0, n1);
    if (k + 1 < dk) {
      FUNC_REAL_FINALIZE_4X4(&in[8*k+7], &in[8*k+8], in + 8*k+9, e + k*6+6, q);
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
#endif

/* FUNC_REAL_FINALIZE, then FUNC_ZREORDER forward. The finalize writes a
   block of 8 vectors o[0..7] per k; the reorder sends o[0..1] and o[4..5]
   forward from out and out + N/2, o[2..3] and o[6..7] backward from out + N/2
   and out + N, as reversed_copy does (real_finalize_reorder_loop). lines
   (PF_LINES): each stream a whole 64-byte line at a time. */
static NEVER_INLINE(void) real_finalize_reorder(int Ncvec, const v4sf *in, v4sf *out, const v4sf *e,
                                                int lines) {
  int dk = Ncvec/SIMD_SZ; /* number of 4x4 matrix blocks */
  v4sf o[8];
  v4sf cr_v = in[0], ci_v = in[Ncvec*2-1], zero = VZERO();
  float xr0, xi0, xr1, xi1, xr2, xi2, xr3, xi3;
  v4sf_union cr, ci;
  static const float s = (float)(M_SQRT1_2);
  assert(in != out);
  cr.v = cr_v; ci.v = ci_v;

  /* block 0, as FUNC_REAL_FINALIZE, with its lanes 0 set in registers
     (VSET_LANE0): set through memory, GCC and MSVC kept o[] there and loaded
     each vector right after the store of its lane, which store forwarding
     cannot serve, a stall of 10 to 15 cycles per vector */
  FUNC_REAL_FINALIZE_4X4(&zero, &zero, in+1, e, o);
  REAL_FINALIZE_EDGE(REAL_FINALIZE_SET_REG);

#ifdef VPAIRS
  (void)lines; /* each stream gets a whole line per block */
  {
    /* the streams of o[0..1], o[2..3], o[4..5], o[6..7]; m floats each */
    float *A = (float*)out, *C = (float*)(out + 2*dk), *B = (float*)(out + 4*dk), *D = (float*)(out + 6*dk);
    const int m = 8*dk;
    int k;
    INTERLEAVE2_TO(o[0], o[1], A);
    INTERLEAVE2_TO(o[4], o[5], B);
    store_pairs(o[2], o[3], C, C + m - 2, C + m - 4, C + m - 6);
    store_pairs(o[6], o[7], D, D + m - 2, D + m - 4, D + m - 6);
    for (k=1; k < dk; ++k) {
      float *c = C + m - 8*k, *d = D + m - 8*k;
      FUNC_REAL_FINALIZE_4X4(&in[8*k-1], &in[8*k+0], in + 8*k+1, e + k*6, o);
      INTERLEAVE2_TO(o[0], o[1], A + 8*k);
      INTERLEAVE2_TO(o[4], o[5], B + 8*k);
      store_pairs(o[2], o[3], c, c - 2, c - 4, c - 6);
      store_pairs(o[6], o[7], d, d - 2, d - 4, d - 6);
    }
  }
#else
  if (lines && sizeof(v4sf) == 16 && dk % 2 == 0) real_finalize_reorder_loop(dk, in, out, e, o, 2);
  else real_finalize_reorder_loop(dk, in, out, e, o, 1);
#endif
}

/* block k of the forward split_cplx_last, with the same arithmetic, from
   the elements at block *j, index *m on (which it advances): element 4k+q in
   x[2q], x[2q+1] */
static ALWAYS_INLINE(void) split_cplx_last_block(int p, int M, const v4sf *src, const v4sf *e, int k,
                                                 int *j, int *m, v4sf *x) {
  v4sf r[4], i[4];
  v4sf sr0, dr0, sr1, dr1, si0, di0, si1, di1;
  int q;
  for (q=0; q < 4; ++q) {
    const v4sf *s = src + 2*((size_t)*j*M + *m);
    r[q] = s[0]; i[q] = s[1];
    if (++*j == p) { *j = 0; ++*m; }
  }
  CPLX_FINALIZE_4X4(r[0], i[0], r[1], i[1], r[2], i[2], r[3], i[3], e, k,
                    x[0], x[1], x[2], x[3], x[4], x[5], x[6], x[7]);
}

/* The last step of a split complex transform (cfft_split_blocks_ps): the
   interleave of its p blocks of M, fused with FUNC_CPLX_FINALIZE (forward,
   reorder == 0), with that and FUNC_ZREORDER (forward, reorder == 1), or with
   the INTERLEAVE2 that ends a backward transform (backward == 1). Element K of
   the DFT is element K / p of block K % p. */
/* the forward loop of split_cplx_last, nb blocks per step (a constant) */
static ALWAYS_INLINE(void) split_cplx_last_loop(int p, int M, const v4sf *src, v4sf *out, const v4sf *e,
                                                 int reorder, const int nb) {
  int k, q, s, dk = p*M/SIMD_SZ;
  int j = 0, m = 0; /* block and index of element 4k + q */
  v4sf x[2][8];
  /* one pointer per q, as in cplx_finalize_reorder_loop */
  v4sf *out0 = out, *out1 = out + 2*dk, *out2 = out + 4*dk, *out3 = out + 6*dk;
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

static NEVER_INLINE(void) split_cplx_last(int p, int M, const v4sf *src, v4sf *out, const v4sf *e,
                                          int backward, int reorder, int lines) {
  int Ncvec = p*M, k, dk = Ncvec/SIMD_SZ;
  int j = 0, m = 0; /* block and index of element k */
  assert(src != out);
  if (backward) {
    for (k=0; k < Ncvec; ++k) {
      const v4sf *y = src + 2*((size_t)j*M + m);
      INTERLEAVE2(y[0], y[1], out[2*k], out[2*k+1]);
      if (++j == p) { j = 0; ++m; }
    }
    return;
  }
  /* with the reorder, PF_LINES and 16-byte vectors two blocks per step, so
     that each of the 4 streams gets a whole 64-byte line at a time */
  if (reorder && lines && sizeof(v4sf) == 16 && dk % 2 == 0) split_cplx_last_loop(p, M, src, out, e, 1, 2);
  else split_cplx_last_loop(p, M, src, out, e, reorder, 1);
}

/* block k of the forward split_cplx_last_composed, as split_cplx_last_block */
static ALWAYS_INLINE(void) split_cplx_last_cblock(const v4sf *src, const v4sf *e, int k, split_pos *pos, v4sf *x) {
  v4sf r[4], i[4];
  v4sf sr0, dr0, sr1, dr1, si0, di0, si1, di1;
  int q;
  for (q=0; q < 4; ++q) {
    const v4sf *s = src + 2*pos->off;
    r[q] = s[0]; i[q] = s[1];
    split_pos_next(pos);
  }
  CPLX_FINALIZE_4X4(r[0], i[0], r[1], i[1], r[2], i[2], r[3], i[3], e, k,
                    x[0], x[1], x[2], x[3], x[4], x[5], x[6], x[7]);
}

static ALWAYS_INLINE(void) split_cplx_last_cloop(int Ncvec, const v4sf *src, v4sf *out, const v4sf *e,
                                                  split_pos *pos, int reorder, const int nb) {
  int k, q, s, dk = Ncvec/SIMD_SZ;
  v4sf x[2][8];
  v4sf *out0 = out, *out1 = out + 2*dk, *out2 = out + 4*dk, *out3 = out + 6*dk;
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
static NEVER_INLINE(void) split_cplx_last_composed(int Ncvec, const int *ifac, int levels, const v4sf *src,
                                                   v4sf *out, const v4sf *e, int backward, int reorder, int lines) {
  split_pos pos;
  int k, dk = Ncvec/SIMD_SZ;
  assert(src != out);
  split_pos_init(&pos, Ncvec, ifac, levels);
  if (backward) {
    for (k=0; k < Ncvec; ++k) {
      const v4sf *y = src + 2*pos.off;
      INTERLEAVE2(y[0], y[1], out[2*k], out[2*k+1]);
      split_pos_next(&pos);
    }
    return;
  }
  if (reorder && lines && sizeof(v4sf) == 16 && dk % 2 == 0) split_cplx_last_cloop(Ncvec, src, out, e, &pos, 1, 2);
  else split_cplx_last_cloop(Ncvec, src, out, e, &pos, reorder, 1);
}

#ifndef VPAIRS
/* one vector pair of unreversed_copy(dk, in, ...): the pair it writes j-th */
static ALWAYS_INLINE(void) unreversed_pair(int j, int dk, const v4sf *in, v4sf *o0, v4sf *o1) {
  v4sf a = in[2*j], b = in[2*j+1], c = in[j == dk-1 ? 0 : 2*j+2];
  v4sf h0 = VSWAPHL(b, c), g1 = VSWAPHL(a, b);
  UNINTERLEAVE2(h0, g1, *o0, *o1);
}
#endif

/* block k of what FUNC_ZREORDER backward writes from in, which holds dk
   4x4 blocks */
static ALWAYS_INLINE(void) zreorder_backward_block(int k, int dk, const v4sf *in, v4sf *blk) {
#ifdef VPAIRS
  /* the streams of blk[0..1], blk[2..3], blk[4..5], blk[6..7]; m floats each */
  const float *A = (const float*)in, *C = (const float*)(in + 2*dk);
  const float *B = (const float*)(in + 4*dk), *D = (const float*)(in + 6*dk);
  const int m = 8*dk;
  const float *c = C + m - 8*k, *d = D + m - 8*k;
  UNINTERLEAVE2_FROM(A + 8*k, blk[0], blk[1]);
  UNINTERLEAVE2_FROM(B + 8*k, blk[4], blk[5]);
  load_pairs(k ? c : C, c - 2, c - 4, c - 6, &blk[2], &blk[3]);
  load_pairs(k ? d : D, d - 2, d - 4, d - 6, &blk[6], &blk[7]);
#else
  UNINTERLEAVE2(in[2*k], in[2*k+1], blk[0], blk[1]);
  UNINTERLEAVE2(in[2*(2*dk+k)], in[2*(2*dk+k)+1], blk[4], blk[5]);
  unreversed_pair(dk-1-k, dk, in + 2*dk, &blk[2], &blk[3]);
  unreversed_pair(dk-1-k, dk, in + 6*dk, &blk[6], &blk[7]);
#endif
}

/* FUNC_ZREORDER backward, then FUNC_REAL_PREPROCESS. Block 0, which also
   gives the scalars of the edges, comes before the loop, which then holds
   nothing but the other blocks. */
static NEVER_INLINE(void) real_reorder_preprocess(int Ncvec, const v4sf *in, v4sf *out, const v4sf *e) {
  int k, q, dk = Ncvec/SIMD_SZ; /* number of 4x4 matrix blocks */
  v4sf_union Xr, Xi, *uout = (v4sf_union*)out;
  v4sf blk[8];
  float cr0, ci0, cr1, ci1, cr2, ci2, cr3, ci3;
  static const float s = (float)M_SQRT2;
  assert(in != out);
  zreorder_backward_block(0, dk, in, blk);
  for (q=0; q < 4; ++q) {
    REAL_PREPROCESS_GATHER(blk, q);
  }
  FUNC_REAL_PREPROCESS_4X4(blk, e, out+1, 1); /* will write only 6 values */
  for (k=1; k < dk; ++k) {
    zreorder_backward_block(k, dk, in, blk);
    FUNC_REAL_PREPROCESS_4X4(blk, e + k*6, out-1+k*8, 0);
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
static NEVER_INLINE(int) transform_top_il(const SETUP_STRUCT *setup, const v4sf *vinput, v4sf *buff0,
                                          v4sf *buff1, int ib, pffft_direction_t direction, int ordered) {
  int k, Ncvec = setup->Ncvec, nf_odd = setup->nf_odd;
  v4sf *buff[2];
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
      v4sf *tmp = buff[!nf_odd];
      for (k=0; k < Ncvec; ++k) {
        UNINTERLEAVE2(vinput[k*2], vinput[k*2+1], tmp[k*2], tmp[k*2+1]);
      }
      ib = (cfftf1_plan_ps(setup->ifac[1], setup->pass, tmp, buff[0], buff[1], -1, setup->pf)
            == buff[0] ? 0 : 1);
    }
    if (ordered) cplx_finalize_reorder(Ncvec, buff[ib], buff[!ib], (v4sf*)setup->e, setup->pf & PF_LINES);
    else FUNC_CPLX_FINALIZE(Ncvec, buff[ib], buff[!ib], (v4sf*)setup->e);
    return !ib;
  }
  if (vinput == buff[ib]) {
    ib = !ib; /* may happen when finput == foutput */
  }
  if (ordered) cplx_reorder_preprocess(Ncvec, vinput, buff[ib], (v4sf*)setup->e);
  else FUNC_CPLX_PREPROCESS(Ncvec, vinput, buff[ib], (v4sf*)setup->e);
  return cfftb_il_ps(setup->ifac[1], setup->pass, buff[ib], buff[0], buff[1], setup->pf) == buff[0] ? 0 : 1;
}

/* The transforms of setup->long_path of FUNC_TRANSFORM_INTERNAL: the split
   ones (setup->split) and those of transform_top_il. Out of line, so that
   the driver of all other transforms stays as small as it was before them:
   that path is a large part of the cost of short transforms. buff0 is the
   output, buff1 the work array; ib as in FUNC_TRANSFORM_INTERNAL. Returns
   the index of the array that holds the result. */
static NEVER_INLINE(int) transform_long(const SETUP_STRUCT *setup, const v4sf *vinput, v4sf *buff0, v4sf *buff1,
                                        int ib, pffft_direction_t direction, int ordered) {
  int k, Ncvec = setup->Ncvec, nf_odd = setup->nf_odd;
  v4sf *buff[2];
  const pf_thresholds *thr = &setup->thr;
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
      v4sf *a = buff[!ib], *b = buff[ib];
      /* in place: the copy at the end may be needed (composed, rfftf_split_ps
         picks the arrays) */
      if (!thr->compose && vinput == a) { a = b; b = buff[!ib]; }
      ib = (rfftf_split_ps(Ncvec*2, vinput, a, b, setup->twiddle, setup->ifac, setup->split,
                            *thr) == buff[0] ? 0 : 1);
      if (ordered) real_finalize_reorder(Ncvec, buff[ib], buff[!ib], (v4sf*)setup->e, setup->pf & PF_LINES);
      else FUNC_REAL_FINALIZE(Ncvec, buff[ib], buff[!ib], (v4sf*)setup->e);
    } else {
      /* the result is where the uninterleave writes if nf_odd is 0 */
      v4sf *a = buff[nf_odd], *b = buff[!nf_odd], *res;
      int p = setup->ifac[2];
      if (split_top_fused(p, Ncvec/p)) {
        if (vinput == b) { b = a; a = buff[!nf_odd]; } /* in place: the copy at the end is needed */
        split_top_ps(p, SPLIT_TOP_IL, Ncvec/p, vinput, b, setup->twiddle, 0, 0, 0, setup->pf & PF_PASS);
        res = cfft_split_sub_ps(Ncvec, a, b, setup->twiddle, setup->ifac, -1, setup->split, *thr);
      } else {
        for (k=0; k < Ncvec; ++k) {
          UNINTERLEAVE2(vinput[k*2], vinput[k*2+1], a[k*2], a[k*2+1]);
        }
        res = cfft_split_blocks_ps(Ncvec, a, b, setup->twiddle, setup->ifac, -1, setup->split, *thr);
      }
      if (thr->compose && setup->split >= 2) /* always 2 or more where composed */
        split_cplx_last_composed(Ncvec, setup->ifac, setup->split, res, res == a ? b : a,
                                 (v4sf*)setup->e, 0, ordered, setup->pf & PF_LINES);
      else
        split_cplx_last(setup->ifac[2], Ncvec/setup->ifac[2], res, res == a ? b : a,
                        (v4sf*)setup->e, 0, ordered, setup->pf & PF_LINES);
      ib = (res == buff[0]); /* the other one */
    }
    if (setup->transform == PFFFT_REAL) ib = !ib;
  } else {
    if (setup->transform == PFFFT_REAL && thr->compose && setup->bwd_flip) ib = !ib;
    if (vinput == buff[ib]) {
      ib = !ib; /* may happen when finput == foutput */
    }
    if (setup->transform == PFFFT_REAL) {
      if (ordered) real_reorder_preprocess(Ncvec, vinput, buff[ib], (v4sf*)setup->e);
      else FUNC_REAL_PREPROCESS(Ncvec, vinput, buff[ib], (v4sf*)setup->e);
      ib = (rfftb_split_ps(Ncvec*2, buff[ib], buff[!ib], setup->twiddle, setup->ifac, setup->split,
                            *thr) == buff[0] ? 0 : 1);
    } else {
      /* the result is where the preprocess writes if nf_odd is 0 */
      v4sf *a = buff[nf_odd], *b = buff[!nf_odd], *res;
      int p = setup->ifac[2];
      if (split_top_fused(p, Ncvec/p)) {
        int mode = ordered ? SPLIT_TOP_RPRE : SPLIT_TOP_PRE;
        if (vinput != a && vinput != b) {
          split_top_ps(p, mode, Ncvec/p, vinput, b, setup->twiddle, (v4sf*)setup->e, a,
                       SPLIT_TOP_CHUNK_BYTES, setup->pf & PF_PASS);
        } else {
          if (vinput == a) { a = b; b = buff[nf_odd]; } /* b is vinput */
          split_top_inplace_ps(p, mode, Ncvec/p, b, a, setup->twiddle, (v4sf*)setup->e, setup->pf & PF_PASS);
        }
        res = cfft_split_sub_ps(Ncvec, a, b, setup->twiddle, setup->ifac, +1, setup->split, *thr);
      } else {
        if (vinput == a) { a = b; b = buff[nf_odd]; } /* in place: the copy at the end is needed */
        if (ordered) cplx_reorder_preprocess(Ncvec, vinput, a, (v4sf*)setup->e);
        else FUNC_CPLX_PREPROCESS(Ncvec, vinput, a, (v4sf*)setup->e);
        res = cfft_split_blocks_ps(Ncvec, a, b, setup->twiddle, setup->ifac, +1, setup->split, *thr);
      }
      if (thr->compose && setup->split >= 2) /* always 2 or more where composed */
        split_cplx_last_composed(Ncvec, setup->ifac, setup->split, res, res == a ? b : a,
                                 (v4sf*)setup->e, 1, 0, 0);
      else
        split_cplx_last(setup->ifac[2], Ncvec/setup->ifac[2], res, res == a ? b : a,
                        (v4sf*)setup->e, 1, 0, 0);
      ib = (res == buff[0]); /* the other one */
    }
  }
  return ib;
}

/* FUNC_TRANSFORM_INTERNAL with the work array scratch (not NULL) */
static ALWAYS_INLINE(void) transform_body(const SETUP_STRUCT *setup, const float *finput, float *foutput,
                                          v4sf *scratch, pffft_direction_t direction, int ordered) {
  int k, Ncvec   = setup->Ncvec;
  int nf_odd = setup->nf_odd;
  const v4sf *vinput = (const v4sf*)finput;
  v4sf *voutput      = (v4sf*)foutput;
  v4sf *buff[2];
  /* the reordering of the ordered transforms is fused with the step next to
     it, so it takes no step of its own */
  int ib = (nf_odd ? 1 : 0);

  buff[0] = voutput;
  buff[1] = scratch;
  assert(VALIGNED(finput) && VALIGNED(foutput));

  /* assert(finput != foutput); */
  if (setup->long_path) {
    ib = transform_long(setup, vinput, buff[0], buff[1], ib, direction, ordered);
  } else if (direction == PFFFT_FORWARD) {
    ib = !ib;
    if (setup->transform == PFFFT_REAL) {
      ib = (rfftf1_plan_ps(setup->ifac[1], setup->pass, vinput, buff[ib], buff[!ib],
                           setup->pf) == buff[0] ? 0 : 1);
      if (ordered) real_finalize_reorder(Ncvec, buff[ib], buff[!ib], (v4sf*)setup->e, setup->pf & PF_LINES);
      else FUNC_REAL_FINALIZE(Ncvec, buff[ib], buff[!ib], (v4sf*)setup->e);
      ib = !ib;
    } else {
      v4sf *tmp = buff[ib];
      for (k=0; k < Ncvec; ++k) {
        UNINTERLEAVE2(vinput[k*2], vinput[k*2+1], tmp[k*2], tmp[k*2+1]);
      }
      ib = (cfftf1_plan_ps(setup->ifac[1], setup->pass, buff[ib], buff[!ib], buff[ib],
                           -1, setup->pf) == buff[0] ? 0 : 1);
      if (ordered) cplx_finalize_reorder(Ncvec, buff[ib], buff[!ib], (v4sf*)setup->e, setup->pf & PF_LINES);
      else FUNC_CPLX_FINALIZE(Ncvec, buff[ib], buff[!ib], (v4sf*)setup->e);
      ib = !ib;
    }
  } else {
    if (vinput == buff[ib]) {
      ib = !ib; /* may happen when finput == foutput */
    }
    if (setup->transform == PFFFT_REAL) {
      if (ordered) real_reorder_preprocess(Ncvec, vinput, buff[ib], (v4sf*)setup->e);
      else FUNC_REAL_PREPROCESS(Ncvec, vinput, buff[ib], (v4sf*)setup->e);
      ib = (rfftb1_plan_ps(setup->ifac[1], setup->pass, buff[ib], buff[0], buff[1],
                           setup->pf) == buff[0] ? 0 : 1);
    } else {
      if (ordered) cplx_reorder_preprocess(Ncvec, vinput, buff[ib], (v4sf*)setup->e);
      else FUNC_CPLX_PREPROCESS(Ncvec, vinput, buff[ib], (v4sf*)setup->e);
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
      v4sf a = buff[ib][2*k], b = buff[ib][2*k+1];
      voutput[2*k] = a; voutput[2*k+1] = b;
    }
    ib = !ib;
  }
  assert(buff[ib] == voutput);
}

/* FUNC_TRANSFORM_INTERNAL without a work array (scratch NULL): with one on
   the stack, and a copy of transform_body of its own. Out of line, so that
   the transform with the caller's work array allocates nothing on the
   stack at run time: the array in its frame, even of one vector, cost a
   call of ___chkstk_darwin on Apple's platforms, stack-clash probes with
   Ubuntu's gcc, __chkstk with MSVC, and a frame pointer on every call. With
   a call of FUNC_TRANSFORM_INTERNAL here instead of the copy, the
   transforms without a work array lost up to 11% on an M2 (f32 real
   32). */
static NEVER_INLINE(void) transform_on_stack(const SETUP_STRUCT *setup, const float *finput, float *foutput,
                                             pffft_direction_t direction, int ordered) {
  VLA_ARRAY_ON_STACK(v4sf, scratch, setup->Ncvec*2);
  transform_body(setup, finput, foutput, scratch, direction, ordered);
}

void FUNC_TRANSFORM_INTERNAL(const SETUP_STRUCT *setup, const float *finput, float *foutput, v4sf *scratch,
                             pffft_direction_t direction, int ordered) {
  if (!scratch) transform_on_stack(setup, finput, foutput, direction, ordered);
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

void FUNC_ZCONVOLVE_ACCUMULATE(const SETUP_STRUCT *s, const float *a, const float *b, float *ab, float scaling) {
  int Ncvec = s->Ncvec;
  const v4sf *va = (const v4sf*)a;
  const v4sf *vb = (const v4sf*)b;
  v4sf *vab = (v4sf*)ab;

  float ar0, ai0, br0, bi0, abr0, abi0;
  v4sf vscal = LD_PS1(scaling);
  int i;

  assert(VALIGNED(a) && VALIGNED(b) && VALIGNED(ab));
  ar0 = ((v4sf_union*)va)[0].f[0];
  ai0 = ((v4sf_union*)va)[1].f[0];
  br0 = ((v4sf_union*)vb)[0].f[0];
  bi0 = ((v4sf_union*)vb)[1].f[0];
  abr0 = ((v4sf_union*)vab)[0].f[0];
  abi0 = ((v4sf_union*)vab)[1].f[0];

  for (i=0; i < Ncvec; i += 2) {
    v4sf ar, ai, br, bi;
    ZCONV_STEP(2*i, ar, ai, br, bi, ZCONV_ACCUMULATE);
  }
  if (s->transform == PFFFT_REAL) {
    ((v4sf_union*)vab)[0].f[0] = abr0 + ar0*br0*scaling;
    ((v4sf_union*)vab)[1].f[0] = abi0 + ai0*bi0*scaling;
  }
}

void FUNC_ZCONVOLVE_SCALE(const SETUP_STRUCT *s, const float *a, const float *b, float *ab, float scaling) {
  v4sf vscal = LD_PS1(scaling);
  const v4sf *va = (const v4sf*)a;
  const v4sf *vb = (const v4sf*)b;
  v4sf *vab = (v4sf*)ab;
  float sar, sai, sbr, sbi;
  const int NcvecMulTwo = 2*s->Ncvec;  /* int Ncvec = s->Ncvec; */
  int k; /* was i -- but always used "2*i" - except at for() */

  assert(VALIGNED(a) && VALIGNED(b) && VALIGNED(ab));
  sar = ((v4sf_union*)va)[0].f[0];
  sai = ((v4sf_union*)va)[1].f[0];
  sbr = ((v4sf_union*)vb)[0].f[0];
  sbi = ((v4sf_union*)vb)[1].f[0];

  for (k=0; k < NcvecMulTwo; k += 4) {
    v4sf var, vai, vbr, vbi;
    ZCONV_STEP(k, var, vai, vbr, vbi, ZCONV_SCALE);
  }

  if (s->transform == PFFFT_REAL) {
    ((v4sf_union*)vab)[0].f[0] = sar*sbr*scaling;
    ((v4sf_union*)vab)[1].f[0] = sai*sbi*scaling;
  }
}


void FUNC_ZCONVOLVE(const SETUP_STRUCT *s, const float *a, const float *b, float *ab) {
  const v4sf *va = (const v4sf*)a;
  const v4sf *vb = (const v4sf*)b;
  v4sf *vab = (v4sf*)ab;
  float sar, sai, sbr, sbi;
  const int NcvecMulTwo = 2*s->Ncvec;  /* int Ncvec = s->Ncvec; */
  int k; /* was i -- but always used "2*i" - except at for() */

  assert(VALIGNED(a) && VALIGNED(b) && VALIGNED(ab));
  sar = ((v4sf_union*)va)[0].f[0];
  sai = ((v4sf_union*)va)[1].f[0];
  sbr = ((v4sf_union*)vb)[0].f[0];
  sbi = ((v4sf_union*)vb)[1].f[0];

  for (k=0; k < NcvecMulTwo; k += 4) {
    v4sf var, vai, vbr, vbi;
    ZCONV_STEP(k, var, vai, vbr, vbi, ZCONV_PLAIN);
  }

  if (s->transform == PFFFT_REAL) {
    ((v4sf_union*)vab)[0].f[0] = sar*sbr;
    ((v4sf_union*)vab)[1].f[0] = sai*sbi;
  }
}


#undef ZCONV_STEP
#undef ZCONV_ACCUMULATE
#undef ZCONV_SCALE
#undef ZCONV_PLAIN

int FUNC_ZCONVERT_ZP(const SETUP_STRUCT *s, const float *in, float *out, float scaling) {
  int j, nv = s->Ncvec * 2;  /* number of simd vectors: alternating real/imag vector pairs */
  /* no RESTRICT: in may alias out by contract */
  const v4sf *vin = (const v4sf*)in;
  v4sf *vout = (v4sf*)out;
  const float nscaling = scaling / (float)s->N;  /* unit-gain normalization */
  v4sf vs = LD_PS1(nscaling);
  if (s->transform != PFFFT_REAL) return -1;
  assert(VALIGNED(in) && VALIGNED(out));
  /*
    unordered forward REAL layout: even-indexed vectors hold the real
    parts of 4 coefficients each, odd-indexed vectors their imaginary
    parts -- except the very first odd lane, which packs the real
    Nyquist coefficient F(N/2) next to F(0) in vector 0 (same packing
    that pffft_zconvolve_accumulate() treats component-wise).
    Zero-phase form: keep/scale the real vectors, zero the imag
    vectors, keep/scale the Nyquist lane.

    The conversion applies a 1/N factor (times 'scaling'): with
    scaling == 1, transform(x, FORWARD) -> zconvolve_zp() ->
    transform(.., BACKWARD) yields the circular convolution of x
    with the filter at unit gain. */
  vout[0] = VMUL(vin[0], vs);
  {
    /* latch the scaled Nyquist coefficient before zeroing: with
       in == out the vector store below would destroy vin[1].f[0] */
    const float nyquist = ((const v4sf_union*)vin)[1].f[0] * nscaling;
    const v4sf vz = VZERO();
    vout[1] = vz;
    ((v4sf_union*)vout)[1].f[0] = nyquist;
    for (j = 2; j < nv; j += 2) {
      vout[j] = VMUL(vin[j], vs);
      vout[j+1] = vz;
    }
  }
  return 0;
}

int FUNC_ZCONVOLVE_ZP(const SETUP_STRUCT *s, const float *x, const float *hzp, float *ab) {
  int j, np = s->Ncvec;  /* number of real/imag vector pairs */
  /* no RESTRICT: any pair of pointers may alias by contract */
  const v4sf *vx = (const v4sf*)x;
  const v4sf *vh = (const v4sf*)hzp;
  v4sf *vab = (v4sf*)ab;
  if (s->transform != PFFFT_REAL) return -1;
  assert(VALIGNED(x) && VALIGNED(hzp) && VALIGNED(ab));
  /*
    with a zero-phase filter (imag vectors all zero):
    Y_re = X_re * H_re   and   Y_im = X_im * H_re.
    The first two vectors additionally carry the real DC and Nyquist
    coefficients in their f[0] lanes (see FUNC_ZCONVERT_ZP), so that
    pair is finished scalar-wise, component-wise, exactly like
    FUNC_ZCONVOLVE_ACCUMULATE() does. */
  {
    /* note: the Nyquist product reads hv1.f[0], not hv0.f[0] */
    v4sf_union xv1, hv0, hv1;
    xv1.v = vx[1];
    hv0.v = vh[0]; hv1.v = vh[1];
    vab[0] = VMUL(vx[0], vh[0]);
    ((v4sf_union*)vab)[1].f[0] = xv1.f[0] * hv1.f[0];
    ((v4sf_union*)vab)[1].f[1] = xv1.f[1] * hv0.f[1];
    ((v4sf_union*)vab)[1].f[2] = xv1.f[2] * hv0.f[2];
    ((v4sf_union*)vab)[1].f[3] = xv1.f[3] * hv0.f[3];
  }
  for (j = 1; j < np; ++j) {
    v4sf hr = vh[2*j];
    vab[2*j] = VMUL(vx[2*j], hr);
    vab[2*j+1] = VMUL(vx[2*j+1], hr);
  }
  return 0;
}

#else  /* #if ( SIMD_SZ == 4 )   * !defined(PFFFT_SIMD_DISABLE) */

/* standard routine using scalar floats, without SIMD stuff. */

#define pffft_zreorder_nosimd FUNC_ZREORDER
void pffft_zreorder_nosimd(const SETUP_STRUCT *setup, const float *in, float *out, pffft_direction_t direction) {
  int k, N = setup->N;
  if (setup->transform == PFFFT_COMPLEX) {
    for (k=0; k < 2*N; ++k) out[k] = in[k];
    return;
  }
  else if (direction == PFFFT_FORWARD) {
    float x_N = in[N-1];
    for (k=N-1; k > 1; --k) out[k] = in[k-1];
    out[0] = in[0];
    out[1] = x_N;
  } else {
    float x_N = in[1];
    for (k=1; k < N-1; ++k) out[k] = in[k+1];
    out[0] = in[0];
    out[N-1] = x_N;
  }
}

#define pffft_transform_internal_nosimd FUNC_TRANSFORM_INTERNAL
void pffft_transform_internal_nosimd(const SETUP_STRUCT *setup, const float *input, float *output, float *scratch,
                                    pffft_direction_t direction, int ordered);

/* as the transform_on_stack of the SIMD build */
static NEVER_INLINE(void) transform_on_stack(const SETUP_STRUCT *setup, const float *input, float *output,
                                             pffft_direction_t direction, int ordered) {
  VLA_ARRAY_ON_STACK(v4sf, scratch, setup->Ncvec*2);
  pffft_transform_internal_nosimd(setup, input, output, scratch, direction, ordered);
}

void pffft_transform_internal_nosimd(const SETUP_STRUCT *setup, const float *input, float *output, float *scratch,
                                    pffft_direction_t direction, int ordered) {
  int Ncvec   = setup->Ncvec;
  int nf_odd = (setup->ifac[1] & 1);
  float *buff[2];
  int ib;
  if (scratch == 0) {
    transform_on_stack(setup, input, output, direction, ordered);
    return;
  }
  buff[0] = output; buff[1] = scratch;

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
      FUNC_ZREORDER(setup, buff[ib], buff[!ib], PFFFT_FORWARD); ib = !ib;
    }
  } else {
    if (input == buff[ib]) {
      ib = !ib; /* may happen when finput == foutput */
    }
    if (ordered) {
      FUNC_ZREORDER(setup, input, buff[!ib], PFFFT_BACKWARD);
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
      float a = buff[ib][2*k], b = buff[ib][2*k+1];
      output[2*k] = a; output[2*k+1] = b;
    }
    ib = !ib;
  }
  assert(buff[ib] == output);
}

#define pffft_zconvolve_accumulate_nosimd FUNC_ZCONVOLVE_ACCUMULATE
void pffft_zconvolve_accumulate_nosimd(const SETUP_STRUCT *s, const float *a, const float *b,
                                       float *ab, float scaling) {
  int NcvecMulTwo = 2*s->Ncvec;  /* int Ncvec = s->Ncvec; */
  int k; /* was i -- but always used "2*i" - except at for() */

  if (s->transform == PFFFT_REAL) {
    /* take care of the fftpack ordering */
    ab[0] += a[0]*b[0]*scaling;
    ab[NcvecMulTwo-1] += a[NcvecMulTwo-1]*b[NcvecMulTwo-1]*scaling;
    ++ab; ++a; ++b; NcvecMulTwo -= 2;
  }
  for (k=0; k < NcvecMulTwo; k += 2) {
    float ar, ai, br, bi;
    ar = a[k+0]; ai = a[k+1];
    br = b[k+0]; bi = b[k+1];
    VCPLXMUL(ar, ai, br, bi);
    ab[k+0] += ar*scaling;
    ab[k+1] += ai*scaling;
  }
}

#define pffft_zconvolve_scale_nosimd FUNC_ZCONVOLVE_SCALE
void pffft_zconvolve_scale_nosimd(const SETUP_STRUCT *s, const float *a, const float *b,
                                    float *ab, float scaling) {
  int NcvecMulTwo = 2*s->Ncvec;  /* int Ncvec = s->Ncvec; */
  int k; /* was i -- but always used "2*i" - except at for() */

  if (s->transform == PFFFT_REAL) {
    /* take care of the fftpack ordering */
    ab[0] = a[0]*b[0]*scaling;
    ab[NcvecMulTwo-1] = a[NcvecMulTwo-1]*b[NcvecMulTwo-1]*scaling;
    ++ab; ++a; ++b; NcvecMulTwo -= 2;
  }
  for (k=0; k < NcvecMulTwo; k += 2) {
    float ar, ai, br, bi;
    ar = a[k+0]; ai = a[k+1];
    br = b[k+0]; bi = b[k+1];
    VCPLXMUL(ar, ai, br, bi);
    ab[k+0] = ar*scaling;
    ab[k+1] = ai*scaling;
  }
}


#define pffft_zconvolve_nosimd FUNC_ZCONVOLVE
void pffft_zconvolve_nosimd(const SETUP_STRUCT *s, const float *a, const float *b,
                            float *ab) {
  int NcvecMulTwo = 2*s->Ncvec;  /* int Ncvec = s->Ncvec; */
  int k; /* was i -- but always used "2*i" - except at for() */

  if (s->transform == PFFFT_REAL) {
    /* take care of the fftpack ordering */
    ab[0] = a[0]*b[0];
    ab[NcvecMulTwo-1] = a[NcvecMulTwo-1]*b[NcvecMulTwo-1];
    ++ab; ++a; ++b; NcvecMulTwo -= 2;
  }
  for (k=0; k < NcvecMulTwo; k += 2) {
    float ar, ai, br, bi;
    ar = a[k+0]; ai = a[k+1];
    br = b[k+0]; bi = b[k+1];
    VCPLXMUL(ar, ai, br, bi);
    ab[k+0] = ar;
    ab[k+1] = ai;
  }
}


#define pffft_zconvert_zp_nosimd FUNC_ZCONVERT_ZP
int pffft_zconvert_zp_nosimd(const SETUP_STRUCT *s, const float *in, float *out, float scaling) {
  int k, N2 = s->Ncvec * 2;
  float nscaling = scaling / (float)s->N;  /* unit-gain normalization */
  if (s->transform != PFFFT_REAL) return -1;
  out[0] = in[0] * nscaling;
  out[N2-1] = in[N2-1] * nscaling;
  for (k = 1; k < N2-1; k += 2) {
    out[k] = in[k] * nscaling;
    out[k+1] = 0.f;
  }
  return 0;
}

#define pffft_zconvolve_zp_nosimd FUNC_ZCONVOLVE_ZP
int pffft_zconvolve_zp_nosimd(const SETUP_STRUCT *s, const float *x, const float *hzp, float *ab) {
  int k, N2 = s->Ncvec * 2;
  if (s->transform != PFFFT_REAL) return -1;
  ab[0] = x[0] * hzp[0];
  ab[N2-1] = x[N2-1] * hzp[N2-1];
  for (k = 1; k < N2-1; k += 2) {
    float hr = hzp[k];
    ab[k] = x[k] * hr;
    ab[k+1] = x[k+1] * hr;
  }
  return 0;
}

#endif /* #if ( SIMD_SZ == 4 )    * !defined(PFFFT_SIMD_DISABLE) */


/* the caller's work array must be aligned as VALIGNED asks; the one on the
   stack (transform_on_stack) is aligned as stack arrays of vectors are
   (PF_STACK_ARRAY_ALIGN, 64 bytes with MSVC), which in the four-lane scalar
   build of double precision is less */
void FUNC_TRANSFORM_UNORDRD(const SETUP_STRUCT *setup, const float *input, float *output, float *work, pffft_direction_t direction) {
  assert(!work || VALIGNED(work));
  FUNC_TRANSFORM_INTERNAL(setup, input, output, (v4sf*)work, direction, 0);
}

void FUNC_TRANSFORM_ORDERED(const SETUP_STRUCT *setup, const float *input, float *output, float *work, pffft_direction_t direction) {
  assert(!work || VALIGNED(work));
  FUNC_TRANSFORM_INTERNAL(setup, input, output, (v4sf*)work, direction, 1);
}


#if ( SIMD_SZ == 4 )

#define assertv4(v,f0,f1,f2,f3) assert(v.f[0] == (f0) && v.f[1] == (f1) && v.f[2] == (f2) && v.f[3] == (f3))

/* detect bugs with the vector support macros */
PFFFT_EXPORT void FUNC_VALIDATE_SIMD_A(void) {
  float f[16] = { 0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15 };
  v4sf_union a0, a1, a2, a3, t, u;
  memcpy(a0.f, f, 4*sizeof(float));
  memcpy(a1.f, f+4, 4*sizeof(float));
  memcpy(a2.f, f+8, 4*sizeof(float));
  memcpy(a3.f, f+12, 4*sizeof(float));

  t = a0; u = a1; t.v = VZERO();
  printf("VZERO=[%2g %2g %2g %2g]\n", t.f[0], t.f[1], t.f[2], t.f[3]); assertv4(t, 0, 0, 0, 0);
  t.v = VADD(a1.v, a2.v);
  printf("VADD(4:7,8:11)=[%2g %2g %2g %2g]\n", t.f[0], t.f[1], t.f[2], t.f[3]); assertv4(t, 12, 14, 16, 18);
  t.v = VMUL(a1.v, a2.v);
  printf("VMUL(4:7,8:11)=[%2g %2g %2g %2g]\n", t.f[0], t.f[1], t.f[2], t.f[3]); assertv4(t, 32, 45, 60, 77);
  t.v = VMADD(a1.v, a2.v,a0.v);
  printf("VMADD(4:7,8:11,0:3)=[%2g %2g %2g %2g]\n", t.f[0], t.f[1], t.f[2], t.f[3]); assertv4(t, 32, 46, 62, 80);

  INTERLEAVE2(a1.v,a2.v,t.v,u.v);
  printf("INTERLEAVE2(4:7,8:11)=[%2g %2g %2g %2g] [%2g %2g %2g %2g]\n", t.f[0], t.f[1], t.f[2], t.f[3], u.f[0], u.f[1], u.f[2], u.f[3]);
  assertv4(t, 4, 8, 5, 9); assertv4(u, 6, 10, 7, 11);
  UNINTERLEAVE2(a1.v,a2.v,t.v,u.v);
  printf("UNINTERLEAVE2(4:7,8:11)=[%2g %2g %2g %2g] [%2g %2g %2g %2g]\n", t.f[0], t.f[1], t.f[2], t.f[3], u.f[0], u.f[1], u.f[2], u.f[3]);
  assertv4(t, 4, 6, 8, 10); assertv4(u, 5, 7, 9, 11);

  t.v=LD_PS1(f[15]);
  printf("LD_PS1(15)=[%2g %2g %2g %2g]\n", t.f[0], t.f[1], t.f[2], t.f[3]);
  assertv4(t, 15, 15, 15, 15);
  t.v = VSWAPHL(a1.v, a2.v);
  printf("VSWAPHL(4:7,8:11)=[%2g %2g %2g %2g]\n", t.f[0], t.f[1], t.f[2], t.f[3]);
  assertv4(t, 8, 9, 6, 7);
  VTRANSPOSE4(a0.v, a1.v, a2.v, a3.v);
  printf("VTRANSPOSE4(0:3,4:7,8:11,12:15)=[%2g %2g %2g %2g] [%2g %2g %2g %2g] [%2g %2g %2g %2g] [%2g %2g %2g %2g]\n",
         a0.f[0], a0.f[1], a0.f[2], a0.f[3], a1.f[0], a1.f[1], a1.f[2], a1.f[3],
         a2.f[0], a2.f[1], a2.f[2], a2.f[3], a3.f[0], a3.f[1], a3.f[2], a3.f[3]);
  assertv4(a0, 0, 4, 8, 12); assertv4(a1, 1, 5, 9, 13); assertv4(a2, 2, 6, 10, 14); assertv4(a3, 3, 7, 11, 15);
}


static void pffft_assert1( float result, float ref, const char * vartxt, const char * functxt, int * numErrs, const char * f, int lineNo )
{
  if ( !( fabs( result - ref ) < 0.01F ) )
  {
    fprintf(stderr, "%s: assert for %s at %s(%d)\n  expected %f  value %f\n", functxt, vartxt, f, lineNo, ref, result);
    ++(*numErrs);
  }
}

static void pffft_assert4(  vsfscalar v0, vsfscalar v1, vsfscalar v2, vsfscalar v3,
  float a, float b, float c, float d, const char * functxt, int * numErrs, const char * f, int lineNo )
{
  pffft_assert1( v0, a, "[0]", functxt, numErrs, f, lineNo );
  pffft_assert1( v1, b, "[1]", functxt, numErrs, f, lineNo );
  pffft_assert1( v2, c, "[2]", functxt, numErrs, f, lineNo );
  pffft_assert1( v3, d, "[3]", functxt, numErrs, f, lineNo );
}

#define PFFFT_ASSERT4( V, a, b, c, d, FUNCTXT )  pffft_assert4( (V).f[0], (V).f[1], (V).f[2], (V).f[3], a, b, c, d, FUNCTXT, &numErrs, __FILE__, __LINE__ )


PFFFT_EXPORT int FUNC_VALIDATE_SIMD_EX(FILE * DbgOut)
{
  int numErrs = 0;

  {
    v4sf_union C;
    int k;
    for ( k = 0; k < 4; ++k )  C.f[k] = 30 + k+1;

    if (DbgOut) {
      fprintf(DbgOut, "\ninput: { }\n" );
    }
    C.v = VZERO();
    if (DbgOut) {
      fprintf(DbgOut, "VZERO(a) => C) => {\n" );
      fprintf(DbgOut, "  Out C:  %f, %f, %f, %f\n", C.f[0], C.f[1], C.f[2], C.f[3] );
      fprintf(DbgOut, "}\n" );
    }
    PFFFT_ASSERT4( C, 0.0F, 0.0F, 0.0F, 0.0F, "VZERO() Out C" );
  }

  {
    v4sf_union C;
    float a = 42.0F;
    int k;
    for ( k = 0; k < 4; ++k )  C.f[k] = 30 + k+1;

    if (DbgOut) {
      fprintf(DbgOut, "\ninput: a = {\n" );
      fprintf(DbgOut, "  Inp a:  %f\n", a );
      fprintf(DbgOut, "}\n" );
    }
    C.v = LD_PS1(a);
    if (DbgOut) {
      fprintf(DbgOut, "LD_PS1(a) => C) => {\n" );
      fprintf(DbgOut, "  Out C:  %f, %f, %f, %f\n", C.f[0], C.f[1], C.f[2], C.f[3] );
      fprintf(DbgOut, "}\n" );
    }
    PFFFT_ASSERT4( C, 42.0F, 42.0F, 42.0F, 42.0F, "LD_PS1() Out C" );
  }

  {
    v4sf_union C;
    float a[16];
    int numAligned = 0, numUnaligned = 0;
    int k;
    const char * pUn;
    for ( k = 0; k < 16; ++k ) a[k] = k+1;

    for ( k = 0; k + 3 < 16; ++k )
    {
      const float * ptr = &a[k];
      if (DbgOut)
        fprintf(DbgOut, "\ninput: a = [ %f, %f, %f, %f ]\n", ptr[0], ptr[1], ptr[2], ptr[3] );
      if ( VALIGNED(ptr) )
      {
        C.v = VLOAD_ALIGNED( ptr );
        pUn = "";
        ++numAligned;
      }
      else
      {
        C.v = VLOAD_UNALIGNED( ptr );
        pUn = "UN";
        ++numUnaligned;
      }
      if (DbgOut) {
        fprintf(DbgOut, "C = VLOAD_%sALIGNED(&a[%d]) => {\n", pUn, k );
        fprintf(DbgOut, "  Out C:  %f, %f, %f, %f\n", C.f[0], C.f[1], C.f[2], C.f[3] );
        fprintf(DbgOut, "}\n" );
      }
      //PFFFT_ASSERT4( C, 32.0F, 34.0F, 36.0F, 38.0F, "VADD(): Out C" );

      if ( numAligned >= 1 && numUnaligned >= 4 )
        break;
    }
    if ( numAligned < 1 ) {
      fprintf(stderr, "VALIGNED() should have found at least 1 occurence!");
      ++numErrs;
    }
    /* backends without alignment requirements (NEON/WASM float) may accept
       every float address -- then there is no unaligned path to exercise */
    if ( numUnaligned < 4 && !(VALIGNED(&a[1]) && VALIGNED(&a[2]) && VALIGNED(&a[3])) ) {
      fprintf(stderr, "!VALIGNED() should have found at least 4 occurences!");
      ++numErrs;
    }
  }

  {
    v4sf_union A, B, C;
    int k;
    for ( k = 0; k < 4; ++k )  A.f[k] = 10 + k+1;
    for ( k = 0; k < 4; ++k )  B.f[k] = 20 + k+1;
    for ( k = 0; k < 4; ++k )  C.f[k] = 30 + k+1;

    if (DbgOut) {
      fprintf(DbgOut, "\ninput: A,B = {\n" );
      fprintf(DbgOut, "  Inp A:  %f, %f, %f, %f\n", A.f[0], A.f[1], A.f[2], A.f[3] );
      fprintf(DbgOut, "  Inp B:  %f, %f, %f, %f\n", B.f[0], B.f[1], B.f[2], B.f[3] );
      fprintf(DbgOut, "}\n" );
    }
    C.v = VADD(A.v, B.v);
    if (DbgOut) {
      fprintf(DbgOut, "C = VADD(A,B) => {\n" );
      fprintf(DbgOut, "  Out C:  %f, %f, %f, %f\n", C.f[0], C.f[1], C.f[2], C.f[3] );
      fprintf(DbgOut, "}\n" );
    }
    PFFFT_ASSERT4( A, 11.0F, 12.0F, 13.0F, 14.0F, "VADD(): Inp A" );
    PFFFT_ASSERT4( B, 21.0F, 22.0F, 23.0F, 24.0F, "VADD(): Inp B" );
    PFFFT_ASSERT4( C, 32.0F, 34.0F, 36.0F, 38.0F, "VADD(): Out C" );
  }

  {
    v4sf_union A, B, C;
    int k;
    for ( k = 0; k < 4; ++k )  A.f[k] = 20 + 2*k+1;
    for ( k = 0; k < 4; ++k )  B.f[k] = 10 + k+1;
    for ( k = 0; k < 4; ++k )  C.f[k] = 30 + k+1;

    if (DbgOut) {
      fprintf(DbgOut, "\ninput: A,B = {\n" );
      fprintf(DbgOut, "  Inp A:  %f, %f, %f, %f\n", A.f[0], A.f[1], A.f[2], A.f[3] );
      fprintf(DbgOut, "  Inp B:  %f, %f, %f, %f\n", B.f[0], B.f[1], B.f[2], B.f[3] );
      fprintf(DbgOut, "}\n" );
    }
    C.v = VSUB(A.v, B.v);
    if (DbgOut) {
      fprintf(DbgOut, "C = VSUB(A,B) => {\n" );
      fprintf(DbgOut, "  Out C:  %f, %f, %f, %f\n", C.f[0], C.f[1], C.f[2], C.f[3] );
      fprintf(DbgOut, "}\n" );
    }
    PFFFT_ASSERT4( A, 21.0F, 23.0F, 25.0F, 27.0F, "VSUB(): Inp A" );
    PFFFT_ASSERT4( B, 11.0F, 12.0F, 13.0F, 14.0F, "VSUB(): Inp B" );
    PFFFT_ASSERT4( C, 10.0F, 11.0F, 12.0F, 13.0F, "VSUB(): Out C" );
  }

  {
    v4sf_union A, B, C;
    int k;
    for ( k = 0; k < 4; ++k )  A.f[k] = 10 + k+1;
    for ( k = 0; k < 4; ++k )  B.f[k] = k+1;
    for ( k = 0; k < 4; ++k )  C.f[k] = 30 + k+1;

    if (DbgOut) {
      fprintf(DbgOut, "\ninput: A,B = {\n" );
      fprintf(DbgOut, "  Inp A:  %f, %f, %f, %f\n", A.f[0], A.f[1], A.f[2], A.f[3] );
      fprintf(DbgOut, "  Inp B:  %f, %f, %f, %f\n", B.f[0], B.f[1], B.f[2], B.f[3] );
      fprintf(DbgOut, "}\n" );
    }
    C.v = VMUL(A.v, B.v);
    if (DbgOut) {
      fprintf(DbgOut, "C = VMUL(A,B) => {\n" );
      fprintf(DbgOut, "  Out C:  %f, %f, %f, %f\n", C.f[0], C.f[1], C.f[2], C.f[3] );
      fprintf(DbgOut, "}\n" );
    }
    PFFFT_ASSERT4( A, 11.0F, 12.0F, 13.0F, 14.0F, "VMUL(): Inp A" );
    PFFFT_ASSERT4( B,  1.0F,  2.0F,  3.0F,  4.0F, "VMUL(): Inp B" );
    PFFFT_ASSERT4( C, 11.0F, 24.0F, 39.0F, 56.0F, "VMUL(): Out C" );
  }

  {
    v4sf_union A, B, C, D;
    int k;
    for ( k = 0; k < 4; ++k )  A.f[k] = 10 + k+1;
    for ( k = 0; k < 4; ++k )  B.f[k] = k+1;
    for ( k = 0; k < 4; ++k )  C.f[k] = 10 + k;
    for ( k = 0; k < 4; ++k )  D.f[k] = 40 + k+1;

    if (DbgOut) {
      fprintf(DbgOut, "\ninput: A,B,C = {\n" );
      fprintf(DbgOut, "  Inp A:  %f, %f, %f, %f\n", A.f[0], A.f[1], A.f[2], A.f[3] );
      fprintf(DbgOut, "  Inp B:  %f, %f, %f, %f\n", B.f[0], B.f[1], B.f[2], B.f[3] );
      fprintf(DbgOut, "  Inp C:  %f, %f, %f, %f\n", C.f[0], C.f[1], C.f[2], C.f[3] );
      fprintf(DbgOut, "}\n" );
    }
    D.v = VMADD(A.v, B.v, C.v);
    if (DbgOut) {
      fprintf(DbgOut, "D = VMADD(A,B,C) => {\n" );
      fprintf(DbgOut, "  Out D:  %f, %f, %f, %f\n", D.f[0], D.f[1], D.f[2], D.f[3] );
      fprintf(DbgOut, "}\n" );
    }
    PFFFT_ASSERT4( A, 11.0F, 12.0F, 13.0F, 14.0F, "VMADD(): Inp A" );
    PFFFT_ASSERT4( B,  1.0F,  2.0F,  3.0F,  4.0F, "VMADD(): Inp B" );
    PFFFT_ASSERT4( C, 10.0F, 11.0F, 12.0F, 13.0F, "VMADD(): Inp C" );
    PFFFT_ASSERT4( D, 21.0F, 35.0F, 51.0F, 69.0F, "VMADD(): Out D" );
  }

  {
    v4sf_union A, B, C, D;
    int k;
    for ( k = 0; k < 4; ++k )  A.f[k] = 10 + k+1;
    for ( k = 0; k < 4; ++k )  B.f[k] = 20 + k+1;
    for ( k = 0; k < 4; ++k )  C.f[k] = 30 + k+1;
    for ( k = 0; k < 4; ++k )  D.f[k] = 40 + k+1;

    if (DbgOut) {
      fprintf(DbgOut, "\ninput: A,B = {\n" );
      fprintf(DbgOut, "  Inp A:  %f, %f, %f, %f\n", A.f[0], A.f[1], A.f[2], A.f[3] );
      fprintf(DbgOut, "  Inp B:  %f, %f, %f, %f\n", B.f[0], B.f[1], B.f[2], B.f[3] );
      fprintf(DbgOut, "}\n" );
    }
    INTERLEAVE2(A.v, B.v, C.v, D.v);
    if (DbgOut) {
      fprintf(DbgOut, "INTERLEAVE2(A,B, => C,D) => {\n" );
      fprintf(DbgOut, "  Out C:  %f, %f, %f, %f\n", C.f[0], C.f[1], C.f[2], C.f[3] );
      fprintf(DbgOut, "  Out D:  %f, %f, %f, %f\n", D.f[0], D.f[1], D.f[2], D.f[3] );
      fprintf(DbgOut, "}\n" );
    }
    PFFFT_ASSERT4( A, 11.0F, 12.0F, 13.0F, 14.0F, "INTERLEAVE2() Inp A" );
    PFFFT_ASSERT4( B, 21.0F, 22.0F, 23.0F, 24.0F, "INTERLEAVE2() Inp B" );
    PFFFT_ASSERT4( C, 11.0F, 21.0F, 12.0F, 22.0F, "INTERLEAVE2() Out C" );
    PFFFT_ASSERT4( D, 13.0F, 23.0F, 14.0F, 24.0F, "INTERLEAVE2() Out D" );
  }

  {
    v4sf_union A, B, C, D;
    int k;
    for ( k = 0; k < 4; ++k )  A.f[k] = 10 + k+1;
    for ( k = 0; k < 4; ++k )  B.f[k] = 20 + k+1;
    for ( k = 0; k < 4; ++k )  C.f[k] = 30 + k+1;
    for ( k = 0; k < 4; ++k )  D.f[k] = 40 + k+1;

    if (DbgOut) {
      fprintf(DbgOut, "\ninput: A,B = {\n" );
      fprintf(DbgOut, "  Inp A:  %f, %f, %f, %f\n", A.f[0], A.f[1], A.f[2], A.f[3] );
      fprintf(DbgOut, "  Inp B:  %f, %f, %f, %f\n", B.f[0], B.f[1], B.f[2], B.f[3] );
      fprintf(DbgOut, "}\n" );
    }
    UNINTERLEAVE2(A.v, B.v, C.v, D.v);
    if (DbgOut) {
      fprintf(DbgOut, "UNINTERLEAVE2(A,B, => C,D) => {\n" );
      fprintf(DbgOut, "  Out C:  %f, %f, %f, %f\n", C.f[0], C.f[1], C.f[2], C.f[3] );
      fprintf(DbgOut, "  Out D:  %f, %f, %f, %f\n", D.f[0], D.f[1], D.f[2], D.f[3] );
      fprintf(DbgOut, "}\n" );
    }
    PFFFT_ASSERT4( A, 11.0F, 12.0F, 13.0F, 14.0F, "UNINTERLEAVE2() Inp A" );
    PFFFT_ASSERT4( B, 21.0F, 22.0F, 23.0F, 24.0F, "UNINTERLEAVE2() Inp B" );
    PFFFT_ASSERT4( C, 11.0F, 13.0F, 21.0F, 23.0F, "UNINTERLEAVE2() Out C" );
    PFFFT_ASSERT4( D, 12.0F, 14.0F, 22.0F, 24.0F, "UNINTERLEAVE2() Out D" );
  }

  {
    v4sf_union A, B, C, D;
    int k;
    for ( k = 0; k < 4; ++k )  A.f[k] = 10 + k+1;
    for ( k = 0; k < 4; ++k )  B.f[k] = 20 + k+1;
    for ( k = 0; k < 4; ++k )  C.f[k] = 30 + k+1;
    for ( k = 0; k < 4; ++k )  D.f[k] = 40 + k+1;

    if (DbgOut) {
      fprintf(DbgOut, "\ninput: A,B,C,D = {\n" );
      fprintf(DbgOut, "  Inp A:  %f, %f, %f, %f\n", A.f[0], A.f[1], A.f[2], A.f[3] );
      fprintf(DbgOut, "  Inp B:  %f, %f, %f, %f\n", B.f[0], B.f[1], B.f[2], B.f[3] );
      fprintf(DbgOut, "  Inp C:  %f, %f, %f, %f\n", C.f[0], C.f[1], C.f[2], C.f[3] );
      fprintf(DbgOut, "  Inp D:  %f, %f, %f, %f\n", D.f[0], D.f[1], D.f[2], D.f[3] );
      fprintf(DbgOut, "}\n" );
    }
    VTRANSPOSE4(A.v, B.v, C.v, D.v);
    if (DbgOut) {
      fprintf(DbgOut, "VTRANSPOSE4(A,B,C,D) => {\n" );
      fprintf(DbgOut, "  Out A:  %f, %f, %f, %f\n", A.f[0], A.f[1], A.f[2], A.f[3] );
      fprintf(DbgOut, "  Out B:  %f, %f, %f, %f\n", B.f[0], B.f[1], B.f[2], B.f[3] );
      fprintf(DbgOut, "  Out C:  %f, %f, %f, %f\n", C.f[0], C.f[1], C.f[2], C.f[3] );
      fprintf(DbgOut, "  Out D:  %f, %f, %f, %f\n", D.f[0], D.f[1], D.f[2], D.f[3] );
      fprintf(DbgOut, "}\n" );
    }
    PFFFT_ASSERT4( A, 11.0F, 21.0F, 31.0F, 41.0F, "VTRANSPOSE4(): Out A" );
    PFFFT_ASSERT4( B, 12.0F, 22.0F, 32.0F, 42.0F, "VTRANSPOSE4(): Out B" );
    PFFFT_ASSERT4( C, 13.0F, 23.0F, 33.0F, 43.0F, "VTRANSPOSE4(): Out C" );
    PFFFT_ASSERT4( D, 14.0F, 24.0F, 34.0F, 44.0F, "VTRANSPOSE4(): Out D" );
  }

  {
    v4sf_union A, B, C;
    int k;
    for ( k = 0; k < 4; ++k )  A.f[k] = 10 + k+1;
    for ( k = 0; k < 4; ++k )  B.f[k] = 20 + k+1;
    for ( k = 0; k < 4; ++k )  C.f[k] = 30 + k+1;

    if (DbgOut) {
      fprintf(DbgOut, "\ninput: A,B = {\n" );
      fprintf(DbgOut, "  Inp A:  %f, %f, %f, %f\n", A.f[0], A.f[1], A.f[2], A.f[3] );
      fprintf(DbgOut, "  Inp B:  %f, %f, %f, %f\n", B.f[0], B.f[1], B.f[2], B.f[3] );
      fprintf(DbgOut, "}\n" );
    }
    C.v = VSWAPHL(A.v, B.v);
    if (DbgOut) {
      fprintf(DbgOut, "C = VSWAPHL(A,B) => {\n" );
      fprintf(DbgOut, "  Out C:  %f, %f, %f, %f\n", C.f[0], C.f[1], C.f[2], C.f[3] );
      fprintf(DbgOut, "}\n" );
    }
    PFFFT_ASSERT4( A, 11.0F, 12.0F, 13.0F, 14.0F, "VSWAPHL(): Inp A" );
    PFFFT_ASSERT4( B, 21.0F, 22.0F, 23.0F, 24.0F, "VSWAPHL(): Inp B" );
    PFFFT_ASSERT4( C, 21.0F, 22.0F, 13.0F, 14.0F, "VSWAPHL(): Out C" );
  }

  {
    v4sf_union A, C;
    int k;
    for ( k = 0; k < 4; ++k )  A.f[k] = 10 + k+1;
    for ( k = 0; k < 4; ++k )  C.f[k] = 30 + k+1;

    if (DbgOut) {
      fprintf(DbgOut, "\ninput: A = {\n" );
      fprintf(DbgOut, "  Inp A:  %f, %f, %f, %f\n", A.f[0], A.f[1], A.f[2], A.f[3] );
      fprintf(DbgOut, "}\n" );
    }
    C.v = VREV_S(A.v);
    if (DbgOut) {
      fprintf(DbgOut, "C = VREV_S(A) => {\n" );
      fprintf(DbgOut, "  Out C:  %f, %f, %f, %f\n", C.f[0], C.f[1], C.f[2], C.f[3] );
      fprintf(DbgOut, "}\n" );
    }
    PFFFT_ASSERT4( A, 11.0F, 12.0F, 13.0F, 14.0F, "VREV_S(): Inp A" );
    PFFFT_ASSERT4( C, 14.0F, 13.0F, 12.0F, 11.0F, "VREV_S(): Out C" );
  }

  {
    v4sf_union A, C;
    int k;
    for ( k = 0; k < 4; ++k )  A.f[k] = 10 + k+1;

    if (DbgOut) {
      fprintf(DbgOut, "\ninput: A = {\n" );
      fprintf(DbgOut, "  Inp A:  %f, %f, %f, %f\n", A.f[0], A.f[1], A.f[2], A.f[3] );
      fprintf(DbgOut, "}\n" );
    }
    C.v = VREV_C(A.v);
    if (DbgOut) {
      fprintf(DbgOut, "C = VREV_C(A) => {\n" );
      fprintf(DbgOut, "  Out C:  %f, %f, %f, %f\n", C.f[0], C.f[1], C.f[2], C.f[3] );
      fprintf(DbgOut, "}\n" );
    }
    PFFFT_ASSERT4( A, 11.0F, 12.0F, 13.0F, 14.0F, "VREV_C(): Inp A" );
    PFFFT_ASSERT4( C, 13.0F, 14.0F, 11.0F, 12.0F, "VREV_C(): Out A" );
  }

  return numErrs;
}

#else  /* if ( SIMD_SZ == 4 ) */

PFFFT_EXPORT void FUNC_VALIDATE_SIMD_A()
{
}

PFFFT_EXPORT int FUNC_VALIDATE_SIMD_EX(FILE * DbgOut)
{
  return -1;
}

#endif  /* end if ( SIMD_SZ == 4 ) */

