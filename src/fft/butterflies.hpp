/* The macros that several kernels share: additions with the sign of the transform (VADD_FSIGN),
   and operations on two four-lane vectors in one register (Y...).

   Contract: These rules hold for the macros here and in the files after this one. A macro uses
   variables of its caller by name, such as fsign, and its comment names them. A macro can
   evaluate an operand more than once and does not put operands in parentheses, so the operands
   must be variables or array elements. A macro of several statements needs braces around it, and
   one that declares variables can stand only once in a block. A butterfly that two loops share is
   an always-inline function (Cplx3::bfly) where the compilers make code of it that is as good as
   that of a macro.

   Needs: nothing from the files before it. The last file that uses VADD_FSIGN, VSUB_FSIGN or
   YPASSF4_RI undefines it. The other macros stay defined.

   License: see pffft_priv_impl.hpp. */

/*
  Names in the radix kernels. A pass of radix p has p*l1 rows of ido vectors on each of its two
  sides. One side has them as l1 blocks of p rows each, the other as p legs of l1 rows each. Row j
  of block k and row k of leg j belong together. The forward real passes read legs and write
  blocks, all other passes read blocks and write legs.

  In the real passes, a pair is the elements i-1 and i of a row, and the mirrored pair is the
  elements ic-1 and ic, with ic = ido - i. In the code, leg0 points to row k of leg 0 and block to
  block k, so row k of leg j is at leg0 + j*l1ido and row j of the block at block + j*ido. cc0, cc1,
  .. and ch0, ch1, .. point to such rows of the input and the output, x0, x1, .. and y0, y1, .. to
  their pairs. The blocks in split_top.hpp and split.hpp are other ones, which those files define.
*/

/*
  a + fsign*b and a - fsign*b, for fsign == -1 or +1, as one VSUB or VADD.
  In the always-inline helpers below fsign is a constant, so the choice is
  made at compile time, with any compiler (MSVC, for one, does not fold a
  multiply by a constant -1 into an addition).
*/
#define VADD_FSIGN(a, b) (fsign < 0 ? VSUB(a, b) : VADD(a, b))
#define VSUB_FSIGN(a, b) (fsign < 0 ? VADD(a, b) : VSUB(a, b))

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

  - Two rows per register, in a pass with twiddles: the same element of a row
    of block k and of block k+1, which share the twiddles. They lie ido or 4*ido vectors apart, so
  each register is loaded as two halves (YLOAD2; on x86 a load and a vinsertf128 from memory) and
  stored as two (YSTORE2; a store and a vextractf128 to memory): no shuffles between registers. A
  pass with l1 == 1 has no second block.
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
#define YCPLXMUL_FSIGN(ar, ai, Wr, Wi)    \
  do {                                    \
    WideVec t_ = YMUL(ar, Wi);            \
    if (fsign < 0) {                      \
      ar = YFMADD(ai, Wi, YMUL(ar, Wr));  \
      ai = YFMSUB(ai, Wr, t_);            \
    } else {                              \
      ar = YFNMADD(ai, Wi, YMUL(ar, Wr)); \
      ai = YFMADD(ai, Wr, t_);            \
    }                                     \
  } while (0)
/* VCPLXMULCONJ(ar, ai, Wr, Wi) */
#define YCPLXMULCONJ(ar, ai, Wr, Wi)            \
  do {                                          \
    WideVec t_ = YMUL(ai, Wi);                  \
    ai         = YFNMADD(ar, Wi, YMUL(ai, Wr)); \
    ar         = YFMADD(ar, Wr, t_);            \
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
#  define Y_KEEP(p) ((void) 0)
#endif
/* The row kernels run in the transforms whose arrays the setup's
   wide_rows_min_* and wide_rows_max_* take (PF_ROWS; pffft_tuning.h has
   the defaults and why): passf4<F> of Cplx4 and radf4<F> and radb4<F> of
   Real4 whose flags F have PF_ROWS hold the rows two per register, the
   others are the four-lane loops. call(), callf() and callb() pick a row
   kernel where the passes pair rows (PF_ROWS without PF_LINES) and the pass
   has two blocks to pair. */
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
#define YPASSF4_RI(c, y0, y1, y2, y3)                                                               \
  do {                                                                                              \
    const Scalar* c_  = (const Scalar*) (c);                                                        \
    WideVec       c0_ = YLOAD(c_), c1_ = YLOAD(c_ + 8), c2_ = YLOAD(c_ + 16), c3_ = YLOAD(c_ + 24); \
    WideVec       t1_ = YSUB(c0_, c2_), t2_ = YADD(c0_, c2_), t3_ = YADD(c1_, c3_),                 \
                  t4_ = YMULI4(c1_, c3_);                                                           \
    y0                = YADD(t2_, t3_);                                                             \
    y1                = YADD_FSIGN(t1_, t4_);                                                       \
    y2                = YSUB(t2_, t3_);                                                             \
    y3                = YSUB_FSIGN(t1_, t4_);                                                       \
  } while (0)
