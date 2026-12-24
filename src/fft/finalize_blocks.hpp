/* The 4x4 blocks of the steps between the passes and the ordered output of a complex
   transform, as macros.

   Contract: The macros work on the caller's variables by name. They are for four lanes only.

   Needs: nothing from the files before it. split_top.hpp, finalize.hpp and
   finalize_reorder.hpp use the macros. finalize_reorder.hpp undefines them.

   License: see pffft_priv_impl.hpp. */

/*
  The 4x4 blocks of the complex finalize (after the forward passes) and
  preprocess (before the backward ones), each shared by its three loops:
  cplx_finalize, cplx_finalize_block and split_cplx_last_block, and
  cplx_preprocess, cplx_reorder_preprocess and SplitTop::pre_group.
  Macros, for the reason and with the rules given above PASSF3_BFLY: an
  always-inline function that took the 8 loaded vectors changed the code
  of its callers (with clang for x86-64 SSE, an inner loop of
  split_cplx_last went from 21 to 30 instructions, with more stack
  accesses; with clang for Windows on x64, the loop of
  cplx_reorder_preprocess got longer). They use the caller's temporaries
  sr0, dr0, sr1, dr1, si0, di0, si1 and di1 by name. All these users are
  built for four lanes only; all but SplitTop::pre_group are in
  pffft_priv_impl.h, which also undefines the macros.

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
#define CPLX_FINALIZE_4X4(r0, i0, r1, i1, r2, i2, r3, i3, w, k, d0, d1, d2, d3, d4, d5, d6, d7) \
  VTRANSPOSE4(r0, r1, r2, r3);                                                                  \
  VTRANSPOSE4(i0, i1, i2, i3);                                                                  \
  VCPLXMUL(r1, i1, w[k * 6 + 0], w[k * 6 + 1]);                                                 \
  VCPLXMUL(r2, i2, w[k * 6 + 2], w[k * 6 + 3]);                                                 \
  VCPLXMUL(r3, i3, w[k * 6 + 4], w[k * 6 + 5]);                                                 \
  sr0 = VADD(r0, r2);                                                                           \
  dr0 = VSUB(r0, r2);                                                                           \
  sr1 = VADD(r1, r3);                                                                           \
  dr1 = VSUB(r1, r3);                                                                           \
  si0 = VADD(i0, i2);                                                                           \
  di0 = VSUB(i0, i2);                                                                           \
  si1 = VADD(i1, i3);                                                                           \
  di1 = VSUB(i1, i3);                                                                           \
  d0  = VADD(sr0, sr1);                                                                         \
  d1  = VADD(si0, si1);                                                                         \
  d2  = VADD(dr0, di1);                                                                         \
  d3  = VSUB(di0, dr1);                                                                         \
  d4  = VSUB(sr0, sr1);                                                                         \
  d5  = VSUB(si0, si1);                                                                         \
  d6  = VSUB(dr0, di1);                                                                         \
  d7  = VADD(di0, dr1)

#define CPLX_PREPROCESS_4X4(r0, i0, r1, i1, r2, i2, r3, i3, w0, w1, w2, w3, w4, w5) \
  sr0 = VADD(r0, r2);                                                               \
  dr0 = VSUB(r0, r2);                                                               \
  sr1 = VADD(r1, r3);                                                               \
  dr1 = VSUB(r1, r3);                                                               \
  si0 = VADD(i0, i2);                                                               \
  di0 = VSUB(i0, i2);                                                               \
  si1 = VADD(i1, i3);                                                               \
  di1 = VSUB(i1, i3);                                                               \
  r0  = VADD(sr0, sr1);                                                             \
  i0  = VADD(si0, si1);                                                             \
  r1  = VSUB(dr0, di1);                                                             \
  i1  = VADD(di0, dr1);                                                             \
  r2  = VSUB(sr0, sr1);                                                             \
  i2  = VSUB(si0, si1);                                                             \
  r3  = VADD(dr0, di1);                                                             \
  i3  = VSUB(di0, dr1);                                                             \
  VCPLXMULCONJ(r1, i1, w0, w1);                                                     \
  VCPLXMULCONJ(r2, i2, w2, w3);                                                     \
  VCPLXMULCONJ(r3, i3, w4, w5);                                                     \
  VTRANSPOSE4(r0, r1, r2, r3);                                                      \
  VTRANSPOSE4(i0, i1, i2, i3)
