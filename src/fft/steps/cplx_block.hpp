// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

// CplxBlock: one block of the steps between the passes of a complex transform and its output.
//
// With v lanes, the passes compute v transforms at a time, transform m in lane m. The steps
// finalize (forward) and preprocess (backward) combine them, block by block. A block is v x v
// complex numbers: their real parts are in the vectors r0, r1, ..., their imaginary parts in i0,
// i1, ... preprocess is the inverse of finalize, times v.
//
// CplxBlock<Layout<Backend, 4>> is in cplx_block4.hpp, CplxBlock<Layout<Backend, 8>> in
// cplx_block8.hpp. The two have the same functions, but finalize(e), load_ordered and
// store_ordered are only in the second. The loops over the blocks are in steps_complex.hpp,
// steps_real8.hpp and split_top.hpp.
//
//   The side of the passes. Block k has the elements vk .. vk+v-1 of the passes.
//     load_finalized(cursor, e)   r_s and i_s get the elements of transform s, and then the step
//                                 finalize is done: the twiddles e of the block, and the forward
//                                 DFT of length v. The cursor gives the v elements of the block and
//                                 ends at the next block.
//     store_transposed<Way>(out)  the inverse of these loads, for elements that follow each other
//                                 at out. Way says how (BlockStore).
//
//   The side of the spectrum. r_s and i_s have the elements vk .. vk+v-1 plus s * Ncvec.
//     load(in), store(out)        the internal order: r0 i0 r1 i1 ... of block k at in, out
//     load_ordered(in, k, blocks)
//                                 the canonical order: r_s and i_s interleaved, in the pair
//                                 k + s * blocks. blocks is the number of blocks of the transform.
//     store_ordered(x, out, k, blocks)
//                                 the inverse, for the blocks k, k + 1, ... The rows of the array x
//                                 have them in the internal order.
//                                 With four lanes, the loops in steps_complex.hpp contain the
//                                 loads and the stores of these two functions.
//     ordered_input(in, blocks), ordered_output(out, blocks)
//                                 make the arguments in and out of load_ordered and store_ordered
//                                 from the pointer to the array, with four lanes one pointer per
//                                 stream s. A loop calls them once.
//
//   The arithmetic alone, with the twiddles e of the block.
//     preprocess(e)               the backward DFT of length v, then the conjugate twiddles
//     finalize(e)                 the step finalize for a block that is loaded already, for the
//                                 real transforms with eight lanes (steps_real8.hpp)

#ifndef PFFFT_FFT_STEPS_CPLX_BLOCK_HPP
#define PFFFT_FFT_STEPS_CPLX_BLOCK_HPP

namespace {

// How store_transposed() stores a block. The array has the same values in the end.
enum class BlockStore {
  plain,    // as is best for most steps
  ordered,  // for the step that reads its input from several streams (cplx_reorder_preprocess)
  whole     // for vectors that are loaded right after: each store writes a whole vector
};

template <class L> struct CplxBlock;

}  // namespace

#endif  // PFFFT_FFT_STEPS_CPLX_BLOCK_HPP
