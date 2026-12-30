// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief The interface of `RealSteps`, the steps between the passes of a real transform and its
spectrum, and an explanation of the orders of a real spectrum.

The code is in the two specializations of the struct: `steps_real4.hpp` has the one for four lanes,
`steps_real8.hpp` the one for eight. `transform.hpp`, `short_transform.hpp` and `reorder.hpp` call
the functions. With one lane, a real transform does not need these steps, only a change of the
order, which is in `reorder.hpp`. docs/glossary.md explains the terms, such as lane, FFTPACK order
and canonical order.

## What the steps compute

A real transform of length N with v lanes is v real transforms of length n = N/v. Lane q transforms
the input values number q, q + v, q + 2v and so on. The passes of the forward transform compute the
spectrum F_q of each lane, and leave it in the FFTPACK order.

The spectrum of a real signal has a symmetry: F_q(n-m) is the conjugate of F_q(m). So the passes
compute only F_q(0) to F_q(n/2). The spectrum F of the whole transform has the same symmetry for its
length: F(N-k) is the conjugate of F(k). So F(0) to F(N/2) are enough.

Finalize combines the v spectra F_q into F:

    F(m + s*n) = sum over q of  u^(q*s) * w^(q*m) * F_q(m)

    m = 1 ... n/2-1,   s and q = 0 ... v-1,   w = exp(-2*pi*i/N),   u = exp(-2*pi*i/v)

A complex transform has the same formula, but with twice as many values of m (`cplx_block.hpp`).

- For s < v/2, the index m + s*n is below N/2. The canonical order has this number.
- For s >= v/2, the index is above N/2. The canonical order does not have this number, but its
  conjugate, F((v-s)*n - m). In this index, m has a minus sign: if m goes up, the index goes down.

In the second case, finalize for four lanes computes the conjugate at once. Finalize for eight lanes
stores F(m + s*n) itself, and the functions that reorder compute the conjugate.

The case m = 0 is computed separately. F_q(0) and F_q(n/2) are both real, so the two need only the
space of one complex number. Finalize computes from them all numbers of F whose index is a multiple
of n/2: F(0), F(n/2), F(n), ..., F(N/2). F(0) and F(N/2) are real, and share the space of one
complex number too. So these are v complex numbers. They are in lane 0 of block 0.

Preprocess is the inverse of finalize, but its results are larger by the factor v.

## The internal order

The internal order has one block after the other. A block has v*v complex numbers, in v pairs of
vectors: a vector of real parts, then a vector of imaginary parts.

In the tables, a row is one pair of vectors of a block, and a column is one lane. An entry k stands
for F(k). This is the table for four lanes and N = 64 (n = 16):

    vectors of
    the block       block 0                block 1
    0 and 1         0*  1   2   3          4   5   6   7
    2 and 3         8   15  14  13         12  11  10  9
    4 and 5         16  17  18  19         20  21  22  23
    6 and 7         24  31  30  29         28  27  26  25

For eight lanes and N = 128 (n = 16), there is one block. An entry k' stands for the conjugate of
F(k), which is F(N-k):

    0 and 1         0*  1   2   3   4   5   6   7
    2 and 3         16  17  18  19  20  21  22  23
    4 and 5         32  33  34  35  36  37  38  39
    6 and 7         48  49  50  51  52  53  54  55
    8 and 9         56' 63' 62' 61' 60' 59' 58' 57'
    10 and 11       40' 47' 46' 45' 44' 43' 42' 41'
    12 and 13       24' 31' 30' 29' 28' 27' 26' 25'
    14 and 15       8'  15' 14' 13' 12' 11' 10' 9'

(* The vector of real parts has F(0) here, and the vector of imaginary parts has F(N/2).)

## The way to the canonical order

The canonical order is F(0), F(1), ..., F(N/2-1), interleaved, and the imaginary part of F(0) is
F(N/2). Cut it into v equal parts of n/2 complex numbers. The tables show that each pair of vectors
belongs to one part: the vectors 2 and 3 of all blocks have the numbers of one part, and so on. Some
parts go up: from lane to lane and from block to block, the index gets larger. The others go down.

    four lanes:     vectors     0, 1    2, 3    4, 5    6, 7
                    part        0       1       2       3
                    goes        up      down    up      down

    eight lanes:    vectors     0, 1    2, 3    4, 5    6, 7    8, 9    10, 11  12, 13  14, 15
                    part        0       2       4       6       7       5       3       1
                    goes        up      up      up      up      down    down    down    down

A part that goes down is not simply reversed. Count its numbers in the internal order: number j is
in lane j % v of block j / v. In the canonical order, number 0 is at the first place of the part,
but number j > 0 is at the place n/2 - j. For example, part 1 in the table for four lanes:

    internal order      8 15 14 13   12 11 10 9     the numbers j = 0 ... 7
    canonical order     8 9 10 11 12 13 14 15       the places 0 ... 7

So in these parts, a vector of the canonical order can need numbers from two blocks.
`reversed_copy()` in `steps_real4.hpp` has a picture of this.
*/

#ifndef PFFFT_FFT_STEPS_STEPS_REAL_HPP
#define PFFFT_FFT_STEPS_STEPS_REAL_HPP

namespace {

/**
The steps between the passes of a real transform and its spectrum. The top of the file explains what
they compute.

`RealSteps<Layout<Backend, 4>>` and `RealSteps<Layout<Backend, 8>>` have the same functions:

    real_finalize(Ncvec, in, out, e)                  finalize
    real_finalize_reorder(Ncvec, in, out, e, lines)   finalize, then zreorder forward
    real_preprocess(Ncvec, in, out, e)                preprocess
    real_reorder_preprocess(Ncvec, in, out, e)        zreorder backward, then preprocess
    zreorder(blocks, in, out, direction, lines)       forward: from the internal to the canonical
                                                      order; backward: from the canonical to the
                                                      internal order

The second and the fourth function are for ordered transforms. They do two steps in one sweep, and
give the same result as the two steps one after the other.

    Ncvec     the number of complex vectors in an array (Setup::Ncvec), N/(2v)
    blocks    the number of blocks in an array, Ncvec / v. zreorder() gets this number, because its
              caller has it already (reorder.hpp).
    in, out   the arrays. For real_finalize() and real_preprocess(), they can be the same array. For
              the other functions, they must be different arrays.
    e         the twiddles between the lanes (Setup::e): 2*(v-1) vectors for each block, the real
              and the imaginary parts for q = 1 ... v-1
    lines     bool: whether to store whole cache lines (the flag PASS_WHOLE_LINES). zreorder() for
              four lanes ignores this parameter. real_reorder_preprocess() does not need it: this
              function writes the array from its start to its end, so the lines get full anyway.

All arrays are arrays of vectors, so they must be aligned to `buffer_align` (docs/glossary.md).

@tparam L  the layout. `L::has_real` must be true. This is so for all layouts with four lanes. With
           eight lanes, only some backends have the functions that the real transforms need.
*/
template <class L> struct RealSteps;

}  // namespace

#endif  // PFFFT_FFT_STEPS_STEPS_REAL_HPP
