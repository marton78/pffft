// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

// RealSteps: the steps between the passes of a real transform and its output.
//
// real_finalize runs after the passes of the forward transform, real_preprocess before those of the
// backward one. The ordered transforms have versions of the two that are fused with zreorder: they
// save a sweep over the data. zreorder, which goes from the internal order of the spectrum to the
// canonical one and back, is here too.
//
// RealSteps<Layout<Backend, 4>> is in steps_real4.hpp, RealSteps<Layout<Backend, 8>> in
// steps_real8.hpp. The two have the same functions. Ncvec is that of the setup (setup.hpp), and e
// points to the twiddles between the lanes. real_finalize and real_preprocess work in place too.
// The input and the output of the others are different arrays.
//
//   real_finalize(Ncvec, in, out, e)
//   real_finalize_reorder(Ncvec, in, out, e, lines)
//                                     real_finalize, then zreorder forward
//   real_preprocess(Ncvec, in, out, e)
//   real_reorder_preprocess(Ncvec, in, out, e)
//                                     zreorder backward, then real_preprocess
//   zreorder(blocks, in, out, direction, lines)
//                                     blocks is Ncvec / lanes. lines: store whole cache lines,
//                                     which the version for four lanes ignores.

#ifndef PFFFT_FFT_STEPS_STEPS_REAL_HPP
#define PFFFT_FFT_STEPS_STEPS_REAL_HPP

namespace {

template <class L> struct RealSteps;

}  // namespace

#endif  // PFFFT_FFT_STEPS_STEPS_REAL_HPP
