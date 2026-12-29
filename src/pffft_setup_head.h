/* Copyright (c) 2013 Julien Pommier
   Copyright (c) 2020 Hayati Ayguen
   Copyright (c) 2020 Dario Mambro
   Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
   Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
   SPDX-License-Identifier: NCL */

/**
@file
@brief The head of a setup: the fields of a setup that all sources of the library know.

The public headers declare the types PFFFT_Setup and PFFFTD_Setup without their fields. This file
defines the two types. The setup that a copy of pffft_priv_impl.hpp makes is a struct derived from
one of them (Setup<L>, in fft/setup.hpp), and only this copy knows its other fields. So a pointer to
a setup converts without a reinterpret_cast, and pffft_dispatch_impl.h, which is C, finds the
variant in the setups of every copy. The library includes this file, programs do not.

The head has these fields. `variant` exists only in a build that dispatches at run time
(PFFFT_DISPATCH). `lanes` tells the setups with four lanes from those with eight, in a copy that
has both (PF_OPS_EIGHT in simd/pf_f32.h). The functions of the API read `lanes` before anything else
of the setup. `N` is in the head so that the head has no padding after `lanes`.
*/

#ifndef PFFFT_SETUP_HEAD_H
#define PFFFT_SETUP_HEAD_H

/** The head of a setup for float (pffft.h). */
struct PFFFT_Setup
{
#ifdef PFFFT_DISPATCH
  /** The table of the variant that made the setup (pffft_dispatch.h). pffft_dispatch_impl.h reads
      it. */
  const void* variant;
#endif
  int lanes; /**< the number of lanes of the layout of the setup */
  int N;     /**< the length of the transform */
};

/** The head of a setup for double (pffft_double.h). The fields are those of PFFFT_Setup. */
struct PFFFTD_Setup
{
#ifdef PFFFT_DISPATCH
  const void* variant;
#endif
  int lanes;
  int N;
};

#endif /* PFFFT_SETUP_HEAD_H */
