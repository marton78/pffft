/* Copyright (c) 2013 Julien Pommier
   Copyright (c) 2020 Hayati Ayguen
   Copyright (c) 2020 Dario Mambro
   Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
   Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
   SPDX-License-Identifier: NCL */

/* Internal: the head of a setup, the part of it that all sources of the library know.

   The public headers declare the types PFFFT_Setup and PFFFTD_Setup without their fields. This file
   defines them. The setup that a copy of pffft_priv_impl.hpp makes is a struct derived from one of
   them (Setup<L>, in fft/setup.hpp), and only this copy knows its other fields. So a pointer to a
   setup converts without a reinterpret_cast, and pffft_dispatch_impl.h, in C, finds the variant in
   the setups of every copy.

   Both types have the same fields:
     - variant exists only in a build that dispatches at run time (PFFFT_DISPATCH), and
       pffft_dispatch_impl.h reads it.
     - lanes tells the setups with four lanes from those with eight in a copy that has both
       (PF_OPS_EIGHT). The functions of the API read it before anything else of the setup.
     - N is here so that the head has no padding after lanes. */

#ifndef PFFFT_SETUP_HEAD_H
#define PFFFT_SETUP_HEAD_H

/* for float (pffft.h) */
struct PFFFT_Setup
{
#ifdef PFFFT_DISPATCH
  const void* variant; /* the table of its variant (pffft_dispatch.h) */
#endif
  int lanes; /* the scalars per vector of its layout */
  int N;     /* its length */
};

/* for double (pffft_double.h) */
struct PFFFTD_Setup
{
#ifdef PFFFT_DISPATCH
  const void* variant;
#endif
  int lanes;
  int N;
};

#endif /* PFFFT_SETUP_HEAD_H */
