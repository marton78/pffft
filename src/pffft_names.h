// Copyright (c) 2013 Julien Pommier
// Copyright (c) 2020 Hayati Ayguen
// Copyright (c) 2020 Dario Mambro
// Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
// Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
// SPDX-License-Identifier: NCL

/**
@file
@brief The names of one copy of pffft: the macros that make the names of its functions.

A library can contain several copies of the same source (docs/architecture.md). A copy has one
precision and one set of SIMD instructions, and is one compilation of `pffft_priv_impl.hpp`.
The sources of the copy define their functions with the macros of this file, so that each copy has
names of its own.

`PFFFT_PRECISION_DOUBLE`, `PFFFT_DISPATCH` and `PFFFT_VARIANT_ID` (`pffft_config.h`) say which copy
this is. Without them it is the copy for float in a library that does not dispatch at run time. The
prefix of the functions of a copy is `PFFFT_PREFIX`:

    Library                 Copy                 float                double
    one copy per precision  the only one         pffft_               pffftd_
    several SIMD variants   the baseline         pffft_baseline_      pffftd_baseline_
    several SIMD variants   the variant <id>     pffft_<id>_          pffftd_<id>_

All functions of a copy with C linkage have this prefix. So the copies can be linked together, and
tools can tell them apart. The public names are those of the only copy. With several copies, the
public names belong to the functions in `dispatch/pffft_dispatch_impl.h`, which call a copy.
*/

#ifndef PFFFT_NAMES_H
#define PFFFT_NAMES_H

#include "pf_concat.h"
#include "pffft_config.h"

// Per precision: the public header, the prefix of the public functions (PFFFT_NAME_STEM), and the
// public type of a setup (SETUP_STRUCT).
#ifdef PFFFT_PRECISION_DOUBLE
#  include "pffft_double.h"
#  define PFFFT_NAME_STEM pffftd_
#  define SETUP_STRUCT PFFFTD_Setup
#else
#  include "pffft.h"
#  define PFFFT_NAME_STEM pffft_
#  define SETUP_STRUCT PFFFT_Setup
#endif

#if !defined(PFFFT_DISPATCH) && defined(PFFFT_VARIANT_ID)
#  error "src/variants/: a build that dispatches at run time defines PFFFT_DISPATCH"
#elif !defined(PFFFT_DISPATCH)
#  define PFFFT_PREFIX PFFFT_NAME_STEM
#elif defined(PFFFT_VARIANT_ID)
#  define PFFFT_PREFIX PF_VCAT3(PFFFT_NAME_STEM, PFFFT_VARIANT_ID, _)
#else
#  define PFFFT_PREFIX PF_VCAT(PFFFT_NAME_STEM, baseline_)
#endif

// The name of a function of this copy: PF_VNAME(new_setup)
#define PF_VNAME(name) PF_VCAT(PFFFT_PREFIX, name)

// The name of a function of the self-test of this copy: PF_VALIDATE_NAME(simd)
#define PF_VALIDATE_NAME(name) PF_VCAT3(validate_, PFFFT_PREFIX, name)

// The name of a function that all copies of a precision share: PF_PUBLIC_NAME(aligned_malloc)
#define PF_PUBLIC_NAME(name) PF_VCAT(PFFFT_NAME_STEM, name)

// PF_EXTERN_C stands before each function and variable of this copy that has C linkage. It also
// stands before the declarations of what the copy uses from other sources. With several copies, all
// of these functions and variables are hidden: only the functions of pffft_dispatch_impl.h are
// public. With one copy, the public header says which functions a shared library exports.
#ifdef PFFFT_DISPATCH
#  define PF_EXTERN_C extern "C" PFFFT_HIDDEN
#else
#  define PF_EXTERN_C extern "C"
#endif

#endif  // PFFFT_NAMES_H
