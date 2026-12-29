// Copyright (c) 2026 Marton Danoczy
// SPDX-License-Identifier: NCL

/**
@file
@brief The x86-64-v3 variant of `pf_carrier.cpp`, in a build with runtime dispatch.

The file includes `pf_carrier.cpp` again. CMake compiles it with the flags of the line x86_64_v3 of
`src/variants/x86_64.cmake`. The functions and their table get the names `pfdsp_x86_64_v3_*`
(`pfdsp_dispatch_names.h`). In other builds, the file is empty (`pfdsp_dispatch.h`).
*/

#if defined(PFDSP_DISPATCH) && defined(PFDSP_VARIANT_X86V3)
#  if defined(_MSC_VER) && !defined(_NO_CRT_STDIO_INLINE)
// The C runtime has inline stdio functions. The linker could keep the code of one of them that was
// compiled with the flags of this variant, for every caller.
#    define _NO_CRT_STDIO_INLINE
#  endif
#  define PF_CPU_FEATURES_NO_DETECT  // the bits only: pfdsp_dispatch.cpp detects
#  include "../cpu_features/pf_cpu_features.h"
#  if !defined(PFDSP_REQUIRES_X86V3)
#    error "src/dsp/pfdsp_variant_x86v3_carrier.cpp needs PFDSP_REQUIRES_X86V3, its requirements (src/variants/x86_64.cmake)"
#  elif ((PF_X86_COMPILED | PF_X86_RUNTIME_ONLY) & (PFDSP_REQUIRES_X86V3)) != (PFDSP_REQUIRES_X86V3)
#    error "src/dsp/pfdsp_variant_x86v3_carrier.cpp needs the flags of x86_64_v3 (src/variants/x86_64.cmake)"
#  endif

#  if (PF_X86_COMPILED & ~(PFDSP_REQUIRES_X86V3)) != 0 || PF_X86_COMPILED_OTHER != 0
// The requirements must name every feature that the flags enable. The flags must not enable a
// feature that pf_cpu_features.h does not detect (src/variants/x86_64.cmake).
#    warning "pfdsp's x86-64-v3 variant: its flags enable CPU features beyond its requirements, or one that pfdsp does not detect; it runs only where the baseline's flags enable them too"
#  endif
#  define PFDSP_VARIANT_PREFIX pfdsp_x86_64_v3_
#  include "pf_carrier.cpp"
#endif
