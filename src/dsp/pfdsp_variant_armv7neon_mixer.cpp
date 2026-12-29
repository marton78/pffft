// Copyright (c) 2026 Marton Danoczy
// SPDX-License-Identifier: NCL

// The NEON variant of pf_mixer.cpp in a 32-bit Arm build that dispatches at
// run time (pfdsp_dispatch.h): the same code, compiled with the flags of
// the line armv7_neon of src/variants/armv7.cmake (CMake sets them), its
// functions and their table named pfdsp_neon_* (pfdsp_dispatch_names.h).
// In other builds the file is empty.
#if defined(PFDSP_DISPATCH) && defined(PFDSP_VARIANT_ARMV7NEON)
#  define PF_CPU_FEATURES_NO_DETECT  // the bits only
#  include "../cpu_features/pf_cpu_features.h"
#  if !defined(PFDSP_REQUIRES_ARMV7NEON)
#    error "src/dsp/pfdsp_variant_armv7neon_mixer.cpp needs PFDSP_REQUIRES_ARMV7NEON, its requirements (src/variants/armv7.cmake)"
#  elif (PF_ARM_COMPILED & (PFDSP_REQUIRES_ARMV7NEON)) != (PFDSP_REQUIRES_ARMV7NEON)
#    error "src/dsp/pfdsp_variant_armv7neon_mixer.cpp needs the flags of armv7_neon (src/variants/armv7.cmake)"
#  endif

#  if (PF_ARM_COMPILED & ~(PFDSP_REQUIRES_ARMV7NEON)) != 0 || PF_ARM_COMPILED_OTHER != 0
// the requirements must name every feature the flags enable, and the flags
// none that pf_cpu_features.h does not detect (src/variants/armv7.cmake)
#    warning "pfdsp's NEON variant: its flags enable CPU features beyond its requirements, or one that pfdsp does not detect; it runs only where the baseline's flags enable them too"
#  endif
#  define PFDSP_VARIANT_PREFIX pfdsp_neon_
#  include "pf_mixer.cpp"
#  include "pfdsp_dispatch.h"  // pfdsp_flags
// the CPU features this copy's flags enable, for the choice
// (pfdsp_dispatch.cpp)
const pfdsp_flags pfdsp_neon_flags = {PF_ARM_COMPILED, PF_ARM_COMPILED_OTHER};
#endif
