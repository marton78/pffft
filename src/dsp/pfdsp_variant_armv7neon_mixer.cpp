// Copyright (c) 2026 Marton Danoczy
// SPDX-License-Identifier: NCL

/**
@file
@brief The NEON variant of `pf_mixer.cpp`, in a 32-bit Arm build with runtime dispatch.

The file includes `pf_mixer.cpp` again. CMake compiles it with the flags of the line armv7_neon of
`src/variants/armv7.cmake`. The functions and their table get the names `pfdsp_neon_*`
(`pfdsp_dispatch_names.h`). It also defines `pfdsp_neon_flags`, the CPU features that the flags of
both files of the variant enable, for the choice in `pfdsp_dispatch.cpp`. In other builds, the file
is empty (`pfdsp_dispatch.h`).
*/

#if defined(PFDSP_DISPATCH) && defined(PFDSP_VARIANT_ARMV7NEON)
#  define PF_CPU_FEATURES_NO_DETECT  // the bits only: pfdsp_dispatch.cpp detects
#  include "../cpu_features/pf_cpu_features.h"
#  if !defined(PFDSP_REQUIRES_ARMV7NEON)
#    error "src/dsp/pfdsp_variant_armv7neon_mixer.cpp needs PFDSP_REQUIRES_ARMV7NEON, its requirements (src/variants/armv7.cmake)"
#  elif (PF_ARM_COMPILED & (PFDSP_REQUIRES_ARMV7NEON)) != (PFDSP_REQUIRES_ARMV7NEON)
#    error "src/dsp/pfdsp_variant_armv7neon_mixer.cpp needs the flags of armv7_neon (src/variants/armv7.cmake)"
#  endif

#  if (PF_ARM_COMPILED & ~(PFDSP_REQUIRES_ARMV7NEON)) != 0 || PF_ARM_COMPILED_OTHER != 0
// The requirements must name every feature that the flags enable. The flags must not enable a
// feature that pf_cpu_features.h does not detect (src/variants/armv7.cmake).
#    warning "pfdsp's NEON variant: its flags enable CPU features beyond its requirements, or one that pfdsp does not detect; it runs only where the baseline's flags enable them too"
#  endif
#  define PFDSP_VARIANT_PREFIX pfdsp_neon_
#  include "pf_mixer.cpp"
#  include "pfdsp_dispatch.h"  // pfdsp_flags
/// The CPU features that the flags of this variant enable, for the choice in pfdsp_dispatch.cpp.
const pfdsp_flags pfdsp_neon_flags = {PF_ARM_COMPILED, PF_ARM_COMPILED_OTHER};
#endif
