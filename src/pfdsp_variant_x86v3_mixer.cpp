/* The x86-64-v3 variant of pf_mixer.cpp in a build that dispatches at run
   time (pfdsp_dispatch.h): the same code, compiled with the flags of the
   line x86_64_v3 of src/variants/x86_64.cmake (CMake sets them), its
   functions and their table named pfdsp_x86_64_v3_*
   (pfdsp_dispatch_names.h). In other builds the file is empty. */
#if defined(PFDSP_DISPATCH) && defined(PFDSP_VARIANT_X86V3)
#  if defined(_MSC_VER) && !defined(_NO_CRT_STDIO_INLINE)
/* the C runtime's inline stdio functions, compiled with the variant's
   flags, could be the copy the linker keeps for every caller */
#    define _NO_CRT_STDIO_INLINE
#  endif
#  define PF_CPU_FEATURES_NO_DETECT /* the bits only */
#  include "pf_cpu_features.h"
#  if !defined(PFDSP_REQUIRES_X86V3)
#    error "src/pfdsp_variant_x86v3_mixer.cpp needs PFDSP_REQUIRES_X86V3, its requirements (src/variants/x86_64.cmake)"
#  elif ((PF_X86_COMPILED | PF_X86_RUNTIME_ONLY) & (PFDSP_REQUIRES_X86V3)) != (PFDSP_REQUIRES_X86V3)
#    error "src/pfdsp_variant_x86v3_mixer.cpp needs the flags of x86_64_v3 (src/variants/x86_64.cmake)"
#  endif
#  if (PF_X86_COMPILED & ~(PFDSP_REQUIRES_X86V3)) != 0 || PF_X86_COMPILED_OTHER != 0
/* the requirements must name every feature the flags enable, and the flags
   none that pf_cpu_features.h does not detect (src/variants/x86_64.cmake) */
#    if defined(_MSC_VER) && !defined(__clang__) /* cl has no #warning */
#      pragma message("warning: pfdsp's x86-64-v3 variant: its flags enable CPU features beyond its requirements, or one that pfdsp does not detect; it runs only where the baseline's flags enable them too")
#    else
#      warning "pfdsp's x86-64-v3 variant: its flags enable CPU features beyond its requirements, or one that pfdsp does not detect; it runs only where the baseline's flags enable them too"
#    endif
#  endif
#  define PFDSP_VARIANT_PREFIX pfdsp_x86_64_v3_
#  include "pf_mixer.cpp"
/* the CPU features this copy's flags enable, for the choice
   (pfdsp_dispatch.cpp) */
const unsigned pfdsp_x86_64_v3_compiled[2] = {PF_X86_COMPILED, PF_X86_COMPILED_OTHER};
#endif
