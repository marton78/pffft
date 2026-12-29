/* Internal: the names of the C functions of one copy of pffft_priv_impl.hpp.
   Each has the prefix PFFFT_PREFIX. A build without runtime
   dispatch has one copy per precision, with the public prefix pffft_ or
   pffftd_ (pffft_f32.cpp, pffft_f64.cpp). A build that dispatches has one copy
   per SIMD variant, each with the prefix pffft_<tag>_ or pffftd_<tag>_
   (pffft_dispatch.h), so that the copies can be linked together and the
   tools tell them apart; the public names are then pffft_dispatch_impl.h's. */
#ifndef PF_VCAT
#  define PF_VCAT_(a, b) a##b
#  define PF_VCAT(a, b) PF_VCAT_(a, b)
#  define PF_VCAT3_(a, b, c) a##b##c
#  define PF_VCAT3(a, b, c) PF_VCAT3_(a, b, c)
#endif
/* a function of this copy: PF_VNAME(new_setup) */
#define PF_VNAME(name) PF_VCAT(PFFFT_PREFIX, name)
/* a function of the self-test of this copy: PF_VALIDATE_NAME(simd) */
#define PF_VALIDATE_NAME(name) PF_VCAT3(validate_, PFFFT_PREFIX, name)
/* a function that all copies of a precision share: PF_PUBLIC_NAME(aligned_malloc) */
#define PF_PUBLIC_NAME(name) PF_VCAT(PFFFT_NAME_STEM, name)
