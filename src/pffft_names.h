/* Internal: the names of the functions of one copy of pffft_priv_impl.h:
   every function takes the prefix PFFFT_PREFIX. A build without runtime
   dispatch has one copy per precision, with the public prefix pffft_ or
   pffftd_ (pffft.cpp, pffft_double.cpp). A build that dispatches has one copy
   per SIMD variant, each with the prefix pffft_<tag>_ or pffftd_<tag>_
   (pffft_dispatch.h), so that the copies can be linked together and the
   tools tell them apart; the public names are then pffft_dispatch.c's. */
#ifndef PF_VCAT
#  define PF_VCAT_(a, b) a##b
#  define PF_VCAT(a, b) PF_VCAT_(a, b)
#  define PF_VCAT3_(a, b, c) a##b##c
#  define PF_VCAT3(a, b, c) PF_VCAT3_(a, b, c)
#endif
#define PF_VNAME(name) PF_VCAT(PFFFT_PREFIX, name)

#define FUNC_NEW_SETUP             PF_VNAME(new_setup)
#define FUNC_DESTROY               PF_VNAME(destroy_setup)
#ifndef FUNC_NEW_SETUP_TUNED
#  define FUNC_NEW_SETUP_TUNED     PF_VNAME(new_setup_tuned)
#endif
#define FUNC_DEFAULT_TUNING        PF_VNAME(default_tuning)
#define FUNC_TRANSFORM_UNORDRD     PF_VNAME(transform)
#define FUNC_TRANSFORM_ORDERED     PF_VNAME(transform_ordered)
#define FUNC_ZREORDER              PF_VNAME(zreorder)
#define FUNC_ZCONVOLVE_ACCUMULATE  PF_VNAME(zconvolve_accumulate)
#define FUNC_ZCONVOLVE             PF_VNAME(zconvolve)
#define FUNC_ZCONVERT_ZP           PF_VNAME(zconvert_zp)
#define FUNC_ZCONVOLVE_ZP          PF_VNAME(zconvolve_zp)
#define FUNC_ZCONVOLVE_SCALE       PF_VNAME(zconvolve_scale)
#define FUNC_SIMD_SIZE             PF_VNAME(simd_size)
#define FUNC_MIN_FFT_SIZE          PF_VNAME(min_fft_size)
#define FUNC_IS_VALID_SIZE         PF_VNAME(is_valid_size)
#define FUNC_NEAREST_SIZE          PF_VNAME(nearest_transform_size)
#define FUNC_SIMD_ARCH             PF_VNAME(simd_arch)
#define FUNC_VALIDATE_SIMD_A       PF_VCAT3(validate_, PFFFT_PREFIX, simd)
#define FUNC_VALIDATE_SIMD_EX      PF_VCAT3(validate_, PFFFT_PREFIX, simd_ex)
#define FUNC_CPLX_FINALIZE         PF_VNAME(cplx_finalize)
#define FUNC_CPLX_PREPROCESS       PF_VNAME(cplx_preprocess)
#define FUNC_REAL_PREPROCESS_4X4   PF_VNAME(real_preprocess_4x4)
#define FUNC_REAL_PREPROCESS       PF_VNAME(real_preprocess)
#define FUNC_REAL_FINALIZE_4X4     PF_VNAME(real_finalize_4x4)
#define FUNC_REAL_FINALIZE         PF_VNAME(real_finalize)
#define FUNC_TRANSFORM_INTERNAL    PF_VNAME(transform_internal)
