# The SIMD variants of 32- and 64-bit big-endian PowerPC builds that dispatch
# at run time (src/dispatch/pffft_dispatch.h), in order of preference: each CPU runs
# the last one it can. Lines as in src/variants/x86_64.cmake, which says what
# each column holds; here the CPU features are the PF_PPC_* bits of
# src/cpu_features/ppc.h, and only GCC and Clang have flags.
#
# Only builds for an operating system that reports the CPU's features
# (Linux, FreeBSD) dispatch. Little-endian ppc64le has AltiVec (and VSX)
# always: it builds the AltiVec backend without dispatch.
#
# The baseline of a distribution's compiler for 32-bit PowerPC (Debian's
# powerpc port) and of Debian's for 64-bit big-endian PowerPC (POWER4) has
# no AltiVec: pffft's 4xScalar code. Compilers whose default CPU has AltiVec
# already (Ubuntu's cross compiler for ppc64, POWER7) build the AltiVec
# backend without dispatch, and so does Clang for 64-bit big-endian PowerPC,
# which enables AltiVec whatever -mcpu says (only -mno-altivec turns it off).
# AltiVec runs float only: there is no AltiVec backend for double.
#
# -maltivec is added to the baseline's flags (a -mcpu there stays). Without
# VSX, AltiVec loads and stores ignore the low four bits of an address:
# buffers must be aligned to 16 bytes, as pffft.h says, or the results are
# wrong (4xScalar works with less in release builds; debug builds assert
# 16 bytes with every backend).

#             id           precisions requires          GCC/Clang
pffft_variant(ppc_altivec  f32        "PF_PPC_ALTIVEC"  "-maltivec")
