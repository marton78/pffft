/* The instances of the kernels with four lanes (one in a build without SIMD) that do not
   follow their templates: the complex passes of radix 8 and 6, the complex passes with
   interleaved output, and all real passes.

   Contract: The position of a kernel in this list is its place in the object, on which the
   code that GCC makes of the kernels depends (pffft_priv_impl.hpp). A kernel that a pass can
   call and that is not in a list still works, but it lands elsewhere.

   Needs: the templates of the passes, and the flags (pass_policy.hpp).

   License: see pffft_priv_impl.hpp. */

/* complex radix 8 and 6: Cplx8 and Cplx6 (pffft_priv_impl.hpp),
   instantiated here for their place in the object (see the top of that
   file) */
template Cplx8<SimdLayout>::Kernel Cplx8<SimdLayout>::passf8<0>;
template Cplx8<SimdLayout>::Kernel Cplx8<SimdLayout>::passf8<PF_ALL>;
/* the [re | im] kernel (PF_RI8), with and without the prefetches */
template Cplx8<SimdLayout>::Kernel Cplx8<SimdLayout>::passf8<PF_RI8>;
template Cplx8<SimdLayout>::Kernel Cplx8<SimdLayout>::passf8<PF_ALL | PF_RI8>;
template Cplx6<SimdLayout>::Kernel Cplx6<SimdLayout>::passf6<0>;
template Cplx6<SimdLayout>::Kernel Cplx6<SimdLayout>::passf6<PF_ALL>;
/* the [re | im] kernel (PF_RI6), with and without the prefetches */
template Cplx6<SimdLayout>::Kernel Cplx6<SimdLayout>::passf6<PF_RI6>;
template Cplx6<SimdLayout>::Kernel Cplx6<SimdLayout>::passf6<PF_ALL | PF_RI6>;

/* the backward passes with their output interleaved, for cfftb_il_ps; one
   lane has no interleaved vectors */
#if SIMD_SZ != 1
template Cplx8<SimdLayout>::KernelIl Cplx8<SimdLayout>::passb8_il;
template Cplx6<SimdLayout>::KernelIl Cplx6<SimdLayout>::passb6_il;
template Cplx4<SimdLayout>::KernelIl Cplx4<SimdLayout>::passb4_il;
#endif

/* real radix 2: Real2 (pffft_priv_impl.hpp), instantiated here for its
   place in the object (see the top of that file) */
template Real2<SimdLayout>::Kernel Real2<SimdLayout>::radf2<0>;
template Real2<SimdLayout>::Kernel Real2<SimdLayout>::radf2<PF_ALL>;
template Real2<SimdLayout>::Kernel Real2<SimdLayout>::radb2<0>;
template Real2<SimdLayout>::Kernel Real2<SimdLayout>::radb2<PF_ALL>;

/* real radix 3: Real3 (pffft_priv_impl.hpp), instantiated here for its
   place in the object (see the top of that file) */
template Real3<SimdLayout>::Kernel Real3<SimdLayout>::radf3<0>;
template Real3<SimdLayout>::Kernel Real3<SimdLayout>::radf3<PF_ALL>;
template Real3<SimdLayout>::Kernel Real3<SimdLayout>::radb3<0>;
template Real3<SimdLayout>::Kernel Real3<SimdLayout>::radb3<PF_ALL>;

/* real radix 4: Real4 (pffft_priv_impl.hpp), instantiated here for its
   place in the object (see the top of that file) */
template Real4<SimdLayout>::Kernel Real4<SimdLayout>::radf4<0>;
template Real4<SimdLayout>::Kernel Real4<SimdLayout>::radf4<PF_ALL>;
template Real4<SimdLayout>::Kernel Real4<SimdLayout>::radf4<PF_LINES>;
template Real4<SimdLayout>::Kernel Real4<SimdLayout>::radf4<PF_ALL | PF_LINES>;
template Real4<SimdLayout>::Kernel Real4<SimdLayout>::radf4<PF_ROWS>;
template Real4<SimdLayout>::Kernel Real4<SimdLayout>::radf4<PF_ALL | PF_ROWS>;
template Real4<SimdLayout>::Kernel Real4<SimdLayout>::radb4<0>;
template Real4<SimdLayout>::Kernel Real4<SimdLayout>::radb4<PF_ALL>;
template Real4<SimdLayout>::Kernel Real4<SimdLayout>::radb4<PF_LINES>;
template Real4<SimdLayout>::Kernel Real4<SimdLayout>::radb4<PF_ALL | PF_LINES>;
template Real4<SimdLayout>::Kernel Real4<SimdLayout>::radb4<PF_ROWS>;
template Real4<SimdLayout>::Kernel Real4<SimdLayout>::radb4<PF_ALL | PF_ROWS>;

/* real radix 5: Real5 (pffft_priv_impl.hpp), instantiated here for its
   place in the object (see the top of that file) */
template Real5<SimdLayout>::Kernel Real5<SimdLayout>::radf5<0>;
template Real5<SimdLayout>::Kernel Real5<SimdLayout>::radf5<PF_ALL>;
template Real5<SimdLayout>::Kernel Real5<SimdLayout>::radb5<0>;
template Real5<SimdLayout>::Kernel Real5<SimdLayout>::radb5<PF_ALL>;

/* real radix 8 and 6 (pffft_priv_impl.hpp), instantiated here for their
   place in the object (see the top of that file) */
template Real8<SimdLayout>::Kernel Real8<SimdLayout>::radf8;
template Real8<SimdLayout>::Kernel Real8<SimdLayout>::radb8<0>;
template Real8<SimdLayout>::Kernel Real8<SimdLayout>::radb8<PF_ALL>;
template Real6<SimdLayout>::Kernel Real6<SimdLayout>::radf6;
template Real6<SimdLayout>::Kernel Real6<SimdLayout>::radb6<0>;
template Real6<SimdLayout>::Kernel Real6<SimdLayout>::radb6<PF_ALL>;
