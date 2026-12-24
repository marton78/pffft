/* The instances of the kernels of SplitTop, and after them those of all kernels with eight
   lanes.

   Contract: The kernels with eight lanes come after all others, so that those keep their
   places among each other.

   Needs: the complex passes, SplitTop, SimdLayout and EightLayout (pffft_layout.hpp), PF_ALL
   (pass_policy.hpp).

   License: see pffft_priv_impl.hpp. */

/* the first pass of a split complex transform, fused with the sweep before it:
   SplitTop (pffft_priv_impl.hpp), its kernels instantiated here for their place
   in the object (see the top of that file). One lane has no fused first
   pass. */
#if SIMD_SZ != 1
template SplitTop<SimdLayout>::Kernel SplitTop<SimdLayout>::split_top<3, SPLIT_TOP_IL>;
template SplitTop<SimdLayout>::Kernel SplitTop<SimdLayout>::split_top<3, SPLIT_TOP_PRE>;
template SplitTop<SimdLayout>::Kernel SplitTop<SimdLayout>::split_top<3, SPLIT_TOP_RPRE>;
template SplitTop<SimdLayout>::Kernel SplitTop<SimdLayout>::split_top<4, SPLIT_TOP_IL>;
template SplitTop<SimdLayout>::Kernel SplitTop<SimdLayout>::split_top<4, SPLIT_TOP_PRE>;
template SplitTop<SimdLayout>::Kernel SplitTop<SimdLayout>::split_top<4, SPLIT_TOP_RPRE>;
template SplitTop<SimdLayout>::Kernel SplitTop<SimdLayout>::split_top<5, SPLIT_TOP_IL>;
template SplitTop<SimdLayout>::Kernel SplitTop<SimdLayout>::split_top<5, SPLIT_TOP_PRE>;
template SplitTop<SimdLayout>::Kernel SplitTop<SimdLayout>::split_top<5, SPLIT_TOP_RPRE>;
#endif

/* The kernels with eight lanes, after all those with four, so that the kernels
   with four lanes keep their places among each other. Eight lanes run complex
   transforms that are not split. They have no kernels with whole-line stores or
   with two vectors per register, and only the forward one of the fused first
   passes. */
#ifdef PF_OPS_EIGHT
template Cplx2<EightLayout>::Kernel    Cplx2<EightLayout>::passf2;
template Cplx3<EightLayout>::Kernel    Cplx3<EightLayout>::passf3<0>;
template Cplx3<EightLayout>::Kernel    Cplx3<EightLayout>::passf3<PF_ALL>;
template Cplx4<EightLayout>::Kernel    Cplx4<EightLayout>::passf4<0>;
template Cplx4<EightLayout>::Kernel    Cplx4<EightLayout>::passf4<PF_ALL>;
template Cplx5<EightLayout>::Kernel    Cplx5<EightLayout>::passf5;
template Cplx8<EightLayout>::Kernel    Cplx8<EightLayout>::passf8<0>;
template Cplx8<EightLayout>::Kernel    Cplx8<EightLayout>::passf8<PF_ALL>;
template Cplx6<EightLayout>::Kernel    Cplx6<EightLayout>::passf6<0>;
template Cplx6<EightLayout>::Kernel    Cplx6<EightLayout>::passf6<PF_ALL>;
template Cplx8<EightLayout>::KernelIl  Cplx8<EightLayout>::passb8_il;
template Cplx6<EightLayout>::KernelIl  Cplx6<EightLayout>::passb6_il;
template Cplx4<EightLayout>::KernelIl  Cplx4<EightLayout>::passb4_il;
template SplitTop<EightLayout>::Kernel SplitTop<EightLayout>::split_top<3, SPLIT_TOP_IL>;
template SplitTop<EightLayout>::Kernel SplitTop<EightLayout>::split_top<4, SPLIT_TOP_IL>;
template SplitTop<EightLayout>::Kernel SplitTop<EightLayout>::split_top<5, SPLIT_TOP_IL>;
#endif
