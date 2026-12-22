/* Internal: the head of a setup, the part of it that is read outside the
   copy of pffft_priv_impl.h that made it. Every copy defines the rest of
   its setups as it likes (Fft<L>::Setup, in pffft_priv_impl.h); the public type
   (PFFFT_Setup, PFFFTD_Setup) is never defined. The head is the first
   member of every setup that has one, and has the same definition in
   every source of a build, so that one copy may read the head of a setup
   that another made:
     - pffft_setup_head, in a copy that has an eight-lane copy (PF_TWIN) and
       in that copy itself (PFFFT_EIGHT_LANES): lanes says which of the two
       made a setup, and the four-lane copy hands the eight-lane copy's
       setups to it before it reads anything else of them;
     - pffft_variant_head, in the other copies of a build that dispatches at
       run time.
   In a build that dispatches (PFFFT_DISPATCH), both begin with the table of
   the variant that made the setup, which pffft_dispatch.c reads
   (PFFFT_SETUP_VARIANT). A copy of a build that does not dispatch and has
   no eight-lane copy has no head. The heads keep the fields that the setups
   had in their place before, so that each setup's layout stays the same. */

#ifndef PFFFT_SETUP_HEAD_H
#define PFFFT_SETUP_HEAD_H

typedef struct pffft_setup_head
{
#ifdef PFFFT_DISPATCH
  const void* variant; /* the table of its variant (pffft_dispatch.h) */
#endif
  int lanes; /* the SIMD_SZ of the copy that made it: 8 for a setup of the
                eight-lane copy, 4 for one of the four-lane copy that hands
                it setups */
  int N;     /* its length, alike in both copies; in the head, so that the
                head has no padding after lanes */
} pffft_setup_head;

#ifdef PFFFT_DISPATCH
typedef struct pffft_variant_head
{
  const void* variant; /* the table of its variant (pffft_dispatch.h) */
} pffft_variant_head;
#endif

#endif /* PFFFT_SETUP_HEAD_H */
