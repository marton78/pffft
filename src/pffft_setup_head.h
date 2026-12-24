/* Internal: the head of a setup, the part of it that is read outside the
   copy of pffft_priv_impl.h that made it. Every copy defines the rest of
   its setups as it likes (Fft<L>::Setup, in pffft_priv_impl.h); the public type
   (PFFFT_Setup, PFFFTD_Setup) is never defined. The head is the first
   member of every setup, and has the same definition in every source of a
   build, so that pffft_dispatch.c finds the variant in the setups of every copy:
     - variant exists only in a build that dispatches at run time
       (PFFFT_DISPATCH). It is the first member, and pffft_dispatch.c reads it
       (PFFFT_SETUP_VARIANT).
     - lanes tells the setups with four lanes from those with eight in a copy
       that has both (PF_OPS_EIGHT). The functions of the API read it before
       anything else of the setup. */

#ifndef PFFFT_SETUP_HEAD_H
#define PFFFT_SETUP_HEAD_H

typedef struct pffft_setup_head
{
#ifdef PFFFT_DISPATCH
  const void* variant; /* the table of its variant (pffft_dispatch.h) */
#endif
  int lanes; /* the scalars per vector of its layout */
  int N;     /* its length; in the head, so that the head has no padding after
                lanes */
} pffft_setup_head;

#endif /* PFFFT_SETUP_HEAD_H */
