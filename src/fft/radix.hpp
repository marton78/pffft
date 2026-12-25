/* The passes by their radix: CplxPass and RealPass.

   Contract: A pass of radix P reads l1*P*ido vectors from in and writes as many to out. The two
   arrays do not overlap.

   Needs: nothing from the files before it. The passes are templates of the layout L, which comes
   later (pffft_layout.hpp).

   License: see pffft_priv_impl.hpp. */

namespace {
/*
  The passes of radix P, in the layout L. Each radix has a specialisation, in the files radix_*.hpp.
  All specialisations have the same interface:

    CplxPass<L, P>::call(pf, ido, l1, in, out, wa, fsign)
    RealPass<L, P>::forward(pf, ido, l1, in, out, wa)
    RealPass<L, P>::backward(pf, ido, l1, in, out, wa)
    CplxPass<L, P>::backward_il(pf, l1, in, out)

    pf     the flags of the pass (pass_policy.hpp)
    ido    the vectors per row. A complex element has two, so ido is even in the complex passes.
    l1     the number of blocks
    wa     the twiddles of the pass
    fsign  -1 for the forward transform, +1 for the backward one

  butterflies.hpp explains rows, blocks and wa. Each function picks a kernel, which is a function
  out of line. A pass whose kernels do not depend on the flags ignores pf. The passes of radix 8 and
  6 have no twiddles and ignore wa. They run only where a row has one element.

  backward_il is the last pass of a backward transform, with its output interleaved. Only the
  radices 8, 6 and 4 have it.
*/
template <class L, int P> struct CplxPass;
template <class L, int P> struct RealPass;
} /* namespace */
