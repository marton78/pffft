/* The passes of a transform: the plan, and Passes, the drivers that run a range of the plan.

   Contract: The input of a driver may be one of the work arrays. The passes write work1 and work2
   in turn, and the drivers return the one with the result (PassArrays). cfftf_il_ps and cfftb_il_ps
   include the sweep that uninterleaves the input or interleaves the output.

   Needs: the layout (layout.hpp), Factors (factors.hpp), the templates of the passes,
   PassRadices and RadixList (radix.hpp), SplitTop, the flags (pass_policy.hpp).

   License: see pffft_priv_impl.hpp. */

namespace {

/* One pass of a transform: the arguments of its kernel, apart from the arrays (radix.hpp). l1
   counts the blocks in the array that the pass gets. This is the whole array, or a block of a split
   transform. */
struct Pass
{
  const Scalar* wa; /* the pass's twiddles */
  int           ip; /* the radix */
  int           l1, ido;
  int           pf; /* the flags (Setup::pf_flags) for arrays of this size */
};

/* All passes of a transform, in the order of the factors. In a split transform, the first passes
   are those of the split levels, one per level. All blocks of a level use the same pass. The passes
   of the leaf blocks follow. */
struct Plan
{
  int  levels; /* the number of split levels, 0 if the transform is not split */
  int  count;  /* the number of passes */
  Pass pass[Factors::max_count];

  const Pass* first() const { return pass; }
  const Pass* leaf() const { return pass + levels; } /* the first pass of the leaf blocks */
  const Pass* end() const { return pass + count; }

  /* Only length 1 has no pass. Then there is no last pass, and no pass that knows the length. */
  const Pass* last() const
  {
    assert(count > 0);
    return pass + count - 1;
  }
  /* the number of elements of the transform */
  int length() const
  {
    assert(count > 0);
    return pass->ip * pass->ido;
  }
};

/* The drivers, and the functions that call the kernel of one pass */
template <class L> struct Passes
{
  using Vec = typename L::Vec;

  /* The steps of a transform read one of two arrays, x and y, and write the other. p is one of
     them, and this function returns the other one. */
  static ALWAYS_INLINE(Vec*) other(const Vec* p, Vec* x, Vec* y)
  {
    assert(p == x || p == y);
    return p == x ? y : x;
  }

  /* The arrays of a run of passes. A pass reads `in` and writes `out`. Then swap() makes this
     output the input of the next pass, which writes the other one of the two work arrays. */
  struct PassArrays
  {
    const Vec* in;
    Vec*       out;
    Vec *      work1, *work2;

    /* The first pass writes work2, or work1 if the input is in work2. */
    ALWAYS_INLINE() PassArrays(const Vec* input, Vec* w1, Vec* w2)
    : in(input), out(input == w2 ? w1 : w2), work1(w1), work2(w2)
    {
      assert(work1 != work2);
    }
    /* Not `in = out`: with that, Clang's drivers for 64-bit Arm execute a few instructions more. */
    ALWAYS_INLINE(void) swap()
    {
      if (out == work2) {
        out = work1;
        in  = work2;
      } else {
        out = work2;
        in  = work1;
      }
    }
    /* The output of the last pass, to be called after swap(). `in` is then one of the work arrays
       and not the input of the transform, so the cast may remove const. */
    ALWAYS_INLINE(Vec*) result() const
    {
      assert(in == work1 || in == work2);
      return (Vec*) in;
    }
  };

  /* one pass of the real forward transform */
  static ALWAYS_INLINE(void) rfftf_pass_ps(Pass pass, const Vec* in, Vec* out)
  {
    PassRadices<L>::dispatch(pass.ip, [&](auto P) ALWAYS_INLINE_LAMBDA {
      RealPass<L, P>::forward(pass.pf, pass.ido, pass.l1, in, out, pass.wa);
    });
  }

  /* One pass of the real backward transform. pf: the flags of the pass. They are an argument,
     because the first pass has others than the plan (first_pass_flags()). */
  static ALWAYS_INLINE(void) rfftb_pass_ps(Pass pass, const Vec* in, Vec* out, int pf)
  {
    PassRadices<L>::dispatch(pass.ip, [&](auto P) ALWAYS_INLINE_LAMBDA {
      RealPass<L, P>::backward(pf, pass.ido, pass.l1, in, out, pass.wa);
    });
  }

  /* one pass of the complex transforms: forward if isign is -1, backward if it is +1 */
  static ALWAYS_INLINE(void) cfft_pass_ps(Pass pass, const Vec* in, Vec* out, int isign)
  {
    /* The vectors per row. If each call computes them, Clang and GCC make the drivers longer. The
       variable must not be const: GCC 7 stops with an internal error if it is. */
    int row = 2 * pass.ido;
    PassRadices<L>::dispatch(pass.ip, [&](auto P) ALWAYS_INLINE_LAMBDA {
      CplxPass<L, P>::call(pass.pf, row, pass.l1, in, out, pass.wa, isign);
    });
  }

  /*
    The drivers run the passes first .. end-1 of a plan. These are all passes of a transform that is
    not split, or those of a leaf block of a split transform. There is at least one.

    In a composed real split, the sweep over the leaf blocks does their last pass in the plan, the
    one with ido == 1 (split_real_dein_composed, split_real_inter_composed). Then the range ends
    before that pass.
  */

  /* the passes of the real forward transform, last to first */
  static NEVER_INLINE(Vec*) rfftf1_ps(const Pass* first, const Pass* end, const Vec* input,
                                      Vec* work1, Vec* work2)
  {
    assert(first != end);
    PassArrays arrays(input, work1, work2);
    for (const Pass* pass = end; pass != first;) {
      --pass;
      rfftf_pass_ps(*pass, arrays.in, arrays.out);
      arrays.swap();
    }
    return arrays.result();
  }

  /* the passes of the real backward transform */
  static NEVER_INLINE(Vec*) rfftb1_ps(const Pass* first, const Pass* end, const Vec* input,
                                      Vec* work1, Vec* work2)
  {
    assert(first != end);
    PassArrays  arrays(input, work1, work2);
    const Pass* pass = first;
    if constexpr (L::prefetch) {
      /* The first pass has a call of its own, because its flags differ. With one loop that picks
         the flags per pass, short real transforms are slower with Clang (docs/tuning.md). Without
         L::prefetch both sets of flags choose the same kernel. */
      rfftb_pass_ps(*pass, arrays.in, arrays.out, first_pass_flags(pass->pf));
      arrays.swap();
      ++pass;
    }
    for (; pass != end; ++pass) {
      rfftb_pass_ps(*pass, arrays.in, arrays.out, pass->pf);
      arrays.swap();
    }
    return arrays.result();
  }

  /* passes of a complex transform, from arrays.in on */
  static ALWAYS_INLINE(void) cfft_passes(const Pass* first, const Pass* end, PassArrays& arrays,
                                         int isign)
  {
    for (const Pass* pass = first; pass != end; ++pass) {
      cfft_pass_ps(*pass, arrays.in, arrays.out, isign);
      arrays.swap();
    }
  }

  /* the passes of a complex transform */
  static NEVER_INLINE(Vec*) cfftf1_ps(const Pass* first, const Pass* end, const Vec* input,
                                      Vec* work1, Vec* work2, int isign)
  {
    assert(first != end);
    PassArrays arrays(input, work1, work2);
    cfft_passes(first, end, arrays, isign);
    return arrays.result();
  }

  /* Reads one byte of each 64-byte line of x, an array of `vectors` vectors. A transform in place
     calls this function between its first pass, which works in place, and the second pass, which
     writes x. The L2 cache then has the lines of x when the second pass writes them. docs/tuning.md
     has the measurements.

     The loop goes from the end to the start. If the L2 cache is too small for all arrays, it then
     keeps the start of x, which the second pass writes first.

     The empty asm takes the values, so that the compiler keeps the reads. */
  static NEVER_INLINE(void) read_early(const Vec* x, int vectors)
  {
    constexpr size_t     line  = 64;
    const unsigned char* bytes = (const unsigned char*) x;
    for (size_t end = (size_t) vectors * sizeof(Vec); end >= line; end -= line) {
      __asm__("" : : "r"((unsigned) bytes[end - line]));
    }
  }

  /* The passes of the forward complex transform, from its interleaved input. The first pass
     uninterleaves the input while it reads it, as in split_top_ps, so this needs no sweep of its
     own. The passes write x and y in turn, x first. The input can be one of the two: the first pass
     works in place, and the second pass writes y after the first one has read all of the input.
     early: call read_early() between these two passes. */
  static NEVER_INLINE(Vec*) cfftf_il_ps(const Pass* first, const Pass* end, const Vec* input,
                                        Vec* x, Vec* y, bool early)
  {
    assert(first->l1 == 1 && SplitTop<L>::fused(first->ip, first->ido));
    /* This function needs only one mode, so it does not call split_top_ps, which can run all. */
    SplitTop<L>::template call_mode<SplitTopMode::uninterleave>(
        first->ip, first->ido, input, x, first->wa, nullptr, nullptr, 0, first->pf);
    if (early) read_early(y, 2 * first->ip * first->ido);
    PassArrays arrays(x, x, y);
    cfft_passes(first + 1, end, arrays, -1);
    return arrays.result();
  }

  /* The passes of the backward complex transform. The last pass writes its output interleaved, so
     this needs no INTERLEAVE2 sweep over the result. */
  static NEVER_INLINE(Vec*) cfftb_il_ps(const Pass* first, const Pass* end, const Vec* input,
                                        Vec* work1, Vec* work2)
  {
    PassArrays  arrays(input, work1, work2);
    const Pass* last = end - 1;
    cfft_passes(first, last, arrays, +1);
    /* factorize_complex puts 8, 6 or 4 last */
    RadixList<8, 6, 4>::dispatch(last->ip, [&](auto P) ALWAYS_INLINE_LAMBDA {
      CplxPass<L, P>::backward_il(last->pf, last->l1, arrays.in, arrays.out);
    });
    return arrays.out;
  }
};

} /* namespace */
