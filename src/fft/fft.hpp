/* The class template Fft: the setup of a transform and the declarations of all functions that
   depend on the layout. Its instances SimdFft and EightFft. Before it, types that all layouts
   share: a list of factors, and the position in a split transform.

   Contract: The files from factors.hpp to convolution.hpp define the functions, and api.hpp
   calls them. A function that a layout does not have is declared, but not compiled.

   Needs: the layout (pffft_layout.hpp), PassThresholds and the flags (pass_policy.hpp),
   pffft_setup_head.h.

   License: see pffft_priv_impl.hpp. */

namespace {

/* the ints of a list of factors: the length, the number of factors, the factors */
constexpr int IFAC_MAX_SIZE = 25;

/* The factors of the length of a transform: 2, 3, 4, 5, 6 or 8 each. Each factor is the radix of a
   pass. The passes and the split transforms take the plain array ifac. */
struct Factors
{
  static constexpr int max_count = IFAC_MAX_SIZE - 2;

  int ifac[IFAC_MAX_SIZE];

  /* a factor and how often it is in the list one after the other */
  struct Repeated
  {
    int radix, copies;
  };
  /* the factors of n in the order of `parts` */
  template <int Parts> Factors(int n, const Repeated (&parts)[Parts])
  {
    ifac[0] = n;
    ifac[1] = 0;
    for (const Repeated& part : parts) {
      assert(count() + part.copies <= max_count);
      for (int i = 0; i < part.copies; ++i) ifac[2 + ifac[1]++] = part.radix;
    }
  }

  int length() const { return ifac[0]; }
  int count() const { return ifac[1]; }
  int radix(int k) const { return ifac[2 + k]; }

  /* Calls visit(ip, l1, ido) for each pass, in the order of the factors:
       ip   the radix of the pass
       l1   the product of the factors before ip
       ido  the product of the factors after ip */
  template <class Visit> void for_each_pass(const Visit& visit) const
  {
    int l1 = 1;
    for (int k = 0; k < count(); ++k) {
      const int ip = radix(k);
      visit(ip, l1, length() / (l1 * ip));
      l1 *= ip;
    }
  }
};

/* The position of element K in the leaf blocks of a composed split transform with L levels. The
   index is K = j_1 + p_1*(j_2 + p_2*(... + p_L*m)): the element is in block j_l at level l, and it
   is element m of its leaf block. The position `off` is j_1*M_1 + ... + j_L*M_L + m, where M_l is
   the length of the blocks of level l. It counts elements: 2 vectors in a complex transform, 1 in a
   real one. next() steps from K to K + 1. */
struct SplitPos
{
  int    L, p[IFAC_MAX_SIZE], j[IFAC_MAX_SIZE];
  size_t M[IFAC_MAX_SIZE], off;

  /* goes to element 0 of a transform of n elements, whose first radices are given: one per level */
  void                init(int n, const int* radices, int levels);
  ALWAYS_INLINE(void) next();
};

void SplitPos::init(int n, const int* radices, int levels)
{
  L   = levels;
  off = 0;
  for (int l = 0; l < levels; ++l) {
    p[l]  = radices[l];
    j[l]  = 0;
    n    /= p[l];
    M[l]  = (size_t) n;
  }
}

void SplitPos::next()
{
  int l  = 0;
  off   += M[0];
  while (++j[l] == p[l]) {
    j[l]  = 0;
    off  -= (size_t) p[l] * M[l];
    if (++l == L) {
      off += 1;
      return;
    }
    off += M[l];
  }
}

/* The position of the composed real sweeps in the leaf blocks of a split transform. A sweep handles
   eight consecutive vectors of a leaf block at a time (a row) and goes through all leaf blocks
   before it takes the next row. The leaf blocks come in the order of their elements,
   J = j_1 + p_1*J'. A group is the p_1 blocks with the same J'. They are M_1 vectors apart, so a
   plain loop walks over them. `lower` gives the start of each group: it is the position in the
   levels below the top one. With a single level there is only one group. */
struct LeafGroups
{
  int      count; /* the number of groups */
  SplitPos lower;

  /* goes to the first row of the first group, for a transform of length n with the factors ifac */
  void init(int n, const int* ifac, int levels)
  {
    lower.init(n / ifac[2], ifac + 3, levels - 1); /* ifac + 3: the radices after the first one */
    count = 1;
    for (int l = 0; l < levels - 1; ++l) count *= lower.p[l];
  }
  /* the first vector of the row in the first block of the group */
  ALWAYS_INLINE(size_t) offset() const { return lower.off; }
  /* only for a transform with several levels */
  ALWAYS_INLINE(void) next_group() { lower.next(); }
  /* To be called after the last group. With several levels, next_group() has then gone on to the
     next vector of the first group, one of the eight. */
  ALWAYS_INLINE(void) next_row(int levels) { lower.off += levels > 1 ? 7 : 8; }
};

/* The library's aligned memory, freed with aligned_free. A null pointer if there is none. api.hpp
   defines the two functions. */
void* aligned_malloc(size_t bytes);
void  aligned_free(void* memory);

/*
  The transforms of one layout L (pffft_layout.hpp): the setup, and all
  functions that depend on the number of lanes or on the vector type. Each copy
  of the library code has one instance per layout: SimdFft and, with eight
  lanes, EightFft. The functions of the API (api.hpp) call them.

  The files after this one define and describe the functions. The definitions
  are outside the class, because a function defined inside is implicitly
  inline, and GCC then inlines far more of them. The exception is pf_flags(): it
  is small, and a transform calls it only for whole arrays.

  ALWAYS_INLINE and NEVER_INLINE stand in the class. At the definition only,
  they have no effect if something has used the class before. A parameter of
  type SimdFft::Setup is enough for that, and no compiler warns.

  The transforms of an instance depend on its lanes. Four lanes have all of
  them. Eight lanes have the complex ones, and do not split them. One lane (the
  build without SIMD) does not split either, and has simpler steps around the
  passes. The class declares all functions for every layout: the compiler does
  not compile a member of a template that nothing uses.
*/
template <class L>
struct Fft
{
  using Ops                  = typename L::Ops;
  using Vec                  = typename L::Vec;
  using Reg                  = typename L::Reg;
  using Union                = typename L::Union;
  using Scalar               = typename L::Scalar;
  using Thresholds           = PassThresholds<L::wide>;
  static constexpr int lanes = L::lanes;
  /* Every layout has the complex transforms that are not split. These two say what else it has.
     A function with a branch for real transforms tests has_real twice:
       if (has_real && transform == PFFFT_REAL) { if constexpr (has_real) ... } else ...
     Without real transforms, the first has_real removes the test, the second one the code. */
  static constexpr bool has_real   = lanes != 8;
  static constexpr bool has_split  = lanes == 4;
  static constexpr int  max_length = 1 << 26; /* of a transform: new_setup in api.hpp checks it */
  /* The smallest length N of the complex transforms of transform_top_il, whose first or last pass
     also uninterleaves or interleaves the data. For N = 32 they were 3 to 8% slower on a Core
     i7-8700B and a Neoverse N2, and 6% faster on a Xeon 6975P and, in f64, on Cobalt 100. For
     N = 48 they were faster, by up to 22% (Core i7-8700B), 15% (Xeon 6975P) and 12% (EPYC 7763). */
  static constexpr int top_il_min_length = 48;

  /* What differs between real and complex transforms: the size of an element, and the thresholds of
     the tuning (pffft_tuning_t). */
  struct Kind
  {
    pffft_transform_t transform;
    bool              real;
    int               vec_per_elem; /* the vectors of an element: 1 real, 2 complex */
    size_t            radix6_max;   /* real only */
    size_t            split_max;
    size_t            level_sweeps_min; /* a number of leaf blocks. The others are bytes. */
    Thresholds        thresholds;       /* those of the passes, with compose false */
  };

  /* The memory of the twiddles. One object owns it, and its destructor frees it. It is moved with a
     cast, not with std::move: a Debug build would emit std::move as a weak function, and the copies
     of a build that dispatches must not have any (tests/check_variant_comdat.cmake). */
  class TwiddleMemory
  {
  public:
    explicit TwiddleMemory(size_t vectors) : data((Vec*) aligned_malloc(vectors * sizeof(Vec))) {}
    TwiddleMemory(TwiddleMemory&& other) : data(other.data) { other.data = nullptr; }
    ~TwiddleMemory() { aligned_free(data); }

    explicit operator bool() const { return data != nullptr; }
    Vec*     get() const { return data; }

  private:
    Vec* data;
  };

  /* Which drivers run a transform, and in which array it ends. "Composed" is described at
     split_cplx_last_composed and split_real_dein_composed. */
  struct Route
  {
    /* The number of split levels (split_levels()). If not 0, cfft_split_ps or rfft?_split_ps run
       the passes, not the drivers of the pass plan (cfftf1_plan_ps, rfft?1_plan_ps). */
    int split;
    /* transform_long runs the transform: it is split, or transform_top_il takes it */
    bool long_path;
    /* transform_top_il: the first pass of the forward transform can read the interleaved input
       (cfftf_il_ps) */
    bool top_il_fwd;
    /* A split transform moves its data in one sweep over all levels, not in one per level. The
       drivers read this from Setup::thr.compose. */
    bool composed;
    /* Composed transforms: the directions that compose in place too. The other direction would need
       a copy at the end. In place, it sweeps per level, as that ends in the output. */
    bool compose_fwd_in_place, compose_bwd_in_place;
    /* The number of passes is odd (of the blocks, if the transform is split). In a composed complex
       transform, each level below the top changes the array once more: this flips nf_odd. */
    bool nf_odd;
    bool nf_odd_lv; /* split transforms only: nf_odd for a sweep per level */
    /* the backward real transform ends in the other array than nf_odd says (split_real_bwd_flip) */
    bool bwd_flip;
  };

  /* One pass of a transform. Factors::for_each_pass explains ip, l1 and ido. */
  struct Pass
  {
    const Scalar* wa; /* the pass's twiddles */
    int           ip; /* the radix */
    int           l1, ido;
  };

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

  /* All passes of a transform that is not split, in the order of the factors. With one lane there
     is no plan. An array cannot be empty, so one unused element remains there. */
  struct Plan
  {
    Pass pass[lanes == 1 ? 1 : Factors::max_count];
  };

  /* A setup. The head (pffft_setup_head.h) comes first, before the fields whose
     types depend on the layout: the functions of the API find in it which layout
     made the setup (eight_lanes() in api.hpp). */
  struct Setup
  {
    pffft_setup_head head;
    Factors          factors; /* of N/lanes */
    /* The array of a transform has S scalars: S = N for a real transform,
       S = 2*N for a complex one. */
    int               Ncvec; /* the number of complex vectors in the array, S/(2*lanes) */
    pffft_transform_t transform;
    /* All twiddles, S scalars (2*Ncvec vectors). The first S - S/lanes are those between the lanes
       (none with one lane), the last S/lanes those of the passes. */
    TwiddleMemory memory;
    const Vec*    e;       /* in memory: the twiddles between the lanes */
    const Scalar* twiddle; /* in memory: the twiddles of the passes */
    Route         route;
    int           pf;     /* pf_flags() of the arrays of the transform */
    Thresholds    thr;    /* the thresholds of pf_flags(), for the blocks of split transforms */
    Thresholds    thr_lv; /* thr for a sweep per level (compose false) */
    Plan          plan;   /* for the transform if it is not split */

    /* N must be a valid length (is_valid_size). The setup takes over the memory, which has room for
       all twiddles. */
    Setup(int N, const Kind& kind, TwiddleMemory&& twiddle_memory);

    /* the number of scalars of the twiddles between the lanes, S - S/lanes */
    static int lane_scalars(int Ncvec) { return 2 * Ncvec * (lanes - 1); }

    /* The library uses the C library only. The global operators new and delete are in the runtime
       of C++. `new` gives a null pointer if there is no memory. */
    static ALWAYS_INLINE(void*) operator new(std::size_t size) noexcept { return malloc(size); }
    static ALWAYS_INLINE(void)  operator delete(void* memory) { free(memory); }
  };
  /* eight_lanes() and the dispatcher read the head at the start of a setup (pffft_setup_head.h) */
  static_assert(std::is_standard_layout<Setup>::value, "Setup: standard layout");
  static_assert(offsetof(Setup, head) == 0, "Setup: the head first");
  static_assert(alignof(Setup) <= alignof(std::max_align_t), "Setup: aligned by malloc()");

  /* the cosine and the sine of an angle */
  struct CosSin
  {
    Scalar cos, sin;
  };

  /* the flags of the passes over arrays of `bytes` */
  static int pf_flags(size_t bytes, Thresholds t)
  {
    int f = 0;
    if (L::prefetch) f |= (bytes >= t.pf_min ? PF_ALL : 0) | (bytes >= t.pf_min / 2 ? PF_FIRST : 0);
    if (L::whole_lines && bytes >= t.ln_min) f |= PF_LINES;
    if constexpr (L::wide) {
      if (bytes >= t.rows_min && bytes <= t.rows_max) f |= PF_ROWS;
      if (bytes >= t.ri_min)
        f |= (bytes <= t.ri4_max ? PF_RI4 : 0) | (bytes <= t.ri6_max ? PF_RI6 : 0) |
             (bytes <= t.ri8_max ? PF_RI8 : 0);
    }
    return f;
  }

  /* the setup */
  static Setup* new_setup(int N, pffft_transform_t transform, const pffft_tuning_t& tuning);
  static Kind   kind_of(pffft_transform_t transform, const pffft_tuning_t& tuning);
  static Route  find_route(const Factors& factors, const Kind& kind);

  /* the factors and the twiddles */
  static CosSin  cos_sin_2pi_ps(int m, int n);
  static void    lane_twiddles(int N, int Ncvec, Scalar* e);
  static Factors factorize_real(int n, size_t radix6_max);
  static Factors factorize_complex(int n);
  static void    pass_twiddles(const Factors& factors, int vec_per_elem, Scalar* wa);

  /* the passes, one after the other over the whole array */
  static ALWAYS_INLINE(void) rfftf_pass_ps(Pass pass, const Vec* in, Vec* out, int pf);
  static ALWAYS_INLINE(void) rfftb_pass_ps(Pass pass, const Vec* in, Vec* out, int pf);
  static ALWAYS_INLINE(void) cfft_pass_ps(Pass pass, const Vec* in, Vec* out, int isign, int pf);
  static NEVER_INLINE(Vec*)  rfftf1_ps(int n, int nf, const Vec* input, Vec* work1, Vec* work2,
                                       const Scalar* wa, const int* ifac, int pf);
  static NEVER_INLINE(Vec*)  rfftb1_ps(int n, int nf, const Vec* input, Vec* work1, Vec* work2,
                                       const Scalar* wa, const int* ifac, int pf);
  static NEVER_INLINE(Vec*)  cfftf1_ps(int n, const Vec* input, Vec* work1, Vec* work2,
                                       const Scalar* wa, const int* ifac, int isign, int pf);

  /* the split transforms: their blocks one after the other */
  static int split_levels(const Factors& factors, int vec_per_elem, size_t split_max);
  template <int vec_per_elem>
  static NEVER_INLINE(void) split_interleave(int p, int M, const Vec* src, Vec* dst);
  static NEVER_INLINE(void) split_deinterleave(int p, int M, const Vec* src, Vec* dst);
  static Vec*               split_array_of(const Vec* res, size_t last, Vec* x, Vec* y);
  static Vec* cfft_split_ps(int n, Vec* a, Vec* b, const Scalar* wa, const int* ifac, int isign,
                            int levels, Thresholds thr);
  static Vec* cfft_split_sub_ps(int n, Vec* a, Vec* b, const Scalar* wa, const int* ifac, int isign,
                                int levels, Thresholds thr);
  static Vec* cfft_split_blocks_ps(int n, Vec* a, Vec* b, const Scalar* wa, const int* ifac,
                                   int isign, int levels, Thresholds thr);
  template <int r>
  static NEVER_INLINE(void) split_real_dein_composed(int n, const int* ifac, int levels,
                                                     const Vec* RESTRICT in, Vec* RESTRICT dst);
  template <int r>
  static NEVER_INLINE(void) split_real_inter_composed(int n, const int* ifac, int levels,
                                                      const Vec* RESTRICT src, Vec* RESTRICT out);
  static Vec* rfftf_split_up_ps(int n, Vec* x, Vec* y, const Scalar* wa, const int* ifac,
                                int levels, Thresholds thr);
  static Vec* rfftb_split_down_ps(int n, Vec* x, Vec* y, const Scalar* wa, const int* ifac,
                                  int levels, Thresholds thr);
  static Vec* rfftf_split_ps(int n, const Vec* in, Vec* a, Vec* b, const Scalar* wa,
                             const int* ifac, int levels, Thresholds thr);
  static Vec* rfftb_split_ps(int n, Vec* a, Vec* b, const Scalar* wa, const int* ifac, int levels,
                             Thresholds thr);

  /* the first pass of a split complex transform, fused with the sweep before it */
  static bool split_top_fused(int p, int M);
  static void split_top_ps(int p, int mode, int M, const Vec* in, Vec* ch, const Scalar* wa,
                           const Vec* e, Vec* tmp, size_t chunk, int pf);
  static NEVER_INLINE(void) split_top_inplace_ps(int p, int mode, int M, Vec* x, Vec* y,
                                                 const Scalar* wa, const Vec* e, int pf);

  /* the passes of a setup that is not split, by its plan */
  static Plan                pass_plan(const Factors& factors, const Scalar* wa, int vec_per_elem);
  static ALWAYS_INLINE(void) cfft_plan_passes(const Setup* setup, int first, int last,
                                              PassArrays& arrays, int isign);
  static NEVER_INLINE(Vec*)  cfftf1_plan_ps(const Setup* setup, const Vec* input, Vec* work1,
                                            Vec* work2, int isign);
  static NEVER_INLINE(Vec*)  cfftf_il_ps(const Setup* setup, const Vec* input, Vec* x, Vec* y);
  static NEVER_INLINE(Vec*)  cfftb_il_ps(const Setup* setup, const Vec* input, Vec* work1,
                                         Vec* work2);
  static NEVER_INLINE(Vec*)  rfftf1_plan_ps(const Setup* setup, const Vec* input, Vec* work1,
                                            Vec* work2);
  static NEVER_INLINE(Vec*)  rfftb1_plan_ps(const Setup* setup, const Vec* input, Vec* work1,
                                            Vec* work2);

  /* between the order of the passes and the canonical one */
  static ALWAYS_INLINE(void) zreorder(const Setup* setup, const Scalar* in, Scalar* out,
                                      pffft_direction_t direction);
  static void                reversed_copy(int N, const Vec* in, int in_stride, Vec* out);
  static void                unreversed_copy(int N, const Vec* in, Vec* out, int out_stride);

  /* the step after the forward passes (finalize) and before the backward ones
     (preprocess) */
  static NEVER_INLINE(void)  cplx_finalize(int Ncvec, const Vec* in, Vec* out, const Vec* e);
  static NEVER_INLINE(void)  cplx_preprocess(int Ncvec, const Vec* in, Vec* out, const Vec* e);
  static ALWAYS_INLINE(void) real_finalize_4x4(Reg r0, Reg i0, const Vec* rest, const Vec* e,
                                               Vec* out);
  static ALWAYS_INLINE(void) real_finalize_first_block(int Ncvec, const Vec* in, const Vec* e,
                                                       Vec* out);
  static ALWAYS_INLINE(void) real_finalize_block(size_t k, const Vec* in, const Vec* e, Vec* out);
  static NEVER_INLINE(void)  real_finalize(int Ncvec, const Vec* in, Vec* out, const Vec* e);
  static ALWAYS_INLINE(void) real_preprocess_4x4(const Vec* in, const Vec* e, Vec* out, bool first);
  static ALWAYS_INLINE(void) real_preprocess_lane0(const Vec* block0, Scalar* Xr, Scalar* Xi);
  static ALWAYS_INLINE(void) real_preprocess_edges(const Scalar* Xr, const Scalar* Xi, int Ncvec,
                                                   Vec* out);
  static ALWAYS_INLINE(void) real_preprocess_block(size_t k, const Vec* in, const Vec* e, Vec* out);
  static NEVER_INLINE(void)  real_preprocess(int Ncvec, const Vec* in, Vec* out, const Vec* e);

  /* Three cursors over the elements of a complex transform, in the order of the elements. get()
     gives the two vectors of the current element, advance() goes to the next one. */
  /* the elements one after the other in an array */
  struct ArrayCursor
  {
    const Vec* src;

    ALWAYS_INLINE(const Vec*) get() const { return src; }
    ALWAYS_INLINE(void)       advance() { src += 2; }
  };
  /* The elements in p blocks of M, as one level of a split transform leaves them. Element K is
     element K / p of block K % p. src points to the current element, which is in block j. */
  struct BlockCursor
  {
    const Vec* src;
    int        p, M;
    int        j = 0;

    ALWAYS_INLINE(const Vec*) get() const { return src; }
    ALWAYS_INLINE(void)       advance()
    {
      if (++j < p) src += 2 * (size_t) M;
      else {
        /* from the last block back to the first one, to its next element */
        j    = 0;
        src -= 2 * ((size_t) (p - 1) * M - 1);
      }
    }
  };
  /* the elements in the leaf blocks of a composed split transform */
  struct LeafCursor
  {
    const Vec* src;
    SplitPos&  pos;

    ALWAYS_INLINE(const Vec*) get() const { return src + 2 * pos.off; }
    ALWAYS_INLINE(void)       advance() { pos.next(); }
  };

  /* finalize and preprocess fused with the reordering */
  static ALWAYS_INLINE(void) store_pairs(Reg a, Reg b, Scalar* p0, Scalar* p1, Scalar* p2,
                                         Scalar* p3);
  static ALWAYS_INLINE(void) load_pairs(const Scalar* p0, const Scalar* p1, const Scalar* p2,
                                        const Scalar* p3, Vec* a, Vec* b);
  static NEVER_INLINE(void)  cplx_finalize_reorder(int Ncvec, const Vec* in, Vec* out, const Vec* e,
                                                   bool lines);
  static NEVER_INLINE(void)  cplx_reorder_preprocess(int Ncvec, const Vec* in, Vec* out,
                                                     const Vec* e);
  template <class Cursor>
  static ALWAYS_INLINE(void) cplx_finalize_block(Cursor& cursor, const Vec* e, Vec* x);
  template <int Blocks, class Cursor>
  static ALWAYS_INLINE(void) cplx_finalize_loop(Cursor& cursor, int dk, Vec* out, const Vec* e,
                                                bool reorder);
  template <class Cursor>
  static ALWAYS_INLINE(void) cplx_finalize_elements(Cursor& cursor, int dk, Vec* out, const Vec* e,
                                                    bool reorder, bool lines);
  static ALWAYS_INLINE(void) real_finalize_reorder_blocks(int dk, const Vec* in, Vec* out,
                                                          const Vec* e, Vec* o);
  static ALWAYS_INLINE(void) real_finalize_reorder_lines(int dk, const Vec* in, Vec* out,
                                                         const Vec* e, Vec* o);
  static NEVER_INLINE(void)  real_finalize_reorder(int Ncvec, const Vec* in, Vec* out, const Vec* e,
                                                   bool lines);

  /* the last pass of a split complex transform, fused with the step after it */
  template <class Cursor>
  static ALWAYS_INLINE(void) split_cplx_last_sweep(Cursor& cursor, int Ncvec, Vec* out,
                                                   const Vec* e, bool backward, bool reorder,
                                                   bool lines);
  static NEVER_INLINE(void)  split_cplx_last(int p, int M, const Vec* src, Vec* out, const Vec* e,
                                             bool backward, bool reorder, bool lines);
  static NEVER_INLINE(void)  split_cplx_last_composed(int Ncvec, const int* ifac, int levels,
                                                      const Vec* src, Vec* out, const Vec* e,
                                                      bool backward, bool reorder, bool lines);

  /* the reordering fused with the step after it, for real transforms */
  static ALWAYS_INLINE(void) unreversed_pair(int j, int dk, const Vec* in, Vec* o0, Vec* o1);
  static ALWAYS_INLINE(void) zreorder_backward_block(int k, int dk, const Vec* in, Vec* blk);
  static NEVER_INLINE(void)  real_reorder_preprocess(int Ncvec, const Vec* in, Vec* out,
                                                     const Vec* e);

  /* the steps before and after the passes, for ordered and unordered transforms */
  static ALWAYS_INLINE(void) cplx_finish(const Setup* setup, const Vec* in, Vec* out, bool ordered);
  static ALWAYS_INLINE(void) real_finish(const Setup* setup, const Vec* in, Vec* out, bool ordered);
  static ALWAYS_INLINE(void) cplx_prepare(const Setup* setup, const Vec* in, Vec* out,
                                          bool ordered);
  static ALWAYS_INLINE(void) real_prepare(const Setup* setup, const Vec* in, Vec* out,
                                          bool ordered);
  static ALWAYS_INLINE(void) uninterleave(int Ncvec, const Vec* in, Vec* out);
  static ALWAYS_INLINE(void) copy_vectors(int Ncvec, const Vec* in, Vec* out);

  /* the transforms */
  static ALWAYS_INLINE(void) transform_body_1(const Setup* setup, const Scalar* finput,
                                              Scalar* foutput, Vec* scratch,
                                              pffft_direction_t direction, bool ordered);
  static ALWAYS_INLINE(void) transform_body_n(const Setup* setup, const Scalar* finput,
                                              Scalar* foutput, Vec* scratch,
                                              pffft_direction_t direction, bool ordered);
  static ALWAYS_INLINE(void) transform_body(const Setup* setup, const Scalar* finput,
                                            Scalar* foutput, Vec* scratch,
                                            pffft_direction_t direction, bool ordered);
  static NEVER_INLINE(void)  transform_on_stack(const Setup* setup, const Scalar* finput,
                                                Scalar* foutput, pffft_direction_t direction,
                                                bool ordered);
  static NEVER_INLINE(int) transform_top_il(const Setup* setup, const Vec* vinput, Vec* buff0,
                                            Vec* buff1, pffft_direction_t direction, bool ordered);
  static NEVER_INLINE(int) transform_long(const Setup* setup, const Vec* vinput, Vec* buff0,
                                          Vec* buff1, pffft_direction_t direction, bool ordered);
  static Vec* split_cplx(const Setup* setup, const Vec* in, Vec* a, Vec* b, bool forward,
                         bool ordered, Thresholds thr);

  /* what a convolution writes */
  enum class Product {
    plain,      /* ab = a * b */
    scaled,     /* ab = a * b * scaling */
    accumulated /* ab = ab + a * b * scaling */
  };
  /* The products of two transforms. zconvolve_accumulate and zconvolve_scale take the factor by
     reference: the NEON backend reads the factor through a pointer, and GCC's stack protector
     guards a function that takes the address of a local variable. A parameter by value would become
     such a variable when the function is inlined. */
  template <Product P>
  static ALWAYS_INLINE(Scalar) multiply_real(Scalar a, Scalar b, const Scalar& ab, Scalar scaling);
  template <Product P>
  static ALWAYS_INLINE(void) multiply_pair(const Vec* a, const Vec* b, Vec* ab, Reg scaling);
  template <Product P>
  static ALWAYS_INLINE(void) multiply_spectra(const Setup* s, const Scalar* a, const Scalar* b,
                                              Scalar* ab, const Scalar& scaling);
  static ALWAYS_INLINE(void) zconvolve_accumulate(const Setup* s, const Scalar* a, const Scalar* b,
                                                  Scalar* ab, const Scalar& scaling);
  static ALWAYS_INLINE(void) zconvolve_scale(const Setup* s, const Scalar* a, const Scalar* b,
                                             Scalar* ab, const Scalar& scaling);
  static ALWAYS_INLINE(void) zconvolve(const Setup* s, const Scalar* a, const Scalar* b,
                                       Scalar* ab);
  static ALWAYS_INLINE(int)  nyquist_index(const Setup* s);
  static ALWAYS_INLINE(int)  zconvert_zp(const Setup* s, const Scalar* in, Scalar* out,
                                         Scalar scaling);
  static ALWAYS_INLINE(int)  zconvolve_zp(const Setup* s, const Scalar* x, const Scalar* hzp,
                                          Scalar* ab);
};
using SimdFft  = Fft<SimdLayout>;
using EightFft = Fft<EightLayout>;

/* A transform with the work array scratch, by a call of the one function that has the code of these
   transforms (transform_internal in api.hpp). For callers that must not have a copy of the code. */
ALWAYS_INLINE(void)
call_transform(const SimdFft::Setup* setup, const Scalar* input, Scalar* output,
               SimdFft::Vec* scratch, pffft_direction_t direction, int ordered);
} /* namespace */
