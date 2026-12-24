/* The class template Fft: the setup of a transform and the declarations of all functions that
   depend on the layout. Its instances SimdFft and EightFft. Before it, the types of its
   members: the size of a list of factors, and the position in a split transform.

   Contract: The files from factors.hpp to convolution.hpp define the functions, and api.hpp
   calls them. A function that a layout does not have is declared, but not compiled.

   Needs: the layout (pffft_layout.hpp), PassThresholds and the flags (pass_policy.hpp),
   pffft_setup_head.h.

   License: see pffft_priv_impl.hpp. */

namespace {
/* the size of a list of factors (decompose): the length, the number of factors,
   and at most 23 factors */
constexpr int IFAC_MAX_SIZE = 25;
} /* namespace */

/* The position of element K of a split transform of L levels whose levels
   below the top did not interleave (complex) or deinterleave (real) their
   blocks: with K = j_1 + p_1*(j_2 + p_2*(... + p_L*m)), it is
   j_1*M_1 + ... + j_L*M_L + m (elements of 2 vectors complex, 1 real), M_l
   the length of the blocks of level l. split_pos_next steps from K to K + 1. */
namespace {
typedef struct split_pos
{
  int    L, p[IFAC_MAX_SIZE], j[IFAC_MAX_SIZE];
  size_t M[IFAC_MAX_SIZE], off;
} split_pos;
} /* namespace */

[[maybe_unused]] static void split_pos_init(split_pos* s, int n, const int* ifac, int levels)
{
  int l;
  s->L   = levels;
  s->off = 0;
  for (l = 0; l < levels; ++l) {
    s->p[l]  = ifac[2 + l];
    s->j[l]  = 0;
    n       /= s->p[l];
    s->M[l]  = (size_t) n;
  }
}

[[maybe_unused]] static ALWAYS_INLINE(void) split_pos_next(split_pos* s)
{
  int l   = 0;
  s->off += s->M[0];
  while (++s->j[l] == s->p[l]) {
    s->j[l]  = 0;
    s->off  -= (size_t) s->p[l] * s->M[l];
    if (++l == s->L) {
      s->off += 1;
      return;
    }
    s->off += s->M[l];
  }
}

/*
  The drivers of the transforms, as templates of the layout L
  (pffft_layout.hpp): its setups, and all functions that depend on the
  number of lanes or on the vector type. Each copy has one instance per
  layout (SimdFft and, with eight lanes, EightFft), which the functions of
  the API at the end of this file call.
  The functions are described where they are defined, below and outside
  the class: inside it they would be implicitly inline, and GCC then inlines
  far more of them (pf_flags(), small and called for whole arrays only, is
  the exception). Whether one is inlined (ALWAYS_INLINE, NEVER_INLINE) is
  said in the class: said at the definition only, it has no effect if
  something has used the class before (a parameter of type SimdFft::Setup
  is enough), and no compiler warns.

  What an instance has depends on its lanes: four, all transforms; eight, the
  complex transforms, which are not split; one (the build without SIMD),
  simpler versions of the functions after the passes. All is declared for
  every layout: a member of a template that nothing uses is not compiled.
*/
namespace {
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
  /* the transforms besides the complex ones that are not split. Where the
     real ones are one branch of an if, it reads
       if (has_real && transform == PFFFT_REAL) { if constexpr (has_real) ... }
     so that the else stays one: the first has_real drops the test, the second
     the code. */
  static constexpr bool has_real   = lanes != 8;
  static constexpr bool has_split  = lanes == 4;
  static constexpr int  max_length = 1 << 26; /* of a transform: see new_setup */
  /* those of the flags of pf_flags() that the passes take */
  static constexpr int pass_flags =
      PF_ALL | PF_LINES | (L::wide ? PF_ROWS | PF_RI4 | PF_RI6 | PF_RI8 : 0);
  /* the bits of Setup::top_il */
  static constexpr int TOP_IL_FWD = 1;
  static constexpr int TOP_IL_BWD = 2;
  /* complex transforms of at least this length (N) that are not split run
     cfftf_il_ps (if split_top_fused) and cfftb_il_ps (Setup::top_il). At
     N = 32 the fused sweeps lost 3 to 8% on a Core i7-8700B and a Neoverse
     N2 (and won 6% on a Xeon 6975P and on Cobalt 100 f64); at N = 48 they
     won up to 22% (Core i7-8700B), 15% (Xeon 6975P) and 12% (EPYC 7763). */
  static constexpr int top_il_min_length = 48;
  /* the bits of Setup::ip_compose */
  static constexpr int IP_COMPOSE_FWD = 1;
  static constexpr int IP_COMPOSE_BWD = 2;

  /* one pass of a setup's plan (pass_plan) */
  struct Pass
  {
    const Scalar* wa; /* the pass's twiddles */
    int           ip, l1, ido;
  };

  /* A setup. The public type (SETUP_STRUCT) is never defined: the
     functions of the API take and return pointers to it, and convert them
     to the type of SimdFft (PF_SETUP_OF) or of EightFft. The head of a setup
     says which of the two made it (eight_lanes()). The head
     (pffft_setup_head.h) comes first, before the fields whose types depend on
     the layout. */
  struct Setup
  {
    pffft_setup_head head;
    /* The array of a transform has S scalars: S = N for a real transform, S = 2*N for a complex
     * one. */
    int Ncvec;               /* the number of complex vectors in the array, S/(2*lanes) */
    int ifac[IFAC_MAX_SIZE]; /* N/lanes, the number of its factors, and the factors (2, 3, 4, 5, 6
                                or 8) */
    pffft_transform_t transform;
    Vec* data; /* the memory for all twiddles, S scalars (2*Ncvec vectors); 'e' and 'twiddle' point
                  into it */
    Scalar*
        e; /* the first S - S/lanes scalars: the twiddles between the lanes (none with one lane) */
    Scalar* twiddle;      /* the last S/lanes scalars: the twiddles of the passes */
    int     split;        /* split levels (split_levels()); if not 0, cfft_split_ps /
                             rfft?_split_ps instead of the drivers of the pass plan
                             (cfftf1_plan_ps / rfft?1_plan_ps) */
    int top_il;           /* a complex transform that is not split: TOP_IL_FWD if
                             the first pass of the forward one reads the interleaved
                             input (cfftf_il_ps), TOP_IL_BWD if the last pass of the
                             backward one writes the interleaved output (cfftb_il_ps) */
    int long_path;        /* split or top_il: transform_long runs the transform */
    int nf_odd;           /* the number of passes (of the blocks if split), odd or even;
                             flipped once per split level below the top of a composed
                             complex transform (setup_long_path) */
    int bwd_flip;         /* split_real_bwd_flip(): the backward real transform ends in the
                             other array than nf_odd says */
    int ip_compose;       /* composed (thr.compose): the directions, IP_COMPOSE_FWD and
                             IP_COMPOSE_BWD, that compose in place too; in place, the
                             others sweep per level (thr_lv, nf_odd_lv), which ends in
                             the output there where the composed transform would need
                             the copy at the end (setup_long_path) */
    int        nf_odd_lv; /* nf_odd for a sweep per level */
    int        pf;        /* pf_flags() of the arrays of the transform */
    Thresholds thr;       /* the thresholds of pf_flags(), for the blocks of split transforms */
    Thresholds thr_lv;    /* thr for a sweep per level (compose 0) */
    /* The pass plan (pass_plan), for the transform if it is not split. With
       one lane there is no plan. An array cannot be empty, so one unused
       element remains there. */
    Pass pass[lanes == 1 ? 1 : IFAC_MAX_SIZE - 2];
    /* new (p) Setup starts a setup's lifetime in the memory of malloc()
       (new_setup); with only this one, no other new of it compiles. Always
       inline: called, GCC warns that free() does not match it
       (-Wmismatched-new-delete) */
    static ALWAYS_INLINE(void*) operator new(std::size_t, void* p) noexcept { return p; }
  };
  /* what makes a Setup in malloc()'s memory a C-like object: no
     constructor runs, no destructor is needed (free() releases it), malloc()
     aligns it, and the head is at its start, where eight_lanes() and the
     dispatcher read it (pffft_setup_head.h) */
  static_assert(std::is_standard_layout<Setup>::value, "Setup: standard layout");
  static_assert(std::is_trivially_default_constructible<Setup>::value, "Setup: no constructor");
  static_assert(std::is_trivially_copyable<Setup>::value, "Setup: trivially copyable");
  static_assert(std::is_trivially_destructible<Setup>::value, "Setup: freed without a destructor");
  static_assert(alignof(Setup) <= alignof(std::max_align_t), "Setup: aligned by malloc()");
  static_assert(offsetof(Setup, head) == 0, "Setup: the head first");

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
  static Thresholds         pass_thresholds(pffft_transform_t transform, const pffft_tuning_t* t);
  static NEVER_INLINE(void) setup_long_path(Setup* s, size_t level_sweeps_min);
  static NEVER_INLINE(void) destroy_setup(Setup* s);
  static Setup*             new_setup(int N, pffft_transform_t transform, const pffft_tuning_t* t);

  /* the factors and the twiddles */
  static void cos_sin_2pi_ps(int m, int n, Scalar* c, Scalar* s);
  static void lane_twiddles(int N, int Ncvec, Scalar* e);
  static bool factorize_real(int n, int* ifac, size_t radix6_max);
  static bool factorize_complex(int n, int* ifac);
  static void pass_twiddles_real(int n, const int* ifac, Scalar* wa);
  static void pass_twiddles_complex(int n, const int* ifac, Scalar* wa);

  /* the passes, one after the other over the whole array */
  static ALWAYS_INLINE(void) rfftf_pass_ps(int ip, int ido, int l1, const Vec* in, Vec* out,
                                           const Scalar* wa, int pf);
  static ALWAYS_INLINE(void) rfftb_pass_ps(int ip, int ido, int l1, const Vec* in, Vec* out,
                                           const Scalar* wa, int pf);
  static ALWAYS_INLINE(void) cfft_pass_ps(int ip, int ido, int l1, const Vec* in, Vec* out,
                                          const Scalar* wa, int isign, int pf);
  static NEVER_INLINE(Vec*)  rfftf1_ps(int n, const Vec* input_readonly, Vec* work1, Vec* work2,
                                       const Scalar* wa, const int* ifac, int pf_mask);
  static ALWAYS_INLINE(void) rfftb1_passes(int first, int last, int n, const Scalar* wa,
                                           const int* ifac, int pf, int* l1, int* iw, Vec** in,
                                           Vec** out, Vec* work1, Vec* work2);
  static NEVER_INLINE(Vec*)  rfftb1_ps(int n, const Vec* input_readonly, Vec* work1, Vec* work2,
                                       const Scalar* wa, const int* ifac, int pf_mask);
  static NEVER_INLINE(Vec*)  cfftf1_ps(int n, const Vec* input_readonly, Vec* work1, Vec* work2,
                                       const Scalar* wa, const int* ifac, int isign, int pf_mask);

  /* the split transforms: their blocks one after the other */
  static int split_levels(int n, const int* ifac, size_t vec_per_elem, size_t split_max);
  static NEVER_INLINE(void) split_interleave(int p, int M, int e, const Vec* src, Vec* dst);
  static NEVER_INLINE(void) split_deinterleave(int p, int M, int e, const Vec* src, Vec* dst);
  static Vec* cfft_split_ps(int n, Vec* a, Vec* b, const Scalar* wa, const int* ifac, int isign,
                            int levels, Thresholds thr);
  static Vec* cfft_split_sub_ps(int n, Vec* a, Vec* b, const Scalar* wa, const int* ifac, int isign,
                                int levels, Thresholds thr);
  static Vec* cfft_split_blocks_ps(int n, Vec* a, Vec* b, const Scalar* wa, const int* ifac,
                                   int isign, int levels, Thresholds thr);
  static NEVER_INLINE(void) split_real_dein_composed(int n, const int* ifac, int levels, int r,
                                                     const Vec* RESTRICT in, Vec* RESTRICT dst);
  static NEVER_INLINE(void) split_real_inter_composed(int n, const int* ifac, int levels, int r,
                                                      const Vec* RESTRICT src, Vec* RESTRICT out);
  static NEVER_INLINE(Vec*) rfftf1_from2_ps(int n, Vec* in, Vec* work1, Vec* work2,
                                            const Scalar* wa, const int* ifac, int pf_mask);
  static NEVER_INLINE(Vec*) rfftb1_but_last_ps(int n, const Vec* input_readonly, Vec* work1,
                                               Vec* work2, const Scalar* wa, const int* ifac,
                                               int pf_mask);
  static Vec* rfftf_split_up_ps(int n, Vec* x, Vec* y, const Scalar* wa, const int* ifac,
                                int levels, Thresholds thr);
  static Vec* rfftb_split_down_ps(int n, Vec* x, Vec* y, const Scalar* wa, const int* ifac,
                                  int levels, Thresholds thr);
  static Vec* rfftf_split_ps(int n, const Vec* in, Vec* a, Vec* b, const Scalar* wa,
                             const int* ifac, int levels, Thresholds thr);
  static Vec* rfftb_split_ps(int n, Vec* a, Vec* b, const Scalar* wa, const int* ifac, int levels,
                             Thresholds thr);

  /* the first pass of a split complex transform, fused with the sweep before it */
  static int  split_top_fused(int p, int M);
  static void split_top_ps(int p, int mode, int M, const Vec* in, Vec* ch, const Scalar* wa,
                           const Vec* e, Vec* tmp, size_t chunk, int pf);
  static NEVER_INLINE(void) split_top_inplace_ps(int p, int mode, int M, Vec* x, Vec* y,
                                                 const Scalar* wa, const Vec* e, int pf);

  /* the passes of a setup that is not split, by its plan */
  static void pass_plan(int n, const int* ifac, const Scalar* wa, int cplx, Pass* pass);
  static NEVER_INLINE(Vec*)  cfftf1_plan_ps(int nf, const Pass* pass, const Vec* input_readonly,
                                            Vec* work1, Vec* work2, int isign, int pf_mask);
  static NEVER_INLINE(Vec*)  cfftf_il_ps(int nf, const Pass* pass, const Vec* in, Vec* x, Vec* y,
                                         int pf_mask);
  static NEVER_INLINE(Vec*)  cfftb_il_ps(int nf, const Pass* pass, const Vec* input, Vec* work1,
                                         Vec* work2, int pf_mask);
  static NEVER_INLINE(Vec*)  rfftf1_plan_ps(int nf, const Pass* pass, const Vec* input_readonly,
                                            Vec* work1, Vec* work2, int pf_mask);
  static ALWAYS_INLINE(void) rfftb1_plan_passes(int first, int last, const Pass* pass, int pf,
                                                Vec** in, Vec** out, Vec* work1, Vec* work2);
  static NEVER_INLINE(Vec*)  rfftb1_plan_ps(int nf, const Pass* pass, const Vec* input_readonly,
                                            Vec* work1, Vec* work2, int pf_mask);

  /* between the order of the passes and the canonical one */
  static ALWAYS_INLINE(void) zreorder(const Setup* setup, const Scalar* in, Scalar* out,
                                      pffft_direction_t direction);
  static void                reversed_copy(int N, const Vec* in, int in_stride, Vec* out);
  static void                unreversed_copy(int N, const Vec* in, Vec* out, int out_stride);

  /* the step after the forward passes (finalize) and before the backward ones
     (preprocess) */
  static void                cplx_finalize(int Ncvec, const Vec* in, Vec* out, const Vec* e);
  static void                cplx_preprocess(int Ncvec, const Vec* in, Vec* out, const Vec* e);
  static ALWAYS_INLINE(void) real_finalize_4x4(const Vec* in0, const Vec* in1, const Vec* in,
                                               const Vec* e, Vec* out);
  static NEVER_INLINE(void)  real_finalize(int Ncvec, const Vec* in, Vec* out, const Vec* e);
  static ALWAYS_INLINE(void) real_preprocess_4x4(const Vec* in, const Vec* e, Vec* out, int first);
  static NEVER_INLINE(void)  real_preprocess(int Ncvec, const Vec* in, Vec* out, const Vec* e);

  /* the same fused with the reordering */
  static ALWAYS_INLINE(void) store_pairs(Reg a, Reg b, Scalar* p0, Scalar* p1, Scalar* p2,
                                         Scalar* p3);
  static ALWAYS_INLINE(void) load_pairs(const Scalar* p0, const Scalar* p1, const Scalar* p2,
                                        const Scalar* p3, Vec* a, Vec* b);
  static NEVER_INLINE(void)  cplx_finalize_reorder(int Ncvec, const Vec* in, Vec* out, const Vec* e,
                                                   int lines);
  static NEVER_INLINE(void)  cplx_reorder_preprocess(int Ncvec, const Vec* in, Vec* out,
                                                     const Vec* e);
  static ALWAYS_INLINE(void) cplx_finalize_block(const Vec* in, const Vec* e, int k, Vec* x);
  static ALWAYS_INLINE(void) cplx_finalize_reorder_loop(int dk, const Vec* in, Vec* out,
                                                        const Vec* e, const int nb);
  static ALWAYS_INLINE(void) real_finalize_reorder_loop(int dk, const Vec* in, Vec* out,
                                                        const Vec* e, Vec* o, const int nb);
  static NEVER_INLINE(void)  real_finalize_reorder(int Ncvec, const Vec* in, Vec* out, const Vec* e,
                                                   int lines);

  /* the last pass of a split complex transform, fused with the step after it */
  static ALWAYS_INLINE(void) split_cplx_last_block(int p, int M, const Vec* src, const Vec* e,
                                                   int k, int* j, int* m, Vec* x);
  static ALWAYS_INLINE(void) split_cplx_last_loop(int p, int M, const Vec* src, Vec* out,
                                                  const Vec* e, int reorder, const int nb);
  static NEVER_INLINE(void)  split_cplx_last(int p, int M, const Vec* src, Vec* out, const Vec* e,
                                             int backward, int reorder, int lines);
  static ALWAYS_INLINE(void) split_cplx_last_cblock(const Vec* src, const Vec* e, int k,
                                                    split_pos* pos, Vec* x);
  static ALWAYS_INLINE(void) split_cplx_last_cloop(int Ncvec, const Vec* src, Vec* out,
                                                   const Vec* e, split_pos* pos, int reorder,
                                                   const int nb);
  static NEVER_INLINE(void)  split_cplx_last_composed(int Ncvec, const int* ifac, int levels,
                                                      const Vec* src, Vec* out, const Vec* e,
                                                      int backward, int reorder, int lines);

  /* the reordering fused with the step after it, for real transforms */
  static ALWAYS_INLINE(void) unreversed_pair(int j, int dk, const Vec* in, Vec* o0, Vec* o1);
  static ALWAYS_INLINE(void) zreorder_backward_block(int k, int dk, const Vec* in, Vec* blk);
  static NEVER_INLINE(void)  real_reorder_preprocess(int Ncvec, const Vec* in, Vec* out,
                                                     const Vec* e);

  /* the transforms */
  static ALWAYS_INLINE(void) transform_body_1(const Setup* setup, const Scalar* finput,
                                              Scalar* foutput, Vec* scratch,
                                              pffft_direction_t direction, int ordered);
  static ALWAYS_INLINE(void) transform_body_n(const Setup* setup, const Scalar* finput,
                                              Scalar* foutput, Vec* scratch,
                                              pffft_direction_t direction, int ordered);
  static ALWAYS_INLINE(void) transform_body(const Setup* setup, const Scalar* finput,
                                            Scalar* foutput, Vec* scratch,
                                            pffft_direction_t direction, int ordered);
  static NEVER_INLINE(void)  transform_on_stack(const Setup* setup, const Scalar* finput,
                                                Scalar* foutput, pffft_direction_t direction,
                                                int ordered);
  static NEVER_INLINE(int)   transform_top_il(const Setup* setup, const Vec* vinput, Vec* buff0,
                                              Vec* buff1, int ib, pffft_direction_t direction,
                                              int ordered);
  static NEVER_INLINE(int)   transform_long(const Setup* setup, const Vec* vinput, Vec* buff0,
                                            Vec* buff1, int ib, pffft_direction_t direction,
                                            int ordered);

  /* The products of two transforms. zconvolve_accumulate and zconvolve_scale take the factor by
     reference: the NEON backend reads the factor through a pointer, and GCC's stack protector
     guards a function that takes the address of a local variable. A parameter by value would become
     such a variable when the function is inlined. */
  static ALWAYS_INLINE(void) zconvolve_accumulate(const Setup* s, const Scalar* a, const Scalar* b,
                                                  Scalar* ab, const Scalar& scaling);
  static ALWAYS_INLINE(void) zconvolve_scale(const Setup* s, const Scalar* a, const Scalar* b,
                                             Scalar* ab, const Scalar& scaling);
  static ALWAYS_INLINE(void) zconvolve(const Setup* s, const Scalar* a, const Scalar* b,
                                       Scalar* ab);
  static ALWAYS_INLINE(int)  zconvert_zp(const Setup* s, const Scalar* in, Scalar* out,
                                         Scalar scaling);
  static ALWAYS_INLINE(int)  zconvolve_zp(const Setup* s, const Scalar* x, const Scalar* hzp,
                                          Scalar* ab);
};
using SimdFft  = Fft<SimdLayout>;
using EightFft = Fft<EightLayout>;
} /* namespace */

/* Only this copy calls it, but it stays external: benchmarks/layout.py
   finds the copies by it. Without extern "C", a function with a parameter
   of a type of this copy (SimdFft::Setup, and Vec where it is a struct)
   is as good as static, and no compiler warns. This declaration gives the
   definition C linkage whether or not it says so itself. */
extern "C" void FUNC_TRANSFORM_INTERNAL(const SimdFft::Setup* setup, const Scalar* input,
                                        Scalar* output, SimdFft::Vec* scratch,
                                        pffft_direction_t direction, int ordered);

#define PF_SETUP_OF(h)  ((SimdFft::Setup*) (h))
#define PF_CSETUP_OF(h) ((const SimdFft::Setup*) (h))

/* Whether s is a setup of EightFft: its head says so (pffft_setup_head.h). Only
   a copy with eight lanes makes such setups. Elsewhere the answer is a
   constant, and the compiler leaves out the calls of EightApi below. */
static ALWAYS_INLINE(bool) eight_lanes(const SETUP_STRUCT* s)
{
  return SimdBackend::has_eight && ((const pffft_setup_head*) s)->lanes != SimdFft::lanes;
}
