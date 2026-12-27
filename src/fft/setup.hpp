/* Setup, and how it is made: the thresholds of its tuning, the plan of the passes, the route of the
   transform.

   Contract: new_setup takes a valid length (is_valid_size). It returns a null pointer if there is
   no memory. `delete` frees a setup. No function changes a setup later, except that a build that
   dispatches adds the variant (pffft_dispatch_variant.hpp).

   Needs: the layout (layout.hpp), pffft_setup_head.h, PassThresholds and the flags
   (pass_policy.hpp), the functions of factors.hpp, setup_twiddles (twiddles.hpp), Plan
   (passes.hpp), Split (split.hpp), SplitTop::fused, ShortFunctions (short_lengths.hpp).

   License: see pffft_priv_impl.hpp. */

namespace {

/* The library's aligned memory, freed with aligned_free. A null pointer if there is none. api.hpp
   defines the two functions. */
void* aligned_malloc(size_t bytes);
void  aligned_free(void* memory);

/* Which drivers run a transform, and in which array it ends. split.hpp describes what "composed"
   means. */
struct Route
{
  /* transform_long runs the transform: it is split, or transform_top_il takes it */
  bool long_path;
  /* transform_top_il: the first pass of the forward transform can read the interleaved input
     (cfftf_il_ps) */
  bool top_il_fwd;
  /* A split transform moves its data in one sweep over all levels, not in one per level. */
  bool composed;
  /* An ordered real transform is composed in place too. This is false if only the composed one
     would need a copy at the end. In place, the transform then sweeps per level. */
  bool compose_in_place;
  /* The number of passes is odd: of a leaf block if the transform is split, else of the transform.
     Each pass changes the array, so the driver chooses the array for the first step by this. */
  bool odd_passes;
  /* The composed transform ends in the other array than the one with a sweep per level. */
  bool composed_flip;
  /* transform_top_il calls Passes::read_early after a first pass that works in place. */
  bool early_read;
};

#if PF_SHORT_TRANSFORMS
template <class L> struct Setup;
/* The functions for the whole transform with this plan, if there are any (short_transform.hpp).
   There are none if the tuning asks for prefetches or for whole-line stores in arrays of this size:
   the functions have neither. */
template <class L> ShortFunctions<L> find_short_functions(const Plan&                    plan,
                                                          const typename Setup<L>::Kind& kind);
#endif

/* A setup. The head (pffft_setup_head.h) comes first, before the fields whose
   types depend on the layout: the functions of the API find in it which layout
   made the setup (eight_lanes() in api.hpp). */
template <class L> struct Setup
{
  using Vec                  = typename L::Vec;
  using Scalar               = typename L::Scalar;
  using Thresholds           = PassThresholds<L::wide>;
  static constexpr int lanes = L::lanes;

  /* The smallest length N of the complex transforms of transform_top_il, whose first or last pass
     also uninterleaves or interleaves the data. Shorter transforms are slower with such a pass on
     some CPUs (docs/tuning.md). */
  static constexpr int top_il_min_length = 48;

  /* What differs between real and complex transforms: the size of an element, and the thresholds of
     the tuning (pffft_tuning_t). */
  struct Kind
  {
    pffft_transform_t transform;
    bool              real;
    int               vec_per_elem; /* the vectors of an element: 1 real, 2 complex */
    size_t            radix6_max;   /* real only */
    size_t            early_read_min, early_read_max; /* complex only */
    size_t            split_max;
    size_t            level_sweeps_min; /* a number of leaf blocks. The others are bytes. */
    Thresholds        thresholds;       /* those of the passes */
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

  pffft_setup_head head;
  /* The array of a transform has S scalars: S = N for a real transform,
     S = 2*N for a complex one. */
  int               Ncvec; /* the number of complex vectors in the array, S/(2*lanes) */
  pffft_transform_t transform;
  /* All twiddles, S scalars (2*Ncvec vectors). The first S - S/lanes are those between the lanes
     (none with one lane), the last S/lanes those of the passes. */
  TwiddleMemory memory;
  const Vec* e; /* in memory: the twiddles between the lanes. The plan has those of the passes. */
  Plan       plan;
  Route      route;

#if PF_SHORT_TRANSFORMS
  ShortFunctions<L> short_functions;
#endif

  /* N must be a valid length (is_valid_size). The setup takes over the memory, which has room for
     all twiddles. The members get their values in the order of their declaration. Then the
     constructor computes the twiddles. */
  Setup(int N, const Kind& kind, const Factors& factors, TwiddleMemory&& twiddle_memory)
  : Ncvec(factors.length * kind.vec_per_elem / 2)
  , transform(kind.transform)
  , memory(static_cast<TwiddleMemory&&>(twiddle_memory))
  , e(memory.get())
  , plan(pass_plan(factors, pass_part(), kind))
  , route(find_route(plan, kind))
#if PF_SHORT_TRANSFORMS
  , short_functions(find_short_functions<L>(plan, kind))
#endif
  {
    /* eight_lanes() and the dispatcher read the head at the start of a setup
       (pffft_setup_head.h). The checks are in a function, because they need the complete struct. */
    static_assert(std::is_standard_layout<Setup>::value, "Setup: standard layout");
    static_assert(offsetof(Setup, head) == 0, "Setup: the head first");
    static_assert(alignof(Setup) <= alignof(std::max_align_t), "Setup: aligned by malloc()");

    head.lanes = lanes;
    head.N     = N;
    setup_twiddles<L>(N, factors, kind.vec_per_elem, (Scalar*) memory.get(), pass_part());
  }

  /* Whether the steps after the passes store whole lines. Their arrays are as large as those of
     the first pass. */
  bool whole_lines() const { return (plan.first()->pf & PF_LINES) != 0; }

  /* where the twiddles of the passes start in memory: after S - S/lanes scalars */
  Scalar* pass_part() const { return (Scalar*) memory.get() + 2 * Ncvec * (lanes - 1); }

  /* The library uses the C library only. The global operators new and delete are in the runtime
     of C++. `new` gives a null pointer if there is no memory. */
  static ALWAYS_INLINE(void*) operator new(std::size_t size) noexcept { return malloc(size); }
  static ALWAYS_INLINE(void)  operator delete(void* memory) { free(memory); }

  /* the thresholds of the tuning for a real or a complex transform */
  static Kind kind_of(pffft_transform_t transform, const pffft_tuning_t& tuning)
  {
    Kind kind;
    kind.transform      = transform;
    kind.real           = L::has_real && transform == PFFFT_REAL;
    kind.vec_per_elem   = kind.real ? 1 : 2;
    kind.radix6_max     = tuning.radix6_max;
    kind.early_read_min = tuning.early_read_min_complex;
    kind.early_read_max = tuning.early_read_max_complex;

    Thresholds& thr = kind.thresholds;
    if (kind.real) {
      kind.split_max        = tuning.split_max_real;
      kind.level_sweeps_min = tuning.split_level_sweeps_min_real;
      thr.pf_min            = tuning.prefetch_min_real;
      thr.ln_min            = tuning.whole_lines_min_real;
    } else {
      kind.split_max        = tuning.split_max_complex;
      kind.level_sweeps_min = tuning.split_level_sweeps_min_complex;
      thr.pf_min            = tuning.prefetch_min_complex;
      thr.ln_min            = tuning.whole_lines_min_complex;
    }
    if constexpr (L::wide) {
      thr.rows_min = kind.real ? tuning.wide_rows_min_real : tuning.wide_rows_min_complex;
      thr.rows_max = kind.real ? tuning.wide_rows_max_real : tuning.wide_rows_max_complex;
      /* real transforms have no [re | im] kernels */
      thr.ri_min  = kind.real ? (size_t) -1 : tuning.wide_ri_min_complex;
      thr.ri4_max = tuning.wide_ri4_max_complex;
      thr.ri6_max = tuning.wide_ri6_max_complex;
      thr.ri8_max = tuning.wide_ri8_max_complex;
    }
    return kind;
  }

  /* the flags of a pass that gets an array of `bytes` */
  static int pf_flags(size_t bytes, const Thresholds& t)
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

  /* The plan of a transform with these factors and the twiddles wa (pass_twiddles).

     The drivers read all arguments of a pass from the plan. A driver that computes l1 and ido waits
     for a division in each pass. This would make short transforms slower.

     The pass of a split level gets one block of this level at a time, so its l1 is 1. The passes of
     the leaf blocks count l1 from the start of a leaf block. The twiddles are those of the whole
     transform. */
  static Plan pass_plan(const Factors& factors, const Scalar* wa, const Kind& kind)
  {
    /* All zero: the function returns the plan, and a copy reads the unused passes too. */
    Plan plan{};
    int  blocks = 1; /* the array that the pass gets is one of so many blocks */
    int  pf     = 0; /* the flags for an array of this size */
    plan.levels =
        L::has_split ? Split<L>::split_levels(factors, kind.vec_per_elem, kind.split_max) : 0;
    factors.for_each_pass([&](int ip, int l1, int ido) {
      if (plan.count <= plan.levels) {
        blocks = l1;
        pf     = pf_flags((size_t) ip * ido * kind.vec_per_elem * sizeof(Vec), kind.thresholds);
      }
      plan.pass[plan.count++]  = {wa, ip, l1 / blocks, ido, pf};
      wa                      += (ip - 1) * ido * kind.vec_per_elem;
    });
    return plan;
  }

  /* the route of a transform with this plan (Route) */
  static Route find_route(const Plan& plan, [[maybe_unused]] const Kind& kind)
  {
    const int levels = plan.levels;
    Route     route  = {}; /* all flags false */
    route.odd_passes = (plan.count - levels) % 2 != 0;
    if constexpr (L::has_split) {
      /* A complex transform can compose from two levels on: with one level there is only one sweep.
         A real one can if its sweeps can do the last pass of the plan (SplitSweepRadices). */
      size_t leaves = 1;
      for (int l = 0; l < levels; ++l) leaves *= (size_t) plan.pass[l].ip;
      if (leaves < kind.level_sweeps_min)
        route.composed = kind.real
                             ? levels >= 1 && Split<L>::SplitSweepRadices::has(plan.last()->ip)
                             : levels >= 2;

      /* A sweep per level changes the array once per level. The single sweep of a composed
         transform changes it once if the transform is complex. In a real one it also does a pass,
         so it does not add a change. If the difference is odd, the result is in the other array.

         In place, an ordered real transform needs a copy at the end if its first step would write
         over the input. With a sweep per level, this is so if odd_passes is false. If composed_flip
         is false, the composed transform needs the copy in the same case. If it is true, it needs
         the copy in the other case. So the transform composes in place unless only the composed one
         needs the copy. */
      if (route.composed) {
        route.composed_flip    = kind.real ? levels % 2 != 0 : levels % 2 == 0;
        route.compose_in_place = !route.composed_flip || !route.odd_passes;
      }
    }

    bool top_il = false; /* transform_top_il takes the transform */
    if constexpr (lanes != 1) {
      top_il           = !kind.real && !levels && plan.length() * lanes >= top_il_min_length;
      route.top_il_fwd = top_il && SplitTop<L>::fused(plan.first()->ip, plan.first()->ido);

      const size_t bytes = (size_t) plan.length() * kind.vec_per_elem * sizeof(Vec);
      route.early_read   = top_il && bytes >= kind.early_read_min && bytes <= kind.early_read_max;
    }
    route.long_path = levels || top_il;
    return route;
  }

  static Setup* new_setup(int N, pffft_transform_t transform, const pffft_tuning_t& tuning)
  {
    const Kind    kind = kind_of(transform, tuning);
    const int     n    = N / lanes;
    TwiddleMemory memory((size_t) n * kind.vec_per_elem);
    if (!memory) return nullptr;
    const Factors factors =
        kind.real ? factorize_real<L>(n, kind.radix6_max) : factorize_complex<L>(n);
    return new Setup(N, kind, factors, static_cast<TwiddleMemory&&>(memory));
  }
};

} /* namespace */
