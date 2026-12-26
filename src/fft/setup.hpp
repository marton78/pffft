/* Making a setup: the thresholds of its tuning, the route of the transform, and the setup itself.

   Contract: new_setup takes a valid length (is_valid_size) of at most max_fft_size. It returns a
   null pointer if there is no memory. `delete` frees a setup. No function changes a setup later,
   except that a build that dispatches adds the variant (pffft_dispatch_variant.h).

   Needs: Fft, factors.hpp, passes.hpp, split.hpp.

   License: see pffft_priv_impl.hpp. */

/* the thresholds of the tuning for a real or a complex transform */
template <class L>
typename Fft<L>::Kind Fft<L>::kind_of(pffft_transform_t transform, const pffft_tuning_t& tuning)
{
  Kind kind;
  kind.transform    = transform;
  kind.real         = has_real && transform == PFFFT_REAL;
  kind.vec_per_elem = kind.real ? 1 : 2;
  kind.radix6_max   = tuning.radix6_max;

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
template <class L>
int Fft<L>::pf_flags(size_t bytes, const Thresholds& t)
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
   10 to 26 cycles per pass for a division. In short transforms this is a part of the time that
   counts.

   The pass of a split level gets one block of this level at a time, so its l1 is 1. The passes of
   the leaf blocks count l1 from the start of a leaf block. The twiddles are those of the whole
   transform. */
template <class L>
Plan Fft<L>::pass_plan(const Factors& factors, const Scalar* wa, const Kind& kind)
{
  Plan plan;
  int  blocks = 1; /* the array that the pass gets is one of so many blocks */
  int  pf     = 0; /* the flags for an array of this size */
  plan.levels = has_split ? Split<L>::split_levels(factors, kind.vec_per_elem, kind.split_max) : 0;
  plan.count  = 0;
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
template <class L>
typename Fft<L>::Route Fft<L>::find_route(const Plan& plan, [[maybe_unused]] const Kind& kind)
{
  const int levels = plan.levels;
  Route     route  = {}; /* all flags false */
  route.nf_odd     = (plan.count - levels) % 2 != 0;
  if constexpr (has_split) {
    route.nf_odd_lv = route.nf_odd;

    /* A complex transform can compose from two levels on: with one level there is only one sweep.
       A real one can if its sweeps can do the last pass of the plan (SplitSweepRadices). */
    size_t leaves = 1;
    for (int l = 0; l < levels; ++l) leaves *= (size_t) plan.pass[l].ip;
    if (leaves < kind.level_sweeps_min)
      route.composed = kind.real ? levels >= 1 && Split<L>::SplitSweepRadices::has(plan.last()->ip)
                                 : levels >= 2;

    /* In place, a direction composes only if this needs no copy at the end. nf_odd says here
       whether the leaves have an odd number of passes.
       - With a sweep per level, these need the copy: real transforms and backward complex ones if
         nf_odd is false, forward complex ones with the fused first pass if nf_odd is true.
       - Composed, the result can end in the other array. In a complex transform, each level below
         the top changes the array once. In a real transform, each level does. */
    if (route.composed && kind.real) {
      const bool in_place        = levels % 2 == 0 || !route.nf_odd;
      route.compose_fwd_in_place = in_place;
      route.compose_bwd_in_place = in_place;
      route.bwd_flip             = Split<L>::split_real_bwd_flip(route.composed, levels);
    } else if (route.composed) {
      const bool flip            = levels % 2 == 0;
      const bool fused           = SplitTop<L>::fused(plan.first()->ip, plan.first()->ido);
      route.compose_fwd_in_place = !flip || route.nf_odd || !fused;
      route.compose_bwd_in_place = !flip || !route.compose_fwd_in_place;
      if (flip) route.nf_odd = !route.nf_odd;
    }
  }

  bool top_il = false; /* transform_top_il takes the transform */
  if constexpr (lanes != 1) {
    top_il           = !kind.real && !levels && plan.length() * lanes >= top_il_min_length;
    route.top_il_fwd = top_il && SplitTop<L>::fused(plan.first()->ip, plan.first()->ido);
  }
  route.long_path = levels || top_il;
  return route;
}

/* The members get their values in the order of their declaration. Then the constructor computes the
   twiddles. */
template <class L>
Fft<L>::Setup::Setup(int N, const Kind& kind, const Factors& factors,
                     TwiddleMemory&& twiddle_memory)
: Ncvec(factors.length * kind.vec_per_elem / 2)
, transform(kind.transform)
, memory(static_cast<TwiddleMemory&&>(twiddle_memory))
, e(memory.get())
, plan(pass_plan(factors, pass_part(), kind))
, route(find_route(plan, kind))
{
  head.lanes = lanes;
  head.N     = N;
  lane_twiddles<L>(N, Ncvec, (Scalar*) memory.get());
  pass_twiddles(factors, kind.vec_per_elem, pass_part());
}

template <class L>
typename Fft<L>::Setup* Fft<L>::new_setup(int N, pffft_transform_t transform,
                                          const pffft_tuning_t& tuning)
{
  const Kind    kind = kind_of(transform, tuning);
  const int     n    = N / lanes;
  TwiddleMemory memory((size_t) n * kind.vec_per_elem);
  if (!memory) return nullptr;
  const Factors factors =
      kind.real ? factorize_real<L>(n, kind.radix6_max) : factorize_complex<L>(n);
  return new Setup(N, kind, factors, static_cast<TwiddleMemory&&>(memory));
}
