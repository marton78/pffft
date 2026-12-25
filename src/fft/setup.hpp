/* Making a setup: the thresholds of its tuning, the route of the transform, and the setup itself.

   Contract: new_setup takes a valid length (is_valid_size) of at most max_length. It returns a null
   pointer if there is no memory. `delete` frees a setup. No function changes a setup later, except
   that a build that dispatches adds the variant (pffft_dispatch_variant.h).

   Needs: Fft, factors.hpp, plan.hpp, split.hpp.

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
  thr.compose     = false;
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

/* the split and the route of a transform (Route) */
template <class L>
typename Fft<L>::Route Fft<L>::find_route(const Factors& factors, [[maybe_unused]] const Kind& kind)
{
  Route route  = {}; /* no split, all flags false */
  route.nf_odd = factors.count() % 2 != 0;
  if constexpr (has_split) {
    route.split     = split_levels(factors, kind.vec_per_elem, kind.split_max);
    route.nf_odd    = (factors.count() - route.split) % 2 != 0;
    route.nf_odd_lv = route.nf_odd;

    /* Composed: complex transforms from 2 levels on (with one, there is
       nothing to compose), real ones where the sweeps can do the leaves'
       first pass (split_real_fused). */
    size_t leaves = 1;
    for (int l = 0; l < route.split; ++l) leaves *= (size_t) factors.radix(l);
    if (leaves < kind.level_sweeps_min)
      route.composed =
          kind.real ? split_real_fused(factors.ifac, route.split) != 0 : route.split >= 2;

    /* In place, a direction composes only if this needs no copy at the end. nf_odd says here
       whether the leaves have an odd number of passes.
       - With a sweep per level, these need the copy: real transforms and backward complex ones if
         nf_odd is false, forward complex ones with the fused first pass if nf_odd is true.
       - Composed, the result can end in the other array. In a complex transform, each level below
         the top changes the array once. In a real transform, each level does. */
    if (route.composed && kind.real) {
      const bool in_place        = route.split % 2 == 0 || !route.nf_odd;
      route.compose_fwd_in_place = in_place;
      route.compose_bwd_in_place = in_place;
      route.bwd_flip             = split_real_bwd_flip(route.composed, route.split);
    } else if (route.composed) {
      const bool flip  = route.split % 2 == 0;
      const bool fused = split_top_fused(factors.radix(0), factors.length() / factors.radix(0));
      route.compose_fwd_in_place = !flip || route.nf_odd || !fused;
      route.compose_bwd_in_place = !flip || !route.compose_fwd_in_place;
      if (flip) route.nf_odd = !route.nf_odd;
    }
  }

  bool top_il = false; /* transform_top_il takes the transform */
  if constexpr (lanes != 1) {
    top_il = !kind.real && !route.split && factors.length() * lanes >= top_il_min_length;
    route.top_il_fwd =
        top_il && split_top_fused(factors.radix(0), factors.length() / factors.radix(0));
  }
  route.long_path = route.split || top_il;
  return route;
}

/* The members get their values in the order of their declaration. Then the constructor computes the
   twiddles. */
template <class L>
Fft<L>::Setup::Setup(int N, const Kind& kind, TwiddleMemory&& twiddle_memory)
: factors(kind.real ? factorize_real(N / lanes, kind.radix6_max) : factorize_complex(N / lanes))
, Ncvec(factors.length() * kind.vec_per_elem / 2)
, transform(kind.transform)
, memory(static_cast<TwiddleMemory&&>(twiddle_memory))
, e(memory.get())
, twiddle((const Scalar*) e + lane_scalars(Ncvec))
, route(find_route(factors, kind))
, pf(pf_flags(2 * (size_t) Ncvec * sizeof(Vec), kind.thresholds))
, thr(kind.thresholds)
, thr_lv(kind.thresholds)
, plan(pass_plan(factors, twiddle, kind.vec_per_elem))
{
  head.lanes  = lanes;
  head.N      = N;
  thr.compose = route.composed;

  Scalar* lanes_part  = (Scalar*) memory.get();
  Scalar* passes_part = lanes_part + lane_scalars(Ncvec);
  lane_twiddles(N, Ncvec, lanes_part);
  if (kind.real) pass_twiddles_real(factors, passes_part);
  else pass_twiddles_complex(factors, passes_part);
}

template <class L>
typename Fft<L>::Setup* Fft<L>::new_setup(int N, pffft_transform_t transform,
                                          const pffft_tuning_t& tuning)
{
  const Kind    kind = kind_of(transform, tuning);
  TwiddleMemory memory((size_t) (N / lanes) * kind.vec_per_elem);
  if (!memory) return nullptr;
  return new Setup(N, kind, static_cast<TwiddleMemory&&>(memory));
}
