/* Making and freeing a setup, and the default thresholds of this CPU.

   Contract: new_setup returns a null pointer if the length is not valid or there is no memory.
   No function changes a setup later, except that a build that dispatches adds the variant
   (pffft_dispatch_variant.h).

   Needs: Fft, factors.hpp, plan.hpp, split.hpp.

   License: see pffft_priv_impl.hpp. */

/* The thresholds that depend on the CPU (pffft_tuning_t, in bytes per
   array): split_max_* for split_levels(), prefetch_min_* and whole_lines_min_*
   for pf_flags(), radix6_max for factorize_real. */
extern "C" void pffft_priv_cpu_tuning(pffft_tuning_t* t); /* pffft_common.c */

static void default_tuning(pffft_tuning_t* t) { pffft_priv_cpu_tuning(t); }

extern "C" void FUNC_DEFAULT_TUNING(pffft_tuning_t* tuning, size_t size)
{
  pffft_tuning_t t;
  if (size < sizeof t.size) return;
  default_tuning(&t);
  /* the fields that the caller's struct has room for */
  if (size > sizeof t) size = sizeof t;
  memcpy(tuning, &t, size);
  tuning->size = size;
}

/* The thresholds of pf_flags(): those of the tuning t for real or for complex
   transforms */
template <class L>
typename Fft<L>::Thresholds Fft<L>::pass_thresholds(pffft_transform_t     transform,
                                                    const pffft_tuning_t* t)
{
  Thresholds thr;
  thr.pf_min  = transform == PFFFT_REAL ? t->prefetch_min_real : t->prefetch_min_complex;
  thr.ln_min  = transform == PFFFT_REAL ? t->whole_lines_min_real : t->whole_lines_min_complex;
  thr.compose = 0; /* setup_long_path sets it; pf_flags() copies thr before */
  if constexpr (L::wide) {
    thr.rows_min = transform == PFFFT_REAL ? t->wide_rows_min_real : t->wide_rows_min_complex;
    thr.rows_max = transform == PFFFT_REAL ? t->wide_rows_max_real : t->wide_rows_max_complex;
    /* real transforms have no [re | im] kernels */
    thr.ri_min  = transform == PFFFT_REAL ? (size_t) -1 : t->wide_ri_min_complex;
    thr.ri4_max = t->wide_ri4_max_complex;
    thr.ri6_max = t->wide_ri6_max_complex;
    thr.ri8_max = t->wide_ri8_max_complex;
  }
  return thr;
}

/* The fields of the setup for transform_long, from its split and nf_odd;
   level_sweeps_min is split_level_sweeps_min_* of its tuning */
template <class L>
void Fft<L>::setup_long_path(Setup* s, [[maybe_unused]] size_t level_sweeps_min)
{
  s->top_il      = 0;
  s->bwd_flip    = 0;
  s->ip_compose  = 0;
  s->thr.compose = 0;
  s->nf_odd_lv   = s->nf_odd;
  if constexpr (has_split) {
    size_t leaves = 1;
    for (int l = 0; l < s->split; ++l) leaves *= (size_t) s->ifac[2 + l];
    /* composed: complex transforms from 2 levels on (with one, there is
       nothing to compose), real ones where the sweeps can do the leaves'
       first pass (split_real_fused) */
    if (s->split && leaves < level_sweeps_min)
      s->thr.compose =
          s->transform == PFFFT_COMPLEX ? s->split >= 2 : split_real_fused(s->ifac, s->split) != 0;
    /* In place, with nf_odd the leaves' passes, odd or even: the per-level
       transform needs the copy at the end where nf_odd is even (real, both
       directions; complex backward) or odd (complex forward, with the fused
       top pass), the composed one where its own parity says so: complex
       transforms flip nf_odd once per level below the top (each leaves its
       result in the other array), real ones once per level. A direction
       composes in place where that adds no copy. */
    if (s->thr.compose && s->transform == PFFFT_COMPLEX) {
      if (!((s->split - 1) & 1)) s->ip_compose = IP_COMPOSE_FWD | IP_COMPOSE_BWD;
      else if (s->nf_odd || !split_top_fused(s->ifac[2], s->Ncvec / s->ifac[2]))
        s->ip_compose = IP_COMPOSE_FWD;
      else s->ip_compose = IP_COMPOSE_BWD;
      s->nf_odd ^= (s->split - 1) & 1;
    }
    if (s->thr.compose && s->transform == PFFFT_REAL)
      s->ip_compose = (s->split & 1) && s->nf_odd ? 0 : IP_COMPOSE_FWD | IP_COMPOSE_BWD;
    if (s->transform == PFFFT_REAL) s->bwd_flip = split_real_bwd_flip(s->thr.compose, s->split);
  }
  if constexpr (lanes != 1) {
    if (s->transform == PFFFT_COMPLEX && (!has_split || !s->split) &&
        s->Ncvec * lanes >= top_il_min_length)
      s->top_il =
          TOP_IL_BWD | (split_top_fused(s->ifac[2], s->Ncvec / s->ifac[2]) ? TOP_IL_FWD : 0);
  }
  s->thr_lv         = s->thr;
  s->thr_lv.compose = 0;
  s->long_path      = s->split || s->top_il;
}

template <class L>
void Fft<L>::destroy_setup(Setup* s)
{
  FUNC_ALIGNED_FREE(s->data);
  free(s);
}

template <class L>
typename Fft<L>::Setup* Fft<L>::new_setup(int N, pffft_transform_t transform,
                                          const pffft_tuning_t* t)
{
  Setup* s = 0;
  size_t array_bytes;
  /* validate N for negative values or potential int overflow */
  if (N < 0) {
    return s;
  }
  if (N > max_length) {
    /* higher values of N will make you enter in the integer overflow world... */
    assert(0);
    return s;
  }
  /* unfortunately, the fft size must be a multiple of 16 for complex FFTs
     and 32 for real FFTs -- a lot of stuff would need to be rewritten to
     handle other cases (or maybe just switch to a scalar fft, I don't know..) */
  if (transform == PFFFT_REAL) {
    if ((N % (2 * lanes * lanes)) || N <= 0) return s;
  }
  if (transform == PFFFT_COMPLEX) {
    if ((N % (lanes * lanes)) || N <= 0) return s;
  }
  if (!has_real && transform == PFFFT_REAL) return s;
  {
    void* mem = malloc(sizeof(Setup));
    if (!mem) return 0;
    s = new (mem) Setup; /* no initialisation: the fields are set below */
  }
  if (!(transform == PFFFT_REAL ? factorize_real(N / lanes, s->ifac, t->radix6_max)
                                : factorize_complex(N / lanes, s->ifac)))
  {
    free(s);
    return 0;
  }
  s->head.lanes = lanes;
  /* assert((N % 32) == 0); */
  s->head.N    = N;
  s->transform = transform;
  /* nb of complex simd vectors */
  s->Ncvec = (transform == PFFFT_REAL ? N / 2 : N) / lanes;
  s->data  = (Vec*) FUNC_ALIGNED_MALLOC(2 * s->Ncvec * sizeof(Vec));
  if (!s->data) {
    free(s);
    return 0;
  }
  s->e       = (Scalar*) s->data;
  s->twiddle = (Scalar*) (s->data + (2 * s->Ncvec * (lanes - 1)) / lanes);

  lane_twiddles(N, s->Ncvec, s->e);
  if (transform == PFFFT_REAL) pass_twiddles_real(N / lanes, s->ifac, s->twiddle);
  else pass_twiddles_complex(N / lanes, s->ifac, s->twiddle);
  array_bytes = 2 * (size_t) s->Ncvec * sizeof(Vec);
  s->thr      = pass_thresholds(transform, t);
  s->pf       = pf_flags(array_bytes, s->thr);
  s->split    = 0;
  s->nf_odd   = s->ifac[1] & 1;
  if constexpr (has_split) {
    int vec_per_elem = (transform == PFFFT_REAL ? 1 : 2), n = 2 * s->Ncvec / vec_per_elem;
    s->split  = split_levels(n, s->ifac, vec_per_elem,
                             transform == PFFFT_REAL ? t->split_max_real : t->split_max_complex);
    s->nf_odd = split_leaf_odd(s->ifac, s->split);
    pass_plan(n, s->ifac, s->twiddle, transform == PFFFT_COMPLEX, s->pass);
  } else if constexpr (lanes != 1) { /* complex */
    pass_plan(s->Ncvec, s->ifac, s->twiddle, 1, s->pass);
  }
  setup_long_path(s, transform == PFFFT_REAL ? t->split_level_sweeps_min_real
                                             : t->split_level_sweeps_min_complex);
  return s;
}

/* a setup with eight lanes or with those of SimdFft, for the thresholds t */
static ALWAYS_INLINE(SETUP_STRUCT*) new_setup(int N, pffft_transform_t transform,
                                              const pffft_tuning_t* t)
{
  if constexpr (SimdBackend::has_eight) {
    /* Eight lanes take the complex transforms
       - whose length is a multiple of 64 (8*8);
       - whose arrays have at most eight_lanes_max_complex bytes;
       - that are not split.
       If this gives no setup, the result is NULL. Either N has a factor other than 2,
       3 and 5, which four lanes do not take either, or an allocation failed. */
    if (transform == PFFFT_COMPLEX && N % 64 == 0) {
      size_t bytes = 2 * (size_t) N * sizeof(Scalar);
      if (bytes <= t->eight_lanes_max_complex && bytes <= t->split_max_complex) {
        return (SETUP_STRUCT*) EightFft::new_setup(N, transform, t);
      }
    }
  }
  return (SETUP_STRUCT*) SimdFft::new_setup(N, transform, t);
}

extern "C" SETUP_STRUCT* FUNC_NEW_SETUP(int N, pffft_transform_t transform)
{
  pffft_tuning_t t;
  default_tuning(&t);
  return new_setup(N, transform, &t);
}

extern "C" SETUP_STRUCT* FUNC_NEW_SETUP_TUNED(int N, pffft_transform_t transform,
                                              const pffft_tuning_t* tuning)
{
  pffft_tuning_t t;
  default_tuning(&t);
  if (tuning) {
    if (!tuning->size) return 0;
    /* the fields the caller knows */
#define TUNING_FIELD(f) \
  if (tuning->size >= offsetof(pffft_tuning_t, f) + sizeof t.f) t.f = tuning->f
    TUNING_FIELD(split_max_real);
    TUNING_FIELD(split_max_complex);
    TUNING_FIELD(prefetch_min_real);
    TUNING_FIELD(prefetch_min_complex);
    TUNING_FIELD(radix6_max);
    TUNING_FIELD(whole_lines_min_real);
    TUNING_FIELD(whole_lines_min_complex);
    TUNING_FIELD(split_level_sweeps_min_real);
    TUNING_FIELD(split_level_sweeps_min_complex);
    TUNING_FIELD(wide_rows_min_real);
    TUNING_FIELD(wide_rows_min_complex);
    TUNING_FIELD(wide_rows_max_real);
    TUNING_FIELD(wide_rows_max_complex);
    TUNING_FIELD(wide_ri_min_complex);
    TUNING_FIELD(wide_ri4_max_complex);
    TUNING_FIELD(wide_ri6_max_complex);
    TUNING_FIELD(wide_ri8_max_complex);
    if constexpr (SimdBackend::has_eight) {
      TUNING_FIELD(eight_lanes_max_complex);
    }
#undef TUNING_FIELD
  }
  return new_setup(N, transform, &t);
}
