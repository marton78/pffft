/* One precision of the dispatcher of a build that dispatches at run time
   (pffft_dispatch.h): the public functions, which call the variant of the
   setup. Included by pffft_common.c with PD(name) the public name,
   PD_VALIDATE(name) the name of a validate_ function, PD_LOCAL(name) a
   name of this file's own, PD_TABLE(name) the table of a variant, PD_SETUP,
   PD_SCALAR and PD_T, after cpu_get(). */

/* the variants built in, the baseline first, and the CPU features each needs */
static const PD_T *const PD_LOCAL(variants)[] = {
  &PD_TABLE(base),
#ifdef PFFFT_VARIANT_X86V3
  &PD_TABLE(x86v3),
#endif
};
static const unsigned PD_LOCAL(required)[] = {
  0,
#ifdef PFFFT_VARIANT_X86V3
  PF_X86_V3,
#endif
};
#define PD_N ((int)(sizeof PD_LOCAL(variants) / sizeof PD_LOCAL(variants)[0]))
#define PD_VARIANT_OF(s) ((const PD_T *)PFFFT_SETUP_VARIANT(s))

/* whether this CPU runs variant k (1, 2, ...) */
static int PD_LOCAL(runs)(int k) {
  cpu_info c;
  if (k < 1 || k > PD_N) return 0;
  cpu_get(&c);
  return !(PD_LOCAL(required)[k - 1] & ~c.features);
}

/* the best variant this CPU runs */
static int PD_LOCAL(best)(void) {
  int k = PD_N;
  while (k > 1 && !PD_LOCAL(runs)(k)) k--;
  return k;
}

PD_SETUP *PD(new_setup)(int N, pffft_transform_t transform) {
  return PD_LOCAL(variants)[PD_LOCAL(best)() - 1]->new_setup_tuned(N, transform, NULL);
}

PD_SETUP *PD(new_setup_tuned)(int N, pffft_transform_t transform, const pffft_tuning_t *tuning) {
  int k = 0;
  if (tuning && tuning->size >= offsetof(pffft_tuning_t, simd) + sizeof tuning->simd) k = tuning->simd;
  if (k == 0) k = PD_LOCAL(best)();
  else if (!PD_LOCAL(runs)(k)) return NULL; /* not built, or not for this CPU */
  return PD_LOCAL(variants)[k - 1]->new_setup_tuned(N, transform, tuning);
}

void PD(destroy_setup)(PD_SETUP *setup) {
  if (setup) PD_VARIANT_OF(setup)->destroy_setup(setup);
}

void PD(default_tuning)(pffft_tuning_t *tuning, size_t size) {
  PD_LOCAL(variants)[0]->default_tuning(tuning, size);
  if (size >= offsetof(pffft_tuning_t, simd) + sizeof tuning->simd) tuning->simd = PD_LOCAL(best)();
}

void PD(transform)(const PD_SETUP *setup, const PD_SCALAR *input, PD_SCALAR *output, PD_SCALAR *work,
                   pffft_direction_t direction) {
  PD_VARIANT_OF(setup)->transform(setup, input, output, work, direction);
}

void PD(transform_ordered)(const PD_SETUP *setup, const PD_SCALAR *input, PD_SCALAR *output, PD_SCALAR *work,
                           pffft_direction_t direction) {
  PD_VARIANT_OF(setup)->transform_ordered(setup, input, output, work, direction);
}

void PD(zreorder)(const PD_SETUP *setup, const PD_SCALAR *input, PD_SCALAR *output, pffft_direction_t direction) {
  PD_VARIANT_OF(setup)->zreorder(setup, input, output, direction);
}

void PD(zconvolve_accumulate)(const PD_SETUP *setup, const PD_SCALAR *dft_a, const PD_SCALAR *dft_b,
                              PD_SCALAR *dft_ab, PD_SCALAR scaling) {
  PD_VARIANT_OF(setup)->zconvolve_accumulate(setup, dft_a, dft_b, dft_ab, scaling);
}

void PD(zconvolve_scale)(const PD_SETUP *setup, const PD_SCALAR *dft_a, const PD_SCALAR *dft_b,
                         PD_SCALAR *dft_ab, PD_SCALAR scaling) {
  PD_VARIANT_OF(setup)->zconvolve_scale(setup, dft_a, dft_b, dft_ab, scaling);
}

void PD(zconvolve)(const PD_SETUP *setup, const PD_SCALAR *dft_a, const PD_SCALAR *dft_b, PD_SCALAR *dft_ab) {
  PD_VARIANT_OF(setup)->zconvolve(setup, dft_a, dft_b, dft_ab);
}

int PD(zconvert_zp)(const PD_SETUP *setup, const PD_SCALAR *in, PD_SCALAR *out, PD_SCALAR scaling) {
  return PD_VARIANT_OF(setup)->zconvert_zp(setup, in, out, scaling);
}

int PD(zconvolve_zp)(const PD_SETUP *setup, const PD_SCALAR *dft_x, const PD_SCALAR *dft_hzp, PD_SCALAR *dft_ab) {
  return PD_VARIANT_OF(setup)->zconvolve_zp(setup, dft_x, dft_hzp, dft_ab);
}

/* deprecated synonym for zconvolve_scale() -- kept for ABI compatibility */
void PD(zconvolve_no_accu)(const PD_SETUP *setup, const PD_SCALAR *dft_a, const PD_SCALAR *dft_b,
                           PD_SCALAR *dft_ab, PD_SCALAR scaling) {
  PD_VARIANT_OF(setup)->zconvolve_scale(setup, dft_a, dft_b, dft_ab, scaling);
}

/* the same in every variant (SIMD_SZ 4): the baseline's */
int PD(simd_size)(void) { return PD_LOCAL(variants)[0]->simd_size(); }
int PD(min_fft_size)(pffft_transform_t transform) { return PD_LOCAL(variants)[0]->min_fft_size(transform); }
int PD(is_valid_size)(int N, pffft_transform_t transform) {
  return PD_LOCAL(variants)[0]->is_valid_size(N, transform);
}
int PD(nearest_transform_size)(int N, pffft_transform_t transform, int higher) {
  return PD_LOCAL(variants)[0]->nearest_transform_size(N, transform, higher);
}

const char *PD(simd_arch)(void) { return PD_LOCAL(variants)[PD_LOCAL(best)() - 1]->simd_arch(); }
const char *PD(simd_arch_in_use)(const PD_SETUP *setup) { return setup ? PD_VARIANT_OF(setup)->simd_arch() : NULL; }
const char *PD(simd_variant_name)(int k) { return k >= 1 && k <= PD_N ? PD_LOCAL(variants)[k - 1]->simd_arch() : NULL; }

/* the tests of the SIMD macros: of the variant new_setup() takes, or of variant k
   (-1 if the build lacks it, -2 if this CPU cannot run it) */
PFFFT_EXPORT void PD_VALIDATE(simd)(void) { PD_LOCAL(variants)[PD_LOCAL(best)() - 1]->validate_simd(); }
PFFFT_EXPORT int PD_VALIDATE(simd_ex)(FILE *DbgOut) {
  return PD_LOCAL(variants)[PD_LOCAL(best)() - 1]->validate_simd_ex(DbgOut);
}
PFFFT_EXPORT int PD_VALIDATE(simd_variant_ex)(int k, FILE *DbgOut) {
  if (k < 1 || k > PD_N) return -1;
  return PD_LOCAL(runs)(k) ? PD_LOCAL(variants)[k - 1]->validate_simd_ex(DbgOut) : -2;
}

#undef PD_N
#undef PD_VARIANT_OF
