/* benchmarks/bench_pfdsp_carrier.c -- bench_pfdsp's cases of pf_carrier.h:
 * the generators of a constant carrier (dc, +-fs/4, fs/2 and their sums).
 *
 * The header is included for its types only; the functions come from the
 * library under test (bench_pfdsp_sym). SAME_TYPE checks at compile time
 * that the pointer types here match the header's declarations. */
#define PFDSP_STATIC_DEFINE /* plain declarations: nothing is imported */
#include "pf_carrier.h"

#include "bench.h"
#include "bench_pfdsp.h"

/* Compiles to nothing, but warns if fn's type is not type. */
#define SAME_TYPE(type, fn) ((void)sizeof((type)0 == &fn))

typedef void (*gen_f_fn)(float *, int);
typedef void (*gen_s16_fn)(short *, int);

/* The private part of an instance: the function. Each writes n complex
 * samples, 2n elements, and keeps no state. */
typedef struct carrier {
  gen_f_fn f;
  gen_s16_fn s16;
} carrier;

static int create_any(void *lib, pfdsp_inst *inst, const char **missing, const char *symbol, int s16) {
  carrier *c = (carrier *)(inst->priv = bench_pfdsp_alloc(sizeof(carrier)));
  if (!c) return -1;
  if (bench_pfdsp_sym(lib, symbol, s16 ? (void *)&c->s16 : (void *)&c->f)) return 0;
  bench_aligned_free(c);
  inst->priv = NULL;
  *missing = symbol;
  return 1;
}

static void run_f(pfdsp_inst *inst, int calls) {
  const carrier *c = (const carrier *)inst->priv;
  for (int i = 0; i < calls; i++) c->f((float *)inst->out, inst->n);
}

static void run_s16(pfdsp_inst *inst, int calls) {
  const carrier *c = (const carrier *)inst->priv;
  for (int i = 0; i < calls; i++) c->s16((short *)inst->out, inst->n);
}

static void destroy(pfdsp_inst *inst) {
  bench_aligned_free(inst->priv);
  inst->priv = NULL;
}

/* One create function per generator, as the case table holds no names for
 * them; each also checks the generator's type. */
#define GENERATOR(fn, s16, type) \
  static int create_##fn(void *lib, pfdsp_inst *inst, const char **missing) { \
    SAME_TYPE(type, fn); \
    return create_any(lib, inst, missing, #fn, s16); \
  }
GENERATOR(generate_dc_f, 0, gen_f_fn)
GENERATOR(generate_dc_s16, 1, gen_s16_fn)
GENERATOR(generate_pos_fs4_f, 0, gen_f_fn)
GENERATOR(generate_pos_fs4_s16, 1, gen_s16_fn)
GENERATOR(generate_neg_fs4_f, 0, gen_f_fn)
GENERATOR(generate_neg_fs4_s16, 1, gen_s16_fn)
GENERATOR(generate_dc_pos_fs4_s16, 1, gen_s16_fn)
GENERATOR(generate_dc_neg_fs4_s16, 1, gen_s16_fn)
GENERATOR(generate_pos_neg_fs4_s16, 1, gen_s16_fn)
GENERATOR(generate_dc_pos_neg_fs4_s16, 1, gen_s16_fn)
GENERATOR(generate_pos_neg_fs2_s16, 1, gen_s16_fn)
GENERATOR(generate_dc_pos_neg_fs2_s16, 1, gen_s16_fn)

/* The fs/4 and fs/2 generators write 4 samples per step and assert n % 4 ==
 * 0; the dc ones take any n, but get the same rule, so that every
 * generator runs at every size. */
#define F32(fn) {#fn, "f32", PFDSP_IN_NONE, 0, 0, 8, 1, 1, 4, 0, create_##fn, run_f, destroy}
#define CS16(fn) {#fn, "cs16", PFDSP_IN_NONE, 0, 0, 4, 1, 0, 4, 0, create_##fn, run_s16, destroy}

static const pfdsp_case cases[] = {
    F32(generate_dc_f),
    CS16(generate_dc_s16),
    F32(generate_pos_fs4_f),
    CS16(generate_pos_fs4_s16),
    F32(generate_neg_fs4_f),
    CS16(generate_neg_fs4_s16),
    CS16(generate_dc_pos_fs4_s16),
    CS16(generate_dc_neg_fs4_s16),
    CS16(generate_pos_neg_fs4_s16),
    CS16(generate_dc_pos_neg_fs4_s16),
    CS16(generate_pos_neg_fs2_s16),
    CS16(generate_dc_pos_neg_fs2_s16),
};

int bench_pfdsp_carrier_cases(const pfdsp_case **list) {
  *list = cases;
  return (int)(sizeof cases / sizeof cases[0]);
}
