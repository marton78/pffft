/* benchmarks/bench_pfdsp_cic.c -- bench_pfdsp's cases of pf_cic.h: the CIC
 * decimators with a mixer in front (digital down-conversion).
 *
 * The header is included for its types only; the functions come from the
 * library under test (bench_pfdsp_sym). SAME_TYPE checks at compile time
 * that the pointer types here match the header's declarations. */
#define PFDSP_STATIC_DEFINE /* plain declarations: nothing is imported */
#include "pf_cic.h"

#include "bench.h"
#include "bench_pfdsp.h"

/* Compiles to nothing, but warns if fn's type is not type. */
#define SAME_TYPE(type, fn) ((void)sizeof((type)0 == &fn))

typedef void *(*init_fn)(int);
typedef void (*free_fn)(void *);
typedef void (*s16_fn)(void *, int16_t *, complexf *, int, float);
typedef void (*cu8_fn)(void *, uint8_t *, complexf *, int, float);

/* The private part of an instance: the function, and the state that the
 * library's cicddc_init() made. */
typedef struct cic {
  s16_fn s16; /* cicddc_s16_c or cicddc_cs16_c */
  cu8_fn cu8;
  free_fn free_state;
  void *state;
} cic;

static int create_any(void *lib, pfdsp_inst *inst, const char **missing, const char *symbol, int u8) {
  cic *c = (cic *)(inst->priv = bench_pfdsp_alloc(sizeof(cic)));
  init_fn init;
  SAME_TYPE(init_fn, cicddc_init);
  SAME_TYPE(free_fn, cicddc_free);
  SAME_TYPE(s16_fn, cicddc_s16_c);
  SAME_TYPE(s16_fn, cicddc_cs16_c);
  SAME_TYPE(cu8_fn, cicddc_cu8_c);
  if (!c) return -1;
  if (!bench_pfdsp_sym(lib, symbol, u8 ? (void *)&c->cu8 : (void *)&c->s16)) *missing = symbol;
  else if (!bench_pfdsp_sym(lib, "cicddc_init", &init)) *missing = "cicddc_init";
  else if (!bench_pfdsp_sym(lib, "cicddc_free", &c->free_state)) *missing = "cicddc_free";
  else {
    c->state = init(PFDSP_CIC_FACTOR);
    if (c->state) return 0;
    bench_aligned_free(c);
    inst->priv = NULL;
    return -1;
  }
  bench_aligned_free(c);
  inst->priv = NULL;
  return 1;
}

static int create_s16(void *lib, pfdsp_inst *inst, const char **missing) {
  return create_any(lib, inst, missing, "cicddc_s16_c", 0);
}

static int create_cs16(void *lib, pfdsp_inst *inst, const char **missing) {
  return create_any(lib, inst, missing, "cicddc_cs16_c", 0);
}

static int create_cu8(void *lib, pfdsp_inst *inst, const char **missing) {
  return create_any(lib, inst, missing, "cicddc_cu8_c", 1);
}

/* n input samples make n / PFDSP_CIC_FACTOR output samples */
static void run_s16(pfdsp_inst *inst, int calls) {
  const cic *c = (const cic *)inst->priv;
  for (int i = 0; i < calls; i++)
    c->s16(c->state, (int16_t *)inst->in, (complexf *)inst->out, inst->n / PFDSP_CIC_FACTOR, PFDSP_RATE);
}

static void run_cu8(pfdsp_inst *inst, int calls) {
  const cic *c = (const cic *)inst->priv;
  for (int i = 0; i < calls; i++)
    c->cu8(c->state, (uint8_t *)inst->in, (complexf *)inst->out, inst->n / PFDSP_CIC_FACTOR, PFDSP_RATE);
}

static void destroy(pfdsp_inst *inst) {
  cic *c = (cic *)inst->priv;
  c->free_state(c->state);
  bench_aligned_free(c);
  inst->priv = NULL;
}

/* n counts input samples, real ones for s16, complex ones (2 elements) for
 * cs16 and cu8; the output is complexf, one per PFDSP_CIC_FACTOR inputs */
static const pfdsp_case cases[] = {
    {"cicddc_s16_c", "s16", PFDSP_IN_S16, 1, 0, 8, PFDSP_CIC_FACTOR, 1, PFDSP_CIC_FACTOR, 0, create_s16, run_s16, destroy},
    {"cicddc_cs16_c", "cs16", PFDSP_IN_S16, 2, 0, 8, PFDSP_CIC_FACTOR, 1, PFDSP_CIC_FACTOR, 0, create_cs16, run_s16, destroy},
    {"cicddc_cu8_c", "cu8", PFDSP_IN_U8, 2, 0, 8, PFDSP_CIC_FACTOR, 1, PFDSP_CIC_FACTOR, 0, create_cu8, run_cu8, destroy},
};

int bench_pfdsp_cic_cases(const pfdsp_case **list) {
  *list = cases;
  return (int)(sizeof cases / sizeof cases[0]);
}
