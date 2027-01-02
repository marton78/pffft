/* benchmarks/bench_pfdsp_mixer.c -- bench_pfdsp's cases of pf_mixer.h: the
 * complex mixers (frequency shifters) and the recursive oscillator.
 *
 * The header is included for its types only; the functions come from the
 * library under test (bench_pfdsp_sym). SAME_TYPE checks at compile time
 * that the pointer types here match the header's declarations. */
#define PFDSP_STATIC_DEFINE /* plain declarations: nothing is imported */
/* The header declares have_sse_shift_mixer_impl() without a prototype, as
 * C++ code does; recent clang warns about that in C under -pedantic. */
#if defined(__clang__)
#  pragma clang diagnostic push
#  pragma clang diagnostic ignored "-Wstrict-prototypes"
#endif
#include "pf_mixer.h"
#if defined(__clang__)
#  pragma clang diagnostic pop
#endif

#include "bench.h"
#include "bench_pfdsp.h"

#define SHIFT_TABLE_SIZE 65536 /* as bench_pf_mixer_float */

/* Compiles to nothing, but warns if fn's type is not type. */
#define SAME_TYPE(type, fn) ((void)sizeof((type)0 == &fn))

typedef float (*math_fn)(const complexf *, complexf *, int, float, float);
typedef shift_table_data_t (*table_init_fn)(int);
typedef void (*table_deinit_fn)(shift_table_data_t);
typedef float (*table_fn)(complexf *, complexf *, int, float, shift_table_data_t, float);
typedef shift_addfast_data_t (*addfast_init_fn)(float);
typedef float (*addfast_fn)(complexf *, complexf *, int, shift_addfast_data_t *, float);
typedef float (*addfast_inp_fn)(complexf *, int, shift_addfast_data_t *, float);
typedef shift_unroll_data_t (*unroll_init_fn)(float, int);
typedef void (*unroll_deinit_fn)(shift_unroll_data_t *);
typedef float (*unroll_fn)(complexf *, complexf *, int, shift_unroll_data_t *, float);
typedef float (*unroll_inp_fn)(complexf *, int, shift_unroll_data_t *, float);
typedef shift_limited_unroll_data_t (*limited_init_fn)(float);
typedef void (*limited_fn)(const complexf *, complexf *, int, shift_limited_unroll_data_t *);
typedef void (*limited_inp_fn)(complexf *, int, shift_limited_unroll_data_t *);
typedef shift_limited_unroll_A_sse_data_t (*sse_a_init_fn)(float, float);
typedef void (*sse_a_fn)(complexf *, int, shift_limited_unroll_A_sse_data_t *);
typedef shift_limited_unroll_B_sse_data_t (*sse_b_init_fn)(float, float);
typedef void (*sse_b_fn)(complexf *, int, shift_limited_unroll_B_sse_data_t *);
typedef shift_limited_unroll_C_sse_data_t (*sse_c_init_fn)(float, float);
typedef void (*sse_c_fn)(complexf *, int, shift_limited_unroll_C_sse_data_t *);
typedef void (*rec_init_fn)(float, float, shift_recursive_osc_conf_t *, shift_recursive_osc_t *);
typedef void (*rec_fn)(const complexf *, complexf *, int, const shift_recursive_osc_conf_t *,
                       shift_recursive_osc_t *);
typedef void (*rec_inp_fn)(complexf *, int, const shift_recursive_osc_conf_t *, shift_recursive_osc_t *);
typedef void (*rec_sse_init_fn)(float, float, shift_recursive_osc_sse_conf_t *, shift_recursive_osc_sse_t *);
typedef void (*rec_sse_fn)(complexf *, int, const shift_recursive_osc_sse_conf_t *, shift_recursive_osc_sse_t *);

/* The private part of an instance. Allocated aligned to 64 bytes, with the
 * state first, so that the state of every library lies alike. */
typedef struct mixer {
  union {
    shift_table_data_t table;
    shift_addfast_data_t addfast;
    shift_unroll_data_t unroll;
    shift_limited_unroll_data_t limited;
    shift_limited_unroll_A_sse_data_t sse_a;
    shift_limited_unroll_B_sse_data_t sse_b;
    shift_limited_unroll_C_sse_data_t sse_c;
    struct {
      shift_recursive_osc_t state;
      shift_recursive_osc_conf_t conf;
    } rec;
    struct {
      shift_recursive_osc_sse_t state;
      shift_recursive_osc_sse_conf_t conf;
    } rec_sse;
  } s;
  union { /* the timed function */
    math_fn math;
    table_fn table;
    addfast_fn addfast;
    addfast_inp_fn addfast_inp;
    unroll_fn unroll;
    unroll_inp_fn unroll_inp;
    limited_fn limited;
    limited_inp_fn limited_inp;
    sse_a_fn sse_a;
    sse_b_fn sse_b;
    sse_c_fn sse_c;
    rec_fn rec;
    rec_inp_fn rec_inp;
    rec_sse_fn rec_sse;
  } f;
  table_deinit_fn table_deinit; /* what frees the state, if anything */
  unroll_deinit_fn unroll_deinit;
  float phase; /* the phase that the last call returned, for the next */
} mixer;

static mixer *new_mixer(pfdsp_inst *inst) {
  return (mixer *)(inst->priv = bench_pfdsp_alloc(sizeof(mixer)));
}

/* Resolves symbol into *fn; else frees the instance, names the symbol in
 * *missing and returns 0. */
static int need(void *lib, pfdsp_inst *inst, const char *symbol, void *fn, const char **missing) {
  if (bench_pfdsp_sym(lib, symbol, fn)) return 1;
  bench_aligned_free(inst->priv);
  inst->priv = NULL;
  *missing = symbol;
  return 0;
}

static void destroy(pfdsp_inst *inst) {
  mixer *m = (mixer *)inst->priv;
  if (m->table_deinit) m->table_deinit(m->s.table);
  if (m->unroll_deinit) m->unroll_deinit(&m->s.unroll);
  bench_aligned_free(m);
  inst->priv = NULL;
}

/* shift_math_cc ---------------------------------------------------------- */

static int create_math(void *lib, pfdsp_inst *inst, const char **missing) {
  mixer *m = new_mixer(inst);
  SAME_TYPE(math_fn, shift_math_cc);
  if (!m) return -1;
  return need(lib, inst, "shift_math_cc", &m->f.math, missing) ? 0 : 1;
}

static void run_math(pfdsp_inst *inst, int calls) {
  mixer *m = (mixer *)inst->priv;
  for (int i = 0; i < calls; i++)
    m->phase = m->f.math((const complexf *)inst->in, (complexf *)inst->out, inst->n, PFDSP_RATE, m->phase);
}

/* shift_table_cc: broken on master (it always takes table index 0), timed
 * as it is ------------------------------------------------------------- */

static int create_table(void *lib, pfdsp_inst *inst, const char **missing) {
  mixer *m = new_mixer(inst);
  table_init_fn init;
  SAME_TYPE(table_init_fn, shift_table_init);
  SAME_TYPE(table_deinit_fn, shift_table_deinit);
  SAME_TYPE(table_fn, shift_table_cc);
  if (!m) return -1;
  if (!need(lib, inst, "shift_table_cc", &m->f.table, missing) || !need(lib, inst, "shift_table_init", &init, missing) ||
      !need(lib, inst, "shift_table_deinit", &m->table_deinit, missing))
    return 1;
  m->s.table = init(SHIFT_TABLE_SIZE);
  if (!m->s.table.table) {
    bench_aligned_free(m);
    inst->priv = NULL;
    return -1;
  }
  return 0;
}

static void run_table(pfdsp_inst *inst, int calls) {
  mixer *m = (mixer *)inst->priv;
  for (int i = 0; i < calls; i++)
    m->phase = m->f.table((complexf *)inst->in, (complexf *)inst->out, inst->n, PFDSP_RATE, m->s.table, m->phase);
}

/* shift_addfast_cc, shift_addfast_inp_c --------------------------------- */

static int create_addfast_any(void *lib, pfdsp_inst *inst, const char **missing, const char *symbol) {
  mixer *m = new_mixer(inst);
  addfast_init_fn init;
  SAME_TYPE(addfast_init_fn, shift_addfast_init);
  SAME_TYPE(addfast_fn, shift_addfast_cc);
  SAME_TYPE(addfast_inp_fn, shift_addfast_inp_c);
  if (!m) return -1;
  /* f.addfast and f.addfast_inp share the place */
  if (!need(lib, inst, symbol, &m->f.addfast, missing) || !need(lib, inst, "shift_addfast_init", &init, missing))
    return 1;
  m->s.addfast = init(PFDSP_RATE);
  return 0;
}

static int create_addfast(void *lib, pfdsp_inst *inst, const char **missing) {
  return create_addfast_any(lib, inst, missing, "shift_addfast_cc");
}

static int create_addfast_inp(void *lib, pfdsp_inst *inst, const char **missing) {
  return create_addfast_any(lib, inst, missing, "shift_addfast_inp_c");
}

static void run_addfast(pfdsp_inst *inst, int calls) {
  mixer *m = (mixer *)inst->priv;
  for (int i = 0; i < calls; i++)
    m->phase = m->f.addfast((complexf *)inst->in, (complexf *)inst->out, inst->n, &m->s.addfast, m->phase);
}

static void run_addfast_inp(pfdsp_inst *inst, int calls) {
  mixer *m = (mixer *)inst->priv;
  for (int i = 0; i < calls; i++)
    m->phase = m->f.addfast_inp((complexf *)inst->in, inst->n, &m->s.addfast, m->phase);
}

/* shift_unroll_cc, shift_unroll_inp_c: a table of n phase steps --------- */

static int create_unroll_any(void *lib, pfdsp_inst *inst, const char **missing, const char *symbol) {
  mixer *m = new_mixer(inst);
  unroll_init_fn init;
  SAME_TYPE(unroll_init_fn, shift_unroll_init);
  SAME_TYPE(unroll_deinit_fn, shift_unroll_deinit);
  SAME_TYPE(unroll_fn, shift_unroll_cc);
  SAME_TYPE(unroll_inp_fn, shift_unroll_inp_c);
  if (!m) return -1;
  if (!need(lib, inst, symbol, &m->f.unroll, missing) || !need(lib, inst, "shift_unroll_init", &init, missing) ||
      !need(lib, inst, "shift_unroll_deinit", &m->unroll_deinit, missing))
    return 1;
  m->s.unroll = init(PFDSP_RATE, inst->n);
  if (!m->s.unroll.dsin || !m->s.unroll.dcos) {
    destroy(inst);
    return -1;
  }
  return 0;
}

static int create_unroll(void *lib, pfdsp_inst *inst, const char **missing) {
  return create_unroll_any(lib, inst, missing, "shift_unroll_cc");
}

static int create_unroll_inp(void *lib, pfdsp_inst *inst, const char **missing) {
  return create_unroll_any(lib, inst, missing, "shift_unroll_inp_c");
}

static void run_unroll(pfdsp_inst *inst, int calls) {
  mixer *m = (mixer *)inst->priv;
  for (int i = 0; i < calls; i++)
    m->phase = m->f.unroll((complexf *)inst->in, (complexf *)inst->out, inst->n, &m->s.unroll, m->phase);
}

static void run_unroll_inp(pfdsp_inst *inst, int calls) {
  mixer *m = (mixer *)inst->priv;
  for (int i = 0; i < calls; i++)
    m->phase = m->f.unroll_inp((complexf *)inst->in, inst->n, &m->s.unroll, m->phase);
}

/* shift_limited_unroll_cc, shift_limited_unroll_inp_c ------------------- */

static int create_limited_any(void *lib, pfdsp_inst *inst, const char **missing, const char *symbol) {
  mixer *m = new_mixer(inst);
  limited_init_fn init;
  SAME_TYPE(limited_init_fn, shift_limited_unroll_init);
  SAME_TYPE(limited_fn, shift_limited_unroll_cc);
  SAME_TYPE(limited_inp_fn, shift_limited_unroll_inp_c);
  if (!m) return -1;
  if (!need(lib, inst, symbol, &m->f.limited, missing) || !need(lib, inst, "shift_limited_unroll_init", &init, missing))
    return 1;
  m->s.limited = init(PFDSP_RATE);
  return 0;
}

static int create_limited(void *lib, pfdsp_inst *inst, const char **missing) {
  return create_limited_any(lib, inst, missing, "shift_limited_unroll_cc");
}

static int create_limited_inp(void *lib, pfdsp_inst *inst, const char **missing) {
  return create_limited_any(lib, inst, missing, "shift_limited_unroll_inp_c");
}

static void run_limited(pfdsp_inst *inst, int calls) {
  mixer *m = (mixer *)inst->priv;
  for (int i = 0; i < calls; i++) m->f.limited((const complexf *)inst->in, (complexf *)inst->out, inst->n, &m->s.limited);
}

static void run_limited_inp(pfdsp_inst *inst, int calls) {
  mixer *m = (mixer *)inst->priv;
  for (int i = 0; i < calls; i++) m->f.limited_inp((complexf *)inst->in, inst->n, &m->s.limited);
}

/* shift_limited_unroll_{A,B,C}_sse_inp_c -------------------------------- */

static int create_sse_a(void *lib, pfdsp_inst *inst, const char **missing) {
  mixer *m = new_mixer(inst);
  sse_a_init_fn init;
  SAME_TYPE(sse_a_init_fn, shift_limited_unroll_A_sse_init);
  SAME_TYPE(sse_a_fn, shift_limited_unroll_A_sse_inp_c);
  if (!m) return -1;
  if (!need(lib, inst, "shift_limited_unroll_A_sse_inp_c", &m->f.sse_a, missing) ||
      !need(lib, inst, "shift_limited_unroll_A_sse_init", &init, missing))
    return 1;
  m->s.sse_a = init(PFDSP_RATE, 0.0f);
  return 0;
}

static int create_sse_b(void *lib, pfdsp_inst *inst, const char **missing) {
  mixer *m = new_mixer(inst);
  sse_b_init_fn init;
  SAME_TYPE(sse_b_init_fn, shift_limited_unroll_B_sse_init);
  SAME_TYPE(sse_b_fn, shift_limited_unroll_B_sse_inp_c);
  if (!m) return -1;
  if (!need(lib, inst, "shift_limited_unroll_B_sse_inp_c", &m->f.sse_b, missing) ||
      !need(lib, inst, "shift_limited_unroll_B_sse_init", &init, missing))
    return 1;
  m->s.sse_b = init(PFDSP_RATE, 0.0f);
  return 0;
}

static int create_sse_c(void *lib, pfdsp_inst *inst, const char **missing) {
  mixer *m = new_mixer(inst);
  sse_c_init_fn init;
  SAME_TYPE(sse_c_init_fn, shift_limited_unroll_C_sse_init);
  SAME_TYPE(sse_c_fn, shift_limited_unroll_C_sse_inp_c);
  if (!m) return -1;
  if (!need(lib, inst, "shift_limited_unroll_C_sse_inp_c", &m->f.sse_c, missing) ||
      !need(lib, inst, "shift_limited_unroll_C_sse_init", &init, missing))
    return 1;
  m->s.sse_c = init(PFDSP_RATE, 0.0f);
  return 0;
}

static void run_sse_a(pfdsp_inst *inst, int calls) {
  mixer *m = (mixer *)inst->priv;
  for (int i = 0; i < calls; i++) m->f.sse_a((complexf *)inst->in, inst->n, &m->s.sse_a);
}

static void run_sse_b(pfdsp_inst *inst, int calls) {
  mixer *m = (mixer *)inst->priv;
  for (int i = 0; i < calls; i++) m->f.sse_b((complexf *)inst->in, inst->n, &m->s.sse_b);
}

static void run_sse_c(pfdsp_inst *inst, int calls) {
  mixer *m = (mixer *)inst->priv;
  for (int i = 0; i < calls; i++) m->f.sse_c((complexf *)inst->in, inst->n, &m->s.sse_c);
}

/* shift_recursive_osc_cc, shift_recursive_osc_inp_c, gen_recursive_osc_c -- */

static int create_rec_any(void *lib, pfdsp_inst *inst, const char **missing, const char *symbol) {
  mixer *m = new_mixer(inst);
  rec_init_fn init;
  SAME_TYPE(rec_init_fn, shift_recursive_osc_init);
  SAME_TYPE(rec_fn, shift_recursive_osc_cc);
  SAME_TYPE(rec_inp_fn, shift_recursive_osc_inp_c);
  SAME_TYPE(rec_inp_fn, gen_recursive_osc_c);
  if (!m) return -1;
  if (!need(lib, inst, symbol, &m->f.rec, missing) || !need(lib, inst, "shift_recursive_osc_init", &init, missing))
    return 1;
  init(PFDSP_RATE, 0.0f, &m->s.rec.conf, &m->s.rec.state);
  return 0;
}

static int create_rec(void *lib, pfdsp_inst *inst, const char **missing) {
  return create_rec_any(lib, inst, missing, "shift_recursive_osc_cc");
}

static int create_rec_inp(void *lib, pfdsp_inst *inst, const char **missing) {
  return create_rec_any(lib, inst, missing, "shift_recursive_osc_inp_c");
}

static int create_gen_rec(void *lib, pfdsp_inst *inst, const char **missing) {
  return create_rec_any(lib, inst, missing, "gen_recursive_osc_c");
}

static void run_rec(pfdsp_inst *inst, int calls) {
  mixer *m = (mixer *)inst->priv;
  for (int i = 0; i < calls; i++)
    m->f.rec((const complexf *)inst->in, (complexf *)inst->out, inst->n, &m->s.rec.conf, &m->s.rec.state);
}

/* shift_recursive_osc_inp_c works in place, gen_recursive_osc_c writes out */
static void run_rec_inp(pfdsp_inst *inst, int calls) {
  mixer *m = (mixer *)inst->priv;
  for (int i = 0; i < calls; i++) m->f.rec_inp((complexf *)inst->out, inst->n, &m->s.rec.conf, &m->s.rec.state);
}

/* shift_recursive_osc_sse_inp_c ----------------------------------------- */

static int create_rec_sse(void *lib, pfdsp_inst *inst, const char **missing) {
  mixer *m = new_mixer(inst);
  rec_sse_init_fn init;
  SAME_TYPE(rec_sse_init_fn, shift_recursive_osc_sse_init);
  SAME_TYPE(rec_sse_fn, shift_recursive_osc_sse_inp_c);
  if (!m) return -1;
  if (!need(lib, inst, "shift_recursive_osc_sse_inp_c", &m->f.rec_sse, missing) ||
      !need(lib, inst, "shift_recursive_osc_sse_init", &init, missing))
    return 1;
  init(PFDSP_RATE, 0.0f, &m->s.rec_sse.conf, &m->s.rec_sse.state);
  return 0;
}

static void run_rec_sse(pfdsp_inst *inst, int calls) {
  mixer *m = (mixer *)inst->priv;
  for (int i = 0; i < calls; i++) m->f.rec_sse((complexf *)inst->in, inst->n, &m->s.rec_sse.conf, &m->s.rec_sse.state);
}

/* ------------------------------------------------------------------------ */

/* The length rules come from the loops: the addfast loops do n/4 blocks of
 * 4 and the recursive oscillators n/8 blocks of 8, ignoring the rest; the
 * SSE loops count down by 4 to exactly 0 and hang otherwise, and
 * shift_limited_unroll_inp_c counts down by 128 likewise in older libraries.
 * Its case keeps the rule of 128, so that those can be timed too. */
#define COMPLEX_OUT(name, multiple, create, run) \
  {name, "f32", PFDSP_IN_F32, 2, 0, 8, 1, 1, multiple, 0, create, run, destroy}
#define IN_PLACE(name, multiple, sse, create, run) \
  {name, "f32", PFDSP_IN_F32, 2, 1, 0, 1, 1, multiple, sse, create, run, destroy}

static const pfdsp_case cases[] = {
    COMPLEX_OUT("shift_math_cc", 1, create_math, run_math),
    COMPLEX_OUT("shift_table_cc", 1, create_table, run_table),
    COMPLEX_OUT("shift_addfast_cc", 4, create_addfast, run_addfast),
    IN_PLACE("shift_addfast_inp_c", 4, 0, create_addfast_inp, run_addfast_inp),
    COMPLEX_OUT("shift_unroll_cc", 1, create_unroll, run_unroll),
    IN_PLACE("shift_unroll_inp_c", 1, 0, create_unroll_inp, run_unroll_inp),
    COMPLEX_OUT("shift_limited_unroll_cc", 4, create_limited, run_limited),
    IN_PLACE("shift_limited_unroll_inp_c", 128, 0, create_limited_inp, run_limited_inp),
    IN_PLACE("shift_limited_unroll_A_sse_inp_c", 4, 1, create_sse_a, run_sse_a),
    IN_PLACE("shift_limited_unroll_B_sse_inp_c", 4, 1, create_sse_b, run_sse_b),
    IN_PLACE("shift_limited_unroll_C_sse_inp_c", 4, 1, create_sse_c, run_sse_c),
    COMPLEX_OUT("shift_recursive_osc_cc", 8, create_rec, run_rec),
    IN_PLACE("shift_recursive_osc_inp_c", 8, 0, create_rec_inp, run_rec_inp),
    /* a generator: no input */
    {"gen_recursive_osc_c", "f32", PFDSP_IN_NONE, 0, 0, 8, 1, 1, 8, 0, create_gen_rec, run_rec_inp, destroy},
    IN_PLACE("shift_recursive_osc_sse_inp_c", 4, 1, create_rec_sse, run_rec_sse),
};

int bench_pfdsp_mixer_cases(const pfdsp_case **list) {
  *list = cases;
  return (int)(sizeof cases / sizeof cases[0]);
}
