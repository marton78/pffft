/* benchmarks/bench_pfdsp.c -- the driver of bench_pfdsp, the benchmark of
 * pfdsp's hot loops: command line, measurement loop, statistics, output.
 *
 * It times the libraries given with --lib side by side in one process, the
 * way bench_fft times pffft (benchmarks/README.md): the cost of a call is
 * the fastest of many short batches of calls on the same block, in CPU
 * cycles where the system counts them, while the libraries take turns in
 * random order. The measuring code is bench_fft's, copied rather than
 * shared, as bench_fft.c keeps it static; a change to one belongs in both.
 * The CSV is bench_fft's, so that results.py and compare.py read it as it
 * is: the xform column names the function, prec its element type, n the
 * block length in samples, pairs the calls per batch, and the costs are per
 * call. */
#if defined(_MSC_VER) && !defined(_CRT_SECURE_NO_WARNINGS)
#  define _CRT_SECURE_NO_WARNINGS /* fopen, gmtime */
#endif

#include "bench.h"
#include "bench_pfdsp.h"

#include <limits.h>
#include <math.h>
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define BENCH_STR_(x) #x
#define BENCH_STR(x) BENCH_STR_(x)
#if defined(__clang__)
#  define BENCH_COMPILER "clang " __clang_version__
#elif defined(__GNUC__)
#  define BENCH_COMPILER "gcc " __VERSION__
#elif defined(_MSC_VER)
#  define BENCH_COMPILER "msvc " BENCH_STR(_MSC_VER)
#else
#  define BENCH_COMPILER "unknown"
#endif

/* small blocks in L1 and L2, and 1048576 (2 to 16 MB) for the outer caches:
 * it still fits a large L2 or L3, so a test of memory bandwidth needs a
 * larger --sizes */
#define DEFAULT_SIZES "64,256,1024,8192,1048576"
#define MAX_SIZES 64
#define MAX_LIBS 16
#define MAX_CASES 64
#define MAX_CALLS (1 << 24)
#define MAX_N (1 << 26)
/* as in bench_fft.c */
#define MIN_ROUNDS 10
#define MIN_CLEAN 3
#define CLEAN_PATIENCE 5
#define PLACE_RANGE 16384
#define CLOCK_SLACK 0.02
/* Calls of an in-place loop on one block before its input is copied in
 * again: the recursive oscillators do not keep the magnitude exactly, so
 * that the block grows or shrinks with every call, by up to a factor of
 * about 1 + 5e-5 for the SSE one (to infinity after some 1e6 calls). */
#define REFILL_CALLS 10000
/* The largest difference allowed between the float outputs of two
 * libraries, relative to the largest output value: CHECK_TOLERANCE plus
 * CHECK_PER_SAMPLE times the block length. That is room for rounding (other
 * instructions, FMA or not), which grows with the block in the mixers'
 * phase: shift_addfast_cc built for x86-64 and for x86-64-v3 differs by
 * 1.6e-4 at n = 2^20 and 1e-2 at 2^26. A part of the block left undone
 * differs by about the values themselves. */
#define CHECK_TOLERANCE 1e-3
#define CHECK_PER_SAMPLE 1e-9

enum { SHOW_CYCLES, SHOW_NS };

typedef struct options {
  const char *sizes, *funcs, *csv;
  struct {
    char label[41]; /* "pfdsp@" and the label fit a name */
    const char *path;
  } lib[MAX_LIBS];
  int nlibs;
  int trials, rounds, pin, quiet, list, show;
  double batch_us, case_seconds;
  unsigned long seed;
  int have_seed;
} options;

/* A library under test: the engine pfdsp@LABEL. */
typedef struct library {
  char name[48];      /* pfdsp@LABEL */
  const char *label, *path;
  void *handle;
  int sse;            /* have_sse_shift_mixer_impl(): the _sse_ loops are real */
  const char *simd;   /* pfdsp_default_variant(), or NULL if it has none */
  char lacks[MAX_CASES]; /* the cases it cannot run, each noted once */
} library;

/* One library during one trial of one case. */
typedef struct slot {
  int lib;
  pfdsp_inst inst;
  int calls, batches, clean;
  double *ns, *cycles, *ghz, *ratios;
  int nratios;
  double best_cycles, best_instructions;
  double clock;
} slot;

/* One line of the CSV. A negative value was not measured. */
typedef struct result {
  int lib, c, n, trial, calls, batches, clean;
  double ns, ns_median, cycles, cycles_median, instructions, ghz, clock;
} result;

static library g_libs[MAX_LIBS];
static int g_nlibs;
static const pfdsp_case *g_cases[MAX_CASES];
static int g_ncases;
static result *g_results;
static int g_nresults, g_maxresults;
static int g_counted, g_failed;
static uint64_t g_rng;
static struct {
  uint64_t ns, cycles, instructions;
  int known;
} g_overhead;

static void die(const char *fmt, ...) {
  va_list ap;
  va_start(ap, fmt);
  fprintf(stderr, "bench_pfdsp: ");
  vfprintf(stderr, fmt, ap);
  fprintf(stderr, "\n");
  va_end(ap);
  exit(2);
}

int bench_pfdsp_sym(void *lib, const char *symbol, void *fn) {
  /* the bits are copied, as ISO C does not convert the object pointer of a
   * symbol lookup to a function pointer (engines.c does the same) */
  void *address = bench_dl_sym(lib, symbol);
  memcpy(fn, &address, sizeof address);
  return address != NULL;
}

void *bench_pfdsp_alloc(size_t bytes) {
  void *p = bench_aligned_alloc(bytes);
  if (p) memset(p, 0, bytes);
  return p;
}

static uint64_t rnd(void) { /* splitmix64, as bench_fft.c */
  uint64_t z = (g_rng += 0x9E3779B97F4A7C15u);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9u;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBu;
  return z ^ (z >> 31);
}

static void shuffle(int *a, int count) {
  for (int i = count - 1; i > 0; i--) {
    int j = (int)(rnd() % (uint64_t)(i + 1)), t = a[i];
    a[i] = a[j];
    a[j] = t;
  }
}

static int compare_doubles(const void *a, const void *b) {
  double x = *(const double *)a, y = *(const double *)b;
  return (x > y) - (x < y);
}

/* Sorts v, so that v[0] is the minimum afterwards. */
static double median(double *v, int n) {
  qsort(v, (size_t)n, sizeof *v, compare_doubles);
  return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

/* Copies the next item of a comma-separated list; returns 0 at its end. */
static int next_item(const char **list, char *item, size_t size) {
  const char *s = *list, *comma;
  size_t len;
  if (!*s) return 0;
  comma = strchr(s, ',');
  len = comma ? (size_t)(comma - s) : strlen(s);
  if (len >= size) die("list item is too long: %s", s);
  memcpy(item, s, len);
  item[len] = 0;
  *list = comma ? comma + 1 : s + len;
  return 1;
}

/* ------------------------------------------------------------------------
 * Libraries and cases
 * ---------------------------------------------------------------------- */

typedef int (*sse_fn)(void);
typedef const char *(*default_variant_fn)(void);

static void load_libraries(const options *o) {
  char err[256];
  for (int i = 0; i < o->nlibs; i++) {
    library *l = &g_libs[g_nlibs++];
    sse_fn sse;
    default_variant_fn default_variant;
    snprintf(l->name, sizeof l->name, "pfdsp@%s", o->lib[i].label);
    l->label = o->lib[i].label;
    l->path = o->lib[i].path;
    l->handle = bench_dl_open(l->path, err, sizeof err);
    if (!l->handle) die("--lib %s=%s: %s", l->label, l->path, err);
    /* a library without it (none so far) has no SSE loops either */
    l->sse = bench_pfdsp_sym(l->handle, "have_sse_shift_mixer_impl", &sse) ? sse() != 0 : 0;
    /* from the runtime dispatch on: the SIMD variant it runs on this CPU */
    l->simd = bench_pfdsp_sym(l->handle, "pfdsp_default_variant", &default_variant) ? default_variant() : NULL;
  }
}

/* All cases in the order of the headers, or those --funcs names. */
static void select_cases(const options *o) {
  const pfdsp_case *all[MAX_CASES], *list;
  int count = 0, k;
  char name[64];
  k = bench_pfdsp_mixer_cases(&list);
  for (int i = 0; i < k; i++) all[count++] = &list[i];
  k = bench_pfdsp_carrier_cases(&list);
  for (int i = 0; i < k; i++) all[count++] = &list[i];
  k = bench_pfdsp_cic_cases(&list);
  for (int i = 0; i < k; i++) all[count++] = &list[i];
  if (!o->funcs) {
    memcpy(g_cases, all, (size_t)count * sizeof all[0]);
    g_ncases = count;
    return;
  }
  for (int i = 0; i < count; i++) {
    const char *funcs = o->funcs;
    while (next_item(&funcs, name, sizeof name)) {
      if (!strcmp(name, all[i]->name)) {
        g_cases[g_ncases++] = all[i];
        break;
      }
    }
  }
  {
    const char *funcs = o->funcs;
    while (next_item(&funcs, name, sizeof name)) {
      int found = 0;
      for (int i = 0; i < count; i++) found |= !strcmp(name, all[i]->name);
      if (!found) die("--funcs: no function '%s' (--list prints them)", name);
    }
  }
}

/* ------------------------------------------------------------------------
 * Measuring: bench_fft.c's method, per call instead of per pair
 * ---------------------------------------------------------------------- */

static double net(double gross, uint64_t overhead) {
  if (gross > (double)overhead) return gross - (double)overhead;
  return gross > 0 ? 0.5 * gross : 0.5;
}

static void sample_overhead(void) {
  bench_snap a, b;
  bench_snap_begin(&a);
  bench_snap_end(&b);
  if (g_counted && (b.stray_cycles != a.stray_cycles || b.cycles == a.cycles)) return;
  if (!g_overhead.known || b.ns - a.ns < g_overhead.ns) g_overhead.ns = b.ns - a.ns;
  if (!g_overhead.known || b.cycles - a.cycles < g_overhead.cycles) g_overhead.cycles = b.cycles - a.cycles;
  if (!g_overhead.known || b.instructions - a.instructions < g_overhead.instructions)
    g_overhead.instructions = b.instructions - a.instructions;
  g_overhead.known = 1;
}

/* The number of calls that fill a batch of target_ns. */
static int calibrate(const pfdsp_case *c, slot *s, double target_ns) {
  int calls = 1;
  double best, want;
  for (;;) {
    double fastest = 0;
    int good = 0;
    best = 0;
    for (int tries = 0; tries < 6 && good < 3; tries++) {
      bench_snap a, b;
      double ns;
      bench_snap_begin(&a);
      c->run(&s->inst, calls);
      bench_snap_end(&b);
      ns = net((double)(b.ns - a.ns), g_overhead.ns);
      if (tries == 0 || ns < fastest) fastest = ns;
      if (b.stray_cycles != a.stray_cycles) continue;
      if (good++ == 0 || ns < best) best = ns;
    }
    if (!good) best = fastest;
    if (8 * best >= target_ns || calls >= MAX_CALLS) break;
    calls *= 4;
  }
  want = floor(calls * target_ns / best + 0.5);
  return want < 1 ? 1 : want > MAX_CALLS ? MAX_CALLS : (int)want;
}

/* Returns the clock of the batch in cycles per nanosecond, 0 if it is not
 * clean. */
static double record(slot *s, const bench_snap *a, const bench_snap *b) {
  s->ns[s->batches++] = (double)(b->ns - a->ns);
  if (g_counted && b->stray_cycles == a->stray_cycles && b->cycles != a->cycles && b->ns > a->ns) {
    double cycles = (double)(b->cycles - a->cycles);
    if (s->clean == 0 || cycles < s->best_cycles) {
      s->best_cycles = cycles;
      s->best_instructions = (double)(b->instructions - a->instructions);
    }
    s->ghz[s->clean] = cycles / (double)(b->ns - a->ns);
    s->cycles[s->clean] = cycles;
    return s->ghz[s->clean++];
  }
  return 0;
}

static void clock_ratios(slot *slots, int count, const int *who, const double *ghz, int nseq) {
  for (int i = 0; i < nseq; i++) {
    double ref = 0;
    if (ghz[i] <= 0) continue;
    for (int j = i - 1; j >= 0 && ref == 0; j--)
      if (who[j] != who[i] && ghz[j] > 0) ref = ghz[j];
    for (int j = i + 1; j < nseq; j++) {
      if (who[j] == who[i] || ghz[j] <= 0) continue;
      if (ghz[j] > ref) ref = ghz[j];
      break;
    }
    if (ref > 0) {
      slot *s = &slots[who[i]];
      s->ratios[s->nratios++] = ghz[i] / ref;
    }
  }
  for (int i = 0; i < count; i++) slots[i].clock = slots[i].nratios ? median(slots[i].ratios, slots[i].nratios) : 0;
}

/* Turns the batches of a slot into the cost of one call; a library that ran
 * at a lower clock than the others is charged its cycles at theirs, as in
 * bench_fft. */
static void add_result(slot *s, int c, int n, int trial) {
  const double per_call = 1.0 / s->calls;
  result *r;
  if (g_nresults == g_maxresults) {
    g_maxresults = g_maxresults ? 2 * g_maxresults : 256;
    g_results = (result *)realloc(g_results, (size_t)g_maxresults * sizeof *g_results);
    if (!g_results) die("out of memory");
  }
  r = &g_results[g_nresults++];
  r->lib = s->lib;
  r->c = c;
  r->n = n;
  r->trial = trial;
  r->calls = s->calls;
  r->batches = s->batches;
  r->clean = s->clean;
  r->ns_median = net(median(s->ns, s->batches), g_overhead.ns) * per_call;
  r->ns = net(s->ns[0], g_overhead.ns) * per_call;
  r->cycles = r->cycles_median = r->instructions = r->ghz = r->clock = -1;
  if (s->clean > 0) {
    double charge = 1;
    r->ghz = median(s->ghz, s->clean);
    if (s->clock > 0) {
      r->clock = s->clock;
      if (s->clock < 1 - CLOCK_SLACK) charge = 1 / s->clock;
    }
    r->cycles_median = net(median(s->cycles, s->clean), g_overhead.cycles) * per_call * charge;
    r->cycles = net(s->best_cycles, g_overhead.cycles) * per_call * charge;
    if (s->best_instructions > 0) r->instructions = net(s->best_instructions, g_overhead.instructions) * per_call;
  }
}

static size_t in_elem_bytes(const pfdsp_case *c) {
  return c->in_type == PFDSP_IN_F32 ? sizeof(float) : c->in_type == PFDSP_IN_S16 ? sizeof(int16_t) : 1;
}

/* The input of a case of length n, random: floats in [-1, 1), any 16-bit or
 * 8-bit value. NULL for a case without input. */
static void *make_input(const pfdsp_case *c, int n, size_t *bytes) {
  size_t count = (size_t)n * (size_t)c->in_per_sample;
  unsigned char *p;
  *bytes = c->in_type == PFDSP_IN_NONE ? 0 : count * in_elem_bytes(c);
  if (!*bytes) return NULL;
  p = (unsigned char *)malloc(*bytes);
  if (!p) die("out of memory");
  for (size_t i = 0; i < count; i++) {
    uint64_t r = rnd();
    if (c->in_type == PFDSP_IN_F32) {
      float v = (float)((double)(r >> 11) * (2.0 / 9007199254740992.0) - 1.0);
      memcpy(p + 4 * i, &v, 4);
    } else if (c->in_type == PFDSP_IN_S16) {
      int16_t v = (int16_t)(uint16_t)(r >> 48);
      memcpy(p + 2 * i, &v, 2);
    } else {
      p[i] = (unsigned char)(r >> 56);
    }
  }
  return p;
}

/* Whether the floats of a case's output are all finite. */
static int output_finite(const pfdsp_case *c, const void *out, int n) {
  size_t count = c->in_place ? (size_t)n * 2 : (size_t)(n / c->out_div) * (size_t)c->out_bytes / sizeof(float);
  for (size_t i = 0; i < count; i++) {
    float v;
    memcpy(&v, (const char *)out + i * sizeof v, sizeof v);
    if (!(v - v == 0)) return 0; /* NaN or infinite */
  }
  return 1;
}

/* Trial 0's check of the libraries against each other: each makes one call
 * from its fresh state on the input, and its output must be finite and match
 * the first finite one, the floats within the tolerance above, the 16-bit
 * values exactly. A library that skips part of the block or writes garbage
 * would otherwise only look fast. An output array is filled with 0xFF bytes
 * (NaN floats, -1 shorts) before the call, so that what it leaves unwritten
 * shows. A failure is noted and sets the exit status; the libraries are
 * timed all the same. */
static void check_outputs(const pfdsp_case *c, slot *slots, int count, const void *input, size_t in_bytes, void *out,
                          size_t out_bytes) {
  unsigned char *ref = (unsigned char *)malloc(out_bytes);
  const library *first = NULL;
  const size_t floats = out_bytes / sizeof(float);
  double scale = 0;
  if (!ref) die("out of memory");
  for (int i = 0; i < count; i++) {
    const library *l = &g_libs[slots[i].lib];
    const int n = slots[i].inst.n;
    if (in_bytes) memcpy(slots[i].inst.in, input, in_bytes);
    if (!c->in_place) memset(out, 0xFF, out_bytes);
    c->run(&slots[i].inst, 1);
    if (c->float_out && !output_finite(c, out, n)) {
      fprintf(stderr, "bench_pfdsp: %s: %s n=%d: one call leaves NaN, infinity or unwritten values\n", l->name, c->name, n);
      g_failed = 1;
    } else if (!first) {
      first = l;
      memcpy(ref, out, out_bytes);
      for (size_t k = 0; c->float_out && k < floats; k++) {
        float v;
        memcpy(&v, ref + k * sizeof v, sizeof v);
        if (fabs(v) > scale) scale = fabs(v);
      }
    } else if (c->float_out) {
      double worst = 0;
      for (size_t k = 0; k < floats; k++) {
        float u, v;
        memcpy(&u, ref + k * sizeof u, sizeof u);
        memcpy(&v, (const char *)out + k * sizeof v, sizeof v);
        if (fabs((double)u - v) > worst) worst = fabs((double)u - v);
      }
      if (worst > (CHECK_TOLERANCE + CHECK_PER_SAMPLE * n) * scale) {
        fprintf(stderr, "bench_pfdsp: %s n=%d: %s and %s differ after one call by up to %.3g (largest value %.3g)\n",
                c->name, n, first->name, l->name, worst, scale);
        g_failed = 1;
      }
    } else if (memcmp(ref, out, out_bytes) != 0) {
      fprintf(stderr, "bench_pfdsp: %s n=%d: %s and %s differ after one call\n", c->name, n, first->name, l->name);
      g_failed = 1;
    }
  }
  free(ref);
}

/* One trial of case c at length n: every library that can do the case sets
 * it up afresh, and the libraries are timed against each other. They share
 * the arrays, as the engines of bench_fft do, so that each sees the same
 * memory. The input is copied in from input[] before timing, and for an
 * in-place loop again, between batches, every REFILL_CALLS calls, so that
 * its block cannot drift away from the input. */
static void run_trial(const options *o, int ci, int n, int trial, const void *input, size_t in_bytes) {
  const pfdsp_case *c = g_cases[ci];
  const size_t out_bytes = c->in_place ? 0 : (size_t)(n / c->out_div) * (size_t)c->out_bytes;
  slot slots[MAX_LIBS];
  int order[MAX_LIBS], count = 0;
  void *block[2] = {NULL, NULL}, *buf[2] = {NULL, NULL}, *dummy = NULL;
  size_t bytes[2];
  bench_snap start, a, b;
  uint64_t now;

  /* Trial 0 takes the memory as it comes, later trials shift the arrays and,
   * through a block of random size allocated first, what the libraries
   * allocate (bench_fft.c's run_trial gives the reason). */
  bytes[0] = (in_bytes + 63) & ~(size_t)63;
  bytes[1] = (out_bytes + 63) & ~(size_t)63;
  if (trial > 0) dummy = malloc(1 + (size_t)(rnd() % (bytes[0] + bytes[1] + PLACE_RANGE)));
  for (int i = 0; i < 2; i++) {
    size_t shift = trial > 0 ? 64 * (size_t)(rnd() % (PLACE_RANGE / 64)) : 0;
    if (!bytes[i]) continue;
    block[i] = bench_aligned_alloc(bytes[i] + (trial > 0 ? PLACE_RANGE : 0));
    if (!block[i]) die("out of memory");
    buf[i] = (char *)block[i] + shift;
    memset(buf[i], 0, bytes[i]);
  }

  for (int i = 0; i < g_nlibs; i++) order[i] = i;
  shuffle(order, g_nlibs);
  for (int k = 0; k < g_nlibs; k++) {
    library *l = &g_libs[order[k]];
    slot *s = &slots[count];
    const char *missing = NULL;
    int made;
    if (l->lacks[ci]) continue;
    if (c->sse && !l->sse) {
      fprintf(stderr, "bench_pfdsp: %s has no SSE mixers (have_sse_shift_mixer_impl() is 0 or missing): %s skipped\n",
              l->name, c->name);
      l->lacks[ci] = 1;
      continue;
    }
    memset(s, 0, sizeof *s);
    s->lib = order[k];
    s->inst.n = n;
    s->inst.in = buf[0];
    s->inst.out = c->in_place ? buf[0] : buf[1];
    made = c->create(l->handle, &s->inst, &missing);
    if (made < 0) die("%s: %s n=%d: out of memory", l->name, c->name, n);
    if (made > 0) {
      fprintf(stderr, "bench_pfdsp: %s: %s lacks %s: skipped\n", l->name, l->path, missing);
      l->lacks[ci] = 1;
      continue;
    }
    count++;
  }
  for (int i = 0; i < count; i++) {
    slots[i].ns = (double *)calloc((size_t)o->rounds, sizeof(double));
    slots[i].cycles = (double *)calloc((size_t)o->rounds, sizeof(double));
    slots[i].ghz = (double *)calloc((size_t)o->rounds, sizeof(double));
    slots[i].ratios = (double *)calloc((size_t)o->rounds, sizeof(double));
    if (!slots[i].ns || !slots[i].cycles || !slots[i].ghz || !slots[i].ratios) die("out of memory");
    order[i] = i;
  }

  if (count > 0) {
    int nseq = 0, *who;
    long since_refill = 0; /* calls on an in-place block since its refill */
    double *ghz;
    if (trial == 0) {
      if (c->in_place) check_outputs(c, slots, count, input, in_bytes, buf[0], in_bytes);
      else check_outputs(c, slots, count, input, in_bytes, buf[1], out_bytes);
    }
    if (in_bytes) memcpy(buf[0], input, in_bytes);
    for (int i = 0; i < count; i++) slots[i].calls = calibrate(c, &slots[i], o->batch_us * 1000.0);
    /* calibrating ran the in-place loops on the input */
    if (in_bytes) memcpy(buf[0], input, in_bytes);

    who = (int *)malloc((size_t)o->rounds * (size_t)count * sizeof(int));
    ghz = (double *)malloc((size_t)o->rounds * (size_t)count * sizeof(double));
    if (!who || !ghz) die("out of memory");
    bench_snap_begin(&start);
    now = start.ns;
    for (int round = 0; round < o->rounds; round++) {
      shuffle(order, count);
      for (int i = 0; i < count; i++) {
        slot *s = &slots[order[i]];
        if (c->in_place && in_bytes) {
          if (since_refill > 0 && since_refill + s->calls > REFILL_CALLS) {
            memcpy(buf[0], input, in_bytes);
            since_refill = 0;
          }
          since_refill += s->calls;
        }
        bench_snap_begin(&a);
        c->run(&s->inst, s->calls);
        bench_snap_end(&b);
        who[nseq] = order[i];
        ghz[nseq++] = record(s, &a, &b);
        now = b.ns;
      }
      sample_overhead();
      if (round + 1 >= MIN_ROUNDS && (double)(now - start.ns) >= o->case_seconds * 1e9) {
        int short_of_clean = 0;
        for (int i = 0; i < count && g_counted; i++) short_of_clean |= slots[i].clean < MIN_CLEAN;
        if (!short_of_clean || (double)(now - start.ns) >= CLEAN_PATIENCE * o->case_seconds * 1e9) break;
      }
    }

    if (c->float_out && !output_finite(c, c->in_place ? buf[0] : buf[1], n)) {
      fprintf(stderr, "bench_pfdsp: %s n=%d: the output holds NaN or infinity after timing\n", c->name, n);
      g_failed = 1;
    }
    clock_ratios(slots, count, who, ghz, nseq);
    free(who);
    free(ghz);
    for (int i = 0; i < count; i++) {
      add_result(&slots[i], ci, n, trial);
      c->destroy(&slots[i].inst);
      free(slots[i].ns);
      free(slots[i].cycles);
      free(slots[i].ghz);
      free(slots[i].ratios);
    }
  }
  for (int i = 0; i < 2; i++) bench_aligned_free(block[i]);
  free(dummy);
}

/* ------------------------------------------------------------------------
 * Output
 * ---------------------------------------------------------------------- */

static void write_header(FILE *f, const char *prefix, const options *o, const char *date) {
  fprintf(f, "%sdate: %s\n", prefix, date);
  bench_platform_describe(f, prefix);
  fprintf(f, "%scompiler: %s\n", prefix, BENCH_COMPILER);
  fprintf(f, "%sbench: pfdsp\n", prefix);
  fprintf(f, "%strials: %d\n", prefix, o->trials);
  fprintf(f, "%srounds: %d\n", prefix, o->rounds);
  fprintf(f, "%sbatch_us: %g\n", prefix, o->batch_us);
  fprintf(f, "%sseed: %lu\n", prefix, o->seed);
  fprintf(f, "%srate: %g\n", prefix, (double)PFDSP_RATE);
  fprintf(f, "%scic_factor: %d\n", prefix, PFDSP_CIC_FACTOR);
  for (int i = 0; i < g_nlibs; i++) {
    const library *l = &g_libs[i];
    fprintf(f, "%slib %s: %s\n", prefix, l->label, l->path);
    fprintf(f, "%ssse_mixers %s: %s\n", prefix, l->label, l->sse ? "yes" : "no");
    if (l->simd) fprintf(f, "%spfdsp_simd %s: %s\n", prefix, l->label, l->simd);
  }
}

static void write_csv(FILE *f, const options *o, const char *date) {
  fprintf(f, "# pffft-bench 1\n");
  write_header(f, "# ", o, date);
  fprintf(f, "engine,prec,xform,n,trial,pairs,batches,clean,ns,ns_median,cycles,cycles_median,instructions,mflops,ghz,clock,simd\n");
  for (int i = 0; i < g_nresults; i++) {
    const result *r = &g_results[i];
    const library *l = &g_libs[r->lib];
    fprintf(f, "%s,%s,%s,%d,%d,%d,%d,%d,%.3f,%.3f,", l->name, g_cases[r->c]->prec, g_cases[r->c]->name, r->n, r->trial,
            r->calls, r->batches, r->clean, r->ns, r->ns_median);
    if (r->cycles >= 0) fprintf(f, "%.3f,%.3f,", r->cycles, r->cycles_median);
    else fprintf(f, ",,");
    if (r->instructions >= 0) fprintf(f, "%.3f,", r->instructions);
    else fprintf(f, ",");
    fprintf(f, ","); /* mflops: not defined for these loops */
    if (r->ghz > 0) fprintf(f, "%.4f,", r->ghz);
    else fprintf(f, ",");
    if (r->clock > 0) fprintf(f, "%.4f", r->clock);
    fputc(',', f);
    for (const char *s = l->simd ? l->simd : ""; *s; s++) fputc(*s == ',' ? ';' : *s, f); /* a field */
    fprintf(f, "\n");
  }
}

static int column_width(const library *l) {
  int len = (int)strlen(l->name);
  return len < 10 ? 10 : len;
}

static void print_table_header(const pfdsp_case *c, int show, int trials) {
  printf("\n%s %s: %s per call, fastest batch", c->prec, c->name, show == SHOW_CYCLES ? "CPU cycles" : "nanoseconds");
  if (trials > 1) printf(", median of %d trials", trials);
  printf("\n%9s ", "n");
  for (int i = 0; i < g_nlibs; i++) printf("  %*s", column_width(&g_libs[i]), g_libs[i].name);
  printf("\n");
}

/* The results of one case and length, all its trials: one table row.
 * Returns 1 if a library was measured but has no value, as no batch was
 * clean. */
static int print_table_row(const result *r, int count, int show) {
  double *v = (double *)malloc((size_t)count * sizeof(double));
  int unclean = 0;
  if (!v) die("out of memory");
  printf("%9d ", r->n);
  for (int lib = 0; lib < g_nlibs; lib++) {
    int k = 0, measured = 0;
    for (int i = 0; i < count; i++) {
      double x = show == SHOW_CYCLES ? r[i].cycles : r[i].ns;
      if (r[i].lib != lib) continue;
      measured = 1;
      if (x >= 0) v[k++] = x;
    }
    if (k == 0) {
      printf("  %*s", column_width(&g_libs[lib]), measured ? "?" : "-");
      unclean |= measured;
    } else {
      double m = median(v, k);
      printf("  %*.*f", column_width(&g_libs[lib]), m < 100 ? 2 : 1, m);
    }
  }
  printf("\n");
  fflush(stdout);
  free(v);
  return unclean;
}

/* --list: the functions, their length rules, and which library lacks one */
static void list_cases(void) {
  for (int ci = 0; ci < g_ncases; ci++) {
    const pfdsp_case *c = g_cases[ci];
    void *fn;
    printf("%-34s %-4s", c->name, c->prec);
    if (c->multiple > 1) printf("  n multiple of %d", c->multiple);
    for (int i = 0; i < g_nlibs; i++) {
      if (!bench_pfdsp_sym(g_libs[i].handle, c->name, &fn)) printf("  (not in %s)", g_libs[i].name);
      else if (c->sse && !g_libs[i].sse) printf("  (no SSE in %s)", g_libs[i].name);
    }
    printf("\n");
  }
}

/* ------------------------------------------------------------------------
 * Command line
 * ---------------------------------------------------------------------- */

static void usage(FILE *f) {
  fprintf(f,
          "bench_pfdsp --lib LABEL=PATH [--lib LABEL=PATH ...] [options]\n"
          "Times the hot loops of pfdsp (pf_mixer.h, pf_carrier.h, pf_cic.h) in the\n"
          "shared libraries given, side by side; no pfdsp is built in.\n"
          "  --lib LABEL=PATH    the engine pfdsp@LABEL: a pfdsp shared library\n"
          "                      (libpfdsp.so, .dylib, pfdsp.dll), repeatable; a\n"
          "                      function the library lacks is skipped for it\n"
          "  --sizes LIST        block lengths in samples, comma separated (default\n"
          "                      " DEFAULT_SIZES "); a function whose length rule a\n"
          "                      size breaks skips that size\n"
          "  --funcs LIST        only these functions, comma separated (--list)\n"
          "  --trials T          default 1\n"
          "  --rounds R          default 100\n"
          "  --batch-us U        default 300\n"
          "  --case-seconds S    default 1.0\n"
          "  --csv FILE          write results as CSV (bench_fft's format); '-' means\n"
          "                      stdout, between #BEGIN-CSV and #END-CSV\n"
          "  --quiet             do not print the table\n"
          "  --show WHAT         table values: cycles or ns (default: cycles if counted)\n"
          "  --seed S            default: from the clock\n"
          "  --pin CPU|auto|none core selection where pinning exists (Linux, Android);\n"
          "                      default auto: the fastest core (--cpu N and --no-pin,\n"
          "                      as bench_fft, also work)\n"
          "  --list              print the functions and their length rules, and what\n"
          "                      each library given lacks, and exit\n"
          "  --help\n");
}

static int int_arg(const char *option, const char *text, int lowest, int highest) {
  char *end;
  long long v = strtoll(text, &end, 10);
  if (end == text || *end || v < lowest || v > highest) die("%s: bad value '%s'", option, text);
  return (int)v;
}

static double real_arg(const char *option, const char *text) {
  char *end;
  double v = strtod(text, &end);
  if (end == text || *end || !(v >= 0 && v < HUGE_VAL)) die("%s: bad value '%s'", option, text);
  return v;
}

static int compare_ints(const void *a, const void *b) {
  int x = *(const int *)a, y = *(const int *)b;
  return (x > y) - (x < y);
}

/* --sizes as a sorted list without duplicates */
static int expand_sizes(const options *o, int *sizes) {
  const char *list = o->sizes ? o->sizes : DEFAULT_SIZES;
  char item[32];
  int count = 0, unique = 0;
  while (next_item(&list, item, sizeof item)) {
    if (count == MAX_SIZES) die("--sizes: at most %d", MAX_SIZES);
    sizes[count++] = int_arg("--sizes", item, 1, MAX_N);
  }
  qsort(sizes, (size_t)count, sizeof *sizes, compare_ints);
  for (int i = 0; i < count; i++)
    if (unique == 0 || sizes[i] != sizes[unique - 1]) sizes[unique++] = sizes[i];
  return unique;
}

static void parse_options(int argc, char **argv, options *o) {
  memset(o, 0, sizeof *o);
  o->show = -1;
  o->trials = 1;
  o->rounds = 100;
  o->batch_us = 300;
  o->case_seconds = 1.0;
  o->pin = BENCH_PIN_AUTO;
  for (int i = 1; i < argc; i++) {
    const char *a = argv[i], *v;
    if (!strcmp(a, "--help") || !strcmp(a, "-h")) {
      usage(stdout);
      exit(0);
    }
    if (!strcmp(a, "--list")) { o->list = 1; continue; }
    if (!strcmp(a, "--quiet")) { o->quiet = 1; continue; }
    if (!strcmp(a, "--no-pin")) { o->pin = BENCH_PIN_NONE; continue; }
    if (i + 1 >= argc) die("%s: unknown option, or its value is missing (see --help)", a);
    v = argv[++i];
    if (!strcmp(a, "--sizes")) o->sizes = v;
    else if (!strcmp(a, "--funcs")) o->funcs = v;
    else if (!strcmp(a, "--lib")) {
      const char *eq = strchr(v, '=');
      size_t len = eq ? (size_t)(eq - v) : 0;
      if (len == 0 || len >= sizeof o->lib[0].label || !eq[1] || strcspn(v, ", \t@") < len)
        die("--lib: expected LABEL=PATH, LABEL 1 to 40 characters without ',', '@' or blanks; got '%s'", v);
      if (o->nlibs == MAX_LIBS) die("--lib: at most %d libraries", MAX_LIBS);
      memcpy(o->lib[o->nlibs].label, v, len);
      for (int k = 0; k < o->nlibs; k++) {
        if (!strcmp(o->lib[k].label, o->lib[o->nlibs].label)) die("--lib: the label '%s' is given twice", o->lib[k].label);
      }
      o->lib[o->nlibs++].path = eq + 1;
    } else if (!strcmp(a, "--trials")) o->trials = int_arg(a, v, 1, INT_MAX);
    else if (!strcmp(a, "--rounds")) o->rounds = int_arg(a, v, 1, INT_MAX);
    else if (!strcmp(a, "--batch-us")) o->batch_us = real_arg(a, v);
    else if (!strcmp(a, "--case-seconds")) o->case_seconds = real_arg(a, v);
    else if (!strcmp(a, "--csv")) o->csv = v;
    else if (!strcmp(a, "--show")) {
      if (!strcmp(v, "cycles")) o->show = SHOW_CYCLES;
      else if (!strcmp(v, "ns")) o->show = SHOW_NS;
      else die("%s: unknown '%s'", a, v);
    } else if (!strcmp(a, "--seed")) {
      char *end;
      o->seed = strtoul(v, &end, 10);
      if (end == v || *end) die("--seed: bad value '%s'", v);
      o->have_seed = 1;
    } else if (!strcmp(a, "--pin")) {
      if (!strcmp(v, "auto")) o->pin = BENCH_PIN_AUTO;
      else if (!strcmp(v, "none")) o->pin = BENCH_PIN_NONE;
      else o->pin = int_arg(a, v, 0, INT_MAX);
    } else if (!strcmp(a, "--cpu")) o->pin = int_arg(a, v, 0, INT_MAX);
    else die("%s: unknown option (see --help)", a);
  }
  if (o->nlibs == 0 && !o->list) die("no library: give at least one --lib LABEL=PATH (see --help)");
}

int main(int argc, char **argv) {
  static int sizes[MAX_SIZES];
  options o;
  bench_snap clock_now;
  char date[32] = "unknown";
  time_t now = time(NULL);
  struct tm *utc = gmtime(&now);
  FILE *csv = NULL;
  int nsizes, show, table, unclean = 0;
  long batches = 0, clean = 0;

  parse_options(argc, argv, &o);
  nsizes = expand_sizes(&o, sizes);
  if (utc) strftime(date, sizeof date, "%Y-%m-%dT%H:%M:%SZ", utc);
  select_cases(&o);
  load_libraries(&o);
  if (o.list) {
    list_cases();
    return 0;
  }
  if (nsizes == 0) die("no sizes to run");

  g_counted = bench_platform_init(o.pin);
  for (int i = 0; i < 1000; i++) sample_overhead();
  if (!o.have_seed) {
    bench_snap_begin(&clock_now);
    o.seed = (unsigned long)((clock_now.ns ^ (clock_now.ns >> 32) ^ ((uint64_t)now << 20)) & 0xFFFFFFFFu);
  }
  g_rng = o.seed;

  show = o.show >= 0 ? o.show : g_counted ? SHOW_CYCLES : SHOW_NS;
  if (show == SHOW_CYCLES && !g_counted) {
    fprintf(stderr, "bench_pfdsp: no cycle counter on this system: showing ns\n");
    show = SHOW_NS;
  }
  table = !o.quiet && !(o.csv && !strcmp(o.csv, "-"));
  if (o.csv && strcmp(o.csv, "-") != 0) {
    csv = fopen(o.csv, "w"); /* now, not after minutes of measuring */
    if (!csv) die("cannot write %s", o.csv);
  }
  if (table) write_header(stdout, "", &o, date);

  for (int ci = 0; ci < g_ncases; ci++) {
    const pfdsp_case *c = g_cases[ci];
    int header = 0;
    for (int i = 0; i < nsizes; i++) {
      const int n = sizes[i];
      int first = g_nresults;
      size_t in_bytes;
      void *input;
      if (n % c->multiple != 0) {
        fprintf(stderr, "bench_pfdsp: %s: n=%d is not a multiple of %d: skipped\n", c->name, n, c->multiple);
        continue;
      }
      input = make_input(c, n, &in_bytes);
      for (int trial = 0; trial < o.trials; trial++) run_trial(&o, ci, n, trial, input, in_bytes);
      free(input);
      if (g_nresults == first) continue; /* no library has the function */
      if (!table) {
        fprintf(stderr, "%s n=%d\n", c->name, n);
        continue;
      }
      if (!header) print_table_header(c, show, o.trials);
      header = 1;
      unclean |= print_table_row(&g_results[first], g_nresults - first, show);
    }
  }

  if (unclean) printf("\n? measured, but no batch was counted cleanly (all left the fast cores): see --show ns\n");
  if (o.csv && !csv) {
    printf("#BEGIN-CSV\n");
    write_csv(stdout, &o, date);
    printf("#END-CSV\n");
  } else if (csv) {
    write_csv(csv, &o, date);
    if (fclose(csv) != 0) die("cannot write %s", o.csv);
  }
  fflush(stdout);

  for (int i = 0; i < g_nresults; i++) {
    batches += g_results[i].batches;
    clean += g_results[i].clean;
  }
  if (g_counted && clean < batches)
    fprintf(stderr, "bench_pfdsp: %ld of %ld batches left the fast cores and are not in the cycle statistics\n",
            batches - clean, batches);
  if (g_nresults == 0) {
    fprintf(stderr, "bench_pfdsp: nothing was measured: no library has the selected functions at the selected sizes\n");
    return 1;
  }
  return g_failed;
}
