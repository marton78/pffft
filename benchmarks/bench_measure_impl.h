/* benchmarks/bench_measure_impl.h -- the measuring code of bench_fft and
 * bench_pfdsp: the clock overhead, batch sizes, the record of each batch,
 * the clocks of the competitors relative to each other, and the cost per
 * run that their batches give; with the helpers they share (random order,
 * median, the command line's lists and numbers).
 *
 * Each driver includes it once, after its own types: the code is static in
 * each, and written against the fields that both drivers' types have. The
 * includer defines first:
 *
 *   BENCH_PROGRAM      its name, for messages ("bench_fft")
 *   slot               one competitor during one trial: the run count of a
 *                      batch is the driver's own, and these fields are this
 *                      file's: ns, cycles, ghz, ratios (arrays of one entry
 *                      per round), batches, clean, nratios, best_cycles,
 *                      best_instructions, best_events[BENCH_MAX_EVENTS], clock
 *   result             one line of the CSV, with the fields ns, ns_median,
 *                      cycles, cycles_median, instructions, ghz, clock
 *   BENCH_RUN(s, k)    runs slot s k times (pairs of transforms, calls)
 *
 * and includes bench.h, <limits.h>, <math.h>, <stdarg.h>, <stdlib.h> and
 * <string.h>. benchmarks/README.md describes the method. */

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

#define MAX_RUNS (1 << 24) /* in one batch */
#define MIN_ROUNDS 10      /* --case-seconds never ends a trial before this */
/* nor before every competitor has this many clean batches, unless the trial
 * has taken CLEAN_PATIENCE times --case-seconds: a batch of a large n takes
 * tens of ms, and on Apple systems, which cannot pin, all 10 of them could
 * touch an efficiency core, leaving no cycle count */
#define MIN_CLEAN 3
#define CLEAN_PATIENCE 5
#define PLACE_RANGE 16384 /* later trials shift each array by less than this */
/* A competitor whose batches ran at a clock this much below that of the
 * batches around them slowed the clock itself, and its cycles are charged for
 * it (see set_costs). Others stay within 0.5%. */
#define CLOCK_SLACK 0.02

static int g_counted; /* is there a cycle counter? */
static int g_failed;  /* a check failed */
static uint64_t g_rng;
static struct {
  uint64_t ns, cycles, instructions, events[BENCH_MAX_EVENTS];
  int known;
} g_overhead; /* cost of an empty bench_snap_begin/end pair: the smallest seen */

static void die(const char *fmt, ...) {
  va_list ap;
  va_start(ap, fmt);
  fprintf(stderr, BENCH_PROGRAM ": ");
  vfprintf(stderr, fmt, ap);
  fprintf(stderr, "\n");
  va_end(ap);
  exit(2);
}

/* splitmix64: the C library's rand() differs between systems, and a --seed
 * should give the same order and placement everywhere. */
static uint64_t rnd(void) {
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

static int compare_ints(const void *a, const void *b) {
  int x = *(const int *)a, y = *(const int *)b;
  return (x > y) - (x < y);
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

/* A reading with the cost of taking it removed. The overhead is the smallest
 * one seen, so a real batch costs more than that; where one does not (a
 * coarse clock) the result still has to stay above zero, or the minimum over
 * the batches would be meaningless. */
static double net(double gross, uint64_t overhead) {
  if (gross > (double)overhead) return gross - (double)overhead;
  return gross > 0 ? 0.5 * gross : 0.5;
}

/* One empty begin/end pair. With a counter only pairs on the fast cores
 * count: a program starts out on a slow core, where the pair takes longer and
 * its cycles are not in the count. That is also why sampling goes on during
 * the rounds instead of ending at start-up. */
static void sample_overhead(void) {
  bench_snap a, b;
  bench_snap_begin(&a);
  bench_snap_end(&b);
  if (g_counted && (b.stray_cycles != a.stray_cycles || b.cycles == a.cycles)) return;
  if (!g_overhead.known || b.ns - a.ns < g_overhead.ns) g_overhead.ns = b.ns - a.ns;
  if (!g_overhead.known || b.cycles - a.cycles < g_overhead.cycles) g_overhead.cycles = b.cycles - a.cycles;
  if (!g_overhead.known || b.instructions - a.instructions < g_overhead.instructions)
    g_overhead.instructions = b.instructions - a.instructions;
  for (int i = 0; i < bench_event_count(); i++) {
    if (!g_overhead.known || b.events[i] - a.events[i] < g_overhead.events[i]) g_overhead.events[i] = b.events[i] - a.events[i];
  }
  g_overhead.known = 1;
}

/* The number of runs that fill a batch of target_ns. Every step is judged by
 * the fastest of three attempts, so that a slow first call (cold caches, lazy
 * binding) cannot settle for a batch that is far too short. For the same
 * reason attempts that strayed to a slow core are repeated, within limits. */
static int calibrate(slot *s, double target_ns) {
  int runs = 1;
  double best, want;
  for (;;) {
    double fastest = 0;
    int good = 0;
    best = 0;
    for (int tries = 0; tries < 6 && good < 3; tries++) {
      bench_snap a, b;
      double ns;
      bench_snap_begin(&a);
      BENCH_RUN(s, runs);
      bench_snap_end(&b);
      ns = net((double)(b.ns - a.ns), g_overhead.ns);
      if (tries == 0 || ns < fastest) fastest = ns;
      if (b.stray_cycles != a.stray_cycles) continue;
      if (good++ == 0 || ns < best) best = ns;
    }
    if (!good) best = fastest;
    /* long enough to be measured well: the rest is proportion */
    if (8 * best >= target_ns || runs >= MAX_RUNS) break;
    runs *= 4;
  }
  want = floor(runs * target_ns / best + 0.5);
  return want < 1 ? 1 : want > MAX_RUNS ? MAX_RUNS : (int)want;
}

/* The arrays of a slot for the batches of up to rounds rounds; and freed. */
static void alloc_batches(slot *s, int rounds) {
  s->ns = (double *)calloc((size_t)rounds, sizeof(double)); /* checks the product */
  s->cycles = (double *)calloc((size_t)rounds, sizeof(double));
  s->ghz = (double *)calloc((size_t)rounds, sizeof(double));
  s->ratios = (double *)calloc((size_t)rounds, sizeof(double));
  if (!s->ns || !s->cycles || !s->ghz || !s->ratios) die("out of memory");
}

static void free_batches(slot *s) {
  free(s->ns);
  free(s->cycles);
  free(s->ghz);
  free(s->ratios);
}

/* Returns the clock of the batch in cycles per nanosecond, 0 if it is not
 * clean. */
static double record(slot *s, const bench_snap *a, const bench_snap *b) {
  s->ns[s->batches++] = (double)(b->ns - a->ns);
  /* Clean: no cycles on another kind of core, which would be missing from the
   * count. A counter that stood still did not count this batch at all. */
  if (g_counted && b->stray_cycles == a->stray_cycles && b->cycles != a->cycles && b->ns > a->ns) {
    double cycles = (double)(b->cycles - a->cycles);
    if (s->clean == 0 || cycles < s->best_cycles) {
      s->best_cycles = cycles;
      s->best_instructions = (double)(b->instructions - a->instructions);
      for (int i = 0; i < bench_event_count(); i++) s->best_events[i] = (double)(b->events[i] - a->events[i]);
    }
    s->ghz[s->clean] = cycles / (double)(b->ns - a->ns);
    s->cycles[s->clean] = cycles;
    return s->ghz[s->clean++];
  }
  return 0;
}

/* The clock of each competitor relative to the others': the median over its
 * clean batches of the batch's clock over the faster of the nearest clean
 * batches of others before and after it. Neighbours, so that the system
 * changing the clock during a trial does not count; the faster one, because
 * the clock recovers only some 40 us after AMX work, slowing the batch that
 * follows. who[] and ghz[] are the slot and record() of each batch in turn. */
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

/* The costs of one run (per: 1 / the runs in a batch) from the batches of a
 * slot; -1 where they were not measured.
 *
 * Cycles do not count a clock that the competitor itself slows: on Apple
 * chips the clock drops by 10-25% while the AMX matrix unit works (vDSP uses
 * it for f32 FFTs from n=256 or 512 on an M2), much as AVX-512 slows Intel
 * cores. The competitors take turns batch by batch, so a clock that differs
 * between them is their own doing, not the system's. One that runs at a lower
 * clock than the others is charged its cycles at theirs, which makes it
 * compare by time. */
static void set_costs(result *r, const slot *s, double per) {
  r->ns_median = net(median(s->ns, s->batches), g_overhead.ns) * per;
  r->ns = net(s->ns[0], g_overhead.ns) * per;
  r->cycles = r->cycles_median = r->instructions = r->ghz = r->clock = -1;
  if (s->clean > 0) {
    double charge = 1;
    r->ghz = median(s->ghz, s->clean);
    if (s->clock > 0) {
      r->clock = s->clock;
      if (s->clock < 1 - CLOCK_SLACK) charge = 1 / s->clock;
    }
    r->cycles_median = net(median(s->cycles, s->clean), g_overhead.cycles) * per * charge;
    r->cycles = net(s->best_cycles, g_overhead.cycles) * per * charge;
    if (s->best_instructions > 0) /* 0: the system counts cycles only */
      r->instructions = net(s->best_instructions, g_overhead.instructions) * per;
  }
}
