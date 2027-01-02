/* benchmarks/bench.h -- internal interfaces of bench_fft, the pffft FFT
 * benchmark.
 *
 * Three translation units share this header:
 *
 *   bench_fft.c  the driver: command line, measurement loop, statistics, output
 *   platform.c   everything that depends on the operating system: clocks, CPU
 *                cycle counters, core selection, shared-library loading
 *   engines.c    one adapter per FFT library; compiled once per precision
 *
 * How a measurement works is described in benchmarks/README.md.
 */
#ifndef PFFFT_BENCH_H
#define PFFFT_BENCH_H

#include <stddef.h>
#include <stdint.h>
#include <stdio.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------------
 * platform.c
 * ---------------------------------------------------------------------- */

#define BENCH_MAX_EVENTS 4 /* --events: hardware events besides cycles and instructions */

/* A reading of the clocks of the calling thread. Only differences between
 * two readings are meaningful. */
typedef struct bench_snap {
  uint64_t ns;           /* monotonic wall clock, nanoseconds */
  uint64_t cycles;       /* CPU cycles spent on the preferred kind of core */
  uint64_t stray_cycles; /* CPU cycles spent on any other kind of core */
  uint64_t instructions; /* instructions retired */
  uint64_t events[BENCH_MAX_EVENTS]; /* those of bench_platform_events() */
} bench_snap;

/* pin_cpu argument of bench_platform_init() */
#define BENCH_PIN_AUTO (-1) /* choose the fastest core where pinning is possible */
#define BENCH_PIN_NONE (-2) /* do not pin the thread to a core */

/* More hardware events to count with the cycles (Linux perf_event only), from a
 * comma-separated list of up to BENCH_MAX_EVENTS. An event is one of perf's
 * generic names (branches, branch-misses, stalled-cycles-frontend,
 * L1-icache-load-misses, iTLB-load-misses, ...), an event of the core's PMU in
 * /sys/bus/event_source/devices/<pmu>/events (stall_frontend, or with the PMU:
 * armv8_pmuv3_0/stall_frontend/), a PMU's fields (cpu/event=0x79,umask=0x08/:
 * its format/ directory says where they go) or a raw code (r1a8). Call before
 * bench_platform_init(), which opens them: one that cannot be opened is left
 * out with a message, and if the PMU cannot count them all together, none is
 * counted. Returns 0, or -1 with the reason in err. */
int bench_platform_events(const char *list, char *err, size_t errlen);
int bench_event_count(void);
const char *bench_event_name(int i);
int bench_event_counted(int i); /* after bench_platform_init(): could event i be opened? */

/* Prepare the calling thread for measuring: steer it to the fastest cores and
 * open the CPU cycle counter. Returns 1 if cycles are counted, 0 if only the
 * wall clock is available. Call once, from the thread that measures. */
int bench_platform_init(int pin_cpu);

/* Read the clocks. bench_snap_begin() goes immediately before the timed code
 * and bench_snap_end() immediately after it; the two differ only in the order
 * in which they read, so that the cycle window is as tight as possible.
 * Without a cycle counter the cycle and instruction fields stay 0. */
void bench_snap_begin(bench_snap *s);
void bench_snap_end(bench_snap *s);

/* Write "<prefix>key: value\n" lines that describe the machine: os, arch, cpu,
 * counter, pinned_cpu, l1d_bytes, l2_bytes, l3_bytes (those that are known). */
void bench_platform_describe(FILE *f, const char *prefix);

/* Memory aligned to 64 bytes. */
void *bench_aligned_alloc(size_t bytes);
void bench_aligned_free(void *p);

/* Shared libraries. bench_dl_open() returns NULL on failure and explains why
 * in err. The library's symbols stay private to the returned handle. */
void *bench_dl_open(const char *path, char *err, size_t errlen);
void *bench_dl_sym(void *lib, const char *symbol);

/* ------------------------------------------------------------------------
 * engines.c
 * ---------------------------------------------------------------------- */

/* The work arrays of one case (precision, transform kind, size). All engines
 * of the case share them, so every engine sees the same memory. They hold
 * zeros while timing: a transform of zeros stays zero, which keeps in-place
 * engines from overflowing and lets the engines share the arrays. */
typedef struct bench_bufs {
  void *buf[4];  /* each 64-byte aligned */
  size_t bytes;  /* size of each array: room for at least 2*n + 64 scalars */
} bench_bufs;

/* One engine set up for one case. */
typedef struct bench_instance {
  void *state;  /* private to the engine */
  void *in;     /* where a pair reads its input: one of bench_bufs.buf[] */
  void *out;    /* where a pair leaves its result; equals in for in-place */
  size_t len;   /* scalars of signal in in and out: n if real, 2*n if complex */
  double gain;  /* after one pair, out[i] == gain * (in[i] before the pair) */
  const char *variant; /* pffft engines: the SIMD variant the setup runs, or NULL */
} bench_instance;

/* An FFT library, or one way of calling it. A "pair" is one forward transform
 * followed by one backward transform of its result. */
typedef struct bench_engine bench_engine;
struct bench_engine {
  char name[56]; /* "pffft", "fftw-est", "pffft@master", "pffft-ip@master", ... */

  /* Set up for n >= 1 points (n real samples, or n complex samples if cplx).
   * Returns 0 on success and nonzero if the engine cannot do this case; it
   * then leaves nothing allocated. Negative: an error that ends the run (a
   * pffft engine whose tune forces a SIMD variant got no setup). May scribble on the arrays: the driver
   * zero-fills them again before timing. */
  int (*create)(const bench_engine *e, int n, int cplx, const bench_bufs *bufs,
                bench_instance *inst);

  /* Run `pairs` pairs. This is the timed code: no allocation, no checks. */
  void (*run)(const bench_instance *inst, int pairs);

  void (*destroy)(bench_instance *inst);

  void *lib;   /* engines from --lib: the loaded library; NULL for built-ins */
  int variant; /* private to the engine */
  int on_request; /* runs only when --engines names it, not by default */
  /* pffft engines: changes to the library's default tuning (--tune), or
   * NULL; ignored by a library from before the tuning */
  const struct bench_tune *tune;
};

#define BENCH_MAX_ENGINES 128

/* The engines compiled into this program, for one precision. Appends at most
 * `max` entries to list and returns how many. Which of the two functions
 * exist is announced by BENCH_HAVE_F32 and BENCH_HAVE_F64, set by the build. */
int bench_engines_f32(bench_engine *list, int max);
int bench_engines_f64(bench_engine *list, int max);

/* The engine "pffft@<label>" of a pffft shared library. Returns how many were
 * appended: 1, 0 if the library was built without this precision, -1 on error
 * with the reason in err. */
int bench_lib_engines_f32(const char *label, const char *path,
                          bench_engine *list, int max, char *err, size_t errlen);
int bench_lib_engines_f64(const char *label, const char *path,
                          bench_engine *list, int max, char *err, size_t errlen);

/* ------------------------------------------------------------------------
 * accuracy.c: bench_fft --accuracy
 * ---------------------------------------------------------------------- */

/* pffft_tuning_t of pffft.h, spelled out: the harness calls libraries of
 * any revision through pointers (engines.c, accuracy.c), and a library reads
 * only the fields within size, which it sets in its default tuning. Some
 * revisions have four more fields: see bench_lib_tuning. */
typedef struct bench_tuning {
  size_t size, split_max_real, split_max_complex, prefetch_min_real, prefetch_min_complex, radix6_max;
  int variant; /* 0: the best variant the CPU runs, k >= 1: the k-th built in */
  int reserved;
  size_t whole_lines_min_real, whole_lines_min_complex;
  size_t split_level_sweeps_min_real, split_level_sweeps_min_complex;
  size_t wide_ri_min_complex, wide_ri4_max_complex, wide_ri6_max_complex, wide_ri8_max_complex;
  size_t eight_lanes_max_complex, split_radix8_min_complex;
} bench_tuning;

/* Room for the pffft_tuning_t of a library of any revision. Some revisions of
 * December 2026 and January 2027 have four fields that the others lack, before
 * wide_ri_min_complex: the thresholds of kernels with two rows per 256-bit
 * register (wide_rows_min_real, _complex, wide_rows_max_real, _complex). These
 * two functions convert the tunings. bench_tuning_from_lib() leaves the four
 * fields out, also from size. bench_tuning_to_lib() needs a lib with the
 * default tuning of the library, and keeps its size and the four fields. */
#define BENCH_ROWS_FIELDS 4
typedef union bench_lib_tuning {
  unsigned char bytes[sizeof(bench_tuning) + BENCH_ROWS_FIELDS * sizeof(size_t)];
  bench_tuning align;
} bench_lib_tuning;
void bench_tuning_from_lib(const bench_lib_tuning *lib, bench_tuning *t);
void bench_tuning_to_lib(const bench_tuning *t, bench_lib_tuning *lib);

/* whether a library's tuning, as its default_tuning() reported it, has variant */
#define BENCH_TUNING_HAS_VARIANT(t) ((t)->size >= offsetof(bench_tuning, variant) + sizeof(int))

/* Changes to the default tuning of a library: the fields whose BENCH_TUNE_
 * bit is in set take the value in tuning. */
typedef struct bench_tune {
  unsigned set;
  bench_tuning tuning;
} bench_tune;
#define BENCH_TUNE_NEVER ((size_t)-1)
#define BENCH_TUNE_SPLIT_REAL    1u
#define BENCH_TUNE_SPLIT_COMPLEX 2u
#define BENCH_TUNE_PREFETCH_REAL    4u
#define BENCH_TUNE_RADIX6_MAX       8u
#define BENCH_TUNE_PREFETCH_COMPLEX 16u
#define BENCH_TUNE_VARIANT          32u
#define BENCH_TUNE_WHOLE_LINES_REAL 64u
#define BENCH_TUNE_WHOLE_LINES_COMPLEX 128u
#define BENCH_TUNE_LEVEL_SWEEPS_REAL 256u
#define BENCH_TUNE_LEVEL_SWEEPS_COMPLEX 512u
#define BENCH_TUNE_RI_MIN           16384u
#define BENCH_TUNE_RI4_MAX          32768u
#define BENCH_TUNE_RI6_MAX          65536u
#define BENCH_TUNE_RI8_MAX          131072u
#define BENCH_TUNE_EIGHT_LANES      262144u
#define BENCH_TUNE_SPLIT_RADIX8     524288u

/* the SIMD variant that tune forces: k >= 1, or 0 (none: the default) */
#define BENCH_TUNE_FORCED_VARIANT(tune) ((tune) && ((tune)->set & BENCH_TUNE_VARIANT) ? (tune)->tuning.variant : 0)

/* t with the changes of tune (NULL: none) */
void bench_tune_apply(const bench_tune *tune, bench_tuning *t);

/* Parses a --tune spec into tune: comma-separated KEY=VALUE, KEY one of
 * split (both kinds), split_real, split_complex, prefetch (both kinds),
 * prefetch_real, prefetch_complex, whole_lines (both kinds), whole_lines_real,
 * whole_lines_complex, ri_min, ri_max (all three), ri4_max, ri6_max, ri8_max
 * (wide_ri_min_complex, wide_ri*_max_complex), eight (eight_lanes_max_complex),
 * radix8 (split_radix8_min_complex) and radix6 (radix6_max), VALUE bytes with
 * an optional suffix k or m (KiB, MiB), or never; level_sweeps (both kinds), level_sweeps_real and level_sweeps_complex
 * (split_level_sweeps_min_*), VALUE a number of blocks, or never; or variant, VALUE a variant
 * number (decimal, 0 the default).
 * Returns 0, or -1 with the reason in err. */
int bench_tune_parse(const char *spec, bench_tune *tune, char *err, size_t errlen);

/* "split_real=...,split_complex=...,prefetch_real=...,prefetch_complex=...,radix6=...,
 * whole_lines_real=...,whole_lines_complex=...,level_sweeps_real=...,level_sweeps_complex=...,
 * ri_min=...,ri4_max=...,ri6_max=...,ri8_max=...,eight=...,radix8=..." of t, the
 * fields within t->size; values in bytes (level_sweeps: blocks), or never */
void bench_tuning_format(const bench_tuning *t, char *buf, size_t n);

/* The default tuning of a pffft (lib from bench_dl_open(), or NULL for the
 * one linked in) in a precision: 1, or 0 if it has none (a revision from
 * before the tuning, or not that precision). */
int bench_default_tuning(void *lib, int f64, bench_tuning *t);

/* Whether a pffft (lib, or NULL for the one linked in) in a precision can
 * run the SIMD variant that tune forces (BENCH_TUNE_FORCED_VARIANT; none: yes).
 * It must have the tuning with the field variant and the variants API, have
 * variant k, and a setup made with it must run it on this CPU. Returns 0, or
 * with the reason in err -2 if this CPU cannot run it, else -1. Never times anything: called before a run, so
 * that a library that would ignore the field cannot be timed as variant k. */
int bench_variant_check(void *lib, int f64, const bench_tune *tune, char *err, size_t errlen);

/* The SIMD variant that a setup of a pffft (lib, or NULL for the one linked
 * in) runs: its variant_in_use(), or for a revision without it the one
 * backend it has (simd_arch()); NULL if it has neither. */
const char *bench_variant_in_use(void *lib, int f64, const void *setup);

/* The SIMD variants of a pffft in a precision for the CSV header and --list:
 * "1=SSE1 2=SSE1/x86_64_v3; default=SSE1/x86_64_v3" (its variants by number, and the one
 * its new_setup() takes on this CPU), "SSE1 (no variants)" for a revision
 * without them; 1, or 0 if it says neither (or lacks the precision). */
int bench_variant_describe(void *lib, int f64, char *buf, size_t n);

/* pffft_cpu_describe() of a pffft (lib, or NULL for the one linked in):
 * 1, or 0 if it has none */
int bench_cpu_describe(void *lib, char *buf, int len);

/* A pffft to check: lib is a library from bench_dl_open(), or NULL for the
 * pffft linked into this program. With tune, its setups are made by
 * new_setup_tuned() from its default tuning with these changes; a library
 * without new_setup_tuned() (from before it) ignores tune. */
typedef struct bench_accuracy_lib {
  const char *label;
  void *lib;
  const bench_tune *tune;
} bench_accuracy_lib;

/* The column line of the CSV that bench_accuracy() writes. */
void bench_accuracy_columns(FILE *csv);

/* Measures every library at every case selected by prec[2] (f32, f64),
 * xform[2] (real, cplx) and sizes, with inputs derived from seed that make
 * at least seeds * 4096 points per case; writes a CSV row per library and
 * case to csv (if not NULL) and the failures to stderr. With bits_only, no
 * errors against the exact transform: only the checks and the hashes.
 * Returns the number of failed checks, or nonzero if nothing could be
 * measured. accuracy.c describes the measures. */
int bench_accuracy(FILE *csv, const bench_accuracy_lib *libs, int nlibs, const int *sizes, int nsizes,
                   const int *prec, const int *xform, int seeds, unsigned long seed, int bits_only);

/* Set by --fftw-measure-max: the largest size that the "fftw-meas" engine
 * plans with FFTW_MEASURE; above it the engine reports the case as
 * unsupported. Defined in bench_fft.c. */
extern int bench_fftw_measure_max;

#ifdef __cplusplus
}
#endif

#endif /* PFFFT_BENCH_H */
