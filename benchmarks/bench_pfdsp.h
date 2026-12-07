/* benchmarks/bench_pfdsp.h -- internal interfaces of bench_pfdsp, the benchmark
 * of pfdsp's hot loops (the mixers, carrier generators and CIC decimators).
 *
 *   bench_pfdsp.c          the driver: command line, measurement, output
 *   bench_pfdsp_mixer.c    the cases of pf_mixer.h
 *   bench_pfdsp_carrier.c  the cases of pf_carrier.h
 *   bench_pfdsp_cic.c      the cases of pf_cic.h
 *   platform.c             clocks, cycle counters, pinning, library loading
 *
 * One file per header (in older versions each of the three defined struct
 * complexf_s, so that no two could be included together). No pfdsp is
 * linked in: every function comes from a library given with --lib, through
 * bench_pfdsp_sym(), and its state is made by that library's own init
 * functions.
 */
#ifndef PFFFT_BENCH_PFDSP_H
#define PFFFT_BENCH_PFDSP_H

#include <stddef.h>

/* the frequency of every mixer and oscillator, in cycles per sample, and of
 * the CIC decimators' mixer */
#define PFDSP_RATE 0.0123f
#define PFDSP_CIC_FACTOR 16 /* decimation of the CIC cases */

/* what the input elements of a case are, for the random data */
enum { PFDSP_IN_NONE, PFDSP_IN_F32, PFDSP_IN_S16, PFDSP_IN_U8 };

/* One case set up with one library for blocks of n samples. */
typedef struct pfdsp_inst {
  void *priv; /* private to the case: the library's functions and the state */
  void *in;   /* what a call reads, NULL if it reads nothing */
  void *out;  /* what a call writes; equals in for a loop that works in place */
  int n;      /* block length in samples (complex samples for complex data) */
} pfdsp_inst;

/* One hot loop of pfdsp. */
typedef struct pfdsp_case {
  const char *name;  /* the function timed; the xform column of the CSV */
  const char *prec;  /* the element type: f32, s16, cs16 or cu8 */
  int in_type;       /* PFDSP_IN_*: the input elements */
  int in_per_sample; /* input elements per sample: 2 for complex, 1 for real */
  int in_place;      /* the output overwrites the input */
  int out_bytes;     /* bytes per output sample, if not in place */
  int out_div;       /* input samples per output sample (decimation), else 1 */
  int float_out;     /* the output is floats: checked to be finite */
  int multiple;      /* n must be a multiple of this */
  int sse;           /* needs have_sse_shift_mixer_impl() != 0: it is an
                        assert(0) stub otherwise */
  /* Sets inst->priv up with library lib for blocks of inst->n samples.
   * Returns 0; 1 if lib lacks a function, with its name in *missing; -1 if
   * out of memory. */
  int (*create)(void *lib, pfdsp_inst *inst, const char **missing);
  /* Calls the function `calls` times on the same block. The timed code: no
   * allocation, no checks. A stateful loop's state advances from call to
   * call, as in a stream. */
  void (*run)(pfdsp_inst *inst, int calls);
  void (*destroy)(pfdsp_inst *inst);
} pfdsp_case;

/* The cases of each header: sets *list and returns how many. */
int bench_pfdsp_mixer_cases(const pfdsp_case **list);
int bench_pfdsp_carrier_cases(const pfdsp_case **list);
int bench_pfdsp_cic_cases(const pfdsp_case **list);

/* Sets *fn, a function pointer of any type, to the function symbol of lib,
 * or to NULL if lib lacks it; returns whether it has it. In bench_pfdsp.c. */
int bench_pfdsp_sym(void *lib, const char *symbol, void *fn);

/* bench_aligned_alloc() of platform.c, zero-filled; NULL if out of memory.
 * bench_aligned_free() frees it. */
void *bench_pfdsp_alloc(size_t bytes);

#endif /* PFFFT_BENCH_PFDSP_H */
