/* stackuse LIB PREFIX: the stack that the exported functions of a pffft library use, in bytes.
   PREFIX: pffft (float) or pffftd (double). Prints lines "function,transform,n,bytes".
   Each call runs in a thread with a painted stack. The painted bytes that changed tell the depth. The depth of a thread
   that calls an empty function is subtracted. */
#include <dlfcn.h>
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>

#define STACK ((size_t) 24 << 20) /* the largest work array for n = 2^20 has 16 MiB */
#define PAINT 0xA5

typedef void *(*new_fn)(int, int);
typedef void (*destroy_fn)(void *);
typedef void (*transform_fn)(const void *, const void *, void *, void *, int);
typedef void (*reorder_fn)(const void *, const void *, void *, int);
typedef void (*conv_f)(const void *, const void *, const void *, void *, float);
typedef void (*conv_d)(const void *, const void *, const void *, void *, double);
typedef void *(*malloc_fn)(size_t);
typedef int (*size_fn)(int, int);

static struct {
  new_fn make;
  destroy_fn destroy;
  transform_fn unordered, ordered;
  reorder_fn reorder;
  conv_f accumulate_f, scale_f;
  conv_d accumulate_d, scale_d;
  void *setup, *in, *out, *work;
  int what, n, transform, is_double;
} g;

static void call(void) {
  switch (g.what) {
    case 1: g.destroy(g.make(g.n, g.transform)); break;
    case 2: g.ordered(g.setup, g.in, g.out, g.work, 0); break;
    case 3: g.ordered(g.setup, g.in, g.out, g.work, 1); break;
    case 4: g.unordered(g.setup, g.in, g.out, g.work, 0); break;
    case 5: g.unordered(g.setup, g.in, g.out, g.work, 1); break;
    case 6: g.ordered(g.setup, g.in, g.out, NULL, 0); break;
    case 7: g.ordered(g.setup, g.in, g.out, NULL, 1); break;
    case 8: g.ordered(g.setup, g.out, g.out, g.work, 0); break;
    case 9: g.reorder(g.setup, g.in, g.out, 0); break;
    case 10: g.reorder(g.setup, g.in, g.out, 1); break;
    case 11: if (g.is_double) g.accumulate_d(g.setup, g.in, g.in, g.out, 1.0); else g.accumulate_f(g.setup, g.in, g.in, g.out, 1.0f); break;
    case 12: if (g.is_double) g.scale_d(g.setup, g.in, g.in, g.out, 1.0); else g.scale_f(g.setup, g.in, g.in, g.out, 1.0f); break;
    default: break;
  }
}
static const char *const names[] = {"", "new_setup + destroy", "ordered forward", "ordered backward", "unordered forward",
  "unordered backward", "ordered forward, work = NULL", "ordered backward, work = NULL", "ordered forward, in place",
  "zreorder forward", "zreorder backward", "zconvolve_accumulate", "zconvolve_scale"};

/* The start and the end of a thread use the stack too, on Linux more than the functions. So the call begins GAP bytes
   deeper. */
#define GAP 65536
static void *body(void *p) {
  volatile char gap[GAP];
  gap[0] = 0;
  call();
  gap[1] = 0;
  return p;
}

static size_t depth(unsigned char *stack, int what) {
  pthread_attr_t attr;
  pthread_t thread;
  size_t i = 0;
  g.what = what;
  memset(stack, PAINT, STACK);
  pthread_attr_init(&attr);
  if (pthread_attr_setstack(&attr, stack, STACK) || pthread_create(&thread, &attr, body, NULL)) {
    fprintf(stderr, "stackuse: no thread\n");
    exit(1);
  }
  pthread_join(thread, NULL);
  while (i < STACK && stack[i] == PAINT) i++;
  return STACK - i;
}

/* malloc and the dynamic linker sometimes do more work and use more stack, so the smallest of a few runs counts */
static size_t least(unsigned char *stack, int what) {
  size_t best = depth(stack, what);
  int i;
  for (i = 0; i < 4; i++) {
    size_t d = depth(stack, what);
    if (d < best) best = d;
  }
  return best;
}

static void *find(void *lib, const char *prefix, const char *name) {
  char full[100];
  void *p;
  snprintf(full, sizeof full, "%s_%s", prefix, name);
  p = dlsym(lib, full);
  if (!p) { fprintf(stderr, "stackuse: no %s\n", full); exit(1); }
  return p;
}

int main(int argc, char **argv) {
  static const int sizes[] = {32, 96, 160, 1024, 16384, 1 << 20};
  unsigned char *stack;
  size_t k, empty;
  void *lib;
  malloc_fn get;
  int what;
  if (argc != 3 || !(lib = dlopen(argv[1], RTLD_NOW | RTLD_LOCAL))) {
    fprintf(stderr, "usage: stackuse LIB PREFIX (%s)\n", argc == 3 ? dlerror() : "");
    return 1;
  }
  g.is_double = !strcmp(argv[2], "pffftd");
  g.make = (new_fn) find(lib, argv[2], "new_setup");
  g.destroy = (destroy_fn) find(lib, argv[2], "destroy_setup");
  g.unordered = (transform_fn) find(lib, argv[2], "transform");
  g.ordered = (transform_fn) find(lib, argv[2], "transform_ordered");
  g.reorder = (reorder_fn) find(lib, argv[2], "zreorder");
  g.accumulate_f = (conv_f) find(lib, argv[2], "zconvolve_accumulate");
  g.scale_f = (conv_f) find(lib, argv[2], "zconvolve_scale");
  g.accumulate_d = (conv_d) g.accumulate_f;
  g.scale_d = (conv_d) g.scale_f;
  get = (malloc_fn) find(lib, argv[2], "aligned_malloc");
  stack = (unsigned char *) mmap(NULL, STACK, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANON, -1, 0);
  if (stack == (unsigned char *) MAP_FAILED) return 1;
  for (k = 0; k < sizeof sizes / sizeof *sizes; k++) {
    for (g.transform = 0; g.transform < 2; g.transform++) { /* PFFFT_REAL, PFFFT_COMPLEX */
      size_t bytes;
      g.n = sizes[k];
      bytes = (size_t) g.n * 2 * (g.is_double ? 8 : 4);
      g.setup = g.make(g.n, g.transform);
      if (!g.setup) continue;
      g.in = get(bytes);
      g.out = get(bytes);
      g.work = get(bytes);
      memset(g.in, 0, bytes);
      memset(g.out, 0, bytes);
      memset(g.work, 0, bytes);
      for (what = 1; what < (int) (sizeof names / sizeof *names); what++) {
        empty = least(stack, 0);
        printf("\"%s\",%s,%d,%ld\n", names[what], g.transform ? "cplx" : "real", g.n, (long) least(stack, what) - (long) empty);
      }
      g.destroy(g.setup);
      /* the arrays stay allocated: the program is short */
    }
  }
  return 0;
}
