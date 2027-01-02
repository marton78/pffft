/* Copyright (c) 2013 Julien Pommier
   Copyright (c) 2020 Hayati Ayguen
   Copyright (c) 2020 Dario Mambro
   Copyright (c) 2004 the University Corporation for Atmospheric Research ("UCAR")
   Based on FFTPACK v4 by Dr Paul Swarztrauber of NCAR (1985)
   SPDX-License-Identifier: NCL */

/**
@file
@brief The functions that both precisions share: aligned memory, powers of two, and the CPU with its
thresholds.

The build compiles this file once, also if it compiles the transforms several times for runtime
dispatch. The functions here use no SIMD instructions and call no transform. Most public ones have a
name with `pffft_` and one with `pffftd_`, which do the same.

The larger part of the file is about the CPU. `cpu_get()` finds out which CPU runs the program, and
how large its caches are. How it does this depends on the operating system and the architecture, so
`cpu_detect()` has one version for each. `cpu_row()` looks for the CPU in the table in
`pffft_tuning.h`. Three functions use the result:

- `pffft_priv_cpu_tuning()` gives the thresholds for this CPU to `fft/api.hpp`.
- `pffft_cpu_describe()` tells the user what was found.
- `pffft_priv_cpu_features()` gives the instruction sets of the CPU to the code of the runtime
  dispatch.
*/

#include "pffft_config.h"

#include "pffft.h"
#include "pffft_double.h"

#include <stdint.h>
#include <stdlib.h>

/* ---- Aligned memory ---- */

/** The alignment of the memory, in bytes: a cache line. No SIMD backend needs more. */
#define MALLOC_V4SF_ALIGNMENT 64

/** How many bytes more than the caller wants `Valigned_malloc()` allocates: enough to move the
    address to the next aligned one, and to store a pointer below it. */
#define EXTRA_BYTES_FOR_ALIGNMENT_AND_A_POINTER (MALLOC_V4SF_ALIGNMENT - 1 + sizeof(void*))

/**
Allocates memory that is aligned to a cache line.

The address from malloc() is stored directly below the aligned one, where `Valigned_free()` finds
it.

@param nb_bytes  the number of bytes
@returns the aligned address, or a null pointer if there is not enough memory
*/
static void * Valigned_malloc(size_t nb_bytes) {
  void *p, *p0;
  if (nb_bytes > SIZE_MAX - EXTRA_BYTES_FOR_ALIGNMENT_AND_A_POINTER) return (void *) 0;
  p0 = malloc(nb_bytes + EXTRA_BYTES_FOR_ALIGNMENT_AND_A_POINTER);
  if (!p0) return (void *) 0;
  p = (void *) (((uintptr_t) p0 + EXTRA_BYTES_FOR_ALIGNMENT_AND_A_POINTER) & (~((uintptr_t) (MALLOC_V4SF_ALIGNMENT-1))));
  *((void **) p - 1) = p0;
  return p;
}

/**
Frees memory from `Valigned_malloc()`.
@param p  the aligned address. A null pointer is allowed.
*/
static void Valigned_free(void *p) {
  if (p) free(*((void **) p - 1));
}

/* ---- Powers of two ---- */

/**
Finds the smallest power of two that is not less than `N`.
@param N  a number from 1 to 2^30
@returns the power of two
*/
static int next_power_of_two(int N) {
  /* The shifts copy the highest bit of N - 1 to all lower bits. The result plus 1 is the power of
     two. See https://graphics.stanford.edu/~seander/bithacks.html#RoundUpPowerOf2 */
  unsigned v = N;
  v--;
  v |= v >> 1;
  v |= v >> 2;
  v |= v >> 4;
  v |= v >> 8;
  v |= v >> 16;
  v++;
  return v;
}

/**
Says whether a number is a power of two.
@param N  the number
@returns 1 if `N` is a power of two, else 0
*/
static int is_power_of_two(int N) {
  /* N & (N - 1) is N without its lowest bit that is 1. A power of two has only one such bit. See
     https://graphics.stanford.edu/~seander/bithacks.html#DetermineIfPowerOf2 */
  int f = N > 0 && !(N & (N - 1));
  return f;
}

/* ---- The public functions for memory and powers of two ---- */

/**
Allocates memory for the arrays of transforms, aligned to 64 bytes.
@param nb_bytes  the number of bytes
@returns the memory, or a null pointer if there is not enough. `pffft_aligned_free()` frees it.
*/
PFFFT_EXPORT void *pffft_aligned_malloc(size_t nb_bytes) { return Valigned_malloc(nb_bytes); }

/**
Frees memory from `pffft_aligned_malloc()`.
@param p  the memory. A null pointer is allowed.
*/
PFFFT_EXPORT void pffft_aligned_free(void *p) { Valigned_free(p); }

/**
Finds the smallest power of two that is not less than `N`.
@param N  a number from 1 to 2^30
@returns the power of two
*/
PFFFT_EXPORT int pffft_next_power_of_two(int N) { return next_power_of_two(N); }

/**
Says whether a number is a power of two.
@param N  the number
@returns 1 if `N` is a power of two, else 0
*/
PFFFT_EXPORT int pffft_is_power_of_two(int N) { return is_power_of_two(N); }

/**
Does the same as `pffft_aligned_malloc()`.
@param nb_bytes  the number of bytes
@returns the memory, or a null pointer if there is not enough. `pffftd_aligned_free()` frees it.
*/
PFFFT_EXPORT void *pffftd_aligned_malloc(size_t nb_bytes) { return Valigned_malloc(nb_bytes); }

/**
Frees memory from `pffftd_aligned_malloc()`.
@param p  the memory. A null pointer is allowed.
*/
PFFFT_EXPORT void pffftd_aligned_free(void *p) { Valigned_free(p); }

/**
Finds the smallest power of two that is not less than `N`.
@param N  a number from 1 to 2^30
@returns the power of two
*/
PFFFT_EXPORT int pffftd_next_power_of_two(int N) { return next_power_of_two(N); }

/**
Says whether a number is a power of two.
@param N  the number
@returns 1 if `N` is a power of two, else 0
*/
PFFFT_EXPORT int pffftd_is_power_of_two(int N) { return is_power_of_two(N); }

/* ---- The CPU and its thresholds ---- */

#include <stddef.h>
#include <stdio.h>
#include <string.h>

#include "pffft_tuning.h"
#ifdef PFFFT_DISPATCH
/* With runtime dispatch, the library has to know the instruction sets of the CPU. On 32-bit Arm and
   PowerPC, it asks getauxval() for them, on 64-bit RISC-V riscv_hwprobe and getauxval(). These
   three macros switch that on in pf_cpu_features.h. Without runtime dispatch, they are not defined,
   so that a shared library does not import these functions for nothing. */
#  define PF_CPU_FEATURES_ARM_DETECT
#  define PF_CPU_FEATURES_RISCV_DETECT
#  define PF_CPU_FEATURES_PPC_DETECT
#endif
#include "cpu_features/pf_cpu_features.h"

/** What the library knows about the CPU. A field is 0 if its value is unknown. */
typedef struct cpu_info {
  /** The architecture, `PFFFT_CPU_*`. */
  int arch;

  /** The vendor. x86: `X86_*`, or 0 for a vendor without a number. Arm: the implementer. RISC-V:
      mvendorid. */
  unsigned vendor;

  /** The model. x86: family << 8 | model. Arm: the part number. RISC-V: the low 32 bits of
      marchid. */
  unsigned id;

  /** The sizes of the L1 data cache, the L2 and the L3, in bytes. Where the cores of a cluster (or,
      on AMD, of a CCD) share a cache, this is the size of the shared one. */
  size_t cache[3];

  /** x86: the name of the vendor from cpuid, such as "GenuineIntel". */
  char vendor_text[13];

  /** x86: 1 if the CPU has two kinds of cores with different caches. Then the sizes in `cache` are
      0. */
  int hybrid;

  /** The instruction sets that the program can use, as bits from pf_cpu_features.h: `PF_X86_*`,
      `PF_ARM_*` (32-bit), `PF_RV_*` or `PF_PPC_*`. Except on x86, only a build with runtime
      dispatch detects them. */
  unsigned features;
} cpu_info;

/* ---- Arm and 64-bit RISC-V, Linux and Android: the files in /sys/devices/system/cpu ---- */
#if (defined(__aarch64__) || defined(__arm__) || (defined(__riscv) && __riscv_xlen == 64)) && defined(__linux__)

/**
Reads a number from the file /sys/devices/system/cpu/cpu<cpu>/<leaf>.

The number can have the suffix K or M, for 1024 and 1048576.

@param cpu   the number of the core
@param leaf  the end of the path, such as "cache/index0/size"
@param text  gets the first line of the file, or an empty string if there is no such file
@param n     the size of `text`
@returns the number, or -1 if the file does not start with one
*/
static long sysfs_number(int cpu, const char *leaf, char *text, size_t n) {
  char path[96];
  FILE *f;
  long v;
  char *end;
  text[0] = 0;
  snprintf(path, sizeof path, "/sys/devices/system/cpu/cpu%d/%s", cpu, leaf);
  f = fopen(path, "r");
  if (!f) return -1;
  if (!fgets(text, (int)n, f)) text[0] = 0;
  fclose(f);
  v = strtol(text, &end, 0);
  if (end == text) return -1;
  if (*end == 'K') v <<= 10;
  if (*end == 'M') v <<= 20;
  return v;
}

/**
Finds the cache sizes of a core.
@param cpu  the number of the core
@param c    gets the sizes that are known, in `cache`
*/
static void sysfs_caches(int cpu, cpu_info *c) {
  int i;
  for (i = 0; i < 10; i++) {
    char leaf[48], text[32];
    long level, bytes;
    snprintf(leaf, sizeof leaf, "cache/index%d/level", i);
    level = sysfs_number(cpu, leaf, text, sizeof text);
    if (level < 1 || level > 3) continue;
    snprintf(leaf, sizeof leaf, "cache/index%d/type", i);
    if (sysfs_number(cpu, leaf, text, sizeof text) == -1 && !strncmp(text, "Instruction", 11)) continue;
    snprintf(leaf, sizeof leaf, "cache/index%d/size", i);
    bytes = sysfs_number(cpu, leaf, text, sizeof text);
    if (bytes > 0) c->cache[level - 1] = (size_t)bytes;
  }
}
#endif

/* ---- x86: cpuid (pf_cpu_features.h) ---- */
#if defined(PF_X86_CPUID)

/**
Finds the cache sizes with cpuid.

cpuid describes one cache per subleaf, until a subleaf has the type 0. The size is the product of
the ways, the partitions, the bytes of a line, and the sets. The registers have each of these
numbers minus 1.

@param leaf  the leaf of cpuid that describes the caches: 4, or 0x8000001D on AMD and Hygon
@param c     gets the sizes, in `cache`
@returns 1 if cpuid described any cache, else 0
*/
static int x86_caches(unsigned leaf, cpu_info *c) {
  unsigned i, r[4];
  int found = 0;
  for (i = 0; i < 16; i++) {
    unsigned type, level;
    pf_cpuid(leaf, i, r);
    type = r[0] & 0x1f;
    level = (r[0] >> 5) & 7;
    if (!type) break;
    if (type == 2 || level < 1 || level > 3) continue; /* type 2: an instruction cache */
    c->cache[level - 1] = (size_t)((r[1] >> 22) + 1) * (((r[1] >> 12) & 0x3ff) + 1) *
                          ((r[1] & 0xfff) + 1) * ((size_t)r[2] + 1);
    found = 1;
  }
  return found;
}

/**
Finds out which CPU runs the program, and how large its caches are.

Each architecture and operating system has its own version of this function. pffft_tuning.h says
which numbers identify a CPU.

@param c  gets the result. All fields must be 0 before. Those whose value the function does not find
          stay 0.
*/
static void cpu_detect(cpu_info *c) {
  unsigned r[4], max, ext;
  pf_cpuid(0, 0, r);
  max = r[0];
  memcpy(c->vendor_text, &r[1], 4);
  memcpy(c->vendor_text + 4, &r[3], 4);
  memcpy(c->vendor_text + 8, &r[2], 4);
  c->vendor_text[12] = 0;
  c->arch = PFFFT_CPU_X86;
  c->vendor = !strcmp(c->vendor_text, "GenuineIntel") ? X86_INTEL
            : !strcmp(c->vendor_text, "AuthenticAMD") ? X86_AMD
            : !strcmp(c->vendor_text, "HygonGenuine") ? X86_HYGON : 0;
  if (max >= 1) {
    unsigned family, model;
    pf_cpuid(1, 0, r);
    family = (r[0] >> 8) & 0xf;
    model = (r[0] >> 4) & 0xf;
    /* The family has more bits if it is 0xf. The model has more bits if the family is 6 or at least
       0xf. */
    if (family == 0xf) family += (r[0] >> 20) & 0xff;
    if (family == 6 || family >= 0xf) model |= ((r[0] >> 16) & 0xf) << 4;
    c->id = family << 8 | model;
  }
  pf_cpuid(0x80000000, 0, r);
  ext = r[0];
  if (c->vendor == X86_AMD || c->vendor == X86_HYGON) {
    /* Leaf 0x8000001D describes the caches if the CPU has the topology extensions. Its L3 is the
       one of a CCD. Older CPUs have the sizes in the leaves 0x80000005 and 0x80000006. */
    int topoext = 0;
    if (ext >= 0x80000001) {
      pf_cpuid(0x80000001, 0, r);
      topoext = (r[2] >> 22) & 1;
    }
    if ((!topoext || ext < 0x8000001D || !x86_caches(0x8000001D, c)) && ext >= 0x80000006) {
      pf_cpuid(0x80000005, 0, r);
      c->cache[0] = (size_t)(r[2] >> 24) << 10;
      pf_cpuid(0x80000006, 0, r);
      c->cache[1] = (size_t)(r[2] >> 16) << 10;
      c->cache[2] = (size_t)(r[3] >> 18) << 19;
    }
  } else if (max >= 4) {
    x86_caches(4, c);
  }
  /* Intel's hybrid CPUs have P-cores and E-cores, with L1 data caches of 48 and 32 KiB. Leaf 4
     describes the core that this thread runs on. The transforms may run on a core of the other
     kind. So the sizes count as unknown, and the thresholds get their fixed values, which suit both
     kinds better than the size from one of them. */
  if (max >= 7) {
    pf_cpuid(7, 0, r);
    if ((r[3] >> 15) & 1) {
      c->hybrid = 1;
      c->cache[0] = c->cache[1] = c->cache[2] = 0;
    }
  }
  c->features = pf_x86_features();
}

/* ---- Arm, Linux and Android: /proc/cpuinfo and /sys/devices/system/cpu ---- */
#elif (defined(__aarch64__) || defined(__arm__)) && defined(__linux__)

static void cpu_detect(cpu_info *c) {
  char line[256];
  FILE *f = fopen("/proc/cpuinfo", "r");
  int proc = -1, best = -1;
  long best_key = -2;
  unsigned imp = 0;
  c->arch = PFFFT_CPU_ARM;
  if (!f) return;
  /* This version describes the fastest core. That is the one with the largest cpu_capacity. If the
     system does not tell the capacities, it is the one with the highest maximum frequency, and if
     it does not tell these either, the first one. */
  while (fgets(line, sizeof line, f)) {
    const char *colon = strchr(line, ':');
    if (!colon) continue;
    if (!strncmp(line, "processor", 9)) {
      proc = atoi(colon + 1);
      imp = 0;
    } else if (!strncmp(line, "CPU implementer", 15)) {
      imp = (unsigned)strtoul(colon + 1, NULL, 0);
    } else if (!strncmp(line, "CPU part", 8) && proc >= 0) {
      char text[32];
      long key = sysfs_number(proc, "cpu_capacity", text, sizeof text);
      if (key < 0) key = sysfs_number(proc, "cpufreq/cpuinfo_max_freq", text, sizeof text);
      if (key > best_key) {
        best_key = key;
        best = proc;
        c->vendor = imp;
        c->id = (unsigned)strtoul(colon + 1, NULL, 0);
      }
    }
  }
  fclose(f);
  if (best < 0) return;
  sysfs_caches(best, c);
}

/* ---- 64-bit RISC-V, Linux and Android: /proc/cpuinfo and /sys/devices/system/cpu ---- */
#elif defined(__riscv) && __riscv_xlen == 64 && defined(__linux__)

/* This version describes the first core in /proc/cpuinfo: its vendor (mvendorid) and the low 32
   bits of its marchid. Bit 63, which is missing then, only says that the vendor chose the number.
   The system call riscv_hwprobe has these numbers too, but some containers refuse it, and show the
   file. Some kernels do not write the two lines. Then vendor and id stay 0. */
static void cpu_detect(cpu_info *c) {
  char line[1024]; /* the line "isa" can be long */
  FILE *f = fopen("/proc/cpuinfo", "r");
  int proc = -1, whole = 1;
  c->arch = PFFFT_CPU_RISCV;
  if (!f) return;
  while (fgets(line, sizeof line, f)) {
    const char *colon = strchr(line, ':');
    const int start = whole; /* 0 if this is the rest of a line that was too long */
    whole = strchr(line, '\n') != NULL;
    if (!start || !colon) continue;
    if (!strncmp(line, "processor", 9)) {
      if (proc >= 0) break;
      proc = atoi(colon + 1);
    } else if (!strncmp(line, "mvendorid", 9)) {
      c->vendor = (unsigned)strtoul(colon + 1, NULL, 0);
    } else if (!strncmp(line, "marchid", 7)) {
      c->id = (unsigned)strtoul(colon + 1, NULL, 0);
    }
  }
  fclose(f);
  if (proc >= 0) sysfs_caches(proc, c);
}

/* ---- Apple's arm64 chips: sysctl ---- */
#elif defined(__APPLE__) && (defined(__aarch64__) || defined(__arm64__))
#  include <sys/sysctl.h>

/**
Finds the size of a cache with sysctl. If the CPU has two kinds of cores, this is the cache of the
performance cores.
@param leaf  the end of the name for sysctl, such as "l2cachesize"
@returns the size in bytes, or 0 if it is unknown
*/
static size_t sysctl_cache(const char *leaf) {
  static const char *const where[2] = {"hw.perflevel0.", "hw."};
  int i;
  for (i = 0; i < 2; i++) {
    char name[64];
    int64_t v = 0; /* sysctl writes 4 or 8 bytes. The CPU is little-endian, so 4 are right too. */
    size_t len = sizeof v;
    snprintf(name, sizeof name, "%s%s", where[i], leaf);
    if (sysctlbyname(name, &v, &len, NULL, 0) == 0 && v > 0) return (size_t)v;
  }
  return 0;
}

static void cpu_detect(cpu_info *c) {
  c->arch = PFFFT_CPU_ARM;
  c->vendor = 0x61; /* Apple */
  c->cache[0] = sysctl_cache("l1dcachesize");
  c->cache[1] = sysctl_cache("l2cachesize");
  c->cache[2] = sysctl_cache("l3cachesize");
}

/* ---- Arm, Windows: the registry ---- */
#elif defined(_WIN32) && (defined(_M_ARM64) || defined(_M_ARM64EC) || defined(_M_ARM) || defined(__aarch64__) || \
                          defined(__arm__))
#  include <windows.h>
#  if defined(_MSC_VER)
#    pragma comment(lib, "advapi32.lib")
#  endif

static void cpu_detect(cpu_info *c) {
  DWORD best_mhz = 0;
  int i;
  c->arch = PFFFT_CPU_ARM;
  /* The registry has the MIDR of each core as "CP 4000". This version describes the core with the
     highest frequency, or the first of several such cores. */
  for (i = 0; i < 1024; i++) {
    char key[96];
    unsigned long long midr = 0;
    DWORD mhz = 0, len = sizeof midr, mlen = sizeof mhz;
    snprintf(key, sizeof key, "HARDWARE\\DESCRIPTION\\System\\CentralProcessor\\%d", i);
    if (RegGetValueA(HKEY_LOCAL_MACHINE, key, "CP 4000", RRF_RT_REG_QWORD, NULL, &midr, &len) != ERROR_SUCCESS)
      break;
    RegGetValueA(HKEY_LOCAL_MACHINE, key, "~MHz", RRF_RT_REG_DWORD, NULL, &mhz, &mlen);
    if (i == 0 || mhz > best_mhz) {
      best_mhz = mhz;
      c->vendor = (unsigned)(midr >> 24) & 0xff;
      c->id = (unsigned)(midr >> 4) & 0xfff;
    }
  }
}

/* ---- Other systems: only the architecture is known ---- */
#else
static void cpu_detect(cpu_info *c) {
#  if defined(__aarch64__) || defined(__arm__) || defined(_M_ARM64) || defined(_M_ARM64EC) || defined(_M_ARM)
  c->arch = PFFFT_CPU_ARM;
#  elif defined(__riscv) && __riscv_xlen == 64
  c->arch = PFFFT_CPU_RISCV;
#  else
  c->arch = PFFFT_CPU_OTHER;
#  endif
}
#endif

/**
Finds out which CPU runs the program, how large its caches are, and which instruction sets it has.
@param c  gets the result. All fields must be 0 before.
*/
static void cpu_find(cpu_info *c) {
  cpu_detect(c);
#if defined(PF_ARM_HWCAP)
  c->features = pf_arm_features();
#elif defined(PF_RV_HWPROBE)
  c->features = pf_rv_features();
#elif defined(PF_PPC_HWCAP)
  c->features = pf_ppc_features();
#endif
}

#if defined(__GNUC__) || defined(__clang__)
/** The CPU, for all threads. It is valid if `g_cpu_state` is 2. */
static cpu_info g_cpu;

/** 0: no thread has found the CPU yet. 1: a thread is writing `g_cpu`. 2: `g_cpu` is valid. */
static int g_cpu_state;

/**
Gets the CPU, as `cpu_find()` describes it.

The library looks for the CPU only once per process if the compiler has atomic operations. The first
thread that has found the CPU writes it to `g_cpu`, for all later calls. No thread waits for another
one: if a second thread comes before `g_cpu` is valid, it finds the CPU itself. Without atomic
operations, each call finds the CPU again.

@param c  gets the CPU
*/
static void cpu_get(cpu_info *c) {
  int expected = 0;
  if (__atomic_load_n(&g_cpu_state, __ATOMIC_ACQUIRE) == 2) {
    *c = g_cpu;
    return;
  }
  memset(c, 0, sizeof *c);
  cpu_find(c);
  if (__atomic_compare_exchange_n(&g_cpu_state, &expected, 1, 0, __ATOMIC_ACQUIRE, __ATOMIC_RELAXED)) {
    g_cpu = *c;
    __atomic_store_n(&g_cpu_state, 2, __ATOMIC_RELEASE);
  }
}
#else
static void cpu_get(cpu_info *c) {
  memset(c, 0, sizeof *c);
  cpu_find(c);
}
#endif

/**
Finds the row of the table of thresholds for a CPU.
@param c  the CPU
@returns the first row that matches, or the last row of the table if none does
*/
static const tuning_row *cpu_row(const cpu_info *c) {
  size_t i, n = sizeof tuning_rows / sizeof tuning_rows[0];
  for (i = 0; i < n; i++) {
    const tuning_row *r = &tuning_rows[i];
    if (r->arch == c->arch && (!r->vendor || r->vendor == c->vendor) && c->id >= r->id_min &&
        c->id <= r->id_max)
      return r;
  }
  return &tuning_rows[n - 1];
}

/**
Computes the value of a threshold.
@param r  the threshold, as the table has it
@param c  the CPU, with the cache sizes
@returns the threshold in bytes, or as a number of leaf blocks if it is one
*/
static size_t rule_value(const tuning_rule *r, const cpu_info *c) {
  if (r->level >= 1 && r->level <= 3 && c->cache[r->level - 1])
    return c->cache[r->level - 1] / r->den * r->num;
  return r->bytes == NEVER_BYTES ? (size_t)-1 : r->bytes;
}

/**
Finds the default thresholds for the CPU that runs the program.

`fft/api.hpp` calls this function. It is not a part of the public interface.

@param t  gets the thresholds
*/
PFFFT_HIDDEN void pffft_priv_cpu_tuning(pffft_tuning_t *t) {
  cpu_info c;
  const tuning_row *r;
  cpu_get(&c);
  r = cpu_row(&c);
  t->size = sizeof *t;
  t->split_max_real = rule_value(&r->split_max_real, &c);
  t->split_max_complex = rule_value(&r->split_max_complex, &c);
  t->prefetch_min_real = rule_value(&r->prefetch_min_real, &c);
  t->prefetch_min_complex = rule_value(&r->prefetch_min_complex, &c);
  t->radix6_max = rule_value(&r->radix6_max, &c);
  t->whole_lines_min_real = rule_value(&r->whole_lines_min_real, &c);
  t->whole_lines_min_complex = rule_value(&r->whole_lines_min_complex, &c);
  t->split_level_sweeps_min_real = rule_value(&r->split_level_sweeps_min_real, &c);
  t->split_level_sweeps_min_complex = rule_value(&r->split_level_sweeps_min_complex, &c);
  t->wide_rows_min_real = rule_value(&r->wide_rows_min_real, &c);
  t->wide_rows_min_complex = rule_value(&r->wide_rows_min_complex, &c);
  t->wide_rows_max_real = rule_value(&r->wide_rows_max_real, &c);
  t->wide_rows_max_complex = rule_value(&r->wide_rows_max_complex, &c);
  t->wide_ri_min_complex = rule_value(&r->wide_ri_min_complex, &c);
  t->wide_ri4_max_complex = rule_value(&r->wide_ri4_max_complex, &c);
  t->wide_ri6_max_complex = rule_value(&r->wide_ri6_max_complex, &c);
  t->wide_ri8_max_complex = rule_value(&r->wide_ri8_max_complex, &c);
  t->eight_lanes_max_complex = rule_value(&r->eight_lanes_max_complex, &c);
  t->split_radix8_min_complex = rule_value(&r->split_radix8_min_complex, &c);
  /* 0 stands for the best variant that the CPU can run. So a program can save these thresholds and
     use them on any other CPU. */
  t->variant = 0;
  t->reserved = 0;
}

/**
Writes the size of a cache as text, such as "L2 512 KiB".
@param buf    gets the text
@param n      the size of `buf`
@param name   the name of the cache
@param bytes  the size of the cache, or 0 if it is unknown
*/
static void cache_text(char *buf, size_t n, const char *name, size_t bytes) {
  if (!bytes) snprintf(buf, n, "%s unknown", name);
  else if (bytes % (1u << 20) == 0) snprintf(buf, n, "%s %u MiB", name, (unsigned)(bytes >> 20));
  else snprintf(buf, n, "%s %u KiB", name, (unsigned)(bytes >> 10));
}

/**
Describes the CPU that runs the program: how it is identified, its caches, and the row of the table
of thresholds that matches.
@param buf  gets the text, or as much of it as fits
@param len  the size of `buf`
@returns the length of the whole text, as from snprintf()
*/
static int cpu_describe(char *buf, int len) {
  cpu_info c;
  char id[64], l1[24], l2[24], l3[24];
  cpu_get(&c);
  if (c.arch == PFFFT_CPU_X86)
    snprintf(id, sizeof id, "x86 %s family 0x%x model 0x%x", c.vendor_text, c.id >> 8, c.id & 0xff);
  else if (c.arch == PFFFT_CPU_ARM)
    snprintf(id, sizeof id, "Arm implementer 0x%02x part 0x%03x", c.vendor, c.id);
  else if (c.arch == PFFFT_CPU_RISCV)
    snprintf(id, sizeof id, "RISC-V vendor 0x%x arch 0x%x", c.vendor, c.id);
  else
    snprintf(id, sizeof id, "unknown CPU");
  cache_text(l1, sizeof l1, "L1d", c.cache[0]);
  cache_text(l2, sizeof l2, "L2", c.cache[1]);
  cache_text(l3, sizeof l3, "L3", c.cache[2]);
  return snprintf(buf, len > 0 ? (size_t)len : 0, "%s%s, %s, %s, %s: %s", id, c.hybrid ? " (hybrid)" : "", l1, l2,
                  l3, cpu_row(&c)->name);
}

/**
Describes the CPU that runs the program, see `cpu_describe()`.
@param buf  gets the text, or as much of it as fits
@param len  the size of `buf`
@returns the length of the whole text, as from snprintf()
*/
PFFFT_EXPORT int pffft_cpu_describe(char *buf, int len) { return cpu_describe(buf, len); }

/**
Describes the CPU that runs the program, see `cpu_describe()`.
@param buf  gets the text, or as much of it as fits
@param len  the size of `buf`
@returns the length of the whole text, as from snprintf()
*/
PFFFT_EXPORT int pffftd_cpu_describe(char *buf, int len) { return cpu_describe(buf, len); }


#ifdef PFFFT_DISPATCH
/**
Finds the instruction sets of the CPU, for the public functions in `dispatch/pffft_dispatch_impl.h`.
They choose a SIMD variant by them.
@returns the bits, `cpu_info::features`
*/
PFFFT_HIDDEN unsigned pffft_priv_cpu_features(void) {
  cpu_info c;
  cpu_get(&c);
  return c.features;
}
#endif
