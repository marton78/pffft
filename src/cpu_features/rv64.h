/* Copyright (c) 2026 Marton Danoczy
   SPDX-License-Identifier: NCL */

/* 64-bit RISC-V, for pf_cpu_features.h, which includes this
   file there. Other code includes that one.

   pf_rv_features() returns PF_RV_* bits, from the Linux kernel's
   riscv_hwprobe system call (Linux 6.4 and later; 0 before, and the kernel
   lets programs use V from 6.5 on). V needs AT_HWCAP's V too:
   riscv_hwprobe reports V 1.0 whether or not this process may use it,
   while the kernel clears AT_HWCAP's V for a process that may not (its
   per-process control, prctl(PR_RISCV_V_SET_CONTROL), and its default,
   sysctl abi.riscv_v_default_allow); a vector instruction there faults.
   V must be version 1.0 as well. Kernels for boards with T-Head cores set
   AT_HWCAP's V for their vector extension 0.7.1, whose instructions are not
   RVV 1.0's. T-Head's kernel 6.6 also reports V in riscv_hwprobe there. So
   pf_rv_vtype_is_1_0() asks the CPU itself.

   A container's seccomp filter can refuse riscv_hwprobe with EPERM, if it
   does not know the call. Then AT_HWCAP has the features, and V counts if
   two tests say that it is version 1.0 (pf_rv_v_is_1_0()). Any other error
   gives 0 features: ENOSYS means a kernel before 6.4, or a filter that
   answers as such a kernel does.

   The vector length VLEN is the CSR vlenb, in bytes. Only a CPU with V has
   that CSR, so pf_rv_features() reads it after it has found V. All CPUs
   that run programs with V have the same VLEN: Linux does not start a CPU
   with another one (6.11 and later), or clears AT_HWCAP's V (before). */

#ifndef PF_CPU_FEATURES_RV64_H
#define PF_CPU_FEATURES_RV64_H

/* Linux (and Android): riscv_hwprobe, system call 258, issued directly (the
   C library's wrapper is recent), and getauxval() for AT_HWCAP; only
   where the includer asks for it, PF_CPU_FEATURES_RISCV_DETECT, as on
   32-bit Arm. riscv_hwprobe fills in the value of each key it knows and sets
   the others' keys to -1; a kernel before 6.4 returns -ENOSYS. */
#if defined(__linux__) && (defined(__GNUC__) || defined(__clang__)) && \
    defined(PF_CPU_FEATURES_RISCV_DETECT) && !defined(PF_CPU_FEATURES_NO_DETECT)
#  define PF_RV_HWPROBE 1
#  include <sys/auxv.h>
/* the kernel's struct riscv_hwprobe: two 64-bit fields, long on LP64 */
typedef struct pf_rv_hwprobe_pair { long key; unsigned long value; } pf_rv_hwprobe_pair;
/* A system call with two arguments and zeros after them. Linux overwrites the
   vector registers in every system call. */
#if defined(__riscv_vector)
#  define PF_RV_SYSCALL_CLOBBERS "memory", "vl", "vtype", "v0", "v1", "v2", "v3", "v4", "v5", "v6", "v7", \
    "v8", "v9", "v10", "v11", "v12", "v13", "v14", "v15", "v16", "v17", "v18", "v19", "v20", "v21", \
    "v22", "v23", "v24", "v25", "v26", "v27", "v28", "v29", "v30", "v31"
#else
#  define PF_RV_SYSCALL_CLOBBERS "memory"
#endif
static long pf_rv_syscall(long number, long arg0, long arg1) {
  register long a0 __asm__("a0") = arg0;
  register long a1 __asm__("a1") = arg1;
  register long a2 __asm__("a2") = 0;
  register long a3 __asm__("a3") = 0;
  register long a4 __asm__("a4") = 0;
  register long a7 __asm__("a7") = number;
  __asm__ __volatile__("ecall" : "+r"(a0) : "r"(a1), "r"(a2), "r"(a3), "r"(a4), "r"(a7) : PF_RV_SYSCALL_CLOBBERS);
  return a0;
}
static long pf_rv_hwprobe(pf_rv_hwprobe_pair *pairs, unsigned long count) {
  /* riscv_hwprobe(pairs, count, cpusetsize 0, cpus NULL: every CPU, flags 0) */
  return pf_rv_syscall(258, (long)pairs, (long)count);
}
#endif

/* 64-bit RISC-V feature bits beyond the base integer set (RV64I). A set
   of features joins them with |, as a SIMD variant's requirements do
   (src/variants/rv64.cmake). riscv_hwprobe reports M and A together (the
   base behaviour IMA), F and D together. */
#define PF_RV_M (1u << 0) /* integer multiplication and division */
#define PF_RV_A (1u << 1) /* atomics */
#define PF_RV_F (1u << 2) /* single-precision floating point */
#define PF_RV_D (1u << 3) /* double-precision floating point */
#define PF_RV_C (1u << 4) /* compressed instructions */
#define PF_RV_V (1u << 5) /* the vector extension, version 1.0 (VLEN 128 or more) */
#define PF_RV_VLEN256 (1u << 6) /* vector registers of 256 bits or more (zvl256b) */
/* RV64GC, what Linux distributions build for: -march=rv64gc (G is IMAFD,
   Zicsr and Zifencei; Linux's programs have the latter two always) */
#define PF_RV_GC (PF_RV_M | PF_RV_A | PF_RV_F | PF_RV_D | PF_RV_C)

/* The 64-bit RISC-V features that the compiler's flags let it use, as for
   x86: PF_RV_COMPILED, as PF_RV_* bits, and PF_RV_COMPILED_OTHER, those
   that pffft does not detect, one bit per group: a minimum vector length
   above 256 bits (zvl512b ...: code that assumes it fails where VLEN is
   256), vector code without V (Zve*), and extensions that add instructions
   compilers use on their own (bit manipulation, half-precision and
   additional floating point, conditional operations, more compressed
   instructions, cache-block operations, more atomics, cryptography, vector
   bit manipulation and cryptography, vector half precision, T-Head's
   vendor extensions). Hints (Zicbop, Zihintpause, Zihintntl) are left out:
   a CPU without them runs them as no-ops. */
#if defined(__riscv_mul)
#  define PF_RC_M PF_RV_M
#else
#  define PF_RC_M 0u
#endif
#if defined(__riscv_atomic)
#  define PF_RC_A PF_RV_A
#else
#  define PF_RC_A 0u
#endif
#if defined(__riscv_flen) && __riscv_flen >= 32
#  define PF_RC_F PF_RV_F
#else
#  define PF_RC_F 0u
#endif
#if defined(__riscv_flen) && __riscv_flen >= 64
#  define PF_RC_D PF_RV_D
#else
#  define PF_RC_D 0u
#endif
#if defined(__riscv_compressed)
#  define PF_RC_C PF_RV_C
#else
#  define PF_RC_C 0u
#endif
#if defined(__riscv_v)
#  define PF_RC_V PF_RV_V
#else
#  define PF_RC_V 0u
#endif
#if defined(__riscv_v_min_vlen) && __riscv_v_min_vlen >= 256
#  define PF_RC_VLEN256 PF_RV_VLEN256
#else
#  define PF_RC_VLEN256 0u
#endif
#define PF_RV_COMPILED (PF_RC_M | PF_RC_A | PF_RC_F | PF_RC_D | PF_RC_C | PF_RC_V | PF_RC_VLEN256)
#if defined(__riscv_v_min_vlen) && __riscv_v_min_vlen > 256
#  define PF_RO_ZVL (1u << 0)
#else
#  define PF_RO_ZVL 0u
#endif
#if defined(__riscv_vector) && !defined(__riscv_v)
#  define PF_RO_ZVE (1u << 1)
#else
#  define PF_RO_ZVE 0u
#endif
#if defined(__riscv_zba) || defined(__riscv_zbb) || defined(__riscv_zbc) || defined(__riscv_zbs) || \
      defined(__riscv_zbkb) || defined(__riscv_zbkc) || defined(__riscv_zbkx)
#  define PF_RO_B (1u << 2)
#else
#  define PF_RO_B 0u
#endif
#if defined(__riscv_zfh) || defined(__riscv_zfhmin) || defined(__riscv_zfa) || defined(__riscv_zfbfmin)
#  define PF_RO_ZF (1u << 3)
#else
#  define PF_RO_ZF 0u
#endif
#if defined(__riscv_zicond) || defined(__riscv_xventanacondops)
#  define PF_RO_ZICOND (1u << 4)
#else
#  define PF_RO_ZICOND 0u
#endif
#if defined(__riscv_zcb) || defined(__riscv_zcmop) || defined(__riscv_zcmp) || defined(__riscv_zcmt) || \
      defined(__riscv_zimop)
#  define PF_RO_ZC (1u << 5)
#else
#  define PF_RO_ZC 0u
#endif
#if defined(__riscv_zicbom) || defined(__riscv_zicboz)
#  define PF_RO_ZICBO (1u << 6)
#else
#  define PF_RO_ZICBO 0u
#endif
#if defined(__riscv_zacas) || defined(__riscv_zabha) || defined(__riscv_zawrs)
#  define PF_RO_ZA (1u << 7)
#else
#  define PF_RO_ZA 0u
#endif
#if defined(__riscv_zknd) || defined(__riscv_zkne) || defined(__riscv_zknh) || defined(__riscv_zksed) || \
      defined(__riscv_zksh)
#  define PF_RO_ZK (1u << 8)
#else
#  define PF_RO_ZK 0u
#endif
#if defined(__riscv_zvbb) || defined(__riscv_zvbc) || defined(__riscv_zvkb) || defined(__riscv_zvkg) || \
      defined(__riscv_zvkned) || defined(__riscv_zvknha) || defined(__riscv_zvknhb) || defined(__riscv_zvksed) || \
      defined(__riscv_zvksh)
#  define PF_RO_ZVK (1u << 9)
#else
#  define PF_RO_ZVK 0u
#endif
#if defined(__riscv_zvfh) || defined(__riscv_zvfhmin) || defined(__riscv_zvfbfmin) || defined(__riscv_zvfbfwma)
#  define PF_RO_ZVF (1u << 10)
#else
#  define PF_RO_ZVF 0u
#endif
#if defined(__riscv_xtheadvector) || defined(__riscv_xtheadba) || defined(__riscv_xtheadbb) || \
      defined(__riscv_xtheadbs) || defined(__riscv_xtheadcondmov) || defined(__riscv_xtheadfmemidx) || \
      defined(__riscv_xtheadmac) || defined(__riscv_xtheadmemidx) || defined(__riscv_xtheadmempair)
#  define PF_RO_XTHEAD (1u << 11)
#else
#  define PF_RO_XTHEAD 0u
#endif

#define PF_RV_COMPILED_OTHER (PF_RO_ZVL | PF_RO_ZVE | PF_RO_B | PF_RO_ZF | PF_RO_ZICOND | PF_RO_ZC | \
    PF_RO_ZICBO | PF_RO_ZA | PF_RO_ZK | PF_RO_ZVK | PF_RO_ZVF | PF_RO_XTHEAD)

#if defined(PF_RV_HWPROBE)
/* the length of a vector register in bytes, on a CPU with V: the CSR vlenb
   by its number, as an assembler without V does not know its name */
static unsigned long pf_rv_vlenb(void) {
  unsigned long bytes;
  __asm__ __volatile__("csrr %0, 0xc22" : "=r"(bytes));
  return bytes;
}

/* prctl(PR_RISCV_V_GET_CONTROL): 0 or more if the kernel has Linux's own
   support for vectors (6.5 and later), an error if not, as in older kernels
   for T-Head cores. The value does not matter: AT_HWCAP has V only if the
   process may use V, and Linux does not take that back. */
static long pf_rv_v_control(void) { return pf_rv_syscall(167, 70, 0); }

/* Whether vsetvli takes e8, m1, ta, ma (vtype 0xc0). Version 1.0 has to.
   0.7.1 has no ta and ma: the instruction sets vtype's sign bit, vill, and
   does not trap. Only for a process that may use V, of either version. The
   instruction and the CSR vtype are encoded, as an assembler without V does
   not know them. noinline: vsetvli changes vl and vtype, as a call may. */
__attribute__((noinline)) static int pf_rv_vtype_is_1_0(void) {
  unsigned long vl;
  long vtype;
  __asm__ __volatile__(".insn i 0x57, 7, %0, x0, 0xc0\n\tcsrr %1, 0xc21" : "=&r"(vl), "=r"(vtype));
  return vtype == 0xc0;
}

/* whether AT_HWCAP's V, if it is set, is version 1.0 */
static int pf_rv_v_is_1_0(void) { return pf_rv_v_control() >= 0 && pf_rv_vtype_is_1_0(); }

/* the features where riscv_hwprobe is refused */
static unsigned pf_rv_features_hwcap(void) {
  const unsigned long hwcap = getauxval(AT_HWCAP);
  unsigned f = 0;
  if (hwcap & (1ul << ('M' - 'A'))) f |= PF_RV_M;
  if (hwcap & (1ul << ('A' - 'A'))) f |= PF_RV_A;
  if (hwcap & (1ul << ('F' - 'A'))) f |= PF_RV_F;
  if (hwcap & (1ul << ('D' - 'A'))) f |= PF_RV_D;
  if (hwcap & (1ul << ('C' - 'A'))) f |= PF_RV_C;
  if ((hwcap & (1ul << ('V' - 'A'))) && pf_rv_v_is_1_0()) f |= PF_RV_V;
  return f;
}

static unsigned pf_rv_features(void) {
  /* keys 3 (base behaviour: bit 0, IMA) and 4 (IMA_EXT_0: bit 0 F and D,
     bit 1 C, bit 2 V) */
  pf_rv_hwprobe_pair p[2];
  unsigned f = 0;
  long error;
  p[0].key = 3;
  p[0].value = 0;
  p[1].key = 4;
  p[1].value = 0;
  error = pf_rv_hwprobe(p, 2);
  if (error == -1) { /* EPERM */
    f = pf_rv_features_hwcap();
  } else if (error != 0) {
    return 0;
  } else {
    if (p[0].key == 3 && (p[0].value & 1u)) f |= PF_RV_M | PF_RV_A;
    if (p[1].key == 4) {
      if (p[1].value & 1u) f |= PF_RV_F | PF_RV_D;
      if (p[1].value & 2u) f |= PF_RV_C;
      if (p[1].value & 4u) f |= PF_RV_V;
    }
    /* V that this process may use, and that is version 1.0 (above) */
    if ((f & PF_RV_V) && !((getauxval(AT_HWCAP) & (1ul << ('V' - 'A'))) && pf_rv_vtype_is_1_0())) f &= ~PF_RV_V;
  }
  if ((f & PF_RV_V) && pf_rv_vlenb() >= 32) f |= PF_RV_VLEN256;
  return f;
}
#endif

#endif /* PF_CPU_FEATURES_RV64_H */
