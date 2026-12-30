/* Copyright (c) 2026 Marton Danoczy
   SPDX-License-Identifier: NCL */

/**
@file
@brief The CPU features of 64-bit RISC-V. `pf_cpu_features.h` includes this file on 64-bit RISC-V,
and explains the names that all architectures have in common. Other code includes
`pf_cpu_features.h`, and not this file.

`pf_rv_features()` asks the Linux kernel, by the system call riscv_hwprobe. Linux has this call from
version 6.4 on, and lets programs use vector instructions from version 6.5 on. If the call fails,
there are two cases:

- The error is EPERM. A container can have a filter for system calls (seccomp) that does not know
  riscv_hwprobe, and refuses it with this error. Then the function takes the features from AT_HWCAP,
  a number that the kernel gives to each program, with one bit for each extension.
- Any other error: the function returns 0, so pffft runs the baseline. The error ENOSYS means that
  the kernel is older than 6.4, or that a filter answers like such a kernel.

**The vector extension V.** If riscv_hwprobe reports V, this is not enough to use V, for two
reasons:

- The kernel can forbid V for a process, by prctl(PR_RISCV_V_SET_CONTROL) or by the default in the
  sysctl abi.riscv_v_default_allow. A vector instruction then faults. riscv_hwprobe still reports V,
  but the kernel clears the bit V of AT_HWCAP. So `pf_rv_features()` reports V only if this bit is
  set, too.
- The version of V must be 1.0. Some CPUs with cores from T-Head have version 0.7.1, whose
  instructions are different. Kernels for boards with these CPUs set the bit V of AT_HWCAP for
  version 0.7.1. T-Head has a Linux kernel of its own. Its version 6.6 reports V in riscv_hwprobe
  for version 0.7.1, too. So `pf_rv_vtype_is_1_0()` asks the CPU itself.

If riscv_hwprobe is refused, the version of the kernel is not known. A kernel older than 6.5 has no
support for vectors, except by changes of the maker of a board. There is no rule for the meaning of
the bit V in such a kernel. In kernels for T-Head cores, it means version 0.7.1. So
`pf_rv_v_is_1_0()` first asks whether the kernel is 6.5 or later, and only then runs the vector
instruction of `pf_rv_vtype_is_1_0()`.

**The length of the vector registers, VLEN.** The CPU has it in the register vlenb, in bytes. Only a
CPU with V has this register, so `pf_rv_features()` reads it after it has found V. All CPU cores
that run programs with V have the same VLEN. Linux compares the cores when it starts. If a core has
another VLEN than the first one, Linux does not use this core (6.11 and later), or clears the bit V
of AT_HWCAP (older versions).
*/

#ifndef PF_CPU_FEATURES_RV64_H
#define PF_CPU_FEATURES_RV64_H

/*
The functions that ask the system exist only if all of this is true:

- The system is Linux or Android.
- The compiler is GCC or Clang, because the code has inline assembly.
- The including file defines PF_CPU_FEATURES_RISCV_DETECT, and not PF_CPU_FEATURES_NO_DETECT. The
  reason is that the functions call getauxval() of the C library. Each new function that a shared
  library for ELF imports moves all code of the library to other addresses.

The code makes the system call riscv_hwprobe itself, because the C library has a function for it
only in recent versions. The caller gives an array of keys, and the kernel writes the value for each
key. If the kernel does not know a key, it sets this key to -1.
*/
#if defined(__linux__) && (defined(__GNUC__) || defined(__clang__)) && \
    defined(PF_CPU_FEATURES_RISCV_DETECT) && !defined(PF_CPU_FEATURES_NO_DETECT)
#  define PF_RV_HWPROBE 1
#  include <sys/auxv.h>
/**
One question to riscv_hwprobe. This is the struct riscv_hwprobe of the kernel. It has two fields of
64 bits, the size of a long on 64-bit RISC-V.
*/
typedef struct pf_rv_hwprobe_pair { long key; unsigned long value; } pf_rv_hwprobe_pair;

/*
What a system call can change, for the asm statement in pf_rv_syscall(): the memory and the vector
registers. Linux overwrites the vector registers in every system call.
*/
#if defined(__riscv_vector)
#  define PF_RV_SYSCALL_CLOBBERS "memory", "vl", "vtype", "v0", "v1", "v2", "v3", "v4", "v5", "v6", "v7", \
    "v8", "v9", "v10", "v11", "v12", "v13", "v14", "v15", "v16", "v17", "v18", "v19", "v20", "v21", \
    "v22", "v23", "v24", "v25", "v26", "v27", "v28", "v29", "v30", "v31"
#else
#  define PF_RV_SYSCALL_CLOBBERS "memory"
#endif
/**
Makes a system call with two arguments. The next three arguments are 0.
@param number  the number of the system call
@param arg0    the first argument
@param arg1    the second argument
@returns       the result of the system call. A negative number is an error.
*/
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
/**
Makes the system call riscv_hwprobe, for the features that all CPU cores have.
@param pairs  the keys. The function writes the values to them.
@param count  the number of pairs
@returns      0, or a negative error number
*/
static long pf_rv_hwprobe(pf_rv_hwprobe_pair *pairs, unsigned long count) {
  /* 258 is the number of the call. The other arguments are 0: the size of a set of CPU cores and
     the pointer to the set (without a set, the call is about all cores), and the flags. */
  return pf_rv_syscall(258, (long)pairs, (long)count);
}
#endif

/*
The features of 64-bit RISC-V, in addition to the basic instructions for integers (RV64I). Several
features are written with | between them, for example the requirements of a variant in
src/variants/rv64.cmake. riscv_hwprobe reports M and A together (the "base behaviour" IMA), and also
F and D together.
*/
#define PF_RV_M (1u << 0) /* integer multiplication and division */
#define PF_RV_A (1u << 1) /* atomics */
#define PF_RV_F (1u << 2) /* single-precision floating point */
#define PF_RV_D (1u << 3) /* double-precision floating point */
#define PF_RV_C (1u << 4) /* compressed instructions */
#define PF_RV_V (1u << 5) /* the vector extension, version 1.0 (VLEN 128 or more) */
#define PF_RV_VLEN256 (1u << 6) /* vector registers of 256 bits or more (zvl256b) */

/** RV64GC, for which Linux distributions build their programs (-march=rv64gc). The letter G means
    IMAFD, Zicsr and Zifencei. Programs on Linux always have the last two. */
#define PF_RV_GC (PF_RV_M | PF_RV_A | PF_RV_F | PF_RV_D | PF_RV_C)

/*
The features that the flags of the compiler enable, by the macros that the compiler defines:

- PF_RV_COMPILED has the bits from above.
- PF_RV_COMPILED_OTHER is for features that pffft does not detect. pffft cannot tell whether a CPU
  has such a feature. So if the flags of a variant enable one that the flags of the baseline do not
  enable, a library with runtime dispatch never runs this variant. The bits count from 0 again and
  are different from those above, so the two numbers must not be mixed. Similar extensions share a
  bit:

    PF_RO_ZVL      vector registers of more than 256 bits (zvl512b and so on). Code that relies on
                   this length fails on a CPU with 256 bits.
    PF_RO_ZVE      vector instructions without the full extension V (Zve...)
    PF_RO_B        bit manipulation
    PF_RO_ZF       half precision and additional floating-point instructions
    PF_RO_ZICOND   conditional operations
    PF_RO_ZC       more compressed instructions
    PF_RO_ZICBO    operations on cache blocks
    PF_RO_ZA       more atomic operations
    PF_RO_ZK       cryptography
    PF_RO_ZVK      bit manipulation and cryptography with vectors
    PF_RO_ZVF      half precision with vectors
    PF_RO_XTHEAD   the extensions of T-Head

If the flags enable one of these extensions, the compiler can use its instructions anywhere in the
code. Extensions that are only hints for the CPU (Zicbop, Zihintpause, Zihintntl) are not in the
list, because a CPU without them ignores the instructions.

Each PF_RC_... and PF_RO_... below is one of these bits, or 0 if the flags do not enable the
feature.
*/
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
/**
Reads the length of a vector register. The CPU must have V. The code has the number of the register
vlenb, because an assembler without V does not know its name.
@returns  the length in bytes
*/
static unsigned long pf_rv_vlenb(void) {
  unsigned long bytes;
  __asm__ __volatile__("csrr %0, 0xc22" : "=r"(bytes));
  return bytes;
}

/**
Asks whether the kernel has the support for vectors that is part of Linux from version 6.5 on. The
call is prctl(PR_RISCV_V_GET_CONTROL). Older kernels do not know it, also if the maker of a board
has added vectors to them.
@returns  0 or more if the kernel has this support, otherwise a negative error number

The value also says whether the process may use V. The callers do not need this: the kernel sets the
bit V of AT_HWCAP when the program starts, and only if the program may use V. After that, Linux does
not take V away from the program.
*/
static long pf_rv_v_control(void) { return pf_rv_syscall(167, 70, 0); }

/**
Asks the CPU whether its vector extension has version 1.0. The process must be allowed to use V, of
either version.
@returns  1 if the version is 1.0, otherwise 0

The function runs the instruction vsetvli with the settings e8, m1, ta, ma. A CPU with version 1.0
must accept them, and then the register vtype has the value 0xc0. Version 0.7.1 does not know ta and
ma. There, the instruction does not fault, but it sets the highest bit of vtype (vill), so vtype is
negative.

The code has the numbers of the instruction and of the register vtype, because an assembler without
V does not know their names. vsetvli changes the registers vl and vtype. The asm statement does not
say so, because compilers older than GCC 13 refuse these names. Instead, the function must not be
inlined: a compiler expects that a call can change the two registers.
*/
__attribute__((noinline)) static int pf_rv_vtype_is_1_0(void) {
  unsigned long vl;
  long vtype;
  __asm__ __volatile__(".insn i 0x57, 7, %0, x0, 0xc0\n\tcsrr %1, 0xc21" : "=&r"(vl), "=r"(vtype));
  return vtype == 0xc0;
}

/**
Asks whether the vector extension has version 1.0, if riscv_hwprobe is refused. A caller must first
test that the bit V of AT_HWCAP is set.
@returns  1 if the version is 1.0, otherwise 0
*/
static int pf_rv_v_is_1_0(void) { return pf_rv_v_control() >= 0 && pf_rv_vtype_is_1_0(); }

/**
Detects the features by AT_HWCAP, for a system that refuses riscv_hwprobe. In AT_HWCAP, the
extension A is bit 0, B is bit 1, and so on: the bit of a letter is its distance from 'A'.
@returns  the PF_RV_... bits of the features that a program can use, without PF_RV_VLEN256
*/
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

/**
Detects the features of the CPU.
@returns  the PF_RV_... bits of the features that a program can use. 0 if riscv_hwprobe fails with
          another error than EPERM.

Each call asks again. The library stores the result, see cpu_get() in src/pffft_common.c.
*/
static unsigned pf_rv_features(void) {
  /* Key 3 is the base behaviour: bit 0 is IMA. Key 4 has the extensions: bit 0 is F and D, bit 1
     is C, bit 2 is V. */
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
    /* V counts only if this process may use it, and if it has version 1.0 (see the top) */
    if ((f & PF_RV_V) && !((getauxval(AT_HWCAP) & (1ul << ('V' - 'A'))) && pf_rv_vtype_is_1_0())) f &= ~PF_RV_V;
  }
  if ((f & PF_RV_V) && pf_rv_vlenb() >= 32) f |= PF_RV_VLEN256;
  return f;
}
#endif

#endif /* PF_CPU_FEATURES_RV64_H */
