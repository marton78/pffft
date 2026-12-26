/* What the passes can do beyond their plain loops: the prefetches, the flags of a pass
   (PF_ALL, PF_LINES, ...), their thresholds in a setup, and with_flags(), which finds the kernel
   for the flags of a pass.

   Contract: A flag chooses how a pass uses the memory and the registers. The result has the
   same bits with every flag, if the compiler contracts only within an expression
   (butterflies.hpp).

   Needs: nothing from the files before it.

   License: see pffft_priv_impl.hpp. */

/*
  Prefetching the output of the radix passes (x86).

  Out of L1 these passes are bound by their stores: each iteration writes to
  2 to 8 output streams. On a Xeon 6975P-C, perf counted 40-50% of the cycles
  of the real transform stalled on a full store buffer, with no more L1/L2
  traffic than without the prefetches; the lines of the store misses
  apparently do not arrive fast enough. Prefetching each output stream
  PF_PREFETCH_DIST bytes ahead made the transforms out of L1 up to 40%
  faster on Intel CPUs (Xeon 6975P-C, Xeon Platinum 8573C, Core i7-8700B);
  docs/benchmarks.md has the numbers. A read prefetch measured as good as one
  for writing (PREFETCHW), and every x86 with SSE has it.

  - Passes over arrays of less than the setup's prefetch_min_real or
    prefetch_min_complex bytes (pffft_tuning_t, half the L1 data cache on
    Intel, 24 KiB on its Xeons) mostly stay in L1, where the
    prefetches cost 0.5-5%. All passes of a transform write the same
    number of vectors, so the transform picks the kernels once, with the
    prefetches or without, both from one loop: f<PF_ALL> or
    f<0> (call(), forward() or backward() of the pass's template).
    Deciding in each kernel instead cost up to 4% at small n.
  - Not in the complex passes of radix 5, where they cost more than they gave
    (see CplxPass<L, 5>).
  - AMD Zen cores did not gain (up to 6% slower with gcc and 14% with MSVC
    at single lengths), so their prefetch thresholds are "never"
    (pffft_tuning.h). A build whose compiler targets Zen
    (-march=znverN, which -march=native picks on compilers that know the
    CPU) leaves the prefetching code out altogether, as the build option
    PFFFT_DISABLE_PREFETCH does. That changes the layout of the rest, which
    moved single short lengths either way (EPYC 7763 with MSVC: -9.5% to
    +14% at n = 64 and 96).
  - Never on WebAssembly, where Emscripten's _mm_prefetch does nothing.
  - Not with eight lanes in double precision, with a vector per
    cache line: on a Xeon Platinum 8573C its complex transforms of 24 KiB
    to 1 MiB ran 1 to 32% slower with the prefetches than without (and so
    up to 24% slower than four lanes), at any distance from 128 to 512
    bytes; without them they are 1 to 67% faster than four lanes. So the
    struct of that backend (Avx512F64x8) has no prefetch(). Single
    precision with eight lanes (32-byte vectors) gains from them, as four
    lanes do.
*/
namespace {
/* Whether the build has prefetches at all. The option PFFFT_DISABLE_PREFETCH
   leaves them out. */
#if defined(PFFFT_DISABLE_PREFETCH) || defined(__EMSCRIPTEN__) || defined(__wasm__)
constexpr bool prefetch_code = false;
#else
constexpr bool prefetch_code = true;
#endif
/* Whether the compiler targets AMD Zen. The passes then do not prefetch their
   output. Extend the list when compilers add later Zen targets. */
#if defined(__znver1__) || defined(__znver2__) || defined(__znver3__) || defined(__znver4__) || \
    defined(__znver5__) || defined(__znver6__)
constexpr bool zen_target = true;
#else
constexpr bool zen_target = false;
#endif
/* the distance in bytes: a constant, which the compiler folds into the
   instruction */
constexpr int PF_PREFETCH_DIST = 128;

/* Prefetches the line PF_PREFETCH_DIST bytes after (Dir = +1) or before (Dir = -1) each of the
   pointers. The passes call this function and prefetch_rows() if they have the flag PF_ALL:

     if (F & PF_ALL) prefetch<L, +1>(y0, y2);

   The comment above says where that pays, and which passes and builds leave it out. A layout
   without prefetches never has the flag.

   Near the ends of a pass the address lies outside the array. A prefetch never faults there. C++
   does not allow computing such a pointer, so transform_body hides the arrays from the compiler
   (the comment there says how). An address computed with integers would be allowed everywhere. But
   Clang does not fold the offset into the instruction then. That cost an instruction per prefetch
   and up to 5% on a Core i7-8700B.

   The test of the flag stands at the call, not in the function. The function would get its
   arguments without the flag too. They are not used then, but Clang makes other loops: some of
   radix 4 and 6 for 64-bit Arm get 5 to 8% longer.

   The parameters are references because Clang rejects pointers by value (-Werror=align-mismatch):
   the deduced type P points to vectors with a larger alignment than Vec has in some backends. The
   function uses the addresses only, so the alignment does not matter. */
template <class L, int Dir, class... P> ALWAYS_INLINE(void) prefetch([[maybe_unused]] const P&... p)
{
  if constexpr (L::prefetch) (L::Ops::prefetch((const char*) p + Dir * PF_PREFETCH_DIST), ...);
}

/* prefetch<L, +1>() for N rows at the same distance (in vectors) from each other: row0,
   row0 + distance, ... It is a recursion because Clang reloads some of the addresses from the stack
   if a loop computes them. */
template <class L, int N>
ALWAYS_INLINE(void) prefetch_rows(const typename L::Vec* row0, int distance)
{
  if constexpr (N > 1) prefetch_rows<L, N - 1>(row0, distance);
  prefetch<L, +1>(row0 + (N - 1) * distance);
}

/* Prefetches the lines at the start of N rows for writing. The rows are as in prefetch_rows(). Only
   for L::wide. */
template <class L, int N>
ALWAYS_INLINE(void) prefetch_rows_to_write(const typename L::Vec* row0, int distance)
{
  if constexpr (N > 1) prefetch_rows_to_write<L, N - 1>(row0, distance);
  L::Wide::prefetchw(row0 + (N - 1) * distance);
}
} /* namespace */

/* The flags of the passes. Fft::pf_flags() computes them for a whole transform, from the size of
   its arrays in bytes and from the thresholds of the setup (PassThresholds). It sets only flags for
   which the layout has kernels. All passes of a transform get the same flags, except the first pass
   of a backward real transform (first_pass_flags()). */
namespace {
/* The pass prefetches its output. For arrays of at least pf_min bytes. */
constexpr int PF_ALL = 1;
/* Only for first_pass_flags(): no pass reads this flag. For arrays of at least pf_min/2 bytes. */
constexpr int PF_FIRST = 2;
/* A pass that can store whole 64-byte lines does so. For arrays of at least ln_min bytes. */
constexpr int PF_LINES = 4;
/* A radix-4 pass with twiddles holds two rows per 256-bit register, if it can and does not store
   whole lines. For arrays of rows_min to rows_max bytes. */
constexpr int PF_ROWS = 8;
/* The last complex pass holds each element [re | im] in one 256-bit register. There is a flag for
   each radix of this pass: 4, 6 and 8. For arrays of ri_min to ri4_max, ri6_max or ri8_max
   bytes. */
constexpr int PF_RI4 = 16;
constexpr int PF_RI6 = 32;
constexpr int PF_RI8 = 64;

/* The flags of the first pass of a backward real transform, whose passes have the flags pf. This
   pass writes to an array that the transform has not touched before, and that is often not in the
   L1 cache. Without prefetches its stores stall already from half of the threshold on (f64 real
   1920 to 2560 on Xeons: 2 to 9%). PF_ROWS has no effect where l1 is 1. It is left out, because
   Clang makes a longer driver with it. */
constexpr int first_pass_flags(int pf) { return (pf & PF_FIRST ? PF_ALL : 0) | (pf & PF_LINES); }

/* The flags of a kernel are a template argument, F. So the compiler makes a function of its own for
   each set of flags, without tests of flags in its loops. The flags pf of a pass are known only at
   run time. with_flags() turns them into the template argument.

   Example:
     with_flags<L, 0, PF_ALL>(pf, [&](auto flags) ALWAYS_INLINE_LAMBDA { passf3<flags>(l1); });
   calls passf3<PF_ALL>(l1) if pf has PF_ALL and the layout L has prefetches, else passf3<0>(l1). */

/* the flags whose kernels exist in the layout L */
template <class L>
constexpr int layout_flags = (L::prefetch ? PF_ALL : 0) | (L::whole_lines ? PF_LINES : 0) |
                             (L::wide ? PF_ROWS | PF_RI4 | PF_RI6 | PF_RI8 : 0);

/* The flags F as a type. The value of an object of this type is a constant, so the object can be a
   template argument. */
template <int F> struct FlagSet
{
  constexpr operator int() const { return F; }
};

/* Calls call(FlagSet<F>{}). F has the flags Always and those flags of Choice that pf has, each only
   if the layout L has it. pf is tested once per flag of Choice. */
template <class L, int Always, int Choice, class Call>
ALWAYS_INLINE(void) with_flags([[maybe_unused]] int pf, const Call& call)
{
  constexpr int always = Always & layout_flags<L>, choice = Choice & layout_flags<L>;
  if constexpr (choice == 0) {
    call(FlagSet<always>{});
  } else {
    constexpr int flag = choice & -choice; /* the lowest one */
    if (pf & flag) with_flags<L, always | flag, choice - flag>(pf, call);
    else with_flags<L, always, choice - flag>(pf, call);
  }
}

/* Tells the compiler that condition is true. A kernel uses this function for what the choice of the
   kernel guarantees. If the condition is false, the behaviour is undefined. So each kernel has an
   assert with the same condition, which stops a Debug build. */
ALWAYS_INLINE(void) assume(bool condition)
{
  if (!condition) __builtin_unreachable();
}

/* The thresholds of a setup, in bytes. They come from its tuning (pffft_tuning_t):
   - pf_min from prefetch_min_*;
   - ln_min from whole_lines_min_*;
   - rows_min and rows_max from wide_rows_min_* and wide_rows_max_*;
   - ri_min and ri*_max from wide_ri_min_complex and wide_ri*_max_complex, only for complex
     transforms.
   The last two groups exist only with L::wide. */
template <bool Wide>
struct PassThresholds
{
  size_t pf_min, ln_min;
  /* true: the split transform moves its data in one sweep over all levels
     (split_level_sweeps_min_*; Fft::find_route). false: it has a sweep per level. */
  bool compose;
};
/* written out, not derived from the other: the setup stays a type of
   standard layout */
template <>
struct PassThresholds<true>
{
  size_t pf_min, ln_min;
  size_t rows_min, rows_max;
  size_t ri_min, ri4_max, ri6_max, ri8_max;
  bool   compose;
};
} /* namespace */
