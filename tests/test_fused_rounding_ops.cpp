/* The operations of test_fused_rounding.c, on inputs where one rounding and two give different
   results.

   With the machine epsilon e and a small integer k, the inputs are a = 1 + k*e and b = 1 - k*e.
   Their product is 1 - k*k*e*e, which rounds to 1:
   - a*b - 1 with one rounding is -k*k*e*e.
   - a*b - 1 with a rounding of the product first is 0. */

#include <float.h>
#include <stdio.h>

#include <type_traits>

#ifdef _MSC_VER
#  define ALWAYS_INLINE(return_type) __forceinline return_type
#  define NEVER_INLINE(return_type)  __declspec(noinline) return_type
#else
#  define ALWAYS_INLINE(return_type) inline return_type __attribute__((always_inline))
#  define NEVER_INLINE(return_type)  __attribute__((noinline)) return_type
#endif

/* Where the backend must round once: in the builds that target an FMA instruction for vectors of
   this precision. The macros of the compiler decide this, not those of the backend, so that the
   test fails if a backend stops using the instruction.

   Elsewhere, both results are right:
   - SSE, AVX and 32-bit NEON without FMA, and WebAssembly, round twice.
   - Relaxed SIMD of WebAssembly leaves the choice to the engine.
   - The scalar and the RISC-V backend write a*b + c as an expression. The compiler and its mode of
     contraction (-ffp-contract) decide there. */
#if defined(PFFFT_SIMD_DISABLE)
#  define ONE_ROUNDING 0
#elif defined(__FMA__) /* x86 */
#  define ONE_ROUNDING 1
#elif (defined(__aarch64__) && defined(__ARM_NEON)) || defined(_M_ARM64)
#  define ONE_ROUNDING 1
#elif defined(PFFFT_ENABLE_DOUBLE) /* none of the backends below has double precision */
#  define ONE_ROUNDING 0
#elif defined(__ARM_NEON) && defined(__ARM_FEATURE_FMA) /* 32-bit Arm */
#  define ONE_ROUNDING 1
#elif defined(PFFFT_ENABLE_HELIUM) && defined(__ARM_FEATURE_MVE) && (__ARM_FEATURE_MVE & 2)
#  define ONE_ROUNDING 1
#elif defined(__ALTIVEC__)
#  define ONE_ROUNDING 1
#else
#  define ONE_ROUNDING 0
#endif

#ifdef PFFFT_ENABLE_DOUBLE
#  include "simd/pf_double.h"
#else
#  include "simd/pf_float.h"
#endif

namespace {

using Scalar = PF_OPS::Scalar;

constexpr int max_lanes = 8;
struct Inputs
{
  Scalar a[max_lanes], b[max_lanes], one[max_lanes], minus_one[max_lanes];
  Scalar want[max_lanes]; /* k*k*e*e */
};

/* The number of lanes that are wrong. sign is that of the expected result. */
NEVER_INLINE(int) check(const char* op, const Scalar* got, const Inputs& in, int sign, int lanes)
{
  int once = 0, twice = 0;
  for (int k = 0; k < lanes; ++k) {
    if (got[k] == sign * in.want[k]) ++once;
    else if (got[k] == 0) ++twice;
  }
  const int wrong = lanes - once - (ONE_ROUNDING ? 0 : twice);
  printf("%s%s: of %d lanes, %d with one rounding, %d with two, %d wrong\n",
         wrong ? "FAILED: " : "", op, lanes, once, twice, wrong);
  return wrong;
}

template <class Ops> ALWAYS_INLINE(typename Ops::Reg) load(const Scalar* p)
{
  typename Ops::Union u;
  for (int k = 0; k < Ops::lanes; ++k) u.f[k] = p[k];
  return u.v;
}
template <class Ops> int check(const char* op, typename Ops::Reg got, const Inputs& in, int sign)
{
  typename Ops::Union u;
  u.v = got;
  return check(op, u.f, in, sign, Ops::lanes);
}

/* The 256-bit operations of the backends that have them (the struct Wide). They round once. */
template <class Ops, class = void> struct WideTest
{
  static int errors(const Inputs&) { return 0; }
};
template <class Ops> struct WideTest<Ops, std::void_t<typename Ops::Wide>>
{
  static int errors(const Inputs& in)
  {
    using Wide                = typename Ops::Wide;
    using Vec                 = typename Wide::Vec;
    static constexpr int size = sizeof(Vec) / sizeof(Scalar);
    static_assert(ONE_ROUNDING && size <= max_lanes, "the 256-bit kernels need FMA");
    const Vec a = Wide::load(in.a), b = Wide::load(in.b);
    Scalar    got[max_lanes];
    Wide::store(got, Wide::madd(a, b, Wide::load(in.minus_one)));
    int wrong = check("Wide::madd", got, in, -1, size);
    Wide::store(got, Wide::msub(a, b, Wide::load(in.one)));
    wrong += check("Wide::msub", got, in, -1, size);
    Wide::store(got, Wide::nmadd(a, b, Wide::load(in.one)));
    return wrong + check("Wide::nmadd", got, in, 1, size);
  }
};

/* the operations of one struct of the backend */
template <class Ops> int errors(const char* name)
{
  /* volatile: the compiler would calculate with constants itself */
  const volatile Scalar one = 1;
  const Scalar          e   = one * Scalar(sizeof(Scalar) == 4 ? FLT_EPSILON : DBL_EPSILON);

  Inputs in;
  for (int k = 0; k < max_lanes; ++k) {
    const Scalar x  = Scalar(k + 1) * e;
    in.a[k]         = one + x;
    in.b[k]         = one - x;
    in.one[k]       = one;
    in.minus_one[k] = -one;
    in.want[k]      = x * x;
  }
  printf("%s, %s\n", name, ONE_ROUNDING ? "one rounding is required" : "one rounding or two");
  const typename Ops::Reg a = load<Ops>(in.a), b = load<Ops>(in.b);
  return check<Ops>("VMADD", VMADD(a, b, load<Ops>(in.minus_one)), in, -1) +
         check<Ops>("VNMADD", VNMADD(a, b, load<Ops>(in.one)), in, 1) + WideTest<Ops>::errors(in);
}

} /* namespace */

extern "C" int fused_rounding_errors(void)
{
  int wrong = errors<PF_OPS>(VARCH);
#ifdef PF_OPS_EIGHT
  wrong += errors<PF_OPS_EIGHT>("eight lanes");
#endif
  return wrong;
}
