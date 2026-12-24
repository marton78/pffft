/* Tests PF_STACK_ARRAY (src/pf_stack_array.h), which makes the work array of a transform that gets
   none. The test checks that
   - the array has the alignment that was asked for;
   - the array overlaps neither a local variable nor the arrays of nested calls;
   - the memory is free again when the function returns.
   It does so for the vectors of the build's backend, for a vector that is aligned less than its
   size, as some AVX vectors are, and for bytes. */

#include <stdio.h>
#include <string.h>

#ifdef _MSC_VER
#  define ALWAYS_INLINE(return_type) __forceinline return_type
#  define NEVER_INLINE(return_type)  __declspec(noinline) return_type
#else
#  define ALWAYS_INLINE(return_type) inline return_type __attribute__((always_inline))
#  define NEVER_INLINE(return_type)  __attribute__((noinline)) return_type
#endif
#include "pf_stack_array.h"
#ifdef PFFFT_ENABLE_DOUBLE
#  include "simd/pf_double.h"
#else
#  include "simd/pf_float.h"
#endif

/* the size is a constant where n is one, up to the largest array that the address space has */
static_assert(stack_array_bytes<16, 100>(0) == 0, "none");
static_assert(stack_array_bytes<16, 100>(100) == 1600, "the largest n");
static_assert(stack_array_bytes<PTRDIFF_MAX, 1>(1) == PTRDIFF_MAX, "the largest array");

struct BackendVec
{
  using Vec                          = PF_OPS::Vec;
  static constexpr int        align  = PF_OPS::stack_align;
  static constexpr const char name[] = "the backend's vector";
};
struct UnderalignedVec
{
  struct Vec
  {
    float f[8];
  };
  static constexpr int        align  = 64;
  static constexpr const char name[] = "32 bytes aligned to 4, the array to 64";
};
struct Byte
{
  using Vec                          = unsigned char;
  static constexpr int        align  = 16;
  static constexpr const char name[] = "bytes, the array aligned to 16";
};

static constexpr int max_bytes = 40000; /* Emscripten's stack has 64 KB */
static bool          failed    = false;

/* Out of line and with volatile arguments: the compiler knows what the alignment and the contents
   should be and would leave out the checks. */
static NEVER_INLINE(void) fill(void* volatile p, int value, size_t bytes)
{
  memset(p, value, bytes);
}
static NEVER_INLINE(bool) holds(void* volatile p, int value, size_t bytes)
{
  const unsigned char* c = static_cast<unsigned char*>(p);
  size_t               k = 0;
  while (k < bytes && c[k] == value) ++k;
  return k == bytes;
}
static NEVER_INLINE(bool) aligned(void* volatile p, int align)
{
  return reinterpret_cast<uintptr_t>(p) % static_cast<unsigned>(align) == 0;
}

/* an array of n vectors next to a local variable, and depth more in calls of itself */
template <class T> static NEVER_INLINE(void) nested(int n, int depth)
{
  using Vec = typename T::Vec;
  unsigned char local[48];
  PF_STACK_ARRAY(Vec, a, n, max_bytes / sizeof(Vec), T::align);
  const size_t bytes = static_cast<size_t>(n) * sizeof(Vec);
  fill(local, 100 + depth, sizeof local);
  fill(a, 1 + depth, bytes);
  if (!aligned(a, T::align)) {
    printf("FAILED: %s: n=%d: not aligned\n", T::name, n);
    failed = true;
  }
  if (depth) nested<T>(n, depth - 1);
  if (!holds(local, 100 + depth, sizeof local) || !holds(a, 1 + depth, bytes)) {
    printf("FAILED: %s: n=%d: overwritten\n", T::name, n);
    failed = true;
  }
}

template <class T> static void test()
{
  const int size = sizeof(typename T::Vec);
  for (int n = 0; n <= 70; ++n) nested<T>(n, 3);
  nested<T>(max_bytes / size, 0);
  /* 40 MB if the arrays stayed */
  for (int k = 0; k < 1000; ++k) nested<T>(max_bytes / size, 0);
  printf("%s: %d bytes, aligned to %d\n", T::name, size, T::align);
}

int main()
{
  test<BackendVec>();
  test<UnderalignedVec>();
  test<Byte>();
  if (failed) return 1;
  printf("ok\n");
  return 0;
}
