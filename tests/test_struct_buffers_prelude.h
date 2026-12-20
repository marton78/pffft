/* the attributes of test_struct_buffers_impl.h. SB_ALIGN: the buffers are
   aligned to one vector of the four-lane scalar code, which debug builds
   assert: 16 bytes for float, 32 for double */
#ifndef TEST_STRUCT_BUFFERS_PRELUDE_H
#define TEST_STRUCT_BUFFERS_PRELUDE_H

#if defined(__GNUC__) || defined(__clang__)
#  define NOINLINE __attribute__((noinline))
#  define SB_ALIGN __attribute__((aligned(32)))
#else
#  define NOINLINE
#  define SB_ALIGN
#endif

#endif
