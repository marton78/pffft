/* the allocator of test_alloc_fail.c, which the library's sources compiled
   into the test call instead of malloc and free */
#ifndef TEST_ALLOC_FAIL_H
#define TEST_ALLOC_FAIL_H

#include <stddef.h>

#ifdef __cplusplus
extern "C"
{
#endif
void* test_malloc(size_t n);
void  test_free(void* p);
#ifdef __cplusplus
}
#endif

#endif
