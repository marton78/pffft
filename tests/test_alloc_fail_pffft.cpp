/* pffft_f32.cpp, which is C++, for test_alloc_fail.c: with its allocator */

/* before the #defines below, which must rename only the library's calls */
#include "test_alloc_fail.h"
#include <stdio.h>
#include <stdlib.h>

#define malloc test_malloc
#define free   test_free
#include "pffft_f32.cpp"
#undef malloc
#undef free
