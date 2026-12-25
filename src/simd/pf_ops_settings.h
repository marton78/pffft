/* The values of the two settings with which a backend chooses how the macros of
   its operations call the functions of its struct: PF_OPS_ARITHMETIC and
   PF_OPS_SHUFFLES. pf_ops.h explains the values. The headers of the backends
   use them, so pf_float.h and pf_double.h include this file before those. */
#ifndef PF_OPS_SETTINGS_H
#define PF_OPS_SETTINGS_H

#define PF_ARITHMETIC_CALLS     1
#define PF_ARITHMETIC_NO_MADD   2
#define PF_ARITHMETIC_HALVES    3
#define PF_ARITHMETIC_OPERATORS 4

#define PF_SHUFFLES_IN_ORDER 1
#define PF_SHUFFLES_OUT_LAST 2
#define PF_SHUFFLES_DIRECT   3

/* How the kernels that also reorder (fft/finalize_reorder.hpp) access their
   streams: by whole vectors, or by pairs of scalars, each pair at its own place.
   A backend that has the functions for pairs says in its member pair_access where
   the kernels use them (pf_avx_double.h). The other backends have no such
   member, which means none. */
namespace {
enum class PairAccess { none, loads, loads_and_stores };
} /* namespace */

#endif
