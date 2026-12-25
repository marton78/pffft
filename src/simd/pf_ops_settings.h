/* The settings of a backend. The headers of the backends use them, so pf_float.h
   and pf_double.h include this file before those. */
#ifndef PF_OPS_SETTINGS_H
#define PF_OPS_SETTINGS_H

/* The values of PF_OPS_ARITHMETIC: how the macros of the arithmetic call the
   functions of the struct. pf_ops.h explains them. */
#define PF_ARITHMETIC_CALLS     1
#define PF_ARITHMETIC_NO_MADD   2
#define PF_ARITHMETIC_HALVES    3
#define PF_ARITHMETIC_OPERATORS 4

/* How the kernels that also reorder (fft/finalize_reorder.hpp) access their
   streams: by whole vectors, or by pairs of scalars, each pair at its own place.
   A backend that has the functions for pairs says in its member pair_access where
   the kernels use them (pf_avx_double.h). The other backends have no such
   member, which means none. */
namespace {
enum class PairAccess { none, loads, loads_and_stores };
} /* namespace */

#endif
