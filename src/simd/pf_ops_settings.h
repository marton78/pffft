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

#endif
