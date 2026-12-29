/* The SIMD backend for the precision of the source that includes this file: double with
   PFFFT_PRECISION_DOUBLE, otherwise float. */
#ifndef PF_BACKEND_H
#define PF_BACKEND_H

/* IWYU pragma: begin_exports */
#ifdef PFFFT_PRECISION_DOUBLE
#  include "pf_f64.h"
#else
#  include "pf_f32.h"
#endif
/* IWYU pragma: end_exports */

#endif /* PF_BACKEND_H */
