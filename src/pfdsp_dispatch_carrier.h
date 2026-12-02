/* Internal: the table of pfdsp's carrier generators (pf_carrier.h), one
   pointer per exported function of pf_carrier.cpp, for a SIMD variant
   (pfdsp_dispatch.h). Includes pf_carrier.h, so no file includes this and
   pf_mixer.h or pf_cic.h (GitHub issue #152). */

#ifndef PFDSP_DISPATCH_CARRIER_H
#define PFDSP_DISPATCH_CARRIER_H

#include "pf_carrier.h"
#include "pfdsp_dispatch.h"

/* Every exported function of pf_carrier.cpp, in the order of
   pf_carrier.h, as X(return type, name, (parameters), (arguments)): the
   table and whatever else needs them all is made from this one list. */
#define PFDSP_CARRIER_FUNCTIONS(X) \
  X(void, generate_dc_f, (float *output, int size), (output, size)) \
  X(void, generate_dc_s16, (short *output, int size), (output, size)) \
  X(void, generate_pos_fs4_f, (float *output, int size), (output, size)) \
  X(void, generate_pos_fs4_s16, (short *output, int size), (output, size)) \
  X(void, generate_neg_fs4_f, (float *output, int size), (output, size)) \
  X(void, generate_neg_fs4_s16, (short *output, int size), (output, size)) \
  X(void, generate_dc_pos_fs4_s16, (short *output, int size), (output, size)) \
  X(void, generate_dc_neg_fs4_s16, (short *output, int size), (output, size)) \
  X(void, generate_pos_neg_fs4_s16, (short *output, int size), (output, size)) \
  X(void, generate_dc_pos_neg_fs4_s16, (short *output, int size), (output, size)) \
  X(void, generate_pos_neg_fs2_s16, (short *output, int size), (output, size)) \
  X(void, generate_dc_pos_neg_fs2_s16, (short *output, int size), (output, size))

#ifdef __cplusplus
extern "C" {
#endif

struct pfdsp_carrier_table {
#define PFDSP_CARRIER_MEMBER(ret, name, params, args) ret(*name) params;
  PFDSP_CARRIER_FUNCTIONS(PFDSP_CARRIER_MEMBER)
#undef PFDSP_CARRIER_MEMBER
};

#ifdef __cplusplus
}
#endif

#endif /* PFDSP_DISPATCH_CARRIER_H */
