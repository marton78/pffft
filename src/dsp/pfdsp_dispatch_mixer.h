/* Copyright (c) 2026 Marton Danoczy
   SPDX-License-Identifier: NCL */

/**
@file
@brief The table of the mixers of one SIMD variant of pfdsp (`pfdsp_dispatch.h`).

The table has one pointer for each exported function of `pf_mixer.cpp`. The public header
`pf_mixer.h` describes the functions. A new function of `pf_mixer.cpp` goes into the list below and
into `pfdsp_dispatch_names.h`.
*/

#ifndef PFDSP_DISPATCH_MIXER_H
#define PFDSP_DISPATCH_MIXER_H

#include "pf_mixer.h"
#include "pfdsp_dispatch.h"

/*
PFDSP_MIXER_FUNCTIONS(X) lists every exported function of pf_mixer.cpp, in the order of pf_mixer.h,
as X(return type, name, (parameters), (arguments)). The table, and whatever else needs all the
functions, is made from this one list.
*/
#define PFDSP_MIXER_FUNCTIONS(X) \
  X(int, have_sse_shift_mixer_impl, (void), ()) \
  X(float, shift_math_cc, \
    (const complexf *input, complexf *output, int input_size, float rate, \
     float starting_phase), \
    (input, output, input_size, rate, starting_phase)) \
  X(void, shift_table_deinit, (shift_table_data_t table_data), (table_data)) \
  X(shift_table_data_t, shift_table_init, (int table_size), (table_size)) \
  X(float, shift_table_cc, \
    (complexf *input, complexf *output, int input_size, float rate, \
     shift_table_data_t table_data, float starting_phase), \
    (input, output, input_size, rate, table_data, starting_phase)) \
  X(shift_addfast_data_t, shift_addfast_init, (float rate), (rate)) \
  X(float, shift_addfast_cc, \
    (complexf *input, complexf *output, int input_size, shift_addfast_data_t *d, \
     float starting_phase), \
    (input, output, input_size, d, starting_phase)) \
  X(float, shift_addfast_inp_c, \
    (complexf *in_out, int N_cplx, shift_addfast_data_t *d, float starting_phase), \
    (in_out, N_cplx, d, starting_phase)) \
  X(shift_unroll_data_t, shift_unroll_init, (float rate, int size), (rate, size)) \
  X(void, shift_unroll_deinit, (shift_unroll_data_t *d), (d)) \
  X(float, shift_unroll_cc, \
    (complexf *input, complexf *output, int size, shift_unroll_data_t *d, \
     float starting_phase), \
    (input, output, size, d, starting_phase)) \
  X(float, shift_unroll_inp_c, \
    (complexf *in_out, int size, shift_unroll_data_t *d, float starting_phase), \
    (in_out, size, d, starting_phase)) \
  X(shift_limited_unroll_data_t, shift_limited_unroll_init, (float rate), (rate)) \
  X(void, shift_limited_unroll_cc, \
    (const complexf *input, complexf *output, int size, shift_limited_unroll_data_t *d), \
    (input, output, size, d)) \
  X(void, shift_limited_unroll_inp_c, \
    (complexf *in_out, int size, shift_limited_unroll_data_t *d), \
    (in_out, size, d)) \
  X(shift_limited_unroll_A_sse_data_t, shift_limited_unroll_A_sse_init, \
    (float relative_freq, float phase_start_rad), \
    (relative_freq, phase_start_rad)) \
  X(void, shift_limited_unroll_A_sse_inp_c, \
    (complexf *in_out, int N_cplx, shift_limited_unroll_A_sse_data_t *d), \
    (in_out, N_cplx, d)) \
  X(shift_limited_unroll_B_sse_data_t, shift_limited_unroll_B_sse_init, \
    (float relative_freq, float phase_start_rad), \
    (relative_freq, phase_start_rad)) \
  X(void, shift_limited_unroll_B_sse_inp_c, \
    (complexf *in_out, int N_cplx, shift_limited_unroll_B_sse_data_t *d), \
    (in_out, N_cplx, d)) \
  X(shift_limited_unroll_C_sse_data_t, shift_limited_unroll_C_sse_init, \
    (float relative_freq, float phase_start_rad), \
    (relative_freq, phase_start_rad)) \
  X(void, shift_limited_unroll_C_sse_inp_c, \
    (complexf *in_out, int N_cplx, shift_limited_unroll_C_sse_data_t *d), \
    (in_out, N_cplx, d)) \
  X(void, shift_recursive_osc_init, \
    (float rate, float starting_phase, shift_recursive_osc_conf_t *conf, \
     shift_recursive_osc_t *state), \
    (rate, starting_phase, conf, state)) \
  X(void, shift_recursive_osc_update_rate, \
    (float rate, shift_recursive_osc_conf_t *conf, shift_recursive_osc_t *state), \
    (rate, conf, state)) \
  X(void, shift_recursive_osc_cc, \
    (const complexf *input, complexf *output, int size, \
     const shift_recursive_osc_conf_t *conf, shift_recursive_osc_t *state), \
    (input, output, size, conf, state)) \
  X(void, shift_recursive_osc_inp_c, \
    (complexf *output, int size, const shift_recursive_osc_conf_t *conf, \
     shift_recursive_osc_t *state), \
    (output, size, conf, state)) \
  X(void, gen_recursive_osc_c, \
    (complexf *output, int size, const shift_recursive_osc_conf_t *conf, \
     shift_recursive_osc_t *state), \
    (output, size, conf, state)) \
  X(void, shift_recursive_osc_sse_init, \
    (float rate, float starting_phase, shift_recursive_osc_sse_conf_t *conf, \
     shift_recursive_osc_sse_t *state), \
    (rate, starting_phase, conf, state)) \
  X(void, shift_recursive_osc_sse_update_rate, \
    (float rate, shift_recursive_osc_sse_conf_t *conf, shift_recursive_osc_sse_t *state), \
    (rate, conf, state)) \
  X(void, shift_recursive_osc_sse_inp_c, \
    (complexf *in_out, int N_cplx, const shift_recursive_osc_sse_conf_t *conf, \
     shift_recursive_osc_sse_t *state_ext), \
    (in_out, N_cplx, conf, state_ext))

#ifdef __cplusplus
extern "C" {
#endif

/** The mixers of one variant: a pointer to each function of the list. */
struct pfdsp_mixer_table {
#define PFDSP_MIXER_MEMBER(ret, name, params, args) ret(*name) params;
  PFDSP_MIXER_FUNCTIONS(PFDSP_MIXER_MEMBER)
#undef PFDSP_MIXER_MEMBER
};

#ifdef __cplusplus
}
#endif

#endif /* PFDSP_DISPATCH_MIXER_H */
