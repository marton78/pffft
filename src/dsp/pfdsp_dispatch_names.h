// Copyright (c) 2026 Marton Danoczy
// SPDX-License-Identifier: NCL

// Internal: the names of one copy of pf_mixer.cpp or pf_carrier.cpp in a
// build that dispatches at run time (pfdsp_dispatch.h). Every exported
// function of the two files takes the prefix PFDSP_VARIANT_PREFIX,
// pfdsp_<tag>_ with the tag the variant's name in lower case and other
// characters as '_' (pfdsp_x86_64_, pfdsp_x86_64_v3_; on 32-bit Arm
// pfdsp_scalar_, pfdsp_neon_), so that the copies
// can be linked together and the tools tell them apart. The public names
// are those of the dispatcher (pfdsp_dispatch_mixer.cpp,
// pfdsp_dispatch_carrier.cpp). pf_cic.cpp has one copy and keeps its
// names.
//
// pf_mixer.cpp and pf_carrier.cpp include this file twice under
// PFDSP_DISPATCH: first, before their header, for the prefixed names and a
// PFDSP_EXPORT that exports nothing; then, after their functions, with
// PFDSP_DISPATCH_TABLE_MIXER or PFDSP_DISPATCH_TABLE_CARRIER defined, for
// the copy's table (pfdsp_dispatch_mixer.h, pfdsp_dispatch_carrier.h),
// named PFDSP_VARIANT_PREFIX followed by mixer_table or carrier_table. The
// second time drops the names, so that the table's members keep the
// public names in every file.

#ifndef PFDSP_DISPATCH_NAMES_H
#define PFDSP_DISPATCH_NAMES_H

// the baseline: the copy that pf_mixer.cpp and pf_carrier.cpp are
// themselves; a variant's file defines the prefix and includes them
#ifndef PFDSP_VARIANT_PREFIX
#  if defined(__arm__) && !defined(__aarch64__)
#    define PFDSP_VARIANT_PREFIX pfdsp_scalar_
#  else
#    define PFDSP_VARIANT_PREFIX pfdsp_x86_64_
#  endif
#endif

#define PFDSP_VCAT_(a, b) a##b
#define PFDSP_VCAT(a, b) PFDSP_VCAT_(a, b)
#define PFDSP_VNAME(name) PFDSP_VCAT(PFDSP_VARIANT_PREFIX, name)

// the copies export nothing: the shared library exports the dispatcher's
// functions only
#if (defined(__GNUC__) || defined(__clang__)) && !defined(_WIN32) && !defined(__CYGWIN__)
#  define PFDSP_EXPORT __attribute__((visibility("hidden")))
#else
#  define PFDSP_EXPORT
#endif

// pf_mixer.cpp
#define have_sse_shift_mixer_impl PFDSP_VNAME(have_sse_shift_mixer_impl)
#define shift_math_cc PFDSP_VNAME(shift_math_cc)
#define shift_table_deinit PFDSP_VNAME(shift_table_deinit)
#define shift_table_init PFDSP_VNAME(shift_table_init)
#define shift_table_cc PFDSP_VNAME(shift_table_cc)
#define shift_addfast_init PFDSP_VNAME(shift_addfast_init)
#define shift_addfast_cc PFDSP_VNAME(shift_addfast_cc)
#define shift_addfast_inp_c PFDSP_VNAME(shift_addfast_inp_c)
#define shift_unroll_init PFDSP_VNAME(shift_unroll_init)
#define shift_unroll_deinit PFDSP_VNAME(shift_unroll_deinit)
#define shift_unroll_cc PFDSP_VNAME(shift_unroll_cc)
#define shift_unroll_inp_c PFDSP_VNAME(shift_unroll_inp_c)
#define shift_limited_unroll_init PFDSP_VNAME(shift_limited_unroll_init)
#define shift_limited_unroll_cc PFDSP_VNAME(shift_limited_unroll_cc)
#define shift_limited_unroll_inp_c PFDSP_VNAME(shift_limited_unroll_inp_c)
#define shift_limited_unroll_A_sse_init PFDSP_VNAME(shift_limited_unroll_A_sse_init)
#define shift_limited_unroll_A_sse_inp_c PFDSP_VNAME(shift_limited_unroll_A_sse_inp_c)
#define shift_limited_unroll_B_sse_init PFDSP_VNAME(shift_limited_unroll_B_sse_init)
#define shift_limited_unroll_B_sse_inp_c PFDSP_VNAME(shift_limited_unroll_B_sse_inp_c)
#define shift_limited_unroll_C_sse_init PFDSP_VNAME(shift_limited_unroll_C_sse_init)
#define shift_limited_unroll_C_sse_inp_c PFDSP_VNAME(shift_limited_unroll_C_sse_inp_c)
#define shift_recursive_osc_init PFDSP_VNAME(shift_recursive_osc_init)
#define shift_recursive_osc_update_rate PFDSP_VNAME(shift_recursive_osc_update_rate)
#define shift_recursive_osc_cc PFDSP_VNAME(shift_recursive_osc_cc)
#define shift_recursive_osc_inp_c PFDSP_VNAME(shift_recursive_osc_inp_c)
#define gen_recursive_osc_c PFDSP_VNAME(gen_recursive_osc_c)
#define shift_recursive_osc_sse_init PFDSP_VNAME(shift_recursive_osc_sse_init)
#define shift_recursive_osc_sse_update_rate PFDSP_VNAME(shift_recursive_osc_sse_update_rate)
#define shift_recursive_osc_sse_inp_c PFDSP_VNAME(shift_recursive_osc_sse_inp_c)

// pf_carrier.cpp
#define generate_dc_f PFDSP_VNAME(generate_dc_f)
#define generate_dc_s16 PFDSP_VNAME(generate_dc_s16)
#define generate_pos_fs4_f PFDSP_VNAME(generate_pos_fs4_f)
#define generate_pos_fs4_s16 PFDSP_VNAME(generate_pos_fs4_s16)
#define generate_neg_fs4_f PFDSP_VNAME(generate_neg_fs4_f)
#define generate_neg_fs4_s16 PFDSP_VNAME(generate_neg_fs4_s16)
#define generate_dc_pos_fs4_s16 PFDSP_VNAME(generate_dc_pos_fs4_s16)
#define generate_dc_neg_fs4_s16 PFDSP_VNAME(generate_dc_neg_fs4_s16)
#define generate_pos_neg_fs4_s16 PFDSP_VNAME(generate_pos_neg_fs4_s16)
#define generate_dc_pos_neg_fs4_s16 PFDSP_VNAME(generate_dc_pos_neg_fs4_s16)
#define generate_pos_neg_fs2_s16 PFDSP_VNAME(generate_pos_neg_fs2_s16)
#define generate_dc_pos_neg_fs2_s16 PFDSP_VNAME(generate_dc_pos_neg_fs2_s16)

#else  // the second time: the table of the copy

#undef have_sse_shift_mixer_impl
#undef shift_math_cc
#undef shift_table_deinit
#undef shift_table_init
#undef shift_table_cc
#undef shift_addfast_init
#undef shift_addfast_cc
#undef shift_addfast_inp_c
#undef shift_unroll_init
#undef shift_unroll_deinit
#undef shift_unroll_cc
#undef shift_unroll_inp_c
#undef shift_limited_unroll_init
#undef shift_limited_unroll_cc
#undef shift_limited_unroll_inp_c
#undef shift_limited_unroll_A_sse_init
#undef shift_limited_unroll_A_sse_inp_c
#undef shift_limited_unroll_B_sse_init
#undef shift_limited_unroll_B_sse_inp_c
#undef shift_limited_unroll_C_sse_init
#undef shift_limited_unroll_C_sse_inp_c
#undef shift_recursive_osc_init
#undef shift_recursive_osc_update_rate
#undef shift_recursive_osc_cc
#undef shift_recursive_osc_inp_c
#undef gen_recursive_osc_c
#undef shift_recursive_osc_sse_init
#undef shift_recursive_osc_sse_update_rate
#undef shift_recursive_osc_sse_inp_c
#undef generate_dc_f
#undef generate_dc_s16
#undef generate_pos_fs4_f
#undef generate_pos_fs4_s16
#undef generate_neg_fs4_f
#undef generate_neg_fs4_s16
#undef generate_dc_pos_fs4_s16
#undef generate_dc_neg_fs4_s16
#undef generate_pos_neg_fs4_s16
#undef generate_dc_pos_neg_fs4_s16
#undef generate_pos_neg_fs2_s16
#undef generate_dc_pos_neg_fs2_s16

#  if defined(PFDSP_DISPATCH_TABLE_MIXER)
#    include "pfdsp_dispatch_mixer.h"
#    define PFDSP_MIXER_ENTRY(ret, name, params, args) PFDSP_VNAME(name),
const struct pfdsp_mixer_table PFDSP_VNAME(mixer_table) = {PFDSP_MIXER_FUNCTIONS(PFDSP_MIXER_ENTRY)};
#  elif defined(PFDSP_DISPATCH_TABLE_CARRIER)
#    include "pfdsp_dispatch_carrier.h"
#    define PFDSP_CARRIER_ENTRY(ret, name, params, args) PFDSP_VNAME(name),
const struct pfdsp_carrier_table PFDSP_VNAME(carrier_table) = {PFDSP_CARRIER_FUNCTIONS(PFDSP_CARRIER_ENTRY)};
#  else
#    error "pfdsp_dispatch_names.h: the second time, define PFDSP_DISPATCH_TABLE_MIXER or PFDSP_DISPATCH_TABLE_CARRIER"
#  endif

#endif  // PFDSP_DISPATCH_NAMES_H
