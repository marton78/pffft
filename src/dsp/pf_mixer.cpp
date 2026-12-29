// Copyright (c) 2014 Andras Retzler
// Copyright (c) 2020 Hayati Ayguen
// SPDX-License-Identifier: BSD-3-Clause

/**
@file
@brief The mixers (`pf_mixer.h`): each multiplies a complex signal by a carrier, which shifts all
frequencies of the signal.

A mixer multiplies each sample x[n] by the phasor exp(i·φ(n)). The phase φ(n) is φ0 + n·w,
where φ0 is the starting phase and w the phase increment per sample. `shift_addfast_*` is one
sample ahead, with φ0 + (n+1)·w. E starts at φ0 = 0. The mixers differ in how they compute the
phasors, which is where the time goes. `pf_mixer.h` calls them algorithms A to J:

    Algorithm  Functions                          The phasors come from
    A          shift_math_cc                      cosf and sinf for each sample
    B          shift_table_*                      a table of a quarter period of the sine
    C          shift_addfast_*                    the phasor of a block of 4, times 4 constants
    D          shift_unroll_*                     a starting phasor times a table, one per sample
    E          shift_limited_unroll_*             as D: a table of 128 entries, in blocks of 128
    F, G, H    shift_limited_unroll_A/B/C_sse_*   as E, with SIMD; three layouts of the table
    I          shift_recursive_osc_*              8 oscillators that a recursion advances
    J          shift_recursive_osc_sse_*          as I, 4 oscillators with SIMD

**Units.** `rate` is the frequency of the carrier in turns per sample, so w = 2·π·rate. There is
one exception: the recursive oscillators (I and J, and `gen_recursive_osc_c`) advance by only
π·rate per sample, because they do not double `rate` as the other mixers do. The API keeps this
behaviour: a change would shift the signals of the programs that use these functions. Phases are in
radians. `starting_phase` is φ0. The names with `_cc` take an input and an output array of complex
samples, those with `_inp_c` work in place. A sample is `complexf`, with the real part `i` and the
imaginary part `q`.

**Carrying on.** To continue a signal in the next call, a mixer either returns the phase of the next
sample, or keeps it in its state (E to J).

In a build with runtime dispatch, this file is compiled several times, for several instruction sets
(`pfdsp_dispatch.h`). `pfdsp_dispatch_names.h` then gives the functions of each copy their own names
and defines the table of the copy. The `_sse_` mixers use the SIMD macros of pffft, so they are not
tied to SSE.
*/

#ifdef PFDSP_DISPATCH
#include "pfdsp_dispatch_names.h"  // in a build with runtime dispatch: the names of this copy
#endif
// The public header is the first header with declarations, so that the compiler finds an include
// that the public header lacks.
#include "pf_mixer.h"
#include "pf_cplx.h"

#include <cmath>
#include <cstdlib>

// Standard C++ does not define M_PI, so the file defines pi: in double (PI_D), for the code that
// takes whole turns off a phase at once, and in float (PI). The float PI is off by 8.7e-8. The
// loops of shift_math_cc() and shift_table_cc(), and the functions that make tables, wrap their
// running phase with PI. So their phase also drifts by 1.7e-7 radians per turn that is taken off.
#define PI_D 3.14159265358979323846
#define PI float(PI_D)

/// Computes the phase for the next call of a mixer that returns it: p + n·w, brought into the
/// range from -π to π.
///
/// The computation is in double. n·w is many turns for a long block, and its rounding in float
/// would be an error of the phase. The turns that are taken off are of 2·PI_D, not 2·PI, because
/// the error of the float PI grows with every turn.
///
/// @param p  the starting phase of this call
/// @param n  the number of samples of this call
/// @param w  the phase increment per sample
/// @returns the phase
static float next_phase(float p, int n, float w)
{
    double a = double(p) + double(n) * double(w);
    return float(a - rint(a * (1.0 / (2 * PI_D))) * (2 * PI_D));
}

// ---- the macros of the compiler and the target ----


#if defined(__GNUC__)
#  define ALWAYS_INLINE(return_type) inline return_type __attribute__ ((always_inline))
#  define RESTRICT __restrict
#elif defined(_MSC_VER)
#  define ALWAYS_INLINE(return_type) __forceinline return_type
#  define RESTRICT __restrict
#else
#  define ALWAYS_INLINE(return_type) inline return_type
#  define RESTRICT
#endif


// PF_MIXER_NEON_VST2: gen_recursive_osc_c() stores its phasors with NEON's interleaving store (see
// there). Only Clang for 32-bit Arm with NEON and without the fused multiply-add (FMA) of VFPv4
// does so. With FMA, the store would make the results differ:
// 1. The interleaving store takes the phasors from vector registers.
// 2. Clang would then keep the phasors in vector registers, also for the recursion, and it does not
//    fuse a product and a sum there.
// 3. shift_recursive_osc_cc() computes the same recursion on scalars, where Clang does fuse.
// 4. So the two functions would compute phasors that differ in their last bits.
#if defined(__clang__) && defined(__arm__) && !defined(__aarch64__) && defined(__ARM_NEON) && \
    !defined(__ARM_FEATURE_FMA) && !defined(PFFFT_SIMD_DISABLE)
#  define PF_MIXER_NEON_VST2 1
#  include <arm_neon.h>
#endif

// PF_MIXER_FPU_D16 marks shift_recursive_osc_cc() and shift_recursive_osc_inp_c(). GCC for 32-bit
// Arm with NEON uses 32 double registers (D32), and then the loops of these two functions spill
// more and are slower than with 16 registers (VFPv3-D16, the armhf baseline of Debian and Ubuntu).
// Their scalar code needs no NEON. So the attribute compiles them for the FPU with 16 registers,
// with the fused multiply-add of VFPv4 where the build has it. The arithmetic is the same.
// gen_recursive_osc_c() does not have the mark. The _sse_ mixers cannot have it: they need NEON,
// which this FPU setting does not have.
#if defined(__GNUC__) && !defined(__clang__) && defined(__arm__) && !defined(__aarch64__) && \
    defined(__ARM_NEON)
#  if defined(__ARM_FEATURE_FMA)
#    define PF_MIXER_FPU_D16 __attribute__((target("fpu=vfpv4-d16")))
#  else
#    define PF_MIXER_FPU_D16 __attribute__((target("fpu=vfpv3-d16")))
#  endif
#else
#  define PF_MIXER_FPU_D16
#endif

// PF_MIXER_NO_SLP marks shift_addfast_inp_c(). For 32-bit Arm with NEON, the straight-line (SLP)
// vectoriser of GCC turns the eight scalar stores per iteration of the function into two 128-bit
// stores. It writes the results to the stack one float at a time and reads them back as vectors,
// which is slower than the scalar code. Without the SLP vectoriser, GCC stores the results as the
// scalar code does.
#if defined(__GNUC__) && !defined(__clang__) && defined(__arm__) && !defined(__aarch64__) && \
    defined(__ARM_NEON)
#  define PF_MIXER_NO_SLP __attribute__((optimize("no-tree-slp-vectorize")))
#else
#  define PF_MIXER_NO_SLP
#endif

// The _sse_ mixers use the SIMD macros of pffft (simd/pf_f32.h). Their data have 4 lanes
// (PF_SHIFT_LIMITED_SIMD_SZ, PF_SHIFT_RECURSIVE_SIMD_SSE_SZ), as every SIMD backend of pffft has.
// Where there is no backend (PFFFT_SIMD_DISABLE, or none for the target), the mixers use the scalar
// code with four lanes. pffft itself uses that code only with PFFFT_SCALVEC_ENABLED.
#ifndef PFFFT_SCALVEC_ENABLED
#  define PFFFT_SCALVEC_ENABLED 1
#endif
#include "../simd/pf_f32.h"
#if SIMD_SZ != 4
#  error "pf_mixer.cpp needs SIMD vectors of 4 floats (simd/pf_f32.h)"
#endif
namespace {
/// The SIMD backend. The macros of the operations look for the name Ops.
using Ops = PF_OPS;
}

/*
PF_MIXER_SSE_NO_CONTRACT marks the _sse_ loops in the scalar code with four lanes under GCC. There,
the loops are compiled without contraction.

The compiler makes several copies of the same update of the phasor: one that the call carries on
with, and one that it stores for the next call. GCC (13 to 15) groups the lanes of these copies
differently (its straight-line, SLP, vectoriser) and then fuses different multiply-adds. A signal
that is processed in two calls would then get other last bits than the same signal in one call.
Unfused, the copies round alike, where floats are computed in float (not with the excess precision
of x87).

Clang contracts only within an expression by default, which is safe. With contraction across
statements (-ffp-contract=fast, the default of icx), the results of two calls can differ from those
of one call where the loops are inlined into their caller. icc and nvc++ define __GNUC__ but warn
about the attribute.
*/
#if defined(PFFFT_SIMD_DISABLE) && defined(__GNUC__) && !defined(__clang__) && \
    !defined(__INTEL_COMPILER) && !defined(__NVCOMPILER)
#  define PF_MIXER_SSE_NO_CONTRACT __attribute__((optimize("fp-contract=off")))
#else
#  define PF_MIXER_SSE_NO_CONTRACT
#endif

// VLOAD and VSTORE are unaligned here, because the buffers of the callers, and the states in the
// data structures, can be unaligned.
#define VLOAD(ptr)     VLOAD_UNALIGNED(ptr)
#define VSTORE(ptr, v) VSTORE_UNALIGNED(ptr, v)

/// Says whether the `_sse_` mixers exist.
///
/// @returns 1: they are built on every target
int have_sse_shift_mixer_impl()
{
    return 1;
}


// ---- algorithm A: cosf and sinf for each sample ----

/// Mixes with `cosf` and `sinf` of the phase of each sample.
///
/// @param input           the input samples
/// @param output          the output samples, not the same array as `input`
/// @param input_size      the number of samples
/// @param rate            turns per sample
/// @param starting_phase  the phase of the first sample, in radians
/// @returns the phase of the next sample, in [0, 2π]
float shift_math_cc(const complexf *input, complexf* output, int input_size, float rate, float starting_phase)
{
    rate*=2;
    float phase=starting_phase;
    float phase_increment=rate*PI;
    float cosval, sinval;
    for(int i=0;i<input_size; i++)
    {
        cosval=cosf(phase);
        sinval=sinf(phase);
        // the sample in, times the phasor cosval + i*sinval
        const complexf& in = input[i];
        complexf& out = output[i];
        out.i=cosval*in.i-sinval*in.q;
        out.q=sinval*in.i+cosval*in.q;
        phase+=phase_increment;
        while(phase>2*PI) phase-=2*PI;
        while(phase<0) phase+=2*PI;
    }
    return phase;
}

// ---- algorithm B: a table of sines ----

/// Makes the sine table of algorithm B. The table has sin(k/table_size · π/2) for k = 0 to
/// table_size-1. The caller frees it with `shift_table_deinit()`.
///
/// @param table_size  the number of entries
/// @returns the table
/// @note The function does not check the result of `malloc()`.
shift_table_data_t shift_table_init(int table_size)
{
    shift_table_data_t output;
    output.table=static_cast<float*>(malloc(sizeof(float)*table_size));
    output.table_size=table_size;
    for(int i=0;i<table_size;i++)
    {
        output.table[i]=sinf((float(i)/table_size)*(PI/2));
    }
    return output;
}

/// Frees the table of `shift_table_init()`.
///
/// @param table_data  the table
void shift_table_deinit(shift_table_data_t table_data)
{
    free(table_data.table);
}


/// Mixes with a sine table. The table covers a quarter period, which the loop divides into the
/// quadrants 0 to 3. In the quadrants 0 and 2, the sine of a sample is that of the phase rounded
/// down to an entry of the table, and the cosine that of the phase rounded up. In the quadrants 1
/// and 3, it is the other way round.
///
/// @param input           the input samples
/// @param output          the output samples, not the same array as `input`
/// @param input_size      the number of samples
/// @param rate            turns per sample
/// @param table_data      the table of `shift_table_init()`
/// @param starting_phase  the phase of the first sample, in radians, any value
/// @returns the phase of the next sample, in [0, 2π]
float shift_table_cc(complexf* input, complexf* output, int input_size, float rate, shift_table_data_t table_data, float starting_phase)
{
    rate*=2;
    // The quadrant and the index below need a phase in [0, 2*PI], as the loop keeps it. So whole
    // turns are taken off the starting phase, in double, which is exact enough and quick for a
    // large one.
    float phase=float(starting_phase-floor(starting_phase/(2*PI_D))*(2*PI_D));
    float phase_increment=rate*PI;
    float cosval, sinval;
    for(int i=0;i<input_size; i++)
    {
        int sin_index, cos_index, temp_index, sin_sign, cos_sign;
        // 0 to 3, and 4 at exactly 2*PI, where the index 0 gives sin 0 and cos about 1
        int quadrant=int(phase/(PI/2.0f));
        float vphase=phase-quadrant*(PI/2.0f);
        sin_index=int(vphase/(PI/2.0f)*table_data.table_size);
        // rounding at the edge of a quadrant can take vphase just outside [0, PI/2)
        if(sin_index<0) sin_index=0;
        if(sin_index>=table_data.table_size) sin_index=table_data.table_size-1;
        cos_index=table_data.table_size-1-sin_index;
        if(quadrant&1) // in the quadrants 1 and 3
        {
            temp_index=sin_index;
            sin_index=cos_index;
            cos_index=temp_index;
        }
        sin_sign=(quadrant>1)?-1:1; // minus in the quadrants 2 and 3
        cos_sign=(quadrant&&quadrant<3)?-1:1; // minus in the quadrants 1 and 2
        sinval=sin_sign*table_data.table[sin_index];
        cosval=cos_sign*table_data.table[cos_index];
        // the sample in, times the phasor cosval + i*sinval
        const complexf& in = input[i];
        complexf& out = output[i];
        out.i=cosval*in.i-sinval*in.q;
        out.q=sinval*in.i+cosval*in.q;
        phase+=phase_increment;
        while(phase>2*PI) phase-=2*PI;
        while(phase<0) phase+=2*PI;
    }
    return phase;
}

// ---- algorithm C: one block of 4 samples at a time ----

/// Computes the constants of algorithm C: the phasors exp(i·j·w) for j = 1 to 4.
///
/// @param rate  turns per sample
/// @returns the constants
shift_addfast_data_t shift_addfast_init(float rate)
{
    shift_addfast_data_t output;
    output.phase_increment=2*rate*PI;
    for(int i=0;i<4;i++)
    {
        output.dsin[i]=sinf(output.phase_increment*(i+1));
        output.dcos[i]=cosf(output.phase_increment*(i+1));
    }
    return output;
}

// shift_addfast_cc and shift_addfast_inp_c reach the samples through a float* to their parts, which
// alternate (i, q, i, q, ...). shift_limited_unroll_inp_c and shift_recursive_osc_cc read the
// members .i and .q, and store through such a float*. The other mixers use the members for both.
// With the members, these four functions are slower on some CPUs or compilers, by up to 19 % on a
// Cortex-A55.

// SADF_L1(j) computes phasor j (0 to 3) of a block: the start phasor, which is the last phasor of
// the block before, times the constant phasor exp(i·(j+1)·w). SADF_L2(j) multiplies sample 4*i+j
// by phasor j and writes the product.
#define SADF_L1(j) \
    cos_vals_ ## j = cos_start * dcos_ ## j - sin_start * dsin_ ## j; \
    sin_vals_ ## j = sin_start * dcos_ ## j + cos_start * dsin_ ## j;

#define SADF_L2(j) \
    { \
        const int offset = 2*(4*i+j); \
        out[offset]=(cos_vals_ ## j)*in[offset]-(sin_vals_ ## j)*in[offset+1]; \
        out[offset+1]=(sin_vals_ ## j)*in[offset]+(cos_vals_ ## j)*in[offset+1]; \
    }

/// Mixes four samples at a time. Sample number n gets the phase starting_phase + (n+1)·w, one
/// sample ahead of the other mixers.
///
/// @param input           the input samples
/// @param output          the output samples, not the same array as `input`
/// @param input_size      the number of samples, a multiple of 4. The function leaves the rest of
///                        `output` unwritten, but the returned phase counts it.
/// @param d               the constants of `shift_addfast_init()`
/// @param starting_phase  the phase before the first sample, in radians
/// @returns the phase for the next call, in [-π, π]
float shift_addfast_cc(complexf *input, complexf* output, int input_size, shift_addfast_data_t* d, float starting_phase)
{
    const float* in = &input->i;
    float* out = &output->i;
    float cos_start=cosf(starting_phase);
    float sin_start=sinf(starting_phase);
    float cos_vals_0, cos_vals_1, cos_vals_2, cos_vals_3,
        sin_vals_0, sin_vals_1, sin_vals_2, sin_vals_3,
        dsin_0 = d->dsin[0], dsin_1 = d->dsin[1], dsin_2 = d->dsin[2], dsin_3 = d->dsin[3],
        dcos_0 = d->dcos[0], dcos_1 = d->dcos[1], dcos_2 = d->dcos[2], dcos_3 = d->dcos[3];

    for(int i=0;i<input_size/4; i++)
    {
        SADF_L1(0)
        SADF_L1(1)
        SADF_L1(2)
        SADF_L1(3)
        SADF_L2(0)
        SADF_L2(1)
        SADF_L2(2)
        SADF_L2(3)
        cos_start = cos_vals_3;
        sin_start = sin_vals_3;
    }
    return next_phase(starting_phase, input_size, d->phase_increment);
}

#undef SADF_L2


#define SADF_L2(j) \
    { \
        float* x = samples + 2*(4*i+j); \
        tmp_inp_cos = x[0]; \
        tmp_inp_sin = x[1]; \
        x[0]=(cos_vals_ ## j)*tmp_inp_cos - (sin_vals_ ## j)*tmp_inp_sin; \
        x[1]=(sin_vals_ ## j)*tmp_inp_cos + (cos_vals_ ## j)*tmp_inp_sin; \
    }

/// `shift_addfast_cc()` in place. It computes the same phases.
///
/// @param in_out          the samples
/// @param N_cplx          the number of samples, a multiple of 4
/// @param d               the constants of `shift_addfast_init()`
/// @param starting_phase  the phase before the first sample, in radians
/// @returns the phase for the next call, in [-π, π]
PF_MIXER_NO_SLP float shift_addfast_inp_c(complexf *in_out, int N_cplx, shift_addfast_data_t* d, float starting_phase)
{
    float* samples = &in_out->i;
    float cos_start=cosf(starting_phase);
    float sin_start=sinf(starting_phase);
    float tmp_inp_cos, tmp_inp_sin,
        cos_vals_0, cos_vals_1, cos_vals_2, cos_vals_3,
        sin_vals_0, sin_vals_1, sin_vals_2, sin_vals_3,
        dsin_0 = d->dsin[0], dsin_1 = d->dsin[1], dsin_2 = d->dsin[2], dsin_3 = d->dsin[3],
        dcos_0 = d->dcos[0], dcos_1 = d->dcos[1], dcos_2 = d->dcos[2], dcos_3 = d->dcos[3];

    for(int i=0;i<N_cplx/4; i++)
    {
        SADF_L1(0)
        SADF_L1(1)
        SADF_L1(2)
        SADF_L1(3)
        SADF_L2(0)
        SADF_L2(1)
        SADF_L2(2)
        SADF_L2(3)
        cos_start = cos_vals_3;
        sin_start = sin_vals_3;
    }
    return next_phase(starting_phase, N_cplx, d->phase_increment);
}

#undef SADF_L1
#undef SADF_L2


// ---- algorithm D: a table with the phasors of a block ----

/// Makes the table of algorithm D: the phasors exp(i·(k+1)·w) for k = 0 to size-1. The caller
/// frees it with `shift_unroll_deinit()`.
///
/// @param rate  turns per sample
/// @param size  the number of entries: the longest block that the mixer can take
/// @returns the table
/// @note The function does not check the results of `malloc()`.
shift_unroll_data_t shift_unroll_init(float rate, int size)
{
    shift_unroll_data_t output;
    output.phase_increment=2*rate*PI;
    output.size = size;
    output.dsin=static_cast<float*>(malloc(sizeof(float)*size));
    output.dcos=static_cast<float*>(malloc(sizeof(float)*size));
    float myphase = 0;
    for(int i=0;i<size;i++)
    {
        myphase += output.phase_increment;
        while(myphase>PI) myphase-=2*PI;
        while(myphase<-PI) myphase+=2*PI;
        output.dsin[i]=sinf(myphase);
        output.dcos[i]=cosf(myphase);
    }
    return output;
}

/// Frees the table of `shift_unroll_init()` and sets its pointers to NULL.
///
/// @param d  the table, or NULL
void shift_unroll_deinit(shift_unroll_data_t* d)
{
    if (!d)
        return;
    free(d->dsin);
    free(d->dcos);
    d->dsin = NULL;
    d->dcos = NULL;
}

/// Mixes with the phasor of the first sample and the table of phasors.
///
/// @param input           the input samples
/// @param output          the output samples, not the same array as `input`
/// @param input_size      the number of samples, at most `d->size`. The function does not check
///                        this.
/// @param d               the table of `shift_unroll_init()`
/// @param starting_phase  the phase of the first sample, in radians
/// @returns the phase of the next sample, in [-π, π]
float shift_unroll_cc(complexf *input, complexf* output, int input_size, shift_unroll_data_t* d, float starting_phase)
{
    float cos_start = cosf(starting_phase);
    float sin_start = sinf(starting_phase);
    float cos_val = cos_start, sin_val = sin_start;
    for(int i=0;i<input_size; i++)
    {
        const complexf& in = input[i];
        complexf& out = output[i];
        out.i = cos_val*in.i - sin_val*in.q;
        out.q = sin_val*in.i + cos_val*in.q;
        // the phasor of the next sample
        cos_val = cos_start * d->dcos[i] - sin_start * d->dsin[i];
        sin_val = sin_start * d->dcos[i] + cos_start * d->dsin[i];
    }
    return next_phase(starting_phase, input_size, d->phase_increment);
}

/// `shift_unroll_cc()` in place.
///
/// @param in_out          the samples
/// @param size            the number of samples, at most `d->size`
/// @param d               the table of `shift_unroll_init()`
/// @param starting_phase  the phase of the first sample, in radians
/// @returns the phase of the next sample, in [-π, π]
float shift_unroll_inp_c(complexf* in_out, int size, shift_unroll_data_t* d, float starting_phase)
{
    float cos_start = cosf(starting_phase);
    float sin_start = sinf(starting_phase);
    float cos_val = cos_start, sin_val = sin_start;
    for(int i=0;i<size; i++)
    {
        float inp_i = in_out[i].i;
        float inp_q = in_out[i].q;
        in_out[i].i = cos_val*inp_i - sin_val*inp_q;
        in_out[i].q = sin_val*inp_i + cos_val*inp_q;
        // the phasor of the next sample
        cos_val = cos_start * d->dcos[i] - sin_start * d->dsin[i];
        sin_val = sin_start * d->dcos[i] + cos_start * d->dsin[i];
    }
    return next_phase(starting_phase, size, d->phase_increment);
}


// ---- algorithm E: a small table, blocks of 128 ----

/// Makes the state of algorithm E: a table of the phasors exp(i·(k+1)·w) for k = 0 to 127, and
/// the phasor of the next sample, which starts at phase 0.
///
/// @param rate  turns per sample
/// @returns the state
shift_limited_unroll_data_t shift_limited_unroll_init(float rate)
{
    shift_limited_unroll_data_t output;
    output.phase_increment=2*rate*PI;
    float myphase = 0;
    for(int i=0; i < PF_SHIFT_LIMITED_UNROLL_SIZE; i++)
    {
        myphase += output.phase_increment;
        while(myphase>PI) myphase-=2*PI;
        while(myphase<-PI) myphase+=2*PI;
        output.dcos[i] = cosf(myphase);
        output.dsin[i] = sinf(myphase);
    }
    output.complex_phase.i = 1.0F;
    output.complex_phase.q = 0.0F;
    return output;
}

/// Mixes in blocks of 128 samples. After each block, the phasor is divided by its modulus, so that
/// its modulus does not drift away from 1.
///
/// @param input   the input samples
/// @param output  the output samples, not the same array as `input`
/// @param size    the number of samples, a multiple of 4. The function does not write the rest of
///                `output`.
/// @param d       the state of `shift_limited_unroll_init()`, which the function advances
void shift_limited_unroll_cc(const complexf *input, complexf* output, int size, shift_limited_unroll_data_t* d)
{
    float cos_start = d->complex_phase.i;
    float sin_start = d->complex_phase.q;
    float cos_val = cos_start, sin_val = sin_start, mag;
    while (size > 0)
    {
        int N = (size >= PF_SHIFT_LIMITED_UNROLL_SIZE) ? PF_SHIFT_LIMITED_UNROLL_SIZE : size;
        for(int i=0;i<N/PF_SHIFT_LIMITED_SIMD_SZ; i++ )
        {
            for(int j=0; j<PF_SHIFT_LIMITED_SIMD_SZ; j++)
            {
                const int k = PF_SHIFT_LIMITED_SIMD_SZ*i+j;
                const complexf& in = input[k];
                complexf& out = output[k];
                out.i = cos_val*in.i - sin_val*in.q;
                out.q = sin_val*in.i + cos_val*in.q;
                // the phasor of the next sample
                cos_val = cos_start * d->dcos[k] - sin_start * d->dsin[k];
                sin_val = sin_start * d->dcos[k] + cos_start * d->dsin[k];
            }
        }
        // the phasor of the next block, with modulus 1
        mag = sqrtf(cos_val * cos_val + sin_val * sin_val);
        cos_val /= mag;
        sin_val /= mag;
        cos_start = cos_val;
        sin_start = sin_val;

        input += N;
        output += N;
        size -= N;
    }
    d->complex_phase.i = cos_val;
    d->complex_phase.q = sin_val;
}

/// `shift_limited_unroll_cc()` in place.
///
/// @param in_out  the samples
/// @param N_cplx  the number of samples, a multiple of 4
/// @param d       the state of `shift_limited_unroll_init()`, which the function advances
void shift_limited_unroll_inp_c(complexf* in_out, int N_cplx, shift_limited_unroll_data_t* d)
{
    float inp_i[PF_SHIFT_LIMITED_SIMD_SZ];
    float inp_q[PF_SHIFT_LIMITED_SIMD_SZ];
    // "starts" is the phasor of the first sample of a block, "vals" that of the current sample
    float cos_start = d->complex_phase.i;
    float sin_start = d->complex_phase.q;
    float cos_val = cos_start, sin_val = sin_start, mag;
    while (N_cplx)
    {
        int N = (N_cplx >= PF_SHIFT_LIMITED_UNROLL_SIZE) ? PF_SHIFT_LIMITED_UNROLL_SIZE : N_cplx;
        float* samples = &in_out->i;
        for(int i=0;i<N/PF_SHIFT_LIMITED_SIMD_SZ; i++ )
        {
            for(int j=0; j<PF_SHIFT_LIMITED_SIMD_SZ; j++)
                inp_i[j] = in_out[PF_SHIFT_LIMITED_SIMD_SZ*i+j].i;
            for(int j=0; j<PF_SHIFT_LIMITED_SIMD_SZ; j++)
                inp_q[j] = in_out[PF_SHIFT_LIMITED_SIMD_SZ*i+j].q;
            for(int j=0; j<PF_SHIFT_LIMITED_SIMD_SZ; j++)
            {
                const int k = PF_SHIFT_LIMITED_SIMD_SZ*i+j;
                float* y = samples + 2*k;
                y[0] = cos_val*inp_i[j] - sin_val*inp_q[j];
                y[1] = sin_val*inp_i[j] + cos_val*inp_q[j];
                // the phasor of the next sample
                cos_val = cos_start * d->dcos[k] - sin_start * d->dsin[k];
                sin_val = sin_start * d->dcos[k] + cos_start * d->dsin[k];
            }
        }
        // the phasor of the next block, with modulus 1
        mag = sqrtf(cos_val * cos_val + sin_val * sin_val);
        cos_val /= mag;
        sin_val /= mag;
        cos_start = cos_val;
        sin_start = sin_val;

        in_out += N;
        N_cplx -= N;
    }
    d->complex_phase.i = cos_start;
    d->complex_phase.q = sin_start;
}


// ---- algorithm F: SIMD, one table for cos and one for sin ----

/**
Makes the state of algorithm F: a table and the phasors of the first 4 samples. Entry g of the table
is the phasor exp(i·4·(g+1)·w). Times the phasors of the first 4 samples of a block, it gives
those of the samples 4·(g+1) to 4·(g+1)+3 of the block.

The layout is two tables, one of cos and one of sin. Each value is stored 4 times, so that a vector
load gives the same value in all lanes.

The struct has the fields `dcos_blk` and `dsin_blk` for later parallel versions (pf_mixer.h). The
function sets them to 0, and no function reads them.

@param relative_freq    turns per sample
@param phase_start_rad  the phase of the first sample, in radians
@returns the state
*/
shift_limited_unroll_A_sse_data_t shift_limited_unroll_A_sse_init(float relative_freq, float phase_start_rad)
{
    shift_limited_unroll_A_sse_data_t output;
    float myphase;

    output.phase_increment = 2*relative_freq*PI;

    myphase = 0.0F;
    for (int i = 0; i < PF_SHIFT_LIMITED_UNROLL_SIZE + PF_SHIFT_LIMITED_SIMD_SZ; i += PF_SHIFT_LIMITED_SIMD_SZ)
    {
        for (int k = 0; k < PF_SHIFT_LIMITED_SIMD_SZ; k++)
        {
            myphase += output.phase_increment;
            while(myphase>PI) myphase-=2*PI;
            while(myphase<-PI) myphase+=2*PI;
        }
        output.dcos[i] = cosf(myphase);
        output.dsin[i] = sinf(myphase);
        for (int k = 1; k < PF_SHIFT_LIMITED_SIMD_SZ; k++)
        {
            output.dcos[i+k] = output.dcos[i];
            output.dsin[i+k] = output.dsin[i];
        }
    }

    output.dcos_blk = 0.0F;
    output.dsin_blk = 0.0F;

    myphase = phase_start_rad;
    for (int i = 0; i < PF_SHIFT_LIMITED_SIMD_SZ; i++)
    {
        output.phase_state_i[i] = cosf(myphase);
        output.phase_state_q[i] = sinf(myphase);
        myphase += output.phase_increment;
        while(myphase>PI) myphase-=2*PI;
        while(myphase<-PI) myphase+=2*PI;
    }
    return output;
}


// The steps of the _sse_ mixers. They take four complex numbers at a time, the real parts in one
// vector and the imaginary parts in the other. The steps are macros, because with inline functions
// GCC makes more instructions for some loops: with the scalar backend, GCC vectorizes these lines
// only if they stand in the loop itself.
static_assert(PF_SHIFT_LIMITED_SIMD_SZ == Ops::lanes && PF_SHIFT_RECURSIVE_SIMD_SSE_SZ == Ops::lanes &&
              PF_SHIFT_LIMITED_UNROLL_SIZE % Ops::lanes == 0, "a block of a mixer has whole vectors");

// out_re + i*out_im = (re + i*im) * (cos_vals + i*sin_vals). The outputs must be other variables
// than the inputs. VMADD(a, b, c) is a*b + c, and VNMADD(a, b, c) is c - a*b (simd/pf_ops.h).
#define ROTATE_FOUR(re, im, cos_vals, sin_vals, out_re, out_im)                    \
    do {                                                                           \
        out_re = VNMADD( im, sin_vals, VMUL(re, cos_vals) );                       \
        out_im = VMADD( im, cos_vals, VMUL(re, sin_vals) );                        \
    } while (0)

// u[0..3] *= cos_vals + i*sin_vals, for complex u
#define MIX_FOUR(u, cos_vals, sin_vals)                                            \
    do {                                                                           \
        v4sf inp_re, inp_im, product_re, product_im, out_a, out_b;                 \
        UNINTERLEAVE2( VLOAD(u), VLOAD((u)+4), inp_re, inp_im );                   \
        ROTATE_FOUR( inp_re, inp_im, cos_vals, sin_vals, product_re, product_im ); \
        INTERLEAVE2( product_re, product_im, out_a, out_b );                       \
        VSTORE( u, out_a );                                                        \
        VSTORE( (u)+4, out_b );                                                    \
    } while (0)

// vals /= |vals|, so that the modulus does not drift away from 1. An estimate of 1/|vals|, as from
// _mm_rsqrt_ps(), causes more spikes in the spectrum. With the square root and the divisions, the
// spectrum is comparable to that of shift_math_cc(). The square root and the divisions are slow
// with blocks of 64 samples, and fast enough with blocks of 128 (PF_SHIFT_LIMITED_UNROLL_SIZE).
#define NORMALIZE_FOUR(cos_vals, sin_vals)                                               \
    do {                                                                                 \
        const v4sf mag = VSQRT( VMADD( cos_vals, cos_vals, VMUL(sin_vals, sin_vals) ) ); \
        cos_vals = VDIV( cos_vals, mag );                                                \
        sin_vals = VDIV( sin_vals, mag );                                                \
    } while (0)


/// Mixes in place in blocks of 128 samples, four at a time, with the state of
/// `shift_limited_unroll_A_sse_init()`. After each block, the phasors are divided by their moduli.
///
/// @param in_out  the samples
/// @param N_cplx  the number of samples, a multiple of 4. Otherwise the loop does not end, and
///                writes past the array.
/// @param d       the state of `shift_limited_unroll_A_sse_init()`, which the function advances
PF_MIXER_SSE_NO_CONTRACT void shift_limited_unroll_A_sse_inp_c(complexf* in_out, int N_cplx, shift_limited_unroll_A_sse_data_t* d)
{
    // "starts": the phasors of the first 4 samples of a block, "vals": those of the current 4
    v4sf cos_starts = VLOAD( &d->phase_state_i[0] );
    v4sf sin_starts = VLOAD( &d->phase_state_q[0] );
    v4sf cos_vals = cos_starts;
    v4sf sin_vals = sin_starts;
    float * RESTRICT p_trig_cos_tab;
    float * RESTRICT p_trig_sin_tab;
    float * RESTRICT u = &in_out->i;

    while (N_cplx)
    {
        const int NB = (N_cplx >= PF_SHIFT_LIMITED_UNROLL_SIZE) ? PF_SHIFT_LIMITED_UNROLL_SIZE : N_cplx;
        int B = NB;
        p_trig_cos_tab = &d->dcos[0];
        p_trig_sin_tab = &d->dsin[0];
        while (B)
        {
            MIX_FOUR(u, cos_vals, sin_vals);
            u += 8;
            // the phasors of the next 4 samples: those of the block, turned by the table
            const v4sf trig_cos = VLOAD(p_trig_cos_tab), trig_sin = VLOAD(p_trig_sin_tab);
            ROTATE_FOUR(trig_cos, trig_sin, cos_starts, sin_starts, cos_vals, sin_vals);
            p_trig_cos_tab += 4;
            p_trig_sin_tab += 4;
            B -= 4;
        }
        N_cplx -= NB;
        // the phasors of the next block, with modulus 1
        NORMALIZE_FOUR(cos_vals, sin_vals);
        cos_starts = cos_vals;
        sin_starts = sin_vals;
    }
    VSTORE( &d->phase_state_i[0], cos_starts );
    VSTORE( &d->phase_state_q[0], sin_starts );
}


// ---- algorithm G: SIMD, a table of pairs of scalars cos, sin ----

/**
Makes the state of algorithm G: a table and the phasors of the first 4 samples. Entry g of the table
is the phasor exp(i·4·(g+1)·w). Times the phasors of the first 4 samples of a block, it gives
those of the samples 4·(g+1) to 4·(g+1)+3 of the block.

The layout is one table of pairs of scalars cos, sin. Each pair is stored twice, and the loop
unpacks it, so that each vector has the same value in all lanes.

The struct has the fields `dcos_blk` and `dsin_blk` for later parallel versions (pf_mixer.h). The
function sets them to 0, and no function reads them.

@param relative_freq    turns per sample
@param phase_start_rad  the phase of the first sample, in radians
@returns the state
*/
shift_limited_unroll_B_sse_data_t shift_limited_unroll_B_sse_init(float relative_freq, float phase_start_rad)
{
    shift_limited_unroll_B_sse_data_t output;
    float myphase;

    output.phase_increment = 2*relative_freq*PI;

    myphase = 0.0F;
    for (int i = 0; i < PF_SHIFT_LIMITED_UNROLL_SIZE + PF_SHIFT_LIMITED_SIMD_SZ; i += PF_SHIFT_LIMITED_SIMD_SZ)
    {
        for (int k = 0; k < PF_SHIFT_LIMITED_SIMD_SZ; k++)
        {
            myphase += output.phase_increment;
            while(myphase>PI) myphase-=2*PI;
            while(myphase<-PI) myphase+=2*PI;
        }
        output.dtrig[i+0] = cosf(myphase);
        output.dtrig[i+1] = sinf(myphase);
        output.dtrig[i+2] = output.dtrig[i+0];
        output.dtrig[i+3] = output.dtrig[i+1];
    }

    output.dcos_blk = 0.0F;
    output.dsin_blk = 0.0F;

    myphase = phase_start_rad;
    for (int i = 0; i < PF_SHIFT_LIMITED_SIMD_SZ; i++)
    {
        output.phase_state_i[i] = cosf(myphase);
        output.phase_state_q[i] = sinf(myphase);
        myphase += output.phase_increment;
        while(myphase>PI) myphase-=2*PI;
        while(myphase<-PI) myphase+=2*PI;
    }
    return output;
}


/// Mixes in place in blocks of 128 samples, four at a time, with the state of
/// `shift_limited_unroll_B_sse_init()`. After each block, the phasors are divided by their moduli.
///
/// @param in_out  the samples
/// @param N_cplx  the number of samples, a multiple of 4. Otherwise the loop does not end, and
///                writes past the array.
/// @param d       the state of `shift_limited_unroll_B_sse_init()`, which the function advances
PF_MIXER_SSE_NO_CONTRACT void shift_limited_unroll_B_sse_inp_c(complexf* in_out, int N_cplx, shift_limited_unroll_B_sse_data_t* d)
{
    // "starts": the phasors of the first 4 samples of a block, "vals": those of the current 4
    v4sf cos_starts = VLOAD( &d->phase_state_i[0] );
    v4sf sin_starts = VLOAD( &d->phase_state_q[0] );
    v4sf cos_vals = cos_starts;
    v4sf sin_vals = sin_starts;
    float * RESTRICT p_trig_tab;
    float * RESTRICT u = &in_out->i;

    while (N_cplx)
    {
        const int NB = (N_cplx >= PF_SHIFT_LIMITED_UNROLL_SIZE) ? PF_SHIFT_LIMITED_UNROLL_SIZE : N_cplx;
        int B = NB;
        p_trig_tab = &d->dtrig[0];
        while (B)
        {
            MIX_FOUR(u, cos_vals, sin_vals);
            u += 8;
            // the phasors of the next 4 samples: those of the block, turned by the table
            const v4sf trig = VLOAD(p_trig_tab);
            v4sf trig_cos, trig_sin;
            UNINTERLEAVE2(trig, trig, trig_cos, trig_sin);
            ROTATE_FOUR(trig_cos, trig_sin, cos_starts, sin_starts, cos_vals, sin_vals);
            p_trig_tab += 4;
            B -= 4;
        }
        N_cplx -= NB;
        // the phasors of the next block, with modulus 1
        NORMALIZE_FOUR(cos_vals, sin_vals);
        cos_starts = cos_vals;
        sin_starts = sin_vals;
    }
    VSTORE( &d->phase_state_i[0], cos_starts );
    VSTORE( &d->phase_state_q[0], sin_starts );
}


// ---- algorithm H: SIMD, a table of blocks of 4 cos and 4 sin ----

/**
Makes the state of algorithm H: a table and the phasors of the first 4 samples. Entry g of the table
is the phasor exp(i·4·(g+1)·w). Times the phasors of the first 4 samples of a block, it gives
those of the samples 4·(g+1) to 4·(g+1)+3 of the block.

The layout is one table of blocks of 4 cos and 4 sin. Each value is stored 4 times, so that a vector
load gives the same value in all lanes.

The struct has the fields `dcos_blk` and `dsin_blk` for later parallel versions (pf_mixer.h). The
function sets them to 0, and no function reads them.

@param relative_freq    turns per sample
@param phase_start_rad  the phase of the first sample, in radians
@returns the state
*/
shift_limited_unroll_C_sse_data_t shift_limited_unroll_C_sse_init(float relative_freq, float phase_start_rad)
{
    shift_limited_unroll_C_sse_data_t output;
    float myphase;

    output.phase_increment = 2*relative_freq*PI;

    myphase = 0.0F;
    for (int i = 0; i < PF_SHIFT_LIMITED_UNROLL_SIZE + PF_SHIFT_LIMITED_SIMD_SZ; i += PF_SHIFT_LIMITED_SIMD_SZ)
    {
        for (int k = 0; k < PF_SHIFT_LIMITED_SIMD_SZ; k++)
        {
            myphase += output.phase_increment;
            while(myphase>PI) myphase-=2*PI;
            while(myphase<-PI) myphase+=2*PI;
        }
        output.dinterl_trig[2*i] = cosf(myphase);
        output.dinterl_trig[2*i+4] = sinf(myphase);
        for (int k = 1; k < PF_SHIFT_LIMITED_SIMD_SZ; k++)
        {
            output.dinterl_trig[2*i+k] = output.dinterl_trig[2*i];
            output.dinterl_trig[2*i+k+4] = output.dinterl_trig[2*i+4];
        }
    }

    output.dcos_blk = 0.0F;
    output.dsin_blk = 0.0F;

    myphase = phase_start_rad;
    for (int i = 0; i < PF_SHIFT_LIMITED_SIMD_SZ; i++)
    {
        output.phase_state_i[i] = cosf(myphase);
        output.phase_state_q[i] = sinf(myphase);
        myphase += output.phase_increment;
        while(myphase>PI) myphase-=2*PI;
        while(myphase<-PI) myphase+=2*PI;
    }
    return output;
}


/// Mixes in place in blocks of 128 samples, four at a time, with the state of
/// `shift_limited_unroll_C_sse_init()`. After each block, the phasors are divided by their moduli.
///
/// @param in_out  the samples
/// @param N_cplx  the number of samples, a multiple of 4. Otherwise the loop does not end, and
///                writes past the array.
/// @param d       the state of `shift_limited_unroll_C_sse_init()`, which the function advances
PF_MIXER_SSE_NO_CONTRACT void shift_limited_unroll_C_sse_inp_c(complexf* in_out, int N_cplx, shift_limited_unroll_C_sse_data_t* d)
{
    // "starts": the phasors of the first 4 samples of a block, "vals": those of the current 4
    v4sf cos_starts = VLOAD( &d->phase_state_i[0] );
    v4sf sin_starts = VLOAD( &d->phase_state_q[0] );
    v4sf cos_vals = cos_starts;
    v4sf sin_vals = sin_starts;
    float * RESTRICT p_trig_tab;
    float * RESTRICT u = &in_out->i;

    while (N_cplx)
    {
        const int NB = (N_cplx >= PF_SHIFT_LIMITED_UNROLL_SIZE) ? PF_SHIFT_LIMITED_UNROLL_SIZE : N_cplx;
        int B = NB;
        p_trig_tab = &d->dinterl_trig[0];
        while (B)
        {
            MIX_FOUR(u, cos_vals, sin_vals);
            u += 8;
            // the phasors of the next 4 samples: those of the block, turned by the table
            const v4sf trig_cos = VLOAD(p_trig_tab), trig_sin = VLOAD(p_trig_tab+4);
            ROTATE_FOUR(trig_cos, trig_sin, cos_starts, sin_starts, cos_vals, sin_vals);
            p_trig_tab += 8;
            B -= 4;
        }
        N_cplx -= NB;
        // the phasors of the next block, with modulus 1
        NORMALIZE_FOUR(cos_vals, sin_vals);
        cos_starts = cos_vals;
        sin_starts = sin_vals;
    }
    VSTORE( &d->phase_state_i[0], cos_starts );
    VSTORE( &d->phase_state_q[0], sin_starts );
}




// ---- algorithm I: recursive oscillators ----

/// Changes the rate of the oscillators of algorithm I. The next sample keeps its phase.
///
/// The recursion turns a phasor by an angle θ, with the constants k1 = tan(θ/2) and k2 = sin(θ).
/// The function fills `state` with 8 phasors that are π·rate apart: the first one is kept, and
/// each further one is turned by θ = π·rate from the one before. `conf` gets k1 and k2 for θ =
/// 8·π·rate, brought into the range from -π to π. With these, the loops advance each of the 8
/// oscillators by 8 samples at a time.
///
/// @param rate   the rate, with a phase increment of π·rate per sample
/// @param conf   gets the constants of the step of 8 samples
/// @param state  the 8 phasors
void shift_recursive_osc_update_rate(float rate, shift_recursive_osc_conf_t *conf, shift_recursive_osc_t* state)
{
    // the constants of a step of one sample
    float phase_increment_s = rate*PI;
    float k1 = tanf(0.5f*phase_increment_s);
    float k2 = 2*k1 /(1 + k1 * k1);
    for (int j=1; j<PF_SHIFT_RECURSIVE_SIMD_SZ; j++)
    {
        float tmp;
        state->u_cos[j] = state->u_cos[j-1];
        state->v_sin[j] = state->v_sin[j-1];
        // one sample further than oscillator j-1
        tmp = state->u_cos[j] - k1 * state->v_sin[j];
        state->v_sin[j] += k2 * tmp;
        state->u_cos[j] = tmp - k1 * state->v_sin[j];
    }

    // the constants of a step of PF_SHIFT_RECURSIVE_SIMD_SZ samples
    float phase_increment_b = phase_increment_s * PF_SHIFT_RECURSIVE_SIMD_SZ;
    while(phase_increment_b > PI) phase_increment_b-=2*PI;
    while(phase_increment_b < -PI) phase_increment_b+=2*PI;
    conf->k1 = tanf(0.5f*phase_increment_b);
    conf->k2 = 2*conf->k1 / (1 + conf->k1 * conf->k1);
}

/// Initialises the oscillators of algorithm I.
///
/// @param rate            the rate, with a phase increment of π·rate per sample
/// @param starting_phase  the phase of the first sample, in radians
/// @param conf            gets the constants of the step
/// @param state           gets the 8 phasors
void shift_recursive_osc_init(float rate, float starting_phase, shift_recursive_osc_conf_t *conf, shift_recursive_osc_t *state)
{
    if (starting_phase != 0.0F)
    {
        state->u_cos[0] = cosf(starting_phase);
        state->v_sin[0] = sinf(starting_phase);
    }
    else
    {
        state->u_cos[0] = 1.0F;
        state->v_sin[0] = 0.0F;
    }
    shift_recursive_osc_update_rate(rate, conf, state);
}


/// Mixes with 8 recursive oscillators, one for each of 8 samples in turn.
///
/// @param input      the input samples
/// @param output     the output samples. Can be the same array as `input`.
/// @param size       the number of samples, a multiple of 8. The function does not write the rest
///                   of `output`, and the phasors do not advance for it.
/// @param conf       the constants of `shift_recursive_osc_init()`
/// @param state_ext  the 8 phasors, which the function advances
PF_MIXER_FPU_D16 void shift_recursive_osc_cc(const complexf *input, complexf* output,
    int size, const shift_recursive_osc_conf_t *conf, shift_recursive_osc_t* state_ext)
{
    float* out = &output->i;
    float tmp[PF_SHIFT_RECURSIVE_SIMD_SZ];
    float inp_i[PF_SHIFT_RECURSIVE_SIMD_SZ];
    float inp_q[PF_SHIFT_RECURSIVE_SIMD_SZ];
    shift_recursive_osc_t state = *state_ext;
    const float k1 = conf->k1;
    const float k2 = conf->k2;
    for(int i=0;i<size/PF_SHIFT_RECURSIVE_SIMD_SZ; i++)
    {
        // the product of the sample and the phasor
        for (int j=0;j<PF_SHIFT_RECURSIVE_SIMD_SZ;j++)
        {
            const int k = PF_SHIFT_RECURSIVE_SIMD_SZ*i+j;
            inp_i[j] = input[k].i;
            inp_q[j] = input[k].q;
        }
        for (int j=0;j<PF_SHIFT_RECURSIVE_SIMD_SZ;j++)
        {
            const int k = PF_SHIFT_RECURSIVE_SIMD_SZ*i+j;
            out[2*k] = state.u_cos[j] * inp_i[j] - state.v_sin[j] * inp_q[j];
            out[2*k+1] = state.v_sin[j] * inp_i[j] + state.u_cos[j] * inp_q[j];
        }
        // one step of the recursion for each oscillator: 8 samples further
        for (int j=0;j<PF_SHIFT_RECURSIVE_SIMD_SZ;j++)
            tmp[j] = state.u_cos[j] - k1 * state.v_sin[j];
        for (int j=0;j<PF_SHIFT_RECURSIVE_SIMD_SZ;j++)
            state.v_sin[j] += k2 * tmp[j];
        for (int j=0;j<PF_SHIFT_RECURSIVE_SIMD_SZ;j++)
            state.u_cos[j] = tmp[j] - k1 * state.v_sin[j];
    }
    *state_ext = state;
}

/// `shift_recursive_osc_cc()` in place.
///
/// @param in_out     the samples
/// @param size       the number of samples, a multiple of 8. The function leaves the rest
///                   unchanged.
/// @param conf       the constants of `shift_recursive_osc_init()`
/// @param state_ext  the 8 phasors, which the function advances
PF_MIXER_FPU_D16 void shift_recursive_osc_inp_c(complexf* in_out,
    int size, const shift_recursive_osc_conf_t *conf, shift_recursive_osc_t* state_ext)
{
    float tmp[PF_SHIFT_RECURSIVE_SIMD_SZ];
    float inp_i[PF_SHIFT_RECURSIVE_SIMD_SZ];
    float inp_q[PF_SHIFT_RECURSIVE_SIMD_SZ];
    shift_recursive_osc_t state = *state_ext;
    const float k1 = conf->k1;
    const float k2 = conf->k2;
    for(int i=0;i<size/PF_SHIFT_RECURSIVE_SIMD_SZ; i++)
    {
        for (int j=0;j<PF_SHIFT_RECURSIVE_SIMD_SZ;j++)
        {
            const int k = PF_SHIFT_RECURSIVE_SIMD_SZ*i+j;
            inp_i[j] = in_out[k].i;
            inp_q[j] = in_out[k].q;
        }
        // the product of the sample and the phasor
        for (int j=0;j<PF_SHIFT_RECURSIVE_SIMD_SZ;j++)
        {
            const int k = PF_SHIFT_RECURSIVE_SIMD_SZ*i+j;
            in_out[k].i = state.u_cos[j] * inp_i[j] - state.v_sin[j] * inp_q[j];
            in_out[k].q = state.v_sin[j] * inp_i[j] + state.u_cos[j] * inp_q[j];
        }
        // one step of the recursion for each oscillator: 8 samples further
        for (int j=0;j<PF_SHIFT_RECURSIVE_SIMD_SZ;j++)
            tmp[j] = state.u_cos[j] - k1 * state.v_sin[j];
        for (int j=0;j<PF_SHIFT_RECURSIVE_SIMD_SZ;j++)
            state.v_sin[j] += k2 * tmp[j];
        for (int j=0;j<PF_SHIFT_RECURSIVE_SIMD_SZ;j++)
            state.u_cos[j] = tmp[j] - k1 * state.v_sin[j];
    }
    *state_ext = state;
}

/// Writes the carrier itself: the phasors of the 8 recursive oscillators, of modulus 1.
///
/// @param output     the samples
/// @param size       the number of samples, a multiple of 8. The function leaves the rest
///                   unwritten.
/// @param conf       the constants of `shift_recursive_osc_init()`
/// @param state_ext  the 8 phasors, which the function advances
void gen_recursive_osc_c(complexf* output,
    int size, const shift_recursive_osc_conf_t *conf, shift_recursive_osc_t* state_ext)
{
    float tmp[PF_SHIFT_RECURSIVE_SIMD_SZ];
    shift_recursive_osc_t state = *state_ext;
    const float k1 = conf->k1;
    const float k2 = conf->k2;
    for(int i=0;i<size/PF_SHIFT_RECURSIVE_SIMD_SZ; i++)
    {
        // write the 8 phasors
#ifdef PF_MIXER_NEON_VST2
        // Clang for 32-bit Arm stores the interleaved values one at a time (16 single-lane stores
        // and their addresses), which is slower than the scalar code. So the code uses NEON's
        // interleaving store.
        for (int j=0;j<PF_SHIFT_RECURSIVE_SIMD_SZ;j+=4)
        {
            float32x4x2_t c;
            c.val[0] = vld1q_f32(state.u_cos + j);
            c.val[1] = vld1q_f32(state.v_sin + j);
            vst2q_f32(&output[PF_SHIFT_RECURSIVE_SIMD_SZ*i+j].i, c);
        }
#else
        for (int j=0;j<PF_SHIFT_RECURSIVE_SIMD_SZ;j++)
        {
            const int k = PF_SHIFT_RECURSIVE_SIMD_SZ*i+j;
            output[k].i = state.u_cos[j];
            output[k].q = state.v_sin[j];
        }
#endif
        // one step of the recursion for each oscillator: 8 samples further
        for (int j=0;j<PF_SHIFT_RECURSIVE_SIMD_SZ;j++)
            tmp[j] = state.u_cos[j] - k1 * state.v_sin[j];
        for (int j=0;j<PF_SHIFT_RECURSIVE_SIMD_SZ;j++)
            state.v_sin[j] += k2 * tmp[j];
        for (int j=0;j<PF_SHIFT_RECURSIVE_SIMD_SZ;j++)
            state.u_cos[j] = tmp[j] - k1 * state.v_sin[j];
    }
    *state_ext = state;
}


// ---- algorithm J: recursive oscillators with SIMD ----

/// Changes the rate of the oscillators of algorithm J. The next sample keeps its phase.
///
/// As `shift_recursive_osc_update_rate()`, with 4 oscillators: `state` gets 4 phasors that are
/// π·rate apart, and `conf` gets k1 and k2 for θ = 4·π·rate.
///
/// @param rate   the rate, with a phase increment of π·rate per sample
/// @param conf   gets the constants of the step of 4 samples
/// @param state  the 4 phasors
void shift_recursive_osc_sse_update_rate(float rate, shift_recursive_osc_sse_conf_t *conf, shift_recursive_osc_sse_t* state)
{
    // the constants of a step of one sample
    float phase_increment_s = rate*PI;
    float k1 = tanf(0.5f*phase_increment_s);
    float k2 = 2*k1 /(1 + k1 * k1);
    for (int j=1; j<PF_SHIFT_RECURSIVE_SIMD_SSE_SZ; j++)
    {
        float tmp;
        state->u_cos[j] = state->u_cos[j-1];
        state->v_sin[j] = state->v_sin[j-1];
        // one sample further than oscillator j-1
        tmp = state->u_cos[j] - k1 * state->v_sin[j];
        state->v_sin[j] += k2 * tmp;
        state->u_cos[j] = tmp - k1 * state->v_sin[j];
    }

    // the constants of a step of PF_SHIFT_RECURSIVE_SIMD_SSE_SZ samples
    float phase_increment_b = phase_increment_s * PF_SHIFT_RECURSIVE_SIMD_SSE_SZ;
    while(phase_increment_b > PI) phase_increment_b-=2*PI;
    while(phase_increment_b < -PI) phase_increment_b+=2*PI;
    conf->k1 = tanf(0.5f*phase_increment_b);
    conf->k2 = 2*conf->k1 / (1 + conf->k1 * conf->k1);
}


/// Initialises the oscillators of algorithm J.
///
/// @param rate            the rate, with a phase increment of π·rate per sample
/// @param starting_phase  the phase of the first sample, in radians
/// @param conf            gets the constants of the step
/// @param state           gets the 4 phasors
void shift_recursive_osc_sse_init(float rate, float starting_phase, shift_recursive_osc_sse_conf_t *conf, shift_recursive_osc_sse_t *state)
{
    if (starting_phase != 0.0F)
    {
        state->u_cos[0] = cosf(starting_phase);
        state->v_sin[0] = sinf(starting_phase);
    }
    else
    {
        state->u_cos[0] = 1.0F;
        state->v_sin[0] = 0.0F;
    }
    shift_recursive_osc_sse_update_rate(rate, conf, state);
}


/// Mixes in place with 4 recursive oscillators in a vector.
///
/// @param in_out     the samples
/// @param N_cplx     the number of samples, a multiple of 4. Otherwise the loop does not end, and
///                   writes past the array.
/// @param conf       the constants of `shift_recursive_osc_sse_init()`
/// @param state_ext  the 4 phasors, which the function advances
PF_MIXER_SSE_NO_CONTRACT void shift_recursive_osc_sse_inp_c(complexf* in_out,
    int N_cplx, const shift_recursive_osc_sse_conf_t *conf, shift_recursive_osc_sse_t* state_ext)
{
    const v4sf k1 = LD_PS1( conf->k1 );
    const v4sf k2 = LD_PS1( conf->k2 );
    v4sf u_cos = VLOAD( &state_ext->u_cos[0] );
    v4sf v_sin = VLOAD( &state_ext->v_sin[0] );
    float * RESTRICT u = &in_out->i;

    while (N_cplx)
    {
        MIX_FOUR(u, u_cos, v_sin);
        u += 8;

        // one step of the recursion for each oscillator: 4 samples further
        const v4sf tmp = VNMADD( k1, v_sin, u_cos );
        v_sin = VMADD( k2, tmp, v_sin );
        u_cos = VNMADD( k1, v_sin, tmp );

        N_cplx -= 4;
    }
    VSTORE( &state_ext->u_cos[0], u_cos );
    VSTORE( &state_ext->v_sin[0], v_sin );
}


#ifdef PFDSP_DISPATCH
#define PFDSP_DISPATCH_TABLE_MIXER 1
#include "pfdsp_dispatch_names.h"  // the table of this copy
#endif
