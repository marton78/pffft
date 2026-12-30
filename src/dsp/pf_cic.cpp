// Copyright (c) 2014 Andras Retzler
// Copyright (c) 2020 Hayati Ayguen
// SPDX-License-Identifier: BSD-3-Clause

/**
@file
@brief A digital down-converter: a mixer followed by a CIC filter that reduces the sample rate
(`pf_cic.h`).

The functions `cicddc_*_c()` differ only in the format of their input. Each reads *factor* input
samples for every output sample, and does two things:

1. **Mix.** Each input sample is multiplied by the phasor i·exp(iφ) = -sin φ + i·cos φ of the
   mixer. The phase φ advances by *rate* turns per input sample, so the mixer shifts all frequencies
   up by *rate*·fs, where fs is the sample rate of the input. The factor i turns the output by a
   quarter turn.
2. **Filter and reduce the sample rate.** A CIC filter of order 3 (cascaded integrator-comb) runs on
   the real and on the imaginary part. Its three integrators run at the sample rate of the input.
   The third integrator and the first comb are replaced by one sum over the *factor* samples of the
   output. The two other combs run at the sample rate of the output.

The filter computes in 64-bit integers that wrap around (`cic_dt`). An output is exact as long as
the value that it stands for fits into 63 bits: the largest product of an input sample and the sine
table, times *factor*³. So *factor* must stay below about 1800.

This file has one copy only: there are no SIMD variants of it.
*/

// The public header comes first, so that the compiler finds an include that it lacks.
#include "pf_cic.h"
#include "pf_cplx.h"

#include <climits>
#include <math.h>
#include <cstdint>
#include <cstdlib>
#include <cstring>

#ifndef M_PI
  #define M_PI    3.14159265358979323846
#endif


// ---- CIC down-converter ----

#define SINESHIFT 12
#define SINESIZE (1<<SINESHIFT)
/// The type of the integrators and combs. It is unsigned, because the integrators grow without
/// bound and are meant to wrap around, and only unsigned arithmetic defines this. The combs undo
/// the wrap. An output is converted to a signed type before it is converted to float.
typedef uint64_t cic_dt;

/// The state of a down-converter, which lasts from one call to the next. The names with a are for
/// the real part, the names with b for the imaginary part.
typedef struct {
    int factor;      ///< input samples per output sample
    uint64_t phase;  ///< the phase of the mixer, in turns times 2^64
    float gain;      ///< turns an output of the filter into a float of about -1 to 1
    cic_dt ig0a, ig0b, ig1a, ig1b;  ///< the first and second integrators
    cic_dt comb0a, comb0b, comb1a, comb1b;  ///< the previous inputs of the two combs
    int16_t *sinetable;  ///< cosines of one and a quarter periods, see cicddc_init()
} cicddc_t;

/// Computes the phase increment per input sample: rate * 2^64, truncated, modulo 2^64.
///
/// @param rate  turns per input sample, with -1 < rate < 1
/// @returns the increment
/// @note A negative rate is negated before the conversion, because the conversion of a negative
///       float to an unsigned type is undefined. |rate| * 2^64 is exact in float and below 2^64.
static uint64_t cic_freq(float rate) {
    const float two_64 = float(1ULL << 63) * 2;
    return rate >= 0 ? uint64_t(rate * two_64) : uint64_t(0) - uint64_t(-rate * two_64);
}

/// Makes a down-converter (`pf_cic.h`). The caller frees it with `cicddc_free()`.
///
/// @param factor  the number of input samples per output sample
/// @returns the state of the down-converter
/// @note The function does not check the results of its two calls of `malloc()`.
void *cicddc_init(int factor) {
    int i;
    // The table has the cosines of one turn and a quarter. The entry a quarter turn after that of φ
    // is cos(φ + π/2) = -sin φ. So the additional quarter gives the real part of the phasor for
    // every phase.
    int sinesize2 = SINESIZE * 5/4;
    cicddc_t *s;
    s = static_cast<cicddc_t *>(malloc(sizeof(cicddc_t)));
    memset(s, 0, sizeof(cicddc_t));

    float sineamp = 32767.0f;
    s->factor = factor;
    s->gain = 1.0f / SHRT_MAX / sineamp / factor / factor / factor; // the filter gains factor^3

    s->sinetable = static_cast<int16_t *>(malloc(sinesize2 * sizeof(*s->sinetable)));
    double f = 2.0 * M_PI / double(SINESIZE);
    for(i = 0; i < sinesize2; i++) {
        s->sinetable[i] = sineamp * cos(f * i);
    }
    return s;
}

/// Frees a down-converter.
///
/// @param state  the state of `cicddc_init()`
void cicddc_free(void *state) {
    cicddc_t *s = static_cast<cicddc_t *>(state);
    free(s->sinetable);
    free(s);
}


/// Down-converts real 16-bit samples.
///
/// @param state    the state of `cicddc_init()`
/// @param input    `outsize` * factor real samples
/// @param output   `outsize` complex samples
/// @param outsize  the number of output samples
/// @param rate     the frequency of the mixer, in turns per input sample, with -1 < rate < 1
void cicddc_s16_c(void *state, int16_t *input, complexf *output, int outsize, float rate) {
    cicddc_t *s = static_cast<cicddc_t *>(state);
    int k;
    int factor = s->factor;
    cic_dt ig0a = s->ig0a, ig0b = s->ig0b, ig1a = s->ig1a, ig1b = s->ig1b;
    cic_dt comb0a = s->comb0a, comb0b = s->comb0b, comb1a = s->comb1a, comb1b = s->comb1b;
    uint64_t phase = s->phase, freq;
    int16_t *sinetable = s->sinetable;
    float gain = s->gain;

    freq = cic_freq(rate);

    int16_t *inp = input;
    for(k = 0; k < outsize; k++) {
        int i;
        cic_dt out0a, out0b, out1a, out1b;
        // the third integrator and the first comb in one: a sum over the samples of this output
        cic_dt ig2a = 0, ig2b = 0;
        for(i = 0; i < factor; i++) {
            cic_dt in_a, in_b;
            int sinep = phase >> (64-SINESHIFT);
            in_a = int32_t(inp[i]) * int32_t(sinetable[sinep + (1<<(SINESHIFT-2))]);
            in_b = int32_t(inp[i]) * int32_t(sinetable[sinep]);
            phase += freq;
            // Integrators. Each takes the value that the integrator before it had in the previous
            // iteration, so that the CPU can compute them at the same time.
            ig2a += ig1a; ig2b += ig1b;
            ig1a += ig0a; ig1b += ig0b;
            ig0a += in_a; ig0b += in_b;
        }
        inp += factor;
        // the two combs, at the sample rate of the output
        out0a  = ig2a - comb0a;  out0b  = ig2b - comb0b;
        comb0a = ig2a;           comb0b = ig2b;
        out1a  = out0a - comb1a; out1b  = out0b - comb1b;
        comb1a = out0a;          comb1b = out0b;

        output[k].i = float(int64_t(out1a)) * gain;
        output[k].q = float(int64_t(out1b)) * gain;
    }

    s->ig0a = ig0a; s->ig0b = ig0b;
    s->ig1a = ig1a; s->ig1b = ig1b;
    s->comb0a = comb0a; s->comb0b = comb0b;
    s->comb1a = comb1a; s->comb1b = comb1b;
    s->phase = phase;
}

/// Down-converts complex 16-bit samples, real and imaginary parts interleaved.
///
/// @param state    the state of `cicddc_init()`
/// @param input    `outsize` * factor complex samples
/// @param output   `outsize` complex samples
/// @param outsize  the number of output samples
/// @param rate     the frequency of the mixer, in turns per input sample, with -1 < rate < 1
void cicddc_cs16_c(void *state, int16_t *input, complexf *output, int outsize, float rate) {
    cicddc_t *s = static_cast<cicddc_t *>(state);
    int k;
    int factor = s->factor;
    cic_dt ig0a = s->ig0a, ig0b = s->ig0b, ig1a = s->ig1a, ig1b = s->ig1b;
    cic_dt comb0a = s->comb0a, comb0b = s->comb0b, comb1a = s->comb1a, comb1b = s->comb1b;
    uint64_t phase = s->phase, freq;
    int16_t *sinetable = s->sinetable;
    float gain = s->gain;

    freq = cic_freq(rate);

    int16_t *inp = input;
    for(k = 0; k < outsize; k++) {
        int i;
        cic_dt out0a, out0b, out1a, out1b;
        // the third integrator and the first comb in one: a sum over the samples of this output
        cic_dt ig2a = 0, ig2b = 0;
        for(i = 0; i < factor; i++) {
            cic_dt in_a, in_b;
            int32_t m_a, m_b, m_c, m_d;
            int sinep = phase >> (64-SINESHIFT);
            m_a = inp[2*i];
            m_b = inp[2*i+1];
            m_c = int32_t(sinetable[sinep + (1<<(SINESHIFT-2))]);
            m_d = int32_t(sinetable[sinep]);
            // complex multiplication of the sample and the phasor
            in_a = m_a*m_c - m_b*m_d;
            in_b = m_a*m_d + m_b*m_c;
            phase += freq;
            // Integrators. Each takes the value that the integrator before it had in the previous
            // iteration, so that the CPU can compute them at the same time.
            ig2a += ig1a; ig2b += ig1b;
            ig1a += ig0a; ig1b += ig0b;
            ig0a += in_a; ig0b += in_b;
        }
        inp += 2*factor;
        // the two combs, at the sample rate of the output
        out0a  = ig2a - comb0a;  out0b  = ig2b - comb0b;
        comb0a = ig2a;           comb0b = ig2b;
        out1a  = out0a - comb1a; out1b  = out0b - comb1b;
        comb1a = out0a;          comb1b = out0b;

        output[k].i = float(int64_t(out1a)) * gain;
        output[k].q = float(int64_t(out1b)) * gain;
    }

    s->ig0a = ig0a; s->ig0b = ig0b;
    s->ig1a = ig1a; s->ig1b = ig1b;
    s->comb0a = comb0a; s->comb0b = comb0b;
    s->comb1a = comb1a; s->comb1b = comb1b;
    s->phase = phase;
}


/// The same as `cicddc_cs16_c()` for unsigned 8-bit samples, such as those of an RTL-SDR receiver:
/// change both functions together. 32614 is subtracted from each sample times 256, which takes off
/// the offset of 127.4.
///
/// @param state    the state of `cicddc_init()`
/// @param input    `outsize` * factor complex samples of unsigned 8-bit parts
/// @param output   `outsize` complex samples
/// @param outsize  the number of output samples
/// @param rate     the frequency of the mixer, in turns per input sample, with -1 < rate < 1
void cicddc_cu8_c(void *state, uint8_t *input, complexf *output, int outsize, float rate) {
    cicddc_t *s = static_cast<cicddc_t *>(state);
    int k;
    int factor = s->factor;
    cic_dt ig0a = s->ig0a, ig0b = s->ig0b, ig1a = s->ig1a, ig1b = s->ig1b;
    cic_dt comb0a = s->comb0a, comb0b = s->comb0b, comb1a = s->comb1a, comb1b = s->comb1b;
    uint64_t phase = s->phase, freq;
    int16_t *sinetable = s->sinetable;
    float gain = s->gain;

    freq = cic_freq(rate);

    uint8_t *inp = input;
    for(k = 0; k < outsize; k++) {
        int i;
        cic_dt out0a, out0b, out1a, out1b;
        // the third integrator and the first comb in one: a sum over the samples of this output
        cic_dt ig2a = 0, ig2b = 0;
        for(i = 0; i < factor; i++) {
            cic_dt in_a, in_b;
            int32_t m_a, m_b, m_c, m_d;
            int sinep = phase >> (64-SINESHIFT);
            // take the offset of 127.4 off each sample
            m_a = (int32_t(inp[2*i])   << 8) - 32614;
            m_b = (int32_t(inp[2*i+1]) << 8) - 32614;
            m_c = int32_t(sinetable[sinep + (1<<(SINESHIFT-2))]);
            m_d = int32_t(sinetable[sinep]);
            // complex multiplication of the sample and the phasor
            in_a = m_a*m_c - m_b*m_d;
            in_b = m_a*m_d + m_b*m_c;
            phase += freq;
            // Integrators. Each takes the value that the integrator before it had in the previous
            // iteration, so that the CPU can compute them at the same time.
            ig2a += ig1a; ig2b += ig1b;
            ig1a += ig0a; ig1b += ig0b;
            ig0a += in_a; ig0b += in_b;
        }
        inp += 2*factor;
        // the two combs, at the sample rate of the output
        out0a  = ig2a - comb0a;  out0b  = ig2b - comb0b;
        comb0a = ig2a;           comb0b = ig2b;
        out1a  = out0a - comb1a; out1b  = out0b - comb1b;
        comb1a = out0a;          comb1b = out0b;

        output[k].i = float(int64_t(out1a)) * gain;
        output[k].q = float(int64_t(out1b)) * gain;
    }

    s->ig0a = ig0a; s->ig0b = ig0b;
    s->ig1a = ig1a; s->ig1b = ig1b;
    s->comb0a = comb0a; s->comb0b = comb0b;
    s->comb1a = comb1a; s->comb1b = comb1b;
    s->phase = phase;
}

