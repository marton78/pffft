// Copyright (c) 2014 Andras Retzler
// Copyright (c) 2020 Hayati Ayguen
// SPDX-License-Identifier: BSD-3-Clause

/**
@file
@brief The carrier generators (`pf_carrier.h`): signals of one frequency, or of two, with a period
of a few samples.

Each function writes `size` complex samples, the real and the imaginary parts interleaved, so
`output` has `2 * size` values. The amplitude is 127/128 for the float carriers and SHRT_MAX for the
16-bit ones. The sum of two carriers, or of a carrier and a constant (dc), takes half of SHRT_MAX
for each, m = SHRT_MAX/2. The carriers have the frequencies 0 (dc), +fs/4, -fs/4 and fs/2.

In a build with runtime dispatch, this file is compiled several times, for several instruction sets
(`pfdsp_dispatch.h`). `pfdsp_dispatch_names.h` then gives the functions of each copy their own names
and defines the table of the copy.
*/

#ifdef PFDSP_DISPATCH
#include "pfdsp_dispatch_names.h"  // in a build with runtime dispatch: the names of this copy
#endif
// The public header is the first header with declarations, so that the compiler finds an include
// that the public header lacks.
#include "pf_carrier.h"
#include <climits>
#include <cassert>

// 32-bit Arm: Clang compiles a loop that stores a fixed period of values so that it loads the
// period from memory again in every iteration (ARMv7, position-independent code). The NEON copy of
// the generators is then slower than the scalar code. If the loop stores the values from a local
// array, the period stays in registers.
//
// PF_CARRIER_PERIOD selects the loops that do this. PF_CARRIER_REPEAT8(out, n, p) writes the 8
// values of p again and again, n values in all; n is a multiple of 8. Compilers for other targets
// keep the period in registers already, so the other targets have the plain loops.
#if defined(__arm__) && !defined(__aarch64__)
#  define PF_CARRIER_PERIOD 1

#  define PF_CARRIER_REPEAT8(out, n, p) \
    for (int i_ = 0; i_ < (n); i_ += 8) \
        for (int k_ = 0; k_ < 8; k_++) (out)[i_ + k_] = (p)[k_]
#endif

/// A constant, the phasor 1 (times 127/128), as float.
///
/// @param output  2 * `size` values: the real and the imaginary parts of `size` samples
/// @param size    the number of samples
void generate_dc_f(float* output, int size)
{
    for(int i=0;i<2*size;)
    {
        // exp(i*0) = 1+i*0
        output[i++]=(127.0F / 128.0F);
        output[i++]=0.0F;
    }
}

/// A constant, the phasor 1 (times SHRT_MAX), as 16-bit integers.
///
/// @param output  2 * `size` values: the real and the imaginary parts of `size` samples
/// @param size    the number of samples
void generate_dc_s16(short* output, int size)
{
    for(int i=0;i<2*size;)
    {
        // exp(i*0) = 1+i*0
        output[i++]=SHRT_MAX;
        output[i++]=0;
    }
}

/// A carrier of frequency +fs/4: exp(i·π·n/2) (times 127/128), as float.
///
/// @param output  2 * `size` values: the real and the imaginary parts of `size` samples
/// @param size    the number of samples, a multiple of 4
void generate_pos_fs4_f(float* output, int size)
{
    // size must be multiple of 4
    assert(!(size&3));
#ifdef PF_CARRIER_PERIOD
    const float p[8] = {(127.0F / 128.0F), 0.0F, 0.0F, (127.0F / 128.0F), (-127.0F / 128.0F), 0.0F, 0.0F, (-127.0F / 128.0F)};
    PF_CARRIER_REPEAT8(output, 2*size, p);
#else
    for(int i=0;i<2*size;)
    {
        // exp(i*0) = 1+i*0
        output[i++]=(127.0F / 128.0F);
        output[i++]=0.0F;
        // exp(i* +pi/2) = 0+i*1
        output[i++]=0.0F;
        output[i++]=(127.0F / 128.0F);
        // exp(i* +pi) = -1+i*0
        output[i++]=(-127.0F / 128.0F);
        output[i++]=0.0F;
        // exp(i* -pi/2) = 0+i*-1
        output[i++]=0.0F;
        output[i++]=(-127.0F / 128.0F);
    }
#endif
}

/// A carrier of frequency +fs/4: exp(i·π·n/2) (times SHRT_MAX), as 16-bit integers.
///
/// @param output  2 * `size` values: the real and the imaginary parts of `size` samples
/// @param size    the number of samples, a multiple of 4
void generate_pos_fs4_s16(short* output, int size)
{
    // size must be multiple of 4
    assert(!(size&3));
#ifdef PF_CARRIER_PERIOD
    const short p[8] = {SHRT_MAX, 0, 0, SHRT_MAX, -SHRT_MAX, 0, 0, -SHRT_MAX};
    PF_CARRIER_REPEAT8(output, 2*size, p);
#else
    for(int i=0;i<2*size;)
    {
        // exp(i*0) = 1+i*0
        output[i++]=SHRT_MAX;
        output[i++]=0;
        // exp(i* +pi/2) = 0+i*1
        output[i++]=0;
        output[i++]=SHRT_MAX;
        // exp(i* +pi) = -1+i*0
        output[i++]=-SHRT_MAX;
        output[i++]=0;
        // exp(i* -pi/2) = 0+i*-1
        output[i++]=0;
        output[i++]=-SHRT_MAX;
    }
#endif
}

/// A carrier of frequency -fs/4: exp(-i·π·n/2) (times 127/128), as float.
///
/// @param output  2 * `size` values: the real and the imaginary parts of `size` samples
/// @param size    the number of samples, a multiple of 4
void generate_neg_fs4_f(float* output, int size)
{
    // size must be multiple of 4
    assert(!(size&3));
#ifdef PF_CARRIER_PERIOD
    const float p[8] = {(127.0F / 128.0F), 0.0F, 0.0F, (-127.0F / 128.0F), (-127.0F / 128.0F), 0.0F, 0.0F, (127.0F / 128.0F)};
    PF_CARRIER_REPEAT8(output, 2*size, p);
#else
    for(int i=0;i<2*size;)
    {
        // exp(i*0) = 1+i*0
        output[i++]=(127.0F / 128.0F);
        output[i++]=0.0F;
        // exp(i* -pi/2) = 0+i*-1
        output[i++]=0.0F;
        output[i++]=(-127.0F / 128.0F);
        // exp(i* +pi) = -1+i*0
        output[i++]=(-127.0F / 128.0F);
        output[i++]=0.0F;
        // exp(i* +pi/2) = 0+i*1
        output[i++]=0.0F;
        output[i++]=(127.0F / 128.0F);
    }
#endif
}

/// A carrier of frequency -fs/4: exp(-i·π·n/2) (times SHRT_MAX), as 16-bit integers.
///
/// @param output  2 * `size` values: the real and the imaginary parts of `size` samples
/// @param size    the number of samples, a multiple of 4
void generate_neg_fs4_s16(short* output, int size)
{
    // size must be multiple of 4
    assert(!(size&3));
#ifdef PF_CARRIER_PERIOD
    const short p[8] = {SHRT_MAX, 0, 0, -SHRT_MAX, -SHRT_MAX, 0, 0, SHRT_MAX};
    PF_CARRIER_REPEAT8(output, 2*size, p);
#else
    for(int i=0;i<2*size;)
    {
        // exp(i*0) = 1+i*0
        output[i++]=SHRT_MAX;
        output[i++]=0;
        // exp(i* -pi/2) = 0+i*-1
        output[i++]=0;
        output[i++]=-SHRT_MAX;
        // exp(i* +pi) = -1+i*0
        output[i++]=-SHRT_MAX;
        output[i++]=0;
        // exp(i* +pi/2) = 0+i*1
        output[i++]=0;
        output[i++]=SHRT_MAX;
    }
#endif
}

// ---- sums of a carrier and a constant, or of two carriers ----

/// A constant plus a carrier of +fs/4: m·(1 + exp(i·π·n/2)), with m = SHRT_MAX/2.
///
/// @param output  2 * `size` values: the real and the imaginary parts of `size` samples
/// @param size    the number of samples, a multiple of 4
void generate_dc_pos_fs4_s16(short* output, int size)
{
    const int m = SHRT_MAX / 2;
    // size must be multiple of 4
    assert(!(size&3));
#ifdef PF_CARRIER_PERIOD
    const short p[8] = {m+m, 0, m+0, m, m-m, 0, m, -m};
    PF_CARRIER_REPEAT8(output, 2*size, p);
#else
    for(int i=0;i<2*size;)
    {
        // exp(i*0) = 1+1+i*0
        output[i++]=m+m;
        output[i++]=0;
        // exp(i* +pi/2) = 1+0+i*1
        output[i++]=m+0;
        output[i++]=m;
        // exp(i* +pi) = 1-1+i*0
        output[i++]=m-m;
        output[i++]=0;
        // exp(i* -pi/2) = 1+0+i*-1
        output[i++]=m;
        output[i++]=-m;
    }
#endif
}

/// A constant plus a carrier of -fs/4: m·(1 + exp(-i·π·n/2)), with m = SHRT_MAX/2.
///
/// @param output  2 * `size` values: the real and the imaginary parts of `size` samples
/// @param size    the number of samples, a multiple of 4
void generate_dc_neg_fs4_s16(short* output, int size)
{
    const int m = SHRT_MAX / 2;
    // size must be multiple of 4
    assert(!(size&3));
#ifdef PF_CARRIER_PERIOD
    const short p[8] = {m+m, 0, m+0, -m, m-m, 0, m+0, m};
    PF_CARRIER_REPEAT8(output, 2*size, p);
#else
    for(int i=0;i<2*size;)
    {
        // exp(i*0) = 1+1+i*0
        output[i++]=m+m;
        output[i++]=0;
        // exp(i* -pi/2) = 1+0+i*-1
        output[i++]=m+0;
        output[i++]=-m;
        // exp(i* +pi) = 1-1+i*0
        output[i++]=m-m;
        output[i++]=0;
        // exp(i* +pi/2) = 1+0+i*1
        output[i++]=m+0;
        output[i++]=m;
    }
#endif
}

/// m·(pos(n) - i·neg(n)) with m = SHRT_MAX/2, where pos(n) = exp(i·π·n/2)
/// and neg(n) = exp(-i·π·n/2).
///
/// The two are the carriers of +fs/4 and -fs/4, the second one turned by -π/2. Their sum has the
/// constant modulus m·√2. pos(n) + neg(n) would be the real signal 2·cos(π·n/2).
///
/// @param output  2 * `size` values: the real and the imaginary parts of `size` samples
/// @param size    the number of samples, a multiple of 4
void generate_pos_neg_fs4_s16(short* output, int size)
{
    const int m = SHRT_MAX / 2;
    // size must be multiple of 4
    assert(!(size&3));
#ifdef PF_CARRIER_PERIOD
    const short p[8] = {m, -m, -m, m, -m, m, m, -m};
    PF_CARRIER_REPEAT8(output, 2*size, p);
#else
    for(int i=0;i<2*size;)
    {
        // pos(0) - i*neg(0) =  1   - i*  1   =  1 +i* -1
        output[i++]=m;
        output[i++]=-m;

        // pos(1) - i*neg(1) = i*1  - i*(-i)  = -1 +i*  1
        output[i++]=-m;
        output[i++]=m;

        // pos(2) - i*neg(2) = -1   - i*(-1)  = -1 +i*  1
        output[i++]=-m;
        output[i++]=m;

        // pos(3) - i*neg(3) = -i   - i*( i)  =  1 +i* -1
        output[i++]=m;
        output[i++]=-m;
    }
#endif
}

/// m·(1 + pos(n) - i·neg(n)): the signal of `generate_pos_neg_fs4_s16()` plus a constant.
///
/// @param output  2 * `size` values: the real and the imaginary parts of `size` samples
/// @param size    the number of samples, a multiple of 4
void generate_dc_pos_neg_fs4_s16(short* output, int size)
{
    const int m = SHRT_MAX / 2;
    // size must be multiple of 4
    assert(!(size&3));
#ifdef PF_CARRIER_PERIOD
    const short p[8] = {m+m, -m, 0, m, 0, m, m+m, -m};
    PF_CARRIER_REPEAT8(output, 2*size, p);
#else
    for(int i=0;i<2*size;)
    {
        // dc + pos(0) - i*neg(0) = 1 +  1   - i*  1   =  2 +i* -1
        output[i++]=m+m;
        output[i++]=-m;

        // dc + pos(1) - i*neg(1) = 1 + i*1  - i*(-i)  =  0 +i*  1
        output[i++]=0;
        output[i++]=m;

        // dc + pos(2) - i*neg(2) = 1 + -1   - i*(-1)  =  0 +i*  1
        output[i++]=0;
        output[i++]=m;

        // dc + pos(3) - i*neg(3) = 1 + -i   - i*( i)  =  2 +i* -1
        output[i++]=m+m;
        output[i++]=-m;
    }
#endif
}


/// m·(-1)^n: the carrier of fs/2, with m = SHRT_MAX/2. At fs/2, pos(n) and neg(n) are the same
/// signal, exp(i·π·n) = (-1)^n, and the function writes it once.
///
/// @param output  2 * `size` values: the real and the imaginary parts of `size` samples
/// @param size    the number of samples, a multiple of 4
void generate_pos_neg_fs2_s16(short* output, int size)
{
    const int m = SHRT_MAX / 2;
    // size must be multiple of 4
    assert(!(size&3));
#ifdef PF_CARRIER_PERIOD
    const short p[8] = {m, 0, -m, 0, m, 0, -m, 0};
    PF_CARRIER_REPEAT8(output, 2*size, p);
#else
    for(int i=0;i<2*size;)
    {
        // exp(i* 0 ) = +1
        output[i++]=m;
        output[i++]=0;
        // exp(i* pi) = -1
        output[i++]=-m;
        output[i++]=0;
        // exp(i* 0 ) = +1
        output[i++]=m;
        output[i++]=0;
        // exp(i* pi) = -1
        output[i++]=-m;
        output[i++]=0;
    }
#endif
}

/// m·(i + (-1)^n): the carrier of fs/2 plus the constant i, with m = SHRT_MAX/2.
///
/// @param output  2 * `size` values: the real and the imaginary parts of `size` samples
/// @param size    the number of samples, a multiple of 4
void generate_dc_pos_neg_fs2_s16(short* output, int size)
{
    const int m = SHRT_MAX / 2;
    // size must be multiple of 4
    assert(!(size&3));
#ifdef PF_CARRIER_PERIOD
    const short p[8] = {m, m, -m, m, m, m, -m, m};
    PF_CARRIER_REPEAT8(output, 2*size, p);
#else
    for(int i=0;i<2*size;)
    {
        // the constant is i dc + exp(i* 0 ) = i*1 +1
        output[i++]=m;
        output[i++]=m;
        // dc + exp(i* pi) = i*1 -1
        output[i++]=-m;
        output[i++]=m;
        // dc + exp(i* 0 ) = i*1 +1
        output[i++]=m;
        output[i++]=m;
        // dc + exp(i* pi) = i*1 -1
        output[i++]=-m;
        output[i++]=m;
    }
#endif
}


#ifdef PFDSP_DISPATCH
#define PFDSP_DISPATCH_TABLE_CARRIER 1
#include "pfdsp_dispatch_names.h"  // the table of this copy
#endif
