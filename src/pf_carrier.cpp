/*
This software is part of pffft/pfdsp, a set of simple DSP routines.

Copyright (c) 2014, Andras Retzler <randras@sdr.hu>
Copyright (c) 2020  Hayati Ayguen <h_ayguen@web.de>

All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:
    * Redistributions of source code must retain the above copyright
      notice, this list of conditions and the following disclaimer.
    * Redistributions in binary form must reproduce the above copyright
      notice, this list of conditions and the following disclaimer in the
      documentation and/or other materials provided with the distribution.
    * Neither the name of the copyright holder nor the
      names of its contributors may be used to endorse or promote products
      derived from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL ANDRAS RETZLER BE LIABLE FOR ANY
DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
(INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
*/
#ifdef PFDSP_DISPATCH
#include "pfdsp_dispatch_names.h" /* a copy of a build that dispatches at run time */
#endif
/* include own header first, to see missing includes */
#include "pf_carrier.h"
#include <limits.h>
#include <assert.h>

/* 32-bit Arm: Clang compiles a loop that stores a fixed period of values
   so that it loads the period from memory again in every iteration
   (ARMv7, position-independent code), which made the NEON copy of the
   generators below up to 41% slower than the scalar code on a Cortex-A7.
   Written from a local array, the period stays in registers. Elsewhere the
   loops stay as they are: compilers for other targets keep the period in
   registers already. */
#if defined(__arm__) && !defined(__aarch64__)
#  define PF_CARRIER_PERIOD 1
#  define PF_CARRIER_REPEAT8(out, n, p) \
    for (int i_ = 0; i_ < (n); i_ += 8) \
        for (int k_ = 0; k_ < 8; k_++) (out)[i_ + k_] = (p)[k_]
#endif

void generate_dc_f(float* output, int size)
{
    for(int i=0;i<2*size;)
    {
        /* exp(i*0) = 1+i*0 */
        output[i++]=(127.0F / 128.0F);
        output[i++]=0.0F;
    }
}

void generate_dc_s16(short* output, int size)
{
    for(int i=0;i<2*size;)
    {
        /* exp(i*0) = 1+i*0 */
        output[i++]=SHRT_MAX;
        output[i++]=0;
    }
}

void generate_pos_fs4_f(float* output, int size)
{
    /* size must be multiple of 4 */
    assert(!(size&3));
#ifdef PF_CARRIER_PERIOD
    const float p[8] = {(127.0F / 128.0F), 0.0F, 0.0F, (127.0F / 128.0F), (-127.0F / 128.0F), 0.0F, 0.0F, (-127.0F / 128.0F)};
    PF_CARRIER_REPEAT8(output, 2*size, p);
#else
    for(int i=0;i<2*size;)
    {
        /* exp(i*0) = 1+i*0 */
        output[i++]=(127.0F / 128.0F);
        output[i++]=0.0F;
        /* exp(i* +pi/2) = 0+i*1 */
        output[i++]=0.0F;
        output[i++]=(127.0F / 128.0F);
        /* exp(i* +pi) = -1+i*0 */
        output[i++]=(-127.0F / 128.0F);
        output[i++]=0.0F;
        /* exp(i* -pi/2) = 0+i*-1 */
        output[i++]=0.0F;
        output[i++]=(-127.0F / 128.0F);
    }
#endif
}

void generate_pos_fs4_s16(short* output, int size)
{
    /* size must be multiple of 4 */
    assert(!(size&3));
#ifdef PF_CARRIER_PERIOD
    const short p[8] = {SHRT_MAX, 0, 0, SHRT_MAX, -SHRT_MAX, 0, 0, -SHRT_MAX};
    PF_CARRIER_REPEAT8(output, 2*size, p);
#else
    for(int i=0;i<2*size;)
    {
        /* exp(i*0) = 1+i*0 */
        output[i++]=SHRT_MAX;
        output[i++]=0;
        /* exp(i* +pi/2) = 0+i*1 */
        output[i++]=0;
        output[i++]=SHRT_MAX;
        /* exp(i* +pi) = -1+i*0 */
        output[i++]=-SHRT_MAX;
        output[i++]=0;
        /* exp(i* -pi/2) = 0+i*-1 */
        output[i++]=0;
        output[i++]=-SHRT_MAX;
    }
#endif
}

void generate_neg_fs4_f(float* output, int size)
{
    /* size must be multiple of 4 */
    assert(!(size&3));
#ifdef PF_CARRIER_PERIOD
    const float p[8] = {(127.0F / 128.0F), 0.0F, 0.0F, (-127.0F / 128.0F), (-127.0F / 128.0F), 0.0F, 0.0F, (127.0F / 128.0F)};
    PF_CARRIER_REPEAT8(output, 2*size, p);
#else
    for(int i=0;i<2*size;)
    {
        /* exp(i*0) = 1+i*0 */
        output[i++]=(127.0F / 128.0F);
        output[i++]=0.0F;
        /* exp(i* -pi/2) = 0+i*-1 */
        output[i++]=0.0F;
        output[i++]=(-127.0F / 128.0F);
        /* exp(i* +pi) = -1+i*0 */
        output[i++]=(-127.0F / 128.0F);
        output[i++]=0.0F;
        /* exp(i* +pi/2) = 0+i*1 */
        output[i++]=0.0F;
        output[i++]=(127.0F / 128.0F);
    }
#endif
}

void generate_neg_fs4_s16(short* output, int size)
{
    /* size must be multiple of 4 */
    assert(!(size&3));
#ifdef PF_CARRIER_PERIOD
    const short p[8] = {SHRT_MAX, 0, 0, -SHRT_MAX, -SHRT_MAX, 0, 0, SHRT_MAX};
    PF_CARRIER_REPEAT8(output, 2*size, p);
#else
    for(int i=0;i<2*size;)
    {
        /* exp(i*0) = 1+i*0 */
        output[i++]=SHRT_MAX;
        output[i++]=0;
        /* exp(i* -pi/2) = 0+i*-1 */
        output[i++]=0;
        output[i++]=-SHRT_MAX;
        /* exp(i* +pi) = -1+i*0 */
        output[i++]=-SHRT_MAX;
        output[i++]=0;
        /* exp(i* +pi/2) = 0+i*1 */
        output[i++]=0;
        output[i++]=SHRT_MAX;
    }
#endif
}

/****************************************************/

void generate_dc_pos_fs4_s16(short* output, int size)
{
    const int m = SHRT_MAX / 2;
    /* size must be multiple of 4 */
    assert(!(size&3));
#ifdef PF_CARRIER_PERIOD
    const short p[8] = {m+m, 0, m+0, m, m-m, 0, m, -m};
    PF_CARRIER_REPEAT8(output, 2*size, p);
#else
    for(int i=0;i<2*size;)
    {
        /* exp(i*0) = 1+1+i*0 */
        output[i++]=m+m;
        output[i++]=0;
        /* exp(i* +pi/2) = 1+0+i*1 */
        output[i++]=m+0;
        output[i++]=m;
        /* exp(i* +pi) = 1-1+i*0 */
        output[i++]=m-m;
        output[i++]=0;
        /* exp(i* -pi/2) = 1+0+i*-1 */
        output[i++]=m;
        output[i++]=-m;
    }
#endif
}

void generate_dc_neg_fs4_s16(short* output, int size)
{
    const int m = SHRT_MAX / 2;
    /* size must be multiple of 4 */
    assert(!(size&3));
#ifdef PF_CARRIER_PERIOD
    const short p[8] = {m+m, 0, m+0, -m, m-m, 0, m+0, m};
    PF_CARRIER_REPEAT8(output, 2*size, p);
#else
    for(int i=0;i<2*size;)
    {
        /* exp(i*0) = 1+1+i*0 */
        output[i++]=m+m;
        output[i++]=0;
        /* exp(i* -pi/2) = 1+0+i*-1 */
        output[i++]=m+0;
        output[i++]=-m;
        /* exp(i* +pi) = 1-1+i*0 */
        output[i++]=m-m;
        output[i++]=0;
        /* exp(i* +pi/2) = 1+0+i*1 */
        output[i++]=m+0;
        output[i++]=m;
    }
#endif
}

/* m * (pos(n) - i*neg(n)), with pos(n) = exp(i*pi*n/2), neg(n) = exp(-i*pi*n/2):
   the two fs/4 carriers, the negative one turned by -pi/2. The sum has the
   constant modulus m*sqrt(2); pos(n) + neg(n) would be the real 2*cos(pi*n/2). */
void generate_pos_neg_fs4_s16(short* output, int size)
{
    const int m = SHRT_MAX / 2;
    /* size must be multiple of 4 */
    assert(!(size&3));
#ifdef PF_CARRIER_PERIOD
    const short p[8] = {m, -m, -m, m, -m, m, m, -m};
    PF_CARRIER_REPEAT8(output, 2*size, p);
#else
    for(int i=0;i<2*size;)
    {
        /* pos(0) - i*neg(0) =  1   - i*  1   =  1 +i* -1 */
        output[i++]=m;
        output[i++]=-m;

        /* pos(1) - i*neg(1) = i*1  - i*(-i)  = -1 +i*  1 */
        output[i++]=-m;
        output[i++]=m;

        /* pos(2) - i*neg(2) = -1   - i*(-1)  = -1 +i*  1 */
        output[i++]=-m;
        output[i++]=m;

        /* pos(3) - i*neg(3) = -i   - i*( i)  =  1 +i* -1 */
        output[i++]=m;
        output[i++]=-m;
    }
#endif
}

/* m * (dc + pos(n) - i*neg(n)), dc = 1: generate_pos_neg_fs4_s16 plus dc */
void generate_dc_pos_neg_fs4_s16(short* output, int size)
{
    const int m = SHRT_MAX / 2;
    /* size must be multiple of 4 */
    assert(!(size&3));
#ifdef PF_CARRIER_PERIOD
    const short p[8] = {m+m, -m, 0, m, 0, m, m+m, -m};
    PF_CARRIER_REPEAT8(output, 2*size, p);
#else
    for(int i=0;i<2*size;)
    {
        /* dc + pos(0) - i*neg(0) = 1 +  1   - i*  1   =  2 +i* -1 */
        output[i++]=m+m;
        output[i++]=-m;

        /* dc + pos(1) - i*neg(1) = 1 + i*1  - i*(-i)  =  0 +i*  1 */
        output[i++]=0;
        output[i++]=m;

        /* dc + pos(2) - i*neg(2) = 1 + -1   - i*(-1)  =  0 +i*  1 */
        output[i++]=0;
        output[i++]=m;

        /* dc + pos(3) - i*neg(3) = 1 + -i   - i*( i)  =  2 +i* -1 */
        output[i++]=m+m;
        output[i++]=-m;
    }
#endif
}


/* m * (-1)^n: at fs/2 pos(n) = neg(n) = exp(i*pi*n) = (-1)^n, written once */
void generate_pos_neg_fs2_s16(short* output, int size)
{
    const int m = SHRT_MAX / 2;
    /* size must be multiple of 4 */
    assert(!(size&3));
#ifdef PF_CARRIER_PERIOD
    const short p[8] = {m, 0, -m, 0, m, 0, -m, 0};
    PF_CARRIER_REPEAT8(output, 2*size, p);
#else
    for(int i=0;i<2*size;)
    {
        /* exp(i* 0 ) = +1 */
        output[i++]=m;
        output[i++]=0;
        /* exp(i* pi) = -1 */
        output[i++]=-m;
        output[i++]=0;
        /* exp(i* 0 ) = +1 */
        output[i++]=m;
        output[i++]=0;
        /* exp(i* pi) = -1 */
        output[i++]=-m;
        output[i++]=0;
    }
#endif
}

void generate_dc_pos_neg_fs2_s16(short* output, int size)
{
    const int m = SHRT_MAX / 2;
    /* size must be multiple of 4 */
    assert(!(size&3));
#ifdef PF_CARRIER_PERIOD
    const short p[8] = {m, m, -m, m, m, m, -m, m};
    PF_CARRIER_REPEAT8(output, 2*size, p);
#else
    for(int i=0;i<2*size;)
    {
        /* with dc = i*1 */
        /* dc + exp(i* 0 ) = i*1 +1 */
        output[i++]=m;
        output[i++]=m;
        /* dc + exp(i* pi) = i*1 -1 */
        output[i++]=-m;
        output[i++]=m;
        /* dc + exp(i* 0 ) = i*1 +1 */
        output[i++]=m;
        output[i++]=m;
        /* dc + exp(i* pi) = i*1 -1 */
        output[i++]=-m;
        output[i++]=m;
    }
#endif
}


#ifdef PFDSP_DISPATCH
#define PFDSP_DISPATCH_TABLE_CARRIER 1
#include "pfdsp_dispatch_names.h" /* this copy's table */
#endif
