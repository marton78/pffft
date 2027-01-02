/* Copyright (c) 2019 Hayati Ayguen
   SPDX-License-Identifier: NCL */

/**
@file
@brief Fast convolution of a long signal with a filter, by FFT (PFFASTCONV).

The public header `pffastconv.h` describes the interface for programs. This file implements it with
the public functions of pffft: the real transform of float, and `pffft_zconvolve()`.

The method is *overlap-save*. The setup computes the spectrum of the filter once, for a transform of
length Nfft. `pffastconv_apply()` then takes a block of Nfft samples of the input, transforms it,
multiplies it by the spectrum of the filter and transforms back. The product of two spectra is a
circular convolution. So only the first Nfft - filterLen + 1 samples of the result are those of the
linear convolution, where filterLen is the length of the filter. The next block starts that many
samples later, so the blocks overlap.

With complex input and output, the real and the imaginary parts are either convolved one after the
other, or, with PFFASTCONV_CPLX_SINGLE_FFT, together in one real transform of twice the length (see
`floats_per_step()`).
*/

#include "pffft_config.h"
#include "pffastconv.h"
#include "pffft.h"

#include <stdlib.h>
#include <string.h>


#if defined(_MSC_VER)
#  pragma warning( disable : 4244 4305 4204 4456 )
#endif


/**
Allocates memory that is aligned as the transforms need it (`pffft_aligned_malloc()`).

@param nb_bytes  the size in bytes
@returns the memory, or NULL
*/
void *pffastconv_malloc(size_t nb_bytes)
{
  return pffft_aligned_malloc(nb_bytes);
}

/**
Frees memory of `pffastconv_malloc()`.

@param p  the memory, or NULL
*/
void pffastconv_free(void *p)
{
  pffft_aligned_free(p);
}

/**
Says how many lanes the transforms have.

@returns `pffft_simd_size()`
*/
int pffastconv_simd_size()
{
  return pffft_simd_size();
}



/** The setup of a fast convolution. It has the buffers, so two threads must not share it. */
struct PFFASTCONV_Setup
{
  float * Xt;      /**< a copy of a block of the input in the time domain, aligned */
  float * Xf;      /**< the spectrum of the block; after the backward transform, the result */
  float * Hf;      /**< the spectrum of the filter, scaled by 1/Nfft */
  float * Mf;      /**< the product of the two spectra, and the work array of the transforms */
  PFFFT_Setup *st; /**< the setup of the real transform of length Nfft */
  int filterLen;   /**< the length of the filter in floats of the transform (floats_per_step()) */
  int Nfft;        /**< the length of the transform in floats */
  int flags;       /**< the flags of the caller, a set of pffastconv_flags_t */
};


/**
Says how many floats of the transform one sample of the input or output takes.

The number is 2 if one FFT takes complex samples with the real and imaginary parts interleaved. The
filter then has a zero between two coefficients. It is 1 otherwise. `Nfft` and `filterLen` of the
setup, and the offsets in `pffastconv_apply()`, count the floats of this array.

@param flags  the flags of the setup
@returns 1 or 2
*/
static int floats_per_step( int flags )
{
  return ( (flags & PFFASTCONV_CPLX_INP_OUT) && (flags & PFFASTCONV_CPLX_SINGLE_FFT) ) ? 2 : 1;
}


/** The largest length of a transform (pffft.h). */
#define MAX_FFT_LEN  (1 << 26)

/**
Makes a setup for the fast convolution with a filter (pffastconv.h).

@param filterCoeffs  the coefficients of the filter, `filterLen` floats
@param filterLen     the number of coefficients
@param blockLen      in: the block length that the caller would like. Out: the block length of the
                     setup, a power of 2, in samples (complex samples with complex input).
@param flags         a set of pffastconv_flags_t
@returns the setup, or NULL if `flags` has PFFASTCONV_CPLX_FILTER, if there is no memory, or if
         pffft has no transform of the length that is needed
*/
PFFASTCONV_Setup * pffastconv_new_setup( const float * filterCoeffs, int filterLen, int * blockLen, int flags )
{
  PFFASTCONV_Setup * s = NULL;
  const int step = floats_per_step( flags );
  const int minFftLen = 2*pffft_simd_size()*pffft_simd_size();
  const int maxBlockLen = MAX_FFT_LEN / step;
  int i, Nfft;

  if ( filterLen > maxBlockLen / 2 + 1 || *blockLen > maxBlockLen )
    return NULL;

  Nfft = 2 * pffft_next_power_of_two(filterLen -1);
  if ( Nfft < minFftLen )
    Nfft = minFftLen;

  if ( flags & PFFASTCONV_CPLX_FILTER )
    return NULL;

  /* Complex input and output are always copied, even with the flags for direct access. The direct
     transforms read and write whole blocks, and the arrays of the caller may be shorter. */
  if ( flags & PFFASTCONV_CPLX_INP_OUT )
    flags &= ~( PFFASTCONV_DIRECT_INP | PFFASTCONV_DIRECT_OUT );

  s = pffastconv_malloc( sizeof(struct PFFASTCONV_Setup) );
  if ( !s )
    return NULL;

  if ( *blockLen > Nfft ) {
    Nfft = *blockLen;
    Nfft = pffft_next_power_of_two(Nfft);
  }
  *blockLen = Nfft;  /* in samples, complex samples with complex input */

  Nfft *= step;

  /* Xt is needed also with PFFASTCONV_DIRECT_INP: the setup puts the filter into Xt below, and the
     backward transforms use Xt as their work array. */
  s->Xt = pffastconv_malloc((unsigned)Nfft * sizeof(float));
  s->Xf = pffastconv_malloc((unsigned)Nfft * sizeof(float));
  s->Hf = pffastconv_malloc((unsigned)Nfft * sizeof(float));
  s->Mf = pffastconv_malloc((unsigned)Nfft * sizeof(float));
  s->st = pffft_new_setup(Nfft, PFFFT_REAL);  /* complex data uses real transforms too */
  if ( !s->Xt || !s->Xf || !s->Hf || !s->Mf || !s->st ) {
    pffastconv_destroy_setup( s );
    return NULL;
  }
  s->filterLen = filterLen;        /* the length of the impulse response */
  if ( step == 2 )
    s->filterLen = 2 * filterLen - 1;
  s->Nfft = Nfft;  /* FFT/block length */
  s->flags = flags;

  memset( s->Xt, 0, (unsigned)Nfft * sizeof(float) );
  if ( flags & PFFASTCONV_CORRELATION ) {
    for ( i = 0; i < filterLen; ++i )
      s->Xt[ ( Nfft - step * i ) & (Nfft -1) ] = filterCoeffs[ i ];
  } else {
    for ( i = 0; i < filterLen; ++i )
      s->Xt[ ( Nfft - step * i ) & (Nfft -1) ] = filterCoeffs[ filterLen - 1 - i ];
  }

  pffft_transform(s->st, s->Xt, s->Hf, /* tmp = */ s->Mf, PFFFT_FORWARD);

  /* The backward transform of pffft does not divide by Nfft. The division is done here, in the
     spectrum of the filter, so that the product of each block needs no scaling. The result has the
     same bits: Nfft is a power of 2 (pffft_next_power_of_two()), and a multiplication by a power of
     2 does not change the rounding, (X*H)*scale == X*(H*scale). */
  {
    const float scale = (float)( 1.0 / Nfft );
    for ( i = 0; i < Nfft; ++i )
      s->Hf[i] *= scale;
  }

  return s;
}


/**
Frees a setup.

@param s  the setup, or NULL
*/
void pffastconv_destroy_setup( PFFASTCONV_Setup * s )
{
  if (!s)
    return;
  pffft_destroy_setup(s->st);
  pffastconv_free(s->Mf);
  pffastconv_free(s->Hf);
  pffastconv_free(s->Xf);
  if ( s->Xt )
    pffastconv_free(s->Xt);
  pffastconv_free(s);
}


/**
Convolves the input with the filter of the setup (pffastconv.h).

The function processes whole blocks. With `applyFlush`, it also processes the rest of the input, as
long as at least one filter length is left.

@param s             the setup
@param input_        the input, `cplxInputLen` samples
@param cplxInputLen  the number of samples, complex samples with complex input
@param output_       the output
@param applyFlush    not 0: also process the last samples, in a block that is not full
@returns the number of output samples. The function has used as many input samples.
*/
int pffastconv_apply(PFFASTCONV_Setup * s, const float *input_, int cplxInputLen, float *output_, int applyFlush)
{
  const float * RESTRICT X = input_;
  float * RESTRICT Y = output_;
  const int Nfft = s->Nfft;
  const int filterLen = s->filterLen;
  const int flags = s->flags;
  const int step = floats_per_step( flags );
  const int inputLen = step * cplxInputLen;
  int inpOff, procLen, numOut = 0, j, part, cplxOff;

  /* The two loops over the blocks go on while inpOff < maxOff. With applyFlush, that is while one
     whole filter length of input is left, otherwise while one whole block is left. inpOff, procLen
     and numOut count floats in the loop for one FFT per block, and samples in the other loop. */
  if ( step == 2 )
  {
    const int maxOff = applyFlush ? (inputLen - filterLen + 1) : (inputLen - Nfft + 1);
    for ( inpOff = 0; inpOff < maxOff; inpOff += numOut )
    {
      procLen = ( (inputLen - inpOff) >= Nfft ) ? Nfft : (inputLen - inpOff);
      numOut = ( procLen - filterLen + 1 ) & ( ~1 );
      if (!numOut)
        break;

      memcpy( s->Xt, X + inpOff, (unsigned)procLen * sizeof(float) );
      if ( procLen < Nfft )
        memset( s->Xt + procLen, 0, (unsigned)(Nfft - procLen) * sizeof(float) );

      pffft_transform(s->st, s->Xt, s->Xf, /* tmp = */ s->Mf, PFFFT_FORWARD);

      pffft_zconvolve(s->st, s->Xf, s->Hf, /* tmp = */ s->Mf);

      pffft_transform(s->st, s->Mf, s->Xf, /* tmp = */ s->Xt, PFFFT_BACKWARD);
      memcpy( Y + inpOff, s->Xf, (unsigned)numOut * sizeof(float) );
    }
    return inpOff / step;
  }
  else
  {
    const int maxOff = applyFlush ? (inputLen - filterLen + 1) : (inputLen - Nfft + 1);
    const int numParts = (flags & PFFASTCONV_CPLX_INP_OUT) ? 2 : 1;

    for ( inpOff = 0; inpOff < maxOff; inpOff += numOut )
    {
      procLen = ( (inputLen - inpOff) >= Nfft ) ? Nfft : (inputLen - inpOff);
      numOut = procLen - filterLen + 1;

      for ( part = 0; part < numParts; ++part )  /* the real part, then the imaginary part */
      {

        if ( flags & PFFASTCONV_CPLX_INP_OUT )
        {
          cplxOff = 2 * inpOff + part;
          for ( j = 0; j < procLen; ++j )
            s->Xt[j] = X[cplxOff + 2 * j];
          if ( procLen < Nfft )
            memset( s->Xt + procLen, 0, (unsigned)(Nfft - procLen) * sizeof(float) );

          pffft_transform(s->st, s->Xt, s->Xf, /* tmp = */ s->Mf, PFFFT_FORWARD);
        }
        else if ( flags & PFFASTCONV_DIRECT_INP )
        {
          pffft_transform(s->st, X + inpOff, s->Xf, /* tmp = */ s->Mf, PFFFT_FORWARD);
        }
        else
        {
          memcpy( s->Xt, X + inpOff, (unsigned)procLen * sizeof(float) );
          if ( procLen < Nfft )
            memset( s->Xt + procLen, 0, (unsigned)(Nfft - procLen) * sizeof(float) );
    
          pffft_transform(s->st, s->Xt, s->Xf, /* tmp = */ s->Mf, PFFFT_FORWARD);
        }

        pffft_zconvolve(s->st, s->Xf, s->Hf, /* tmp = */ s->Mf);

        if ( flags & PFFASTCONV_CPLX_INP_OUT )
        {
          pffft_transform(s->st, s->Mf, s->Xf, /* tmp = */ s->Xt, PFFFT_BACKWARD);
    
          cplxOff = 2 * inpOff + part;
          for ( j = 0; j < numOut; ++j )
            Y[ cplxOff + 2 * j ] = s->Xf[j];
        }
        else if ( flags & PFFASTCONV_DIRECT_OUT )
        {
          pffft_transform(s->st, s->Mf, Y + inpOff, s->Xf, PFFFT_BACKWARD);
        }
        else
        {
          pffft_transform(s->st, s->Mf, s->Xf, /* tmp = */ s->Xt, PFFFT_BACKWARD);
          memcpy( Y + inpOff, s->Xf, (unsigned)numOut * sizeof(float) );
        }

      }
    }

    return inpOff;
  }
}

