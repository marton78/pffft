/* Copyright (c) 2013  Julien Pommier ( pommier@modartt.com ) 

   Based on original fortran 77 code from FFTPACKv4 from NETLIB,
   authored by Dr Paul Swarztrauber of NCAR, in 1985.

   As confirmed by the NCAR fftpack software curators, the following
   FFTPACKv5 license applies to FFTPACKv4 sources. My changes are
   released under the same terms.

   FFTPACK license:

   http://www.cisl.ucar.edu/css/software/fftpack5/ftpk.html

   Copyright (c) 2004 the University Corporation for Atmospheric
   Research ("UCAR"). All rights reserved. Developed by NCAR's
   Computational and Information Systems Laboratory, UCAR,
   www.cisl.ucar.edu.

   Redistribution and use of the Software in source and binary forms,
   with or without modification, is permitted provided that the
   following conditions are met:

   - Neither the names of NCAR's Computational and Information Systems
   Laboratory, the University Corporation for Atmospheric Research,
   nor the names of its sponsors or contributors may be used to
   endorse or promote products derived from this Software without
   specific prior written permission.  

   - Redistributions of source code must retain the above copyright
   notices, this list of conditions, and the disclaimer below.

   - Redistributions in binary form must reproduce the above copyright
   notice, this list of conditions, and the disclaimer below in the
   documentation and/or other materials provided with the
   distribution.

   THIS SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
   EXPRESS OR IMPLIED, INCLUDING, BUT NOT LIMITED TO THE WARRANTIES OF
   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
   NONINFRINGEMENT. IN NO EVENT SHALL THE CONTRIBUTORS OR COPYRIGHT
   HOLDERS BE LIABLE FOR ANY CLAIM, INDIRECT, INCIDENTAL, SPECIAL,
   EXEMPLARY, OR CONSEQUENTIAL DAMAGES OR OTHER LIABILITY, WHETHER IN AN
   ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
   CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS WITH THE
   SOFTWARE.
*/
/*
   PFFFT : a Pretty Fast FFT.

   This is basically an adaptation of the single precision fftpack
   (v4) as found on netlib taking advantage of SIMD instruction found
   on cpus such as intel x86 (SSE1), powerpc (Altivec), and arm (NEON).
   
   For architectures where no SIMD instruction is available, the code
   falls back to a scalar version.  

   Restrictions: 

   - 1D transforms only, with 32-bit single precision.

   - The length N of a transform is a smallest length M times factors of
   2, 3 and 5: N = M*(2^a)*(3^b)*(5^c), with a, b, c >= 0. pffft_min_fft_size()
   returns M. It depends on the build and on the kind of the transform:
     - with SIMD, or with the four-lane scalar code: M = 32 for real
       transforms, 16 for complex ones. For example, 32, 64, 96, 128 and 160
       are lengths of both kinds, and 16, 48, 80 and 144 of complex ones only.
     - with the one-lane scalar code: M = 2 for real transforms, 1 for complex
       ones.
   The largest length is 2^26. Performance is best for 128<=N<=8192.

   - all (float*) pointers in the functions below are expected to
   have an "simd-compatible" alignment, that is 16 bytes on x86 and
   powerpc CPUs, and wherever this list does not say otherwise:
     - 8 bytes on 32-bit ARM CPUs with NEON (16 bytes on Android), where
       the vector loads and stores fault on less, or with Helium;
     - 4 bytes, the alignment of a float, on 64-bit ARM CPUs with NEON and
       with WebAssembly SIMD. (16 bytes on OpenBSD, and in a 64-bit ARM
       build for a target that cannot access misaligned addresses, see the
       README.)
  
   You can allocate such buffers with the functions
   pffft_aligned_malloc / pffft_aligned_free (or with stuff like
   posix_memalign..)

*/

#ifndef PFFFT_H
#define PFFFT_H

#include "pffft_types.h"

#ifdef __cplusplus
extern "C" {
#endif

  /* opaque struct holding internal stuff (precomputed twiddle factors)
     this struct can be shared by many threads as it contains only
     read-only data.
  */
  typedef struct PFFFT_Setup PFFFT_Setup;

  /*
    prepare for performing transforms of size N -- the returned
    PFFFT_Setup structure is read-only so it can safely be shared by
    multiple concurrent threads. 
  */
  PFFFT_EXPORT PFFFT_Setup *pffft_new_setup(int N, pffft_transform_t transform);
  PFFFT_EXPORT void pffft_destroy_setup(PFFFT_Setup *);

  /*
    the tuning that pffft_new_setup() takes on this CPU: start from it
    to change a field for pffft_new_setup_tuned(). size is sizeof of the
    caller's struct: pffft_default_tuning(&t, sizeof t). Fields beyond
    the library's struct are left as they are, and tuning->size tells how
    far the library got.
  */
  PFFFT_EXPORT void pffft_default_tuning(pffft_tuning_t *tuning, size_t size);

  /*
    what pffft_default_tuning() goes by: the CPU as pffft identifies it
    (x86: vendor, family and model; Arm: the MIDR's implementer and part),
    its caches, and the row of src/pffft_tuning.h that matched, e.g.
    "x86 AuthenticAMD family 0x19 model 0x1, L1d 32 KiB, L2 512 KiB, L3 32 MiB:
    AMD Zen". Writes at most len bytes, terminated, to buf; returns the length
    of the whole text, as snprintf() does.
  */
  PFFFT_EXPORT int pffft_cpu_describe(char *buf, int len);

  /*
    pffft_new_setup() with the thresholds of tuning, or the default ones
    if tuning is NULL. Fields beyond tuning->size take their default.
    Returns NULL also if tuning->size is 0 (not set), or if
    tuning->variant asks for a SIMD variant that this build lacks or this CPU
    cannot run.
  */
  PFFFT_EXPORT PFFFT_Setup *pffft_new_setup_tuned(int N, pffft_transform_t transform,
                                                 const pffft_tuning_t *tuning);
  /* 
     Perform a Fourier transform , The z-domain data is stored in the
     most efficient order for transforming it back, or using it for
     convolution. If you need to have its content sorted in the
     "usual" way, that is as an array of interleaved complex numbers,
     either use pffft_transform_ordered , or call pffft_zreorder after
     the forward fft, and before the backward fft.

     Transforms are not scaled: PFFFT_BACKWARD(PFFFT_FORWARD(x)) = N*x.
     Typically you will want to scale the backward transform by 1/N.

     The 'work' pointer should point to an area of N (2*N for complex
     fft) floats, properly aligned. If 'work' is NULL, the transform
     allocates that area on the stack, on every call. Passing a work
     array is faster, most of all for short transforms. Threads usually
     have a small stack, which a large transform without a work array
     can overflow, usually leading to a crash! Allocate the work array
     with pffft_aligned_malloc() in that case.

     For a real forward transform (PFFFT_REAL | PFFFT_FORWARD) with real
     input with input(=transformation) length N, the ordered output
     (pffft_transform_ordered() or pffft_zreorder()) is 'mostly' complex:
       index k in 1 .. N/2 -1  corresponds to frequency k * Samplerate / N
       index k == 0 is a special case:
         the real() part contains the result for the DC frequency 0,
         the imag() part contains the result for the Nyquist frequency Samplerate/2
     both 0-frequency and half frequency components, which are real,
     are assembled in the first entry as  F(0)+i*F(N/2).
     With the output size N/2 complex values (=N real/imag values), it is
     obvious, that the result for negative frequencies are not output,
     cause of symmetry.

     The order of this unordered output is internal to the setup: it
     depends on the build, the CPU and the tuning (x86-64 runs some complex
     transforms with eight lanes, in another order than with four). Give it
     only to this setup, or to a setup of the same library, precision,
     length and kind made with the same tuning: to the backward
     transform, pffft_zreorder() and the pffft_zconvolve*() functions.
     Store, send or compare ordered spectra (pffft_transform_ordered() or
     pffft_zreorder()).

     input and output may alias.
  */
  PFFFT_EXPORT void pffft_transform(const PFFFT_Setup *setup, const float *input, float *output, float *work, pffft_direction_t direction);

  /* 
     Similar to pffft_transform, but makes sure that the output is
     ordered as expected (interleaved complex numbers).  This is
     similar to calling pffft_transform and then pffft_zreorder.
     
     input and output may alias.
  */
  PFFFT_EXPORT void pffft_transform_ordered(const PFFFT_Setup *setup, const float *input, float *output, float *work, pffft_direction_t direction);

  /* 
     call pffft_zreorder(.., PFFFT_FORWARD) after pffft_transform(...,
     PFFFT_FORWARD) if you want to have the frequency components in
     the correct "canonical" order, as interleaved complex numbers.
     
     (for real transforms, both 0-frequency and half frequency
     components, which are real, are assembled in the first entry as
     F(0)+i*F(n/2+1). Note that the original fftpack did place
     F(n/2+1) at the end of the arrays).
     
     input and output should not alias.
  */
  PFFFT_EXPORT void pffft_zreorder(const PFFFT_Setup *setup, const float *input, float *output, pffft_direction_t direction);

  /* 
     Perform a multiplication of the frequency components of dft_a and
     dft_b and accumulate them into dft_ab. The arrays should have
     been obtained with pffft_transform(.., PFFFT_FORWARD) and should
     *not* have been reordered with pffft_zreorder (otherwise just
     perform the operation yourself as the dft coefs are stored as
     interleaved complex numbers).
     
     the operation performed is: dft_ab += (dft_a * fdt_b)*scaling
     
     The dft_a, dft_b and dft_ab pointers may alias.
  */
  PFFFT_EXPORT void pffft_zconvolve_accumulate(const PFFFT_Setup *setup, const float *dft_a, const float *dft_b, float *dft_ab, float scaling);

  /* 
     Perform a multiplication of the frequency components of dft_a and
     dft_b and put result in dft_ab. The arrays should have
     been obtained with pffft_transform(.., PFFFT_FORWARD) and should
     *not* have been reordered with pffft_zreorder (otherwise just
     perform the operation yourself as the dft coefs are stored as
     interleaved complex numbers).

     the operation performed is: dft_ab = (dft_a * fdt_b)*scaling

     The dft_a, dft_b and dft_ab pointers may alias.
  */
  PFFFT_EXPORT void pffft_zconvolve_scale(const PFFFT_Setup *setup, const float *dft_a, const float *dft_b, float *dft_ab, float scaling);
  
  /*
     Perform a multiplication of the frequency components of dft_a and
     dft_b and put result in dft_ab, without accumulation and without
     scaling. The arrays should have been obtained with
     pffft_transform(.., PFFFT_FORWARD) and should *not* have been
     reordered with pffft_zreorder (otherwise just perform the operation
     yourself as the dft coefs are stored as interleaved complex numbers).

     the operation performed is: dft_ab = dft_a * dft_b

     The dft_a, dft_b and dft_ab pointers may alias.
  */
  PFFFT_EXPORT void pffft_zconvolve(const PFFFT_Setup *setup, const float *dft_a, const float *dft_b, float *dft_ab);

  /*
     Convert an unordered PFFFT_REAL forward-transform result (as
     produced by pffft_transform(.., PFFFT_FORWARD)) into "zero-phase"
     form: imaginary vector lanes are zeroed, real lanes are multiplied
     by 'scaling' and normalized by 1/N. Useful for linear-phase FIR
     filters whose impulse response is centered at t = 0 with the
     left-hand taps wrapped around to the end of the transform block:
     their spectrum has no imaginary components. 'in' may alias 'out'.

     With scaling == 1 the pipeline pffft_transform(x, FORWARD) ->
     pffft_zconvolve_zp() -> pffft_transform(.., BACKWARD) yields
     the circular convolution of x with the filter at unit gain.
     'scaling' specifies an additional gain on top of that.

     Layout caveat: the unordered REAL layout packs the two real-valued
     boundary coefficients F(0) and F(N/2) into the first lanes of the
     first two vectors, where F(N/2) occupies an otherwise-imaginary
     lane. pffft_zconvert_zp() scales that lane and does not zero it.
     The output is a spectrum in the unordered layout. The other
     convolution functions accept it, too, and give the same results.
     pffft_zconvolve_zp() needs fewer operations, because it skips the
     products with the zeros.

     Returns 0 on success, nonzero if setup was not created for
     PFFFT_REAL.
  */
  PFFFT_EXPORT int pffft_zconvert_zp(const PFFFT_Setup *setup, const float *in, float *out, float scaling);

  /*
     Frequency-domain multiply of an unordered PFFFT_REAL forward
     spectrum dft_x with a zero-phase filter spectrum dft_hzp produced
     by pffft_zconvert_zp(): dft_ab = dft_x * dft_hzp. No accumulation.
     With a filter converted using scaling == 1, the pipeline
     pffft_transform(x, FORWARD) -> zconvolve_zp() ->
     pffft_transform(.., BACKWARD) yields the circular convolution at
     unit gain. All pointers may alias.

     Returns 0 on success, nonzero if setup was not created for
     PFFFT_REAL.
  */
  PFFFT_EXPORT int pffft_zconvolve_zp(const PFFFT_Setup *setup, const float *dft_x, const float *dft_hzp, float *dft_ab);

  /*
     deprecated synonym for pffft_zconvolve_scale()
  */
  PFFFT_EXPORT void PFFFT_DEPRECATED pffft_zconvolve_no_accu(const PFFFT_Setup *setup, const float *dft_a, const float *dft_b, float *dft_ab, float scaling);

  /* the number of lanes of the layout whose sizes pffft_min_fft_size()
     and pffft_is_valid_size() give: 4 with a SIMD backend or the
     four-lane scalar code (4xScalar), 1 with the one-lane scalar code.
     Some complex setups run eight lanes, which it does not tell (on
     x86-64: 32-bit floats with AVX2 and FMA, 64-bit ones with AVX-512). */
  PFFFT_EXPORT int pffft_simd_size(void);

  /* the SIMD backend of the variant that pffft_new_setup() takes on this CPU:
     - for 32-bit floats SSE1, NEON, Helium, ALTIVEC, RVV or WASM-SIMD;
     - for 64-bit ones SSE2, AVX, NEON, RVV or WASM-SIMD;
     - for both, without SIMD, 4xScalar or Scalar (one lane).
     A variant that runs some complex transforms with eight lanes has the name
     of its four-lane backend. */
  PFFFT_EXPORT const char * pffft_simd_arch(void);

  /* the SIMD variant that pffft_new_setup() takes on this CPU: in a build
     that dispatches at run time its backend, then its id (with x86-64-v3
     SSE1/x86_64_v3 for 32-bit floats, AVX/x86_64_v3 for 64-bit ones), or the
     backend alone for the baseline; in any other build the backend */
  PFFFT_EXPORT const char * pffft_default_variant(void);

  /* the SIMD variant that setup runs; NULL if setup is NULL */
  PFFFT_EXPORT const char * pffft_variant_in_use(const PFFFT_Setup *setup);

  /* the name of the k-th SIMD variant built in (k = 1, 2, ...: the value
     of pffft_tuning_t.variant that forces it), NULL past the last. A build
     that dispatches at run time (TARGET_C_ARCH not set on a target with a
     table in src/variants/, see the README) has the compiler's baseline
     and the variants of the table for this precision; others one. */
  PFFFT_EXPORT const char * pffft_variant_name(int k);

  /* simple helper to get minimum possible fft size */
  PFFFT_EXPORT int pffft_min_fft_size(pffft_transform_t transform);

  /* simple helper to determine size N is valid
     - factorizable to pffft_min_fft_size() with factors 2, 3, 5
     returns bool
  */
  PFFFT_EXPORT int pffft_is_valid_size(int N, pffft_transform_t cplx);

  /* determine nearest valid transform size  (by brute-force testing)
     - factorizable to pffft_min_fft_size() with factors 2, 3, 5.
     higher: bool-flag to find nearest higher value; else lower.
  */
  PFFFT_EXPORT int pffft_nearest_transform_size(int N, pffft_transform_t cplx, int higher);

  /* pffft_next_power_of_two(), pffft_is_power_of_two(),
     pffft_aligned_malloc() and pffft_aligned_free(), which serve both
     precisions, are declared in pffft_types.h */

#ifdef __cplusplus
}
#endif

#endif /* PFFFT_H */

