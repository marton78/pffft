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
   Dario Mambro (https://github.com/unevens/pffft) adapted Julien Pommier's
   PFFFT, which has single precision, to double precision.
*/
/*
   PFFFT : a Pretty Fast FFT.

   1D Fast Fourier Transforms of real and complex data with SIMD
   instructions, or with scalar code where pffft has no SIMD backend. The
   algorithm comes from FFTPACK.

   Restrictions: 

   - 1D transforms only, with 64-bit double precision.

   - The length N of a transform is a smallest length M times factors of
   2, 3 and 5: N = M*(2^a)*(3^b)*(5^c), with a, b, c >= 0. pffftd_min_fft_size()
   returns M. It depends on the build and on the kind of the transform:
     - with SIMD, or with the four-lane scalar code: M = 32 for real
       transforms, 16 for complex ones. For example, 32, 64, 96, 128 and 160
       are lengths of both kinds, and 16, 48, 80 and 144 of complex ones only.
     - with the one-lane scalar code: M = 2 for real transforms, 1 for complex
       ones.
   The largest length is 2^26.

   - all (double*) pointers in the functions below are expected to
   have an "simd-compatible" alignment, that is 32 bytes on x86 and
   powerpc CPUs, and 16 bytes on 64-bit ARM CPUs with NEON and with
   WebAssembly SIMD.
   All other builds, also those with scalar code, need the size of four
   doubles. Buffers from pffftd_aligned_malloc() have the alignment of every build.
   Free them with pffftd_aligned_free().

   The arrays of a transform:

   - Real data are N values. Complex data are N pairs (real part, imaginary
   part), so 2*N values.

   - The ordered spectrum of a complex transform is F(0), F(1), ... F(N-1).
   F(k) belongs to the frequency k*samplerate/N. From k = N/2 on, that is the
   negative frequency (k-N)*samplerate/N.

   - The ordered spectrum of a real transform is N/2 complex numbers, so N
   values. Number k is F(k), for k = 1 ... N/2-1. Number 0 holds two real
   coefficients: its real part is F(0), the DC component, and its imaginary
   part is F(N/2), the component at half the sample rate (Nyquist). The
   negative frequencies are left out, because F(N-k) is the complex conjugate
   of F(k). Code that multiplies two ordered spectra has to multiply the two
   parts of number 0 separately, as real numbers.

   - The unordered spectrum has the same values in an internal order, which
   saves the time for sorting them. The order depends on the build, the CPU
   and the tuning. For example, some CPUs run some transforms with eight
   lanes, in another order than with four. Give an unordered spectrum
   only to the setup that made it, or to a setup of the same library,
   precision, length and kind that was made with the same tuning on the same
   kind of CPU.
   Store, send or compare ordered spectra.
*/

#ifndef PFFFT_DOUBLE_H
#define PFFFT_DOUBLE_H

#include "pffft_types.h" /* IWYU pragma: export */

#ifdef __cplusplus
extern "C" {
#endif

  /* The plan of a transform: its factors, twiddles and thresholds. No
     transform changes it, so several threads can use one setup at the same
     time, each with arrays of its own. */
  typedef struct PFFFTD_Setup PFFFTD_Setup;

  /*
    Makes a setup for transforms of length N. Returns NULL
    - if N is not a valid length (pffftd_is_valid_size()). A debug build of
      the library stops with an assert if N is larger than 2^26;
    - if there is no memory.
  */
  PFFFT_EXPORT PFFFTD_Setup *pffftd_new_setup(int N, pffft_transform_t transform);
  /* Frees a setup. NULL is allowed. */
  PFFFT_EXPORT void pffftd_destroy_setup(PFFFTD_Setup *);

  /*
    Writes the tuning that pffftd_new_setup() takes on this CPU. Start from it
    to change a field for pffftd_new_setup_tuned(). size is the size of the
    caller's struct: pffftd_default_tuning(&t, sizeof t). If that struct is
    larger than the library's, the fields that the library does not know stay
    as they are. tuning->size tells how many bytes were written.
  */
  PFFFT_EXPORT void pffftd_default_tuning(pffft_tuning_t *tuning, size_t size);

  /*
    Describes what pffftd_default_tuning() goes by: the CPU (x86: vendor,
    family and model; Arm: the MIDR's implementer and part), its caches, and
    the row of src/pffft_tuning.h that matches, e.g.
    "x86 AuthenticAMD family 0x19 model 0x1, L1d 32 KiB, L2 512 KiB, L3 32 MiB:
    AMD Zen 3". Writes at most len bytes, terminated, to buf. Returns the length
    of the whole text, as snprintf() does.
  */
  PFFFT_EXPORT int pffftd_cpu_describe(char *buf, int len);

  /*
    pffftd_new_setup() with the thresholds of tuning, or with the default ones
    if tuning is NULL. Fields beyond tuning->size take their default.
    Returns NULL also
    - if tuning->size is 0 (not set);
    - if this build does not have the SIMD variant tuning->variant, or this
      CPU cannot run it.
  */
  PFFFT_EXPORT PFFFTD_Setup *pffftd_new_setup_tuned(int N, pffft_transform_t transform,
                                                 const pffft_tuning_t *tuning);
  /* 
     Computes a Fourier transform whose spectrum is unordered: the output of
     PFFFT_FORWARD, the input of PFFFT_BACKWARD. This is the fastest choice
     for a convolution: transform, pffftd_zconvolve(), transform back.

     Transforms are not scaled: PFFFT_BACKWARD(PFFFT_FORWARD(x)) = N*x.
     Typically you will want to scale the backward transform by 1/N.

     input and output can be the same array. Otherwise they must not overlap.

     work is an array for intermediate results, as large as the data: N
     doubles for a real transform, 2*N for a complex one, aligned like the
     others. It must not overlap input or output. If work is NULL, the
     transform takes that memory from the stack, on every call. A work array
     is faster, most of all for short transforms. And threads often have a
     small stack: a long transform without a work array can overflow it,
     which usually crashes the program. On some CPUs, transforms of up to
     256 points do not use work. They take a few KiB from the stack.
  */
  PFFFT_EXPORT void pffftd_transform(const PFFFTD_Setup *setup, const double *input, double *output, double *work, pffft_direction_t direction);

  /* 
     The same with an ordered spectrum (see the top of this file). It gives
     the values of pffftd_transform() and pffftd_zreorder(), and is faster than
     the two calls.
  */
  PFFFT_EXPORT void pffftd_transform_ordered(const PFFFTD_Setup *setup, const double *input, double *output, double *work, pffft_direction_t direction);

  /* 
     Sorts a spectrum:
     - PFFFT_FORWARD: from the internal order to the ordered one, after a
       forward pffftd_transform();
     - PFFFT_BACKWARD: from the ordered one to the internal order, before a
       backward pffftd_transform().

     input and output must not overlap.
  */
  PFFFT_EXPORT void pffftd_zreorder(const PFFFTD_Setup *setup, const double *input, double *output, pffft_direction_t direction);

  /*
     The products of two spectra, coefficient by coefficient. The backward
     transform of the product is N times the circular convolution of the two
     signals.

     dft_a and dft_b are unordered spectra (pffftd_transform()), and so is the
     result dft_ab. The functions treat F(0) and F(N/2) of a real transform
     as the real numbers that they are. dft_a, dft_b and dft_ab can be the
     same array. Arrays that overlap in part are not allowed.
  */

  /* dft_ab += (dft_a * dft_b)*scaling */
  PFFFT_EXPORT void pffftd_zconvolve_accumulate(const PFFFTD_Setup *setup, const double *dft_a, const double *dft_b, double *dft_ab, double scaling);

  /* dft_ab = (dft_a * dft_b)*scaling */
  PFFFT_EXPORT void pffftd_zconvolve_scale(const PFFFTD_Setup *setup, const double *dft_a, const double *dft_b, double *dft_ab, double scaling);
  
  /* dft_ab = dft_a * dft_b */
  PFFFT_EXPORT void pffftd_zconvolve(const PFFFTD_Setup *setup, const double *dft_a, const double *dft_b, double *dft_ab);

  /*
     Zero-phase filters, for real transforms only. The impulse response of
     such a filter is symmetric around t = 0, with the taps of negative time
     at the end of the block. So its spectrum is real, and a product with it
     needs only half of the multiplications.

     pffftd_zconvert_zp() converts the unordered spectrum in of a filter: it
     sets the imaginary parts to zero and multiplies the real parts by
     scaling/N. F(0) and F(N/2) are both real: it keeps and scales both. The
     result out is an unordered spectrum too, and the functions above accept
     it. in and out can be the same array.

     With scaling == 1, these calls give the circular convolution of x with
     the filter, without a further factor:
       pffftd_transform(x, FORWARD), pffftd_zconvolve_zp(),
       pffftd_transform(.., BACKWARD).

     Returns 0, or another value if setup is not for PFFFT_REAL.
  */
  PFFFT_EXPORT int pffftd_zconvert_zp(const PFFFTD_Setup *setup, const double *in, double *out, double scaling);

  /*
     dft_ab = dft_x * dft_hzp, where dft_x is an unordered spectrum of a real
     transform and dft_hzp a filter from pffftd_zconvert_zp(). The arrays can
     be the same.

     Returns 0, or another value if setup is not for PFFFT_REAL.
  */
  PFFFT_EXPORT int pffftd_zconvolve_zp(const PFFFTD_Setup *setup, const double *dft_x, const double *dft_hzp, double *dft_ab);

  /*
     deprecated synonym for pffftd_zconvolve_scale()
  */
  PFFFT_EXPORT void PFFFT_DEPRECATED pffftd_zconvolve_no_accu(const PFFFTD_Setup *setup, const double *dft_a, const double *dft_b, double *dft_ab, double scaling);

  /* The number of lanes behind the lengths that pffftd_min_fft_size() and
     pffftd_is_valid_size() give: 4 with a SIMD backend or the four-lane
     scalar code (4xScalar), 1 with the one-lane scalar code. It does not say
     whether a setup runs with eight lanes. Some do:
     - complex setups of 32-bit floats with AVX2 and FMA;
     - complex and real setups of 32-bit floats with RISC-V vector registers
       of 256 bits;
     - complex setups of 64-bit floats with AVX-512. */
  PFFFT_EXPORT int pffftd_simd_size(void);

  /* The SIMD backend of the variant that pffftd_new_setup() takes on this CPU:
     - for 32-bit floats SSE1, NEON, Helium, ALTIVEC, RVV or WASM-SIMD;
     - for 64-bit ones SSE2, AVX, NEON, RVV or WASM-SIMD;
     - for both, without SIMD, 4xScalar or Scalar (one lane).
     A variant that runs some transforms with eight lanes has the name of its
     four-lane backend. */
  PFFFT_EXPORT const char * pffftd_simd_arch(void);

  /* The SIMD variant that pffftd_new_setup() takes on this CPU. In a build
     that dispatches at run time, the name is that of the backend, followed
     by the id of the variant: with x86-64-v3 it is SSE1/x86_64_v3 for 32-bit
     floats and AVX/x86_64_v3 for 64-bit ones. The baseline, and the only
     variant of any other build, have the name of the backend alone. */
  PFFFT_EXPORT const char * pffftd_default_variant(void);

  /* The SIMD variant that setup runs, NULL if setup is NULL. */
  PFFFT_EXPORT const char * pffftd_variant_in_use(const PFFFTD_Setup *setup);

  /* The name of the k-th SIMD variant built in, k = 1, 2, ... NULL past the
     last. k is the value of pffft_tuning_t.variant that forces the variant.
     Variant 1 is the compiler's baseline. Only a build that dispatches at
     run time has more: those of its table in src/variants/ for this
     precision (see the README). */
  PFFFT_EXPORT const char * pffftd_variant_name(int k);

  /* the smallest length of a transform */
  PFFFT_EXPORT int pffftd_min_fft_size(pffft_transform_t transform);

  /* Whether a transform can have the length N: 1 or 0. N must be
     pffftd_min_fft_size() times factors of 2, 3 and 5, and at most 2^26. */
  PFFFT_EXPORT int pffftd_is_valid_size(int N, pffft_transform_t cplx);

  /* The valid length nearest to N: N itself if it is valid, else the next
     higher one if higher is not 0, or the next lower one. For N below
     pffftd_min_fft_size() that smallest length. For N above 2^26 there is no
     higher one: the function returns 0 if higher is not 0, else 2^26. */
  PFFFT_EXPORT int pffftd_nearest_transform_size(int N, pffft_transform_t cplx, int higher);

  /* the same as the pffft_ functions of pffft_types.h, which serve both
     precisions */

  /* simple helper to determine next power of 2
     - without inexact/rounding floating point operations
  */
  PFFFT_EXPORT int pffftd_next_power_of_two(int N);

  /* simple helper to determine if power of 2 - returns bool */
  PFFFT_EXPORT int pffftd_is_power_of_two(int N);

  /*
    the double buffers must have the correct alignment (32-byte boundary
    with AVX). This function may be used to obtain such correctly aligned
    buffers.
  */
  PFFFT_EXPORT void *pffftd_aligned_malloc(size_t nb_bytes);
  PFFFT_EXPORT void pffftd_aligned_free(void *);

#ifdef __cplusplus
}
#endif

#endif /* PFFFT_DOUBLE_H */

