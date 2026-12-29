/* Copyright (c) 2013  Julien Pommier ( pommier@modartt.com )
   Copyright (c) 2020  Hayati Ayguen ( h_ayguen@web.de )
   Copyright (c) 2020  Dario Mambro ( dario.mambro@gmail.com )

   Based on original fortran 77 code from FFTPACKv4 from NETLIB
   (http://www.netlib.org/fftpack), authored by Dr Paul Swarztrauber
   of NCAR, in 1985.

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


   PFFFT : a Pretty Fast FFT.

   This file is largely based on the original FFTPACK implementation, modified in
   order to take advantage of SIMD instructions of modern CPUs.
*/

/* The implementation of one copy of pffft: one precision, one set of SIMD
   instructions. It is one translation unit, of the files below in this order.
   The self-test of the copy is a second one, with PFFFT_VALIDATE_ONLY defined.
   None of them is a header of its own: each uses the macros and types of those
   before it, and the names, the precision and the SIMD backend of the copy.

   A function that is defined in a struct is implicitly inline, and GCC then
   inlines it more often. So the functions of the structs have the mark
   ALWAYS_INLINE or NEVER_INLINE. A function has no mark if it does not matter
   what the compiler does: it runs a few times per transform, or only when a
   setup is made. */

#include "pffft_config.h"  // IWYU pragma: keep (before the headers of the system)
#include "pffft_names.h"

#include <cassert>
#include <cmath>
#include <cstddef> /* std::max_align_t */
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <type_traits> /* the properties of the setups (fft/setup.hpp) */

#include "pf_stack_array.hpp"
#include "simd/pf_backend.h"

/* clang-format off */
#ifndef PFFFT_VALIDATE_ONLY

#include "fft/short_lengths.hpp"
#include "fft/sizes.hpp"
#include "fft/passes/pass_policy.hpp"
#include "fft/passes/butterflies.hpp"
#include "fft/passes/radix.hpp"

/* the kernels of the passes, as templates of the layout */
#include "fft/layout.hpp"
#include "fft/passes/radix_complex_2_to_5.hpp"
#include "fft/passes/radix_complex_8_6.hpp"
#include "fft/passes/radix_real_2_3.hpp"
#include "fft/passes/radix_real_4.hpp"
#include "fft/passes/radix_real_5_8_6.hpp"
#include "fft/steps/pair_access.hpp"
#include "fft/steps/cplx_block.hpp"
#include "fft/steps/cplx_block4.hpp"
#include "fft/steps/cplx_block8.hpp"
#include "fft/split_top.hpp"

/* the setup of a transform, and the drivers, which run the passes */
#include "fft/factors.hpp"
#include "fft/twiddles.hpp"
#include "fft/passes/passes.hpp"
#include "fft/split.hpp"
#include "pffft_setup_head.h"
#include "fft/aligned_memory.hpp"
#include "fft/setup.hpp"

/* the steps before and after the passes, and the functions of the API */
#include "fft/steps/steps_complex.hpp"
#include "fft/steps/steps_real.hpp"
#include "fft/steps/steps_real4.hpp"
#include "fft/steps/steps_real8.hpp"
#include "fft/steps/reorder.hpp"
#include "fft/transform.hpp"
#include "fft/short_transform.hpp"
#include "fft/convolution.hpp"
#include "fft/api.hpp"

#else /* PFFFT_VALIDATE_ONLY: src/selftest/selftest_f32.cpp and the like */

/* the self-test of the SIMD macros: validate_pffft_simd, validate_pffft_simd_ex,
   after the files that it needs */
#include "fft/passes/pass_policy.hpp"
#include "fft/layout.hpp"
#include "selftest/selftest_ops.hpp"
#include "selftest/selftest_simd.hpp"

#endif /* PFFFT_VALIDATE_ONLY */
/* clang-format on */

#ifdef PFFFT_DISPATCH
#  include "dispatch/pffft_dispatch_variant.hpp"
#endif
