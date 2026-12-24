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

   This file is largerly based on the original FFTPACK implementation, modified in
   order to take advantage of SIMD instructions of modern CPUs.
*/

/* The implementation of one copy of pffft: one precision, one set of SIMD
   instructions. It is one translation unit, of the files below in this order.
   None of them is a header of its own: each uses the macros and types of those
   before it. Before this file come pffft_precision_impl.h and what it includes:
   the names, the precision and the SIMD backend of the copy.

   The order matters for the generated code too. The line that instantiates a
   kernel, not its template, decides the place of the kernel among the functions
   of the copy, and GCC folds and clones the kernels depending on that place.
   Some kernels are instantiated after their template, the others in the lists
   instances.hpp and instances_split_eight.hpp. */

/* clang-format off */
#include "fft/sizes.hpp"
#include "fft/pass_policy.hpp"
#include "fft/butterflies.hpp"

/* the kernels of the passes, as templates of the layout */
#include "pffft_layout.hpp"
#include "fft/complex_radix2_to_5.hpp"
#include "fft/complex_radix8_6.hpp"
#include "fft/real_radix2_3.hpp"
#include "fft/real_radix4.hpp"
#include "fft/real_radix5_8_6.hpp"
#include "fft/finalize_blocks.hpp"
#include "fft/split_top.hpp"
#include "fft/instances.hpp"

/* the setup of a transform, and the drivers, which run the passes */
#include "fft/split_position.hpp"
#include "pffft_setup_head.h"
#include "fft/fft.hpp"
#include "fft/passes_real.hpp"
#include "fft/factors.hpp"
#include "fft/passes_complex.hpp"
#include "fft/split.hpp"
#include "fft/instances_split_eight.hpp"
#include "fft/plan.hpp"
#include "fft/setup.hpp"

/* the steps before and after the passes, and the functions of the API */
#include "fft/reorder.hpp"
#include "fft/finalize.hpp"
#include "fft/finalize_reorder.hpp"
#include "fft/execute.hpp"
#include "fft/convolution.hpp"
#include "fft/api.hpp"

/* the self-test of the SIMD macros: validate_pffft_simd, validate_pffft_simd_ex */
#include "pffft_validate_ops.hpp"
#include "pffft_validate_simd_impl.h"
/* clang-format on */
