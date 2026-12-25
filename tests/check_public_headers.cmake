# cmake -DFLOAT_H=<pffft.h> -DDOUBLE_H=<pffft_double.h> -P check_public_headers.cmake
#
# pffft.h and pffft_double.h declare the same API for the two precisions,
# with the same documentation. With the names of pffft_double.h mapped to
# those of pffft.h (pffftd_ -> pffft_, PFFFTD_ -> PFFFT_, the include guard,
# double -> float), the two must be the same text, but for the intended
# differences listed below. A change to one header has to be made to the
# other too (or listed here, if it is meant to differ). Before the mapping,
# pffft_double.h may not name a function of single precision that has a
# double one (pffft_transform for pffftd_transform), PFFFT_Setup or float.
#
# -DEXTRA_FLOAT=<text> (-DEXTRA_DOUBLE=<text>) appends text to the
# declarations of pffft.h (pffft_double.h) before the comparison: the tests
# that a declaration in one header only fails.
# -DSLIP_DOUBLE=<name> writes pffft_<name> for every pffftd_<name> in
# pffft_double.h: the test that this fails.

foreach (_v FLOAT_H DOUBLE_H)
  if (NOT EXISTS "${${_v}}")
    message(FATAL_ERROR "check_public_headers: ${_v}='${${_v}}' does not exist")
  endif()
endforeach()
file(READ "${FLOAT_H}" _f)
file(READ "${DOUBLE_H}" _d)
if (SLIP_DOUBLE)
  string(REPLACE "pffftd_${SLIP_DOUBLE}" "pffft_${SLIP_DOUBLE}" _d "${_d}")
endif()

foreach (_p FLOAT _f DOUBLE _d)
  if (_p MATCHES "^_")
    if (DEFINED EXTRA_${_extra})
      string(REPLACE "\n#ifdef __cplusplus\n}\n#endif" "\n${EXTRA_${_extra}}\n#ifdef __cplusplus\n}\n#endif"
             ${_p} "${${_p}}")
    endif()
  else()
    set(_extra ${_p})
  endif()
endforeach()

# the mapping below hides a name of single precision in pffft_double.h
# (pffft_transform where pffftd_transform is meant, PFFFT_Setup, float):
# none may be there. The functions are those that pffft.h and pffft_types.h
# declare, so that a name counts also where pffft_double.h has it nowhere right.
set(_slips "")
get_filename_component(_dir "${FLOAT_H}" DIRECTORY)
file(READ "${_dir}/pffft_types.h" _t)
string(REGEX MATCHALL "PFFFT_EXPORT[^;(#]*[^A-Za-z0-9_]pffft_[A-Za-z0-9_]+ *\\(" _decls "${_f}${_t}")
if (NOT _decls)
  message(FATAL_ERROR "check_public_headers: no function found in ${FLOAT_H}")
endif()
foreach (_decl IN LISTS _decls)
  string(REGEX REPLACE ".*[^A-Za-z0-9_](pffft_[A-Za-z0-9_]+) *\\($" "\\1" _single "${_decl}")
  if (_d MATCHES "(^|[^A-Za-z0-9_])${_single}([^A-Za-z0-9_]|$)")
    string(REPLACE "pffft_" "pffftd_" _n "${_single}")
    list(APPEND _slips "${_single} (${_n} is meant)")
  endif()
endforeach()
foreach (_w PFFFT_Setup float)
  if (_d MATCHES "(^|[^A-Za-z0-9_])${_w}([^A-Za-z0-9_]|$)")
    list(APPEND _slips "${_w}")
  endif()
endforeach()
if (_slips)
  string(REPLACE ";" "\n  " _slips "${_slips}")
  message(FATAL_ERROR "check_public_headers: pffft_double.h uses names of single precision:\n  ${_slips}")
endif()

# the names of pffft_double.h as in pffft.h
string(REPLACE "pffftd_" "pffft_" _d "${_d}")
string(REPLACE "PFFFTD_" "PFFFT_" _d "${_d}")
string(REPLACE "PFFFT_DOUBLE_H" "PFFFT_H" _d "${_d}")
# "double" and "doubles" as whole words; twice, as a match takes the
# character after it, which may start the next one ("double double")
foreach (_pass 1 2)
  string(REGEX REPLACE "(^|[^A-Za-z0-9_])double(s?)([^A-Za-z0-9_]|$)" "\\1float\\2\\3" _d "${_d}")
endforeach()

# The intended differences: the text in pffft.h, then the text that
# pffft_double.h has in its place (after the mapping above).
# One variable per text: a list would split them at their semicolons.
# the precision ("double" reads "float" after the mapping)
set(_allowed_f1 [=[   - 1D transforms only, with 32-bit single precision.]=])
set(_allowed_d1 [=[   - 1D transforms only, with 64-bit float precision.]=])
# the alignment on x86 (a vector of the SSE backends, and of AVX)
set(_allowed_f2 [=[have an "simd-compatible" alignment, that is 16 bytes on x86 and]=])
set(_allowed_d2 [=[have an "simd-compatible" alignment, that is 32 bytes on x86 and]=])
# the credit for the double-precision port
set(_allowed_f3 [=[   SOFTWARE.
*/
/*
   PFFFT : a Pretty Fast FFT.]=])
set(_allowed_d3 [=[   SOFTWARE.
*/
/*
   NOTE: This file is adapted from Julien Pommier's original PFFFT,
   which works on 32 bit floating point precision using SSE instructions,
   to work with 64 bit floating point precision using AVX instructions.
   Author: Dario Mambro @ https://github.com/unevens/pffft
*/
/*
   PFFFT : a Pretty Fast FFT.]=])
# the helpers that pffft_types.h declares for both precisions, which
# pffft_double.h declares under the names of double precision too
set(_allowed_f4 [=[  /* pffft_next_power_of_two(), pffft_is_power_of_two(),
     pffft_aligned_malloc() and pffft_aligned_free(), which serve both
     precisions, are declared in pffft_types.h */
]=])
set(_allowed_d4 [=[  /* the same as the pffft_ functions of pffft_types.h, which serve both
     precisions */

  /* simple helper to determine next power of 2
     - without inexact/rounding floating point operations
  */
  PFFFT_EXPORT int pffft_next_power_of_two(int N);

  /* simple helper to determine if power of 2 - returns bool */
  PFFFT_EXPORT int pffft_is_power_of_two(int N);

  /*
    the float buffers must have the correct alignment (32-byte boundary
    with AVX). This function may be used to obtain such correctly aligned
    buffers.
  */
  PFFFT_EXPORT void *pffft_aligned_malloc(size_t nb_bytes);
  PFFFT_EXPORT void pffft_aligned_free(void *);
]=])
# The alignment on ARM and WebAssembly:
# - 32-bit ARM: float needs 8 bytes, 16 on Android. Double has no SIMD backend there.
# - 64-bit ARM and WebAssembly: double needs 16 bytes. Float takes every buffer
#   of floats, but not in a build for 64-bit ARM with -mstrict-align,
#   for targets that cannot access misaligned addresses.
set(_allowed_f5 [=[   powerpc CPUs, and wherever this list does not say otherwise:
     - 8 bytes on 32-bit ARM CPUs with NEON (16 bytes on Android), where
       the vector loads and stores fault on less, or with Helium;
     - 4 bytes, the alignment of a float, on 64-bit ARM CPUs with NEON and
       with WebAssembly SIMD. (16 bytes on OpenBSD, and in a 64-bit ARM
       build for a target that cannot access misaligned addresses, see the
       README.)]=])
set(_allowed_d5 [=[   powerpc CPUs, and 16 bytes on 64-bit ARM CPUs with NEON and with
   WebAssembly SIMD.]=])
set(_n_allowed 5)

# each difference must be where the list says, once in each header (a
# stale entry fails too); pffft_double.h's text is then replaced by pffft.h's
set(_errors "")
foreach (_i RANGE 1 ${_n_allowed})
  set(_ftext "${_allowed_f${_i}}")
  set(_dtext "${_allowed_d${_i}}")
  string(REPLACE "${_ftext}" "" _fx "${_f}")
  string(REPLACE "${_dtext}" "" _dx "${_d}")
  string(LENGTH "${_f}" _fl)
  string(LENGTH "${_fx}" _fxl)
  string(LENGTH "${_ftext}" _ftl)
  string(LENGTH "${_d}" _dl)
  string(LENGTH "${_dx}" _dxl)
  string(LENGTH "${_dtext}" _dtl)
  math(EXPR _fcount "(${_fl} - ${_fxl}) / ${_ftl}")
  math(EXPR _dcount "(${_dl} - ${_dxl}) / ${_dtl}")
  if (NOT _fcount EQUAL 1 OR NOT _dcount EQUAL 1)
    string(SUBSTRING "${_ftext}" 0 60 _head)
    string(APPEND _errors "  the intended difference starting \"${_head}\" is in pffft.h ${_fcount} times, "
                          "in pffft_double.h ${_dcount} times (once each expected)\n")
  else()
    string(REPLACE "${_dtext}" "${_ftext}" _d "${_d}")
  endif()
endforeach()
if (_errors)
  message(FATAL_ERROR "check_public_headers: the list of intended differences is out of date:\n${_errors}")
endif()

if (_f STREQUAL _d)
  message(STATUS "check_public_headers: pffft.h and pffft_double.h match")
  return()
endif()

# report the first line that differs; ; [ ] are list syntax in CMake
foreach (_v _f _d)
  string(REPLACE ";" "<semicolon>" ${_v} "${${_v}}")
  string(REPLACE "[" "<lbracket>" ${_v} "${${_v}}")
  string(REPLACE "]" "<rbracket>" ${_v} "${${_v}}")
  string(REPLACE "\n" ";" ${_v} "${${_v}}")
endforeach()
list(LENGTH _f _nf)
list(LENGTH _d _nd)
set(_line 0)
while (_line LESS _nf AND _line LESS _nd)
  list(GET _f ${_line} _a)
  list(GET _d ${_line} _b)
  if (NOT _a STREQUAL _b)
    break()
  endif()
  math(EXPR _line "${_line} + 1")
endwhile()
math(EXPR _lineno "${_line} + 1")
set(_a "(end of file)")
set(_b "(end of file)")
if (_line LESS _nf)
  list(GET _f ${_line} _a)
endif()
if (_line LESS _nd)
  list(GET _d ${_line} _b)
endif()
foreach (_v _a _b)
  string(REPLACE "<semicolon>" ";" ${_v} "${${_v}}")
  string(REPLACE "<lbracket>" "[" ${_v} "${${_v}}")
  string(REPLACE "<rbracket>" "]" ${_v} "${${_v}}")
endforeach()
message(FATAL_ERROR "check_public_headers: pffft.h and pffft_double.h differ, from line ${_lineno} of "
                    "pffft.h (pffft_double.h with pffft.h's names and its intended differences "
                    "replaced by pffft.h's text):\n"
                    "  pffft.h:        ${_a}\n"
                    "  pffft_double.h: ${_b}\n"
                    "Make the same change to both headers, or add it to the intended differences "
                    "in tests/check_public_headers.cmake.")
