# check_exports.cmake: a shared library exports the functions that its
# public headers declare with its export macro, and nothing else: every
# other name of its objects, C or C++, is hidden (a name that a kernel
# compiled without the hidden visibility preset leaves global fails).
#
#   cmake -DNM=<nm> -DFORMAT=<ELF|MACHO> -DLIB=<shared library>
#         -DMACRO=<PFFFT_EXPORT> -DHEADERS=<h1,h2> [-DALSO=<regex>]
#         -P check_exports.cmake
#
# ALSO matches further exports, whole names: those that the sources
# export by a name a macro makes (pffft's self-tests of the SIMD macros).
#
# It reads the dynamic symbols (ELF) or the external ones (Mach-O) that
# the library defines; names that the linker defines are allowed.
cmake_minimum_required(VERSION 3.10)
foreach (_v FORMAT LIB MACRO HEADERS)
  if (NOT ${_v})
    message(FATAL_ERROR "check_exports: -D${_v}= missing")
  endif()
endforeach()
if (NOT NM)
  message("SKIPPED: no nm to read the symbols found")
  return()
endif()

# the names that the headers declare with MACRO: the identifier before the
# parenthesis of each declaration
set(declared "")
string(REPLACE "," ";" HEADERS "${HEADERS}")
foreach (h IN LISTS HEADERS)
  file(READ "${h}" text)
  string(REGEX MATCHALL "${MACRO}[^;(#]*\\(" decls "${text}")
  foreach (d IN LISTS decls)
    if (d MATCHES "([A-Za-z_][A-Za-z_0-9]*)[ \t\r\n]*\\($")
      list(APPEND declared "${CMAKE_MATCH_1}")
    endif()
  endforeach()
endforeach()
if (NOT declared)
  message(FATAL_ERROR "check_exports: no declaration with ${MACRO} in ${HEADERS}")
endif()

if (FORMAT STREQUAL "ELF")
  set(args -D --defined-only)
elseif (FORMAT STREQUAL "MACHO")
  set(args -g -U)
else()
  message("SKIPPED: format ${FORMAT}: exports are not read here")
  return()
endif()
execute_process(COMMAND "${NM}" ${args} "${LIB}" OUTPUT_VARIABLE out ERROR_VARIABLE err RESULT_VARIABLE rc)
if (NOT rc EQUAL 0)
  message(FATAL_ERROR "${NM} ${args} ${LIB} failed: ${err}")
endif()
string(REPLACE ";" "," out "${out}")
string(REPLACE "\n" ";" out "${out}")
set(extra "")
set(seen 0)
foreach (line IN LISTS out)
  # "address type name": U, w and v (undefined, weak undefined) are not
  # definitions; ELF symbol versions (name@@VER) are dropped
  if (NOT line MATCHES "^[0-9a-fA-F]+ +([A-Za-z]) +([^ ]+)$")
    continue()
  endif()
  set(type "${CMAKE_MATCH_1}")
  set(name "${CMAKE_MATCH_2}")
  if (type MATCHES "^[Uwv]$")
    continue()
  endif()
  string(REGEX REPLACE "@.*$" "" name "${name}")
  if (FORMAT STREQUAL "MACHO")
    string(REGEX REPLACE "^_" "" name "${name}")
  endif()
  # defined by the linker, or of the C runtime's start files
  if (name MATCHES "^(_init|_fini|_edata|_end|__bss_start|__bss_start__|__bss_end__|_bss_end__|__end__|__data_start|data_start|_etext|__dso_handle|_DYNAMIC|_GLOBAL_OFFSET_TABLE_)$"
      OR name MATCHES "^_?_?mh_dylib_header$")
    continue()
  endif()
  math(EXPR seen "${seen} + 1")
  if (NOT name IN_LIST declared AND NOT (ALSO AND name MATCHES "^(${ALSO})$"))
    list(APPEND extra "${name}")
  endif()
endforeach()
if (seen EQUAL 0)
  message(FATAL_ERROR "check_exports: ${LIB} exports nothing that ${NM} lists:\n${out}")
endif()
if (extra)
  list(SORT extra)
  string(REPLACE ";" "\n  " extra "${extra}")
  message(FATAL_ERROR "names exported by ${LIB} that no public header declares with ${MACRO}:\n  ${extra}")
endif()
message("check_exports: ${LIB}: ${seen} exports, all declared with ${MACRO} or matched by ALSO")
