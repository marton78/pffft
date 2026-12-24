# check_exports.cmake: a shared library exports every function that its
# public headers declare with its export macro, and nothing else: every
# other name of its objects, C or C++, is hidden (a name that a kernel
# compiled without the hidden visibility preset leaves global fails).
#
#   cmake -DNM=<nm> -DFORMAT=<ELF|MACHO> -DLIB=<shared library>
#         -DMACRO=<PFFFT_EXPORT> -DHEADERS=<h1,h2> [-DALSO=<name1,name2>]
#         [-DOTHER_HEADERS=<h3>] -P check_exports.cmake
#
# HEADERS are those of the precisions that the library has. ALSO names the
# further exports: functions that no header declares (pffft's self-tests of
# the SIMD macros). The library may export what OTHER_HEADERS declare, but
# need not: those of the precisions it does not have, some of whose helpers
# it has always.
#
# It reads the dynamic symbols (ELF) or the external ones (Mach-O) that
# the library defines; names that the linker defines are allowed.
# A universal library of macOS is read once per architecture
# (macho_slices.cmake).
cmake_minimum_required(VERSION 3.10)
include("${CMAKE_CURRENT_LIST_DIR}/macho_slices.cmake")
foreach (_v FORMAT LIB MACRO HEADERS)
  if (NOT ${_v})
    message(FATAL_ERROR "check_exports: -D${_v}= missing")
  endif()
endforeach()
if (NOT NM)
  message("SKIPPED: no nm to read the symbols found")
  return()
endif()
check_each_slice("${LIB}")

# the names that the headers declare with MACRO: the identifier before the
# parenthesis of each declaration, without comments and preprocessor lines
# (the definition of MACRO itself)
function(read_declared headers out_var)
  set(names "")
  string(REPLACE "," ";" headers "${headers}")
  foreach (h IN LISTS headers)
    file(READ "${h}" text)
    string(REGEX REPLACE "/\\*([^*]|\\*+[^*/])*\\*+/" " " text "${text}")
    string(REPLACE "\\\n" " " text "${text}")
    string(REGEX REPLACE "(^|\n)[ \t]*#[^\n]*" "\\1" text "${text}")
    string(REGEX MATCHALL "${MACRO}[^;(]*\\(" decls "${text}")
    foreach (d IN LISTS decls)
      if (d MATCHES "([A-Za-z_][A-Za-z_0-9]*)[ \t\r\n]*\\($")
        list(APPEND names "${CMAKE_MATCH_1}")
      endif()
    endforeach()
  endforeach()
  set(${out_var} "${names}" PARENT_SCOPE)
endfunction()
read_declared("${HEADERS}" declared)
read_declared("${OTHER_HEADERS}" allowed)
if (NOT declared)
  message(FATAL_ERROR "check_exports: no declaration with ${MACRO} in ${HEADERS}")
endif()
string(REPLACE "," ";" ALSO "${ALSO}")
list(APPEND declared ${ALSO})
list(APPEND allowed ${declared})

if (FORMAT STREQUAL "ELF")
  set(args -D --defined-only)
elseif (FORMAT STREQUAL "MACHO")
  set(args -g -U)
else()
  message("SKIPPED: format ${FORMAT}: exports are not read here")
  return()
endif()
execute_process(COMMAND "${NM}" ${args} ${NM_ARCH} "${LIB}" OUTPUT_VARIABLE out ERROR_VARIABLE err RESULT_VARIABLE rc)
if (NOT rc EQUAL 0)
  message(FATAL_ERROR "${NM} ${args} ${LIB} failed: ${err}")
endif()
string(REPLACE ";" "," out "${out}")
string(REPLACE "\n" ";" out "${out}")
set(extra "")
set(exported "")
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
  list(APPEND exported "${name}")
  if (NOT name IN_LIST allowed)
    list(APPEND extra "${name}")
  endif()
endforeach()
if (NOT exported)
  message(FATAL_ERROR "check_exports: ${LIB} exports nothing that ${NM} lists:\n${out}")
endif()
set(missing "")
foreach (name IN LISTS declared)
  if (NOT name IN_LIST exported)
    list(APPEND missing "${name}")
  endif()
endforeach()
set(failed "")
if (extra)
  list(REMOVE_DUPLICATES extra)
  list(SORT extra)
  string(REPLACE ";" "\n  " extra "${extra}")
  string(APPEND failed "names exported by ${LIB} that no public header declares with ${MACRO}:\n  ${extra}\n")
endif()
if (missing)
  list(SORT missing)
  string(REPLACE ";" "\n  " missing "${missing}")
  string(APPEND failed "functions that ${LIB} should export and does not:\n  ${missing}\n")
endif()
if (failed)
  message(FATAL_ERROR "${failed}")
endif()
list(REMOVE_DUPLICATES exported)
list(LENGTH exported n)
message("check_exports: ${LIB}: ${n} exports, as the headers declare them with ${MACRO} and ALSO names them")
