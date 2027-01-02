# check_lto_link.cmake: links objects compiled for link-time optimisation
# (GCC) with -Werror=odr -Werror=lto-type-mismatch, once in the order given
# and once reversed: a type defined differently under one name in two
# objects (C++), or a symbol declared with another type than it is
# defined with (C and C++), fails the link. The objects of a library come
# in its archive's order (ARCHIVES, extracted into WORK); those of OBJECTS
# in theirs; FIRST (the program's main) comes first in both links. FLAGS:
# the build's flags for the compiler driver, as one string (CMAKE_C_FLAGS,
# CMAKE_EXE_LINKER_FLAGS, --sysroot of a cross build). STDLIBS: the
# libraries that the toolchain links every program with, as one string
# (CMAKE_C_STANDARD_LIBRARIES).
#
#   cmake -DCC=<gcc> -DAR=<ar> -DWORK=<dir> [-DARCHIVES=<a.a,b.a>]
#         [-DOBJECTS=<x.o,y.o>] -DFIRST=<main.o> [-DLIBS=-lm]
#         [-DSTDLIBS=<libraries>] [-DFLAGS=<flags>] -P check_lto_link.cmake
cmake_minimum_required(VERSION 3.10)
foreach (_v CC WORK FIRST)
  if (NOT ${_v})
    message(FATAL_ERROR "check_lto_link: -D${_v}= missing")
  endif()
endforeach()
string(REPLACE "," ";" ARCHIVES "${ARCHIVES}")
string(REPLACE "," ";" OBJECTS "${OBJECTS}")
string(REPLACE "," ";" LIBS "${LIBS}")
separate_arguments(FLAGS NATIVE_COMMAND "${FLAGS}")  # backslashes of Windows paths kept there
separate_arguments(STDLIBS NATIVE_COMMAND "${STDLIBS}")

# a directory of its own in WORK: it is deleted first
set(WORK "${WORK}/pffft-check-lto-link")
file(REMOVE_RECURSE "${WORK}")
file(MAKE_DIRECTORY "${WORK}")
set(objects ${OBJECTS})
set(i 0)
foreach (archive IN LISTS ARCHIVES)
  math(EXPR i "${i} + 1")
  set(dir "${WORK}/a${i}")
  file(MAKE_DIRECTORY "${dir}")
  execute_process(COMMAND "${AR}" t "${archive}" OUTPUT_VARIABLE members RESULT_VARIABLE rc)
  if (NOT rc EQUAL 0)
    message(FATAL_ERROR "${AR} t ${archive} failed")
  endif()
  execute_process(COMMAND "${AR}" x "${archive}" WORKING_DIRECTORY "${dir}" RESULT_VARIABLE rc)
  if (NOT rc EQUAL 0)
    message(FATAL_ERROR "${AR} x ${archive} failed")
  endif()
  string(REGEX REPLACE "\n$" "" members "${members}")
  string(REPLACE "\n" ";" members "${members}")
  list(REMOVE_DUPLICATES members)
  foreach (m IN LISTS members)
    list(APPEND objects "${dir}/${m}")
  endforeach()
endforeach()
list(LENGTH objects n)
if (n LESS 2)
  message(FATAL_ERROR "check_lto_link: ${n} objects; nothing to compare")
endif()

set(reversed ${objects})
list(REVERSE reversed)
set(failed "")
foreach (order forward reversed)
  if (order STREQUAL "forward")
    set(list ${objects})
  else()
    set(list ${reversed})
  endif()
  execute_process(COMMAND "${CC}" ${FLAGS} -flto -Werror=odr -Werror=lto-type-mismatch
                          "${FIRST}" ${list} ${LIBS} ${STDLIBS} -o "${WORK}/${order}"
                  OUTPUT_VARIABLE out ERROR_VARIABLE err RESULT_VARIABLE rc)
  if (NOT rc EQUAL 0)
    string(REGEX MATCHALL "[^\n]*(Werror=odr|Werror=lto-type-mismatch|multiple definition|One Definition Rule|does not match original declaration)[^\n]*" why "${out}${err}")
    if (NOT why)
      set(why "${err}")
    endif()
    string(REPLACE ";" "\n    " why "${why}")
    list(APPEND failed "${order} order:\n    ${why}")
  endif()
endforeach()
message("${n} objects, linked with link-time optimisation in their order and reversed")
if (failed)
  string(REPLACE ";" "\n  " failed "${failed}")
  message(FATAL_ERROR "the link with -Werror=odr -Werror=lto-type-mismatch failed:\n  ${failed}")
endif()
