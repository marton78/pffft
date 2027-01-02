# check_named_lengths.cmake: libraries for named lengths (PFFFT_LENGTHS) against
# a library for all lengths. Builds a library for all lengths and one for each
# list of LENGTHS below, then checks:
#
#  1. lists that are not written correctly stop CMake with a message that
#     names PFFFT_LENGTHS, and correct ones give the right definitions;
#  2. lengths that no transform can have stop the compiler with such a message;
#  3. ctest passes in each build for named lengths;
#  4. both libraries give results with the same bits, for each function, for
#     each length and in each SIMD variant that this CPU runs
#     (test_named_lengths --bits).
#     This fails on CPUs for which pffft_tuning.h has no eight lanes, such as
#     Zen 1, because small libraries ignore that (docs/tuning.md).
#  5. only the library "long" has the code that splits real transforms. Without
#     this code the results are right and have the same bits, so no test of
#     the results would find that it is missing.
#
#   cmake -DSRC=<pffft> -DWORK=<dir> [-DCONFIG=Debug|Release] [-DGENERATOR=Ninja]
#         [-DOPTIONS=<options of cmake>] [-DRUN=<emulator and its options>]
#         [-DJOBS=4] [-DLIBRARIES=mixed;long] -P check_named_lengths.cmake
#   cmake -DLISTS_ONLY=ON -P check_named_lengths.cmake   # only 1.
#
# OPTIONS and RUN are lists with semicolons. OPTIONS are for all builds.
cmake_minimum_required(VERSION 3.14)

# The lengths of each library, and its other options. The library "long" splits
# the longest transforms on each CPU, and its real 24576 has other factors if the
# threshold radix6_max is higher.
if (NOT LIBRARIES)
  set(LIBRARIES one_length mixed long short all_options)
endif()
set(LENGTHS_one_length real:1024)
set(LENGTHS_mixed "real:256,480,1536;complex:512,720,65536")
set(LENGTHS_long "real:24576,2949120;complex:65536,1966080")
set(LENGTHS_short "real:128;complex:16,64")
set(LENGTHS_all_options "real:64,2400,98304;complex:128,24000")
set(OPTIONS_all_options -DPFFFT_DISABLE_SHORT_TRANSFORMS=ON -DPFFFT_DISABLE_LONG_TRANSFORMS=ON)

set(HERE "${CMAKE_CURRENT_LIST_DIR}")
if (DEFINED LIST)
  # a run of its own for one list, because a wrong one stops CMake
  include("${HERE}/../../cmake/named_lengths.cmake")
  pffft_named_lengths(_definitions "${LIST}")
  message(STATUS "definitions: ${_definitions}")
  return()
endif()

set(failed 0)
macro(fail text)
  message("FAILED: ${text}")
  math(EXPR failed "${failed} + 1")
endmacro()

# check_list(<list> <regular expression for the output> <ON if CMake must stop>)
function(check_list list expected stops)
  execute_process(COMMAND ${CMAKE_COMMAND} "-DLIST=${list}" -P "${HERE}/check_named_lengths.cmake"
                  OUTPUT_VARIABLE _out ERROR_VARIABLE _out RESULT_VARIABLE _result)
  if ((_result AND NOT stops) OR (NOT _result AND stops) OR NOT _out MATCHES "${expected}")
    fail("PFFFT_LENGTHS=${list}: ${_out}")
    set(failed ${failed} PARENT_SCOPE)
  endif()
endfunction()
check_list("real:1024" "definitions: PFFFT_REAL_LENGTHS=1024\n" OFF)
check_list("complex:16,512" "definitions: PFFFT_COMPLEX_LENGTHS=16,512\n" OFF)
check_list("complex:512;real:64;real:96,128" "definitions: PFFFT_REAL_LENGTHS=64,96,128;PFFFT_COMPLEX_LENGTHS=512\n" OFF)
foreach (_list 1024 real real: reel:64 real:64, real:,64 "real:64 128" "real:64, 128" real:64:128 real:-64 real:0 real:064
               real:1e3 "complex:64 real:64" "real:64;128" "real:64;;complex:64" real:67108865 real:99999999999999999999)
  check_list("${_list}" "PFFFT_LENGTHS: " ON)
endforeach()

if (NOT LISTS_ONLY)
  foreach (_v SRC WORK)
    if (NOT ${_v})
      message(FATAL_ERROR "check_named_lengths: -D${_v}= missing")
    endif()
  endforeach()
  if (NOT CONFIG)
    set(CONFIG Release)
  endif()
  if (NOT JOBS)
    set(JOBS 4)
  endif()
  get_filename_component(SRC "${SRC}" ABSOLUTE)
  # a directory of its own in WORK: it is deleted first
  get_filename_component(WORK "${WORK}/pffft-check-named-lengths" ABSOLUTE)
  file(REMOVE_RECURSE "${WORK}")
  file(MAKE_DIRECTORY "${WORK}")
  set(common -DCMAKE_BUILD_TYPE=${CONFIG} -DPFFFT_BUILD_BENCHMARKS=OFF -DPFFFT_BUILD_EXAMPLES=OFF ${OPTIONS})
  if (GENERATOR)
    list(APPEND common -G "${GENERATOR}")
  endif()

  # build(<name> <target> <lengths> <out: output> <out: result> <option>...)
  function(build name target lengths out_var result_var)
    execute_process(COMMAND ${CMAKE_COMMAND} -S "${SRC}" -B "${WORK}/${name}" ${common} "-DPFFFT_LENGTHS=${lengths}" ${ARGN}
                    OUTPUT_VARIABLE _out ERROR_VARIABLE _out RESULT_VARIABLE _result)
    if (NOT _result)
      execute_process(COMMAND ${CMAKE_COMMAND} --build "${WORK}/${name}" --config ${CONFIG} --target ${target}
                              --parallel ${JOBS}
                      OUTPUT_VARIABLE _build_out ERROR_VARIABLE _build_out RESULT_VARIABLE _result)
      string(APPEND _out "${_build_out}")
    endif()
    set(${out_var} "${_out}" PARENT_SCOPE)
    set(${result_var} "${_result}" PARENT_SCOPE)
  endfunction()

  # bits(<name> <out> <lengths>): the output of test_named_lengths --bits
  function(bits name out_var)
    file(GLOB_RECURSE _program "${WORK}/${name}/test_named_lengths" "${WORK}/${name}/test_named_lengths.exe"
                               "${WORK}/${name}/test_named_lengths.js")
    execute_process(COMMAND ${RUN} ${_program} --bits ${ARGN} OUTPUT_VARIABLE _out ERROR_VARIABLE _out
                    RESULT_VARIABLE _result)
    if (_result)
      set(_out "${name}: test_named_lengths stopped with ${_result}: ${_out}")
    endif()
    set(${out_var} "${_out}" PARENT_SCOPE)
  endfunction()

  build(all test_named_lengths "" _out _result)
  if (_result)
    message(FATAL_ERROR "the library for all lengths: ${_out}")
  endif()
  foreach (_name IN LISTS LIBRARIES)
    set(_lengths "${LENGTHS_${_name}}")
    build(${_name} all "${_lengths}" _out _result ${OPTIONS_${_name}})
    if (_result OR _out MATCHES "warning:")
      fail("${_name} (${_lengths}): ${_out}")
      continue()
    endif()
    execute_process(COMMAND ${CMAKE_CTEST_COMMAND} -C ${CONFIG} --output-on-failure --parallel ${JOBS}
                    WORKING_DIRECTORY "${WORK}/${_name}" OUTPUT_VARIABLE _out ERROR_VARIABLE _out RESULT_VARIABLE _result)
    if (_result)
      fail("${_name} (${_lengths}): ${_out}")
    endif()
    find_program(NM NAMES nm llvm-nm)
    file(GLOB_RECURSE _library "${WORK}/${_name}/*pffft.a")
    if (NM AND _library)
      execute_process(COMMAND ${NM} ${_library} OUTPUT_VARIABLE _symbols ERROR_QUIET)
      string(FIND "${_symbols}" "rfftf_split_ps" _split)
      if ((_name STREQUAL "long" AND _split EQUAL -1) OR (NOT _name STREQUAL "long" AND NOT _split EQUAL -1))
        fail("${_name} (${_lengths}): the code that splits real transforms is missing, or not needed")
      endif()
    endif()
    bits(all _expected ${_lengths})
    bits(${_name} _got ${_lengths})
    string(REGEX MATCHALL "(float|double) [^\n]*:( [0-9a-f]+)+\n" _lines "${_expected}")
    list(LENGTH _lines _count)
    if (_got STREQUAL _expected AND _count GREATER 0)
      message(STATUS "${_name} (${_lengths}): the same bits as the library for all lengths, ${_count} setups")
    else()
      fail("${_name} (${_lengths}): other bits than the library for all lengths:\n${_expected}\n${_got}")
    endif()
    file(REMOVE_RECURSE "${WORK}/${_name}")
  endforeach()

  # 1000 is a multiple of neither 16 nor 32, 224 has the factor 7
  foreach (_length real:1000 complex:1000 real:224 complex:224 complex:64,24)
    build(invalid PFFFT "${_length}" _out _result)
    if (NOT _result OR NOT _out MATCHES "PFFFT_LENGTHS: not a valid length")
      fail("${_length} does not stop the compiler with a message: ${_out}")
    endif()
  endforeach()
endif()

if (failed)
  message(FATAL_ERROR "check_named_lengths: ${failed} checks failed")
endif()
message(STATUS "check_named_lengths: all checks passed")
