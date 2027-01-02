# The tests of the option PFFFT_LENGTHS (docs/tuning.md).
#
# Every build has the program test_named_lengths, because
# check_named_lengths.cmake runs it with a library for all lengths too. Every
# build also tests the lists that CMake refuses, and the limits that depend on
# the table of thresholds. The other tests are only in a build with the option.
# They replace the tests of ../CMakeLists.txt there.
add_executable(test_named_lengths test_named_lengths.c test_named_lengths_impl.h)
pffft_test_precisions(test_named_lengths)
target_activate_c_compiler_warnings(test_named_lengths)
if (PFFFT_USE_TYPE_FLOAT)
  target_link_libraries(test_named_lengths PFFASTCONV)
endif()
target_link_libraries(test_named_lengths PFFFT ${ASANLIB} ${MATHLIB})
if (EMSCRIPTEN)
  target_link_options(test_named_lengths PRIVATE "-sSTACK_SIZE=1MB" "-sALLOW_MEMORY_GROWTH=1")
endif()

add_test(NAME check_named_lengths_lists
  COMMAND ${CMAKE_COMMAND} -DLISTS_ONLY=ON -P "${CMAKE_CURRENT_SOURCE_DIR}/check_named_lengths.cmake")

# the limits that src/fft/named_lengths.hpp and src/pffft_config.h repeat from
# the table in src/pffft_tuning.h
add_executable(test_named_limits test_named_limits.cpp)
target_compile_features(test_named_limits PRIVATE cxx_std_17)
target_include_directories(test_named_limits PRIVATE ${PFFFT_SOURCE_DIR}/src ${PFFFT_SOURCE_DIR}/include/pffft)
add_test(NAME test_named_limits COMMAND test_named_limits)

if ("${PFFFT_LENGTHS}" STREQUAL "")
  return()
endif()

message(STATUS "INFO: PFFFT_LENGTHS: ctest runs only the tests in tests/named_lengths and tests/link. The other "
               "tests need lengths that this library does not have")

# the functions for named and for other lengths, thresholds of the caller, pffastconv
add_test(NAME test_named_lengths COMMAND test_named_lengths ${PFFFT_LENGTHS})

# the results against an exact transform, and in place against out of place. Both
# programs leave out the lengths that the library does not have
add_executable(test_accuracy ../test_accuracy.c ${PFFFT_SOURCE_DIR}/benchmarks/accuracy.c)
target_include_directories(test_accuracy PRIVATE ${PFFFT_SOURCE_DIR}/benchmarks)
pffft_test_precisions(test_accuracy BENCH_HAVE_F32 BENCH_HAVE_F64)
target_link_libraries(test_accuracy PFFFT ${ASANLIB} ${MATHLIB})
add_executable(test_in_place ../test_in_place.c ../test_in_place_impl.h)
pffft_test_precisions(test_in_place)
target_link_libraries(test_in_place PFFFT ${ASANLIB} ${MATHLIB})
if (EMSCRIPTEN)
  target_link_options(test_accuracy PRIVATE "-sALLOW_MEMORY_GROWTH=1")
  target_link_options(test_in_place PRIVATE "-sSTACK_SIZE=1MB")
endif()

string(REGEX MATCHALL "[0-9]+" _lengths "${PFFFT_LENGTHS}")
list(REMOVE_DUPLICATES _lengths)
add_test(NAME test_accuracy COMMAND test_accuracy ${_lengths})
add_test(NAME test_accuracy_split COMMAND test_accuracy --split ${_lengths})
add_test(NAME test_accuracy_split_radix8 COMMAND test_accuracy --radix8 ${_lengths})
if (PFFFT_SIMD_VARIANT_COUNT GREATER 1)
  foreach (_k RANGE 1 ${PFFFT_SIMD_VARIANT_COUNT})
    add_test(NAME test_accuracy_variant${_k} COMMAND test_accuracy --variant=${_k} ${_lengths})
    set_tests_properties(test_accuracy_variant${_k} PROPERTIES SKIP_RETURN_CODE 77)
  endforeach()
endif()

# test_in_place has lengths up to 3072
foreach (_n IN LISTS _lengths)
  if (_n LESS 3073)
    set(_has_short_length ON)
  endif()
endforeach()
if (_has_short_length)
  add_test(NAME test_in_place COMMAND test_in_place)
endif()

# the SIMD operations, which do not depend on the lengths
foreach (_prec float double)
  string(TOUPPER "${_prec}" _PREC)
  if (PFFFT_USE_TYPE_${_PREC})
    add_executable(test_pffft_${_prec} ../test_pffft.c)
    target_compile_definitions(test_pffft_${_prec} PRIVATE _USE_MATH_DEFINES PFFFT_ENABLE_${_PREC})
    target_link_libraries(test_pffft_${_prec} PFFFT ${ASANLIB})
    add_test(NAME test_simd_${_prec} COMMAND test_pffft_${_prec} --test-simd)
    set_tests_properties(test_simd_${_prec} PROPERTIES SKIP_RETURN_CODE 77)
  endif()
endforeach()
