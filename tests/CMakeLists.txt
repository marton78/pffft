# The precisions of the build, as definitions of the target: by default
# PFFFT_ENABLE_FLOAT and PFFFT_ENABLE_DOUBLE, else the two names given
function(pffft_test_precisions target)
  set(_float PFFFT_ENABLE_FLOAT)
  set(_double PFFFT_ENABLE_DOUBLE)
  if (ARGC EQUAL 3)
    set(_float ${ARGV1})
    set(_double ${ARGV2})
  endif()
  if (PFFFT_USE_TYPE_FLOAT)
    target_compile_definitions(${target} PRIVATE ${_float})
  endif()
  if (PFFFT_USE_TYPE_DOUBLE)
    target_compile_definitions(${target} PRIVATE ${_double})
  endif()
endfunction()

# A library for named lengths (PFFFT_LENGTHS) has tests of its own. The other
# tests use lengths that this library does not have.
add_subdirectory(named_lengths)
if (NOT "${PFFFT_LENGTHS}" STREQUAL "")
  add_subdirectory(link)
  return()
endif()

if (PFFFT_USE_FFTPACK)
  add_executable(test_fftpack_float ${PFFFT_SOURCE_DIR}/benchmarks/fftpack.c ${PFFFT_SOURCE_DIR}/benchmarks/fftpack.h)
  target_compile_definitions(test_fftpack_float PRIVATE _USE_MATH_DEFINES TESTING_FFTPACK)
  target_link_libraries(test_fftpack_float ${MATHLIB})

  add_executable(test_fftpack_double ${PFFFT_SOURCE_DIR}/benchmarks/fftpack.c ${PFFFT_SOURCE_DIR}/benchmarks/fftpack.h)
  target_compile_definitions(test_fftpack_double PRIVATE _USE_MATH_DEFINES FFTPACK_DOUBLE_PRECISION TESTING_FFTPACK)
  target_link_libraries(test_fftpack_double ${MATHLIB})
endif()

######################################################

# pffft.h and pffft_double.h: the same text with the names of the other
# precision, but for the intended differences of
# check_public_headers.cmake; a declaration added to one header only fails
set(_pffft_headers "-DFLOAT_H=${PFFFT_SOURCE_DIR}/include/pffft/pffft.h"
                   "-DDOUBLE_H=${PFFFT_SOURCE_DIR}/include/pffft/pffft_double.h")
add_test(NAME check_public_headers
  COMMAND ${CMAKE_COMMAND} ${_pffft_headers} -P "${CMAKE_CURRENT_SOURCE_DIR}/check_public_headers.cmake")
add_test(NAME check_public_headers_float_only
  COMMAND ${CMAKE_COMMAND} ${_pffft_headers} "-DEXTRA_FLOAT=  PFFFT_EXPORT int pffft_float_only(int N)"
          -P "${CMAKE_CURRENT_SOURCE_DIR}/check_public_headers.cmake")
add_test(NAME check_public_headers_double_only
  COMMAND ${CMAKE_COMMAND} ${_pffft_headers} "-DEXTRA_DOUBLE=  PFFFT_EXPORT int pffftd_double_only(int N)"
          -P "${CMAKE_CURRENT_SOURCE_DIR}/check_public_headers.cmake")
set_tests_properties(check_public_headers_float_only PROPERTIES
  PASS_REGULAR_EXPRESSION "differ, from line [0-9]+ of.*pffft.h: +PFFFT_EXPORT int pffft_float_only")
set_tests_properties(check_public_headers_double_only PROPERTIES
  PASS_REGULAR_EXPRESSION "differ, from line [0-9]+ of.*pffft_double.h: +PFFFT_EXPORT int pffft_double_only")
# a name of single precision in pffft_double.h, which the mapping would hide
add_test(NAME check_public_headers_double_slip
  COMMAND ${CMAKE_COMMAND} ${_pffft_headers} "-DEXTRA_DOUBLE=  /* see pffft_zreorder() */"
          -P "${CMAKE_CURRENT_SOURCE_DIR}/check_public_headers.cmake")
set_tests_properties(check_public_headers_double_slip PROPERTIES
  PASS_REGULAR_EXPRESSION "pffft_double.h uses names of single precision:.*pffft_zreorder \\(pffftd_zreorder is meant\\)")
# The slip is in every place of the name: pffft_double.h then lacks the right name.
add_test(NAME check_public_headers_double_slip_only
  COMMAND ${CMAKE_COMMAND} ${_pffft_headers} -DSLIP_DOUBLE=destroy_setup
          -P "${CMAKE_CURRENT_SOURCE_DIR}/check_public_headers.cmake")
set_tests_properties(check_public_headers_double_slip_only PROPERTIES
  PASS_REGULAR_EXPRESSION "pffft_double.h uses names of single precision:.*pffft_destroy_setup \\(pffftd_destroy_setup is meant\\)")

######################################################

if (PFFFT_USE_TYPE_FLOAT)
  add_executable( test_pffft_float  test_pffft.c )
  target_compile_definitions(test_pffft_float PRIVATE _USE_MATH_DEFINES)
  target_compile_definitions(test_pffft_float PRIVATE PFFFT_ENABLE_FLOAT)
  target_link_libraries( test_pffft_float  PFFFT ${ASANLIB} )
endif()

######################################################

if (PFFFT_USE_TYPE_DOUBLE)
  add_executable( test_pffft_double  test_pffft.c )
  target_compile_definitions(test_pffft_double PRIVATE _USE_MATH_DEFINES)
  target_compile_definitions(test_pffft_double PRIVATE PFFFT_ENABLE_DOUBLE)
  target_link_libraries( test_pffft_double  PFFFT ${ASANLIB} )
endif()

foreach( _option PFFFT_DISABLE_LONG_TRANSFORMS PFFFT_ALL_KERNELS )
  if (${_option})
    foreach( _t test_pffft_float test_pffft_double )
      if (TARGET ${_t})
        target_compile_definitions(${_t} PRIVATE ${_option}=1)
      endif()
    endforeach()
  endif()
endforeach()

######################################################

######################################################

# The accuracy against an exact FFT and the bitwise equivalences of this
# build (benchmarks/accuracy.c, docs/accuracy.md), also of the split
# transforms: a program of its own, so that it runs without the benchmarks
add_executable( test_accuracy test_accuracy.c ${PFFFT_SOURCE_DIR}/benchmarks/accuracy.c )
target_include_directories( test_accuracy PRIVATE ${PFFFT_SOURCE_DIR}/benchmarks )
pffft_test_precisions(test_accuracy BENCH_HAVE_F32 BENCH_HAVE_F64)
if (EMSCRIPTEN)
  target_link_options( test_accuracy PRIVATE "-sALLOW_MEMORY_GROWTH=1" )
endif()
target_link_libraries( test_accuracy  PFFFT ${ASANLIB} ${MATHLIB} )

######################################################

add_executable( test_cpu_features  test_cpu_features.c )
target_include_directories( test_cpu_features PRIVATE ${PFFFT_SOURCE_DIR}/src )

add_executable( test_tuning_table  test_tuning_table.c )
target_include_directories( test_tuning_table PRIVATE ${PFFFT_SOURCE_DIR}/src )

add_executable( test_fft_factors  test_fft_factors.c )
pffft_test_precisions(test_fft_factors)
target_link_libraries(test_fft_factors PFFFT ${ASANLIB} ${MATHLIB})

######################################################

# the C++ interface, in the build's C++ standard and in C++11
foreach( _t test_pffft_cpp test_pffft_cpp_11 )
  add_executable( ${_t} test_pffft.cpp )
  target_compile_definitions(${_t} PRIVATE _USE_MATH_DEFINES)
  pffft_test_precisions(${_t})
  target_link_libraries( ${_t}  PFFFT ${STDCXXLIB} ${ASANLIB} )
  if (EMSCRIPTEN)
    # the large-size tests overflow Emscripten's default 64 KB stack
    target_link_options(${_t} PRIVATE "-sSTACK_SIZE=1MB")
  endif()
endforeach()
set_property(TARGET test_pffft_cpp_11 PROPERTY CXX_STANDARD 11)
set_property(TARGET test_pffft_cpp_11 PROPERTY CXX_STANDARD_REQUIRED ON)

######################################################

if (PFFFT_USE_TYPE_FLOAT)
  add_executable(test_pffastconv   test_pffastconv.c
    ${SIMD_FLOAT_HDRS} ${SIMD_DOUBLE_HDRS}
  )
  target_compile_definitions(test_pffastconv PRIVATE _USE_MATH_DEFINES)
  if (PFFFT_USE_DEBUG_ASAN)
    target_compile_options(test_pffastconv PRIVATE "-fsanitize=address")
  endif()
  target_set_c_arch_flags(test_pffastconv)
  if (NOT PFFFT_USE_SIMD)
    target_compile_definitions(test_pffastconv PRIVATE PFFFT_SIMD_DISABLE=1)
  endif()
  target_include_directories(test_pffastconv PRIVATE ${PFFFT_SOURCE_DIR}/src)
  target_link_libraries( test_pffastconv  PFFASTCONV ${ASANLIB} ${MATHLIB} )
  if (EMSCRIPTEN)
    target_link_options(test_pffastconv PRIVATE "-sALLOW_MEMORY_GROWTH=1")
  endif()

  add_executable(test_pffastconv_direct test_pffastconv_direct.c)
  target_link_libraries(test_pffastconv_direct PFFASTCONV ${ASANLIB} ${MATHLIB})
endif()

######################################################

# compiles the library's sources itself, with malloc and free replaced
if (PFFFT_USE_TYPE_FLOAT)
  # pffft_f32.cpp is C++ (cmake/kernel_cxx.cmake): test_alloc_fail_pffft.cpp
  # compiles it, test_alloc_fail.c the C sources
  add_executable(test_alloc_fail test_alloc_fail.c test_alloc_fail_pffft.cpp)
  pffft_kernel_cxx_flags(test_alloc_fail)
  # with the baseline's flags, so that setups with eight lanes are covered too
  target_set_c_arch_flags(test_alloc_fail)
  target_compile_definitions(test_alloc_fail PRIVATE _USE_MATH_DEFINES PFFFT_STATIC_DEFINE PFFASTCONV_STATIC_DEFINE)
  target_include_directories(test_alloc_fail PRIVATE ${PFFFT_SOURCE_DIR}/src ${PFFFT_SOURCE_DIR}/include/pffft)
  target_link_libraries(test_alloc_fail ${ASANLIB} ${MATHLIB})
endif()

# pffft compiled together with callers whose buffers are members of their
# own structs (test_struct_buffers_f32.cpp): as a unity build (_unity), and, with
# GCC, as sources of their own with link-time optimisation (_lto), also with
# callers in C (_lto_c, test_struct_buffers_c.c). Not with
# Clang: only GCC gets these cases wrong without may_alias, and Clang's LTO
# crashed the armhf cross linker of CI. The tests compile the library's
# sources themselves: test_struct_buffers_* the four-lane scalar code, whatever
# the options of the library say; test_struct_buffers_simd_* the backend of the
# build's own options and target flags (in a build that dispatches at run time,
# the baseline's), which may be the four-lane scalar code again.
set(_struct_buffers_ipo OFF)
if (CMAKE_C_COMPILER_ID STREQUAL "GNU")
  include(CheckIPOSupported)
  check_ipo_supported(RESULT _struct_buffers_ipo LANGUAGES C CXX)
endif()
# the kernels and the tests, which include them in the unity build, are
# C++ (cmake/kernel_cxx.cmake); the other sources of the library are C
function(pffft_struct_buffers_test name arch_flags)
  set(_srcs test_struct_buffers_f32.cpp test_struct_buffers_f64.cpp)
  set(_lib_srcs ${PFFFT_SOURCE_DIR}/src/pffft_f32.cpp ${PFFFT_SOURCE_DIR}/src/pffft_f64.cpp)
  set(_c_srcs ${PFFFT_SOURCE_DIR}/src/pffft_common.c ${PFFFT_SOURCE_DIR}/src/dispatch/pffft_dispatch_f32.c
              ${PFFFT_SOURCE_DIR}/src/dispatch/pffft_dispatch_f64.c)
  foreach (_kind unity lto lto_c)
    if (NOT _kind STREQUAL "unity" AND NOT _struct_buffers_ipo)
      continue()
    endif()
    set(_t ${name}_${_kind})
    if (_kind STREQUAL "unity")
      add_executable(${_t} ${_srcs} ${_c_srcs})
      target_compile_definitions(${_t} PRIVATE TEST_STRUCT_BUFFERS_UNITY)
    else()
      if (_kind STREQUAL "lto_c")
        set(_srcs test_struct_buffers_c.c)
      endif()
      add_executable(${_t} ${_srcs} ${_lib_srcs} ${_c_srcs})
      set_target_properties(${_t} PROPERTIES INTERPROCEDURAL_OPTIMIZATION TRUE)
    endif()
    pffft_kernel_cxx_flags(${_t})
    target_compile_definitions(${_t} PRIVATE _USE_MATH_DEFINES PFFFT_STATIC_DEFINE ${ARGN})
    target_include_directories(${_t} PRIVATE ${PFFFT_SOURCE_DIR}/src ${PFFFT_SOURCE_DIR}/include/pffft)
    if (arch_flags)
      target_set_c_arch_flags(${_t})
    endif()
    target_link_libraries(${_t} ${ASANLIB} ${MATHLIB})
    if (EMSCRIPTEN)
      # the split transform's work array (128 KiB for double) is on the
      # stack, which is 64 KB by default
      target_link_options(${_t} PRIVATE "-sSTACK_SIZE=1MB")
    endif()
    add_test(NAME ${_t} COMMAND ${_t})
  endforeach()
endfunction()
pffft_struct_buffers_test(test_struct_buffers OFF PFFFT_SIMD_DISABLE=1 PFFFT_SCALVEC_ENABLED=1)
if (PFFFT_USE_SIMD)
  set(_struct_buffers_simd_defs "")
  if (PFFFT_USE_SCALAR_VECT)
    list(APPEND _struct_buffers_simd_defs PFFFT_SCALVEC_ENABLED=1)
  endif()
  pffft_struct_buffers_test(test_struct_buffers_simd ON ${_struct_buffers_simd_defs})
endif()

# the array on the stack of the transforms without a work array
# (src/pf_stack_array.hpp), with the vectors of each precision's backend: the
# library's flags and options (in a build that dispatches at run time, the
# baseline's)
foreach (_prec float double)
  string(TOUPPER "${_prec}" _PREC)
  if (PFFFT_USE_TYPE_${_PREC})
    add_executable(test_stack_array_${_prec} test_stack_array.cpp)
    pffft_kernel_cxx_flags(test_stack_array_${_prec})
    target_activate_cxx_compiler_warnings(test_stack_array_${_prec})
    target_set_c_arch_flags(test_stack_array_${_prec})
    target_include_directories(test_stack_array_${_prec} PRIVATE ${PFFFT_SOURCE_DIR}/src)
    target_compile_definitions(test_stack_array_${_prec} PRIVATE PFFFT_ENABLE_${_PREC})
    if (NOT PFFFT_USE_SIMD)
      target_compile_definitions(test_stack_array_${_prec} PRIVATE PFFFT_SIMD_DISABLE=1)
    endif()
    if (PFFFT_USE_SCALAR_VECT)
      target_compile_definitions(test_stack_array_${_prec} PRIVATE PFFFT_SCALVEC_ENABLED=1)
    endif()
    if (PFFFT_USE_DEBUG_ASAN)
      target_compile_options(test_stack_array_${_prec} PRIVATE "-fsanitize=address")
    endif()
    target_link_libraries(test_stack_array_${_prec} ${ASANLIB})
    add_test(NAME test_stack_array_${_prec} COMMAND test_stack_array_${_prec})
  endif()
endforeach()

# the twiddles of the setups against exact values: a program per precision that
# compiles the library's sources itself, with the baseline's flags
foreach (_prec float double)
  string(TOUPPER "${_prec}" _PREC)
  if (PFFFT_USE_TYPE_${_PREC})
    set(_t test_twiddles_${_prec})
    add_executable(${_t} test_twiddles.cpp ${PFFFT_SOURCE_DIR}/src/pffft_common.c)
    pffft_kernel_cxx_flags(${_t})
    target_set_c_arch_flags(${_t})
    target_include_directories(${_t} PRIVATE ${PFFFT_SOURCE_DIR}/src ${PFFFT_SOURCE_DIR}/include/pffft
                                             ${PFFFT_SOURCE_DIR}/benchmarks)
    target_compile_definitions(${_t} PRIVATE _USE_MATH_DEFINES PFFFT_STATIC_DEFINE PFFFT_ENABLE_${_PREC})
    if (_prec STREQUAL "float")
      target_compile_definitions(${_t} PRIVATE PFFFT_COMMON_NO_DOUBLE)
    else()
      target_compile_definitions(${_t} PRIVATE PFFFT_COMMON_NO_FLOAT)
    endif()
    if (NOT PFFFT_USE_SIMD)
      target_compile_definitions(${_t} PRIVATE PFFFT_SIMD_DISABLE=1)
    endif()
    if (PFFFT_USE_SCALAR_VECT)
      target_compile_definitions(${_t} PRIVATE PFFFT_SCALVEC_ENABLED=1)
    endif()
    target_link_libraries(${_t} ${ASANLIB} ${MATHLIB})
    add_test(NAME ${_t} COMMAND ${_t})
  endif()
endforeach()

# Each header of src/ includes what it uses: the object library
# pffft_headers_alone has one source file per header and precision, which
# includes nothing but the header. A header that lacks an include, or a guard
# in a cycle of includes, stops the build. The include path is that of a build by
# hand (README.md), without src/. The headers get no definitions, as in an editor
# that does not know the build. Windows is the exception: without
# PFFFT_STATIC_DEFINE, the public functions are dllimport there, and a header of
# the self-test defines some of them. Most functions are unused here, and the code
# does not matter.
set(_glob_depends "")
if (NOT CMAKE_VERSION VERSION_LESS 3.12)
  set(_glob_depends CONFIGURE_DEPENDS) # a new header is found without a new run of cmake
endif()
file(GLOB_RECURSE _headers ${_glob_depends} "${PFFFT_SOURCE_DIR}/src/*.h" "${PFFFT_SOURCE_DIR}/src/*.hpp")
set(_header_sources "")
foreach (_header ${_headers})
  file(RELATIVE_PATH _name "${PFFFT_SOURCE_DIR}/src" "${_header}")
  foreach (_prec f32 f64)
    set(_source "${CMAKE_CURRENT_BINARY_DIR}/headers_${_prec}/${_name}.cpp")
    configure_file(header_alone.cpp.in "${_source}" @ONLY)
    list(APPEND _header_sources "${_source}")
    if (_prec STREQUAL "f64")
      set_source_files_properties("${_source}" PROPERTIES COMPILE_DEFINITIONS PFFFT_PRECISION_DOUBLE)
    endif()
  endforeach()
endforeach()
add_library(pffft_headers_alone OBJECT ${_header_sources})
pffft_kernel_cxx_flags(pffft_headers_alone)
target_set_cxx_arch_flags(pffft_headers_alone)
target_activate_cxx_compiler_warnings(pffft_headers_alone)
target_include_directories(pffft_headers_alone PRIVATE ${PFFFT_SOURCE_DIR}/include/pffft)
if (WIN32 OR CYGWIN)
  target_compile_definitions(pffft_headers_alone PRIVATE PFFFT_STATIC_DEFINE)
endif()
pffft_gcc_win64(_gcc_win64)
if (CMAKE_CXX_COMPILER_FRONTEND_VARIANT STREQUAL "MSVC")
  target_compile_options(pffft_headers_alone PRIVATE -Wno-unused-function /Od)
elseif (_gcc_win64)
  target_compile_options(pffft_headers_alone PRIVATE -Wno-unused-function -Og)
else()
  target_compile_options(pffft_headers_alone PRIVATE -Wno-unused-function -O0)
endif()

# one rounding of the multiply-adds, where the backend has FMA instructions
# (test_fused_rounding.c): a program per precision with the flags of the
# library's baseline, and one per SIMD variant of a build that dispatches at
# run time. The object library <name>_ops has the C++ file, and only this one gets
# the variant's flags. main() must run on every CPU. One target for both files is
# not enough: Visual Studio projects give a target's C++ flags to its C files.
function(pffft_fused_rounding_test name prec)
  add_library(${name}_ops OBJECT test_fused_rounding_ops.cpp)
  pffft_kernel_cxx_flags(${name}_ops)
  target_activate_cxx_compiler_warnings(${name}_ops)
  add_executable(${name} test_fused_rounding.c $<TARGET_OBJECTS:${name}_ops>)
  set_target_properties(${name} PROPERTIES LINKER_LANGUAGE CXX)
  foreach (_target ${name} ${name}_ops)
    target_set_c_arch_flags(${_target})
    target_include_directories(${_target} PRIVATE ${PFFFT_SOURCE_DIR}/src)
    target_compile_definitions(${_target} PRIVATE PFFFT_ENABLE_${prec})
    if (NOT PFFFT_USE_SIMD)
      target_compile_definitions(${_target} PRIVATE PFFFT_SIMD_DISABLE=1)
    endif()
    if (PFFFT_USE_SCALAR_VECT)
      target_compile_definitions(${_target} PRIVATE PFFFT_SCALVEC_ENABLED=1)
    endif()
    if (PFFFT_USE_DEBUG_ASAN)
      target_compile_options(${_target} PRIVATE "-fsanitize=address")
    endif()
  endforeach()
  target_link_libraries(${name} ${ASANLIB})
  add_test(NAME ${name} COMMAND ${name})
  set_tests_properties(${name} PROPERTIES SKIP_RETURN_CODE 77)
endfunction()
foreach (_prec float double)
  string(TOUPPER "${_prec}" _PREC)
  if (PFFFT_USE_TYPE_${_PREC})
    pffft_fused_rounding_test(test_fused_rounding_${_prec} ${_PREC})
    set(_ids "${PFFFT_DISPATCH_IDS_F32}")
    if (_prec STREQUAL "double")
      set(_ids "${PFFFT_DISPATCH_IDS_F64}")
    endif()
    foreach (_id IN LISTS _ids)
      set(_name test_fused_rounding_${_prec}_${_id})
      pffft_fused_rounding_test(${_name} ${_PREC})
      separate_arguments(_flags NATIVE_COMMAND "${PFFFT_DISPATCH_FLAGS_${_id}}")
      target_compile_options(${_name}_ops PRIVATE "${_flags}")
      target_compile_definitions(${_name} PRIVATE "FUSED_ROUNDING_REQUIRES=(${PFFFT_DISPATCH_REQUIRES_${_id}})")
    endforeach()
  endif()
endforeach()

######################################################

if (PFFFT_USE_TYPE_FLOAT)
  add_test(NAME test_pffft_float COMMAND test_pffft_float)
  # self-test of the SIMD macros; skipped (exit 77) in a build with one lane
  add_test(NAME test_simd_float COMMAND test_pffft_float --test-simd)
  set_tests_properties(test_simd_float PROPERTIES SKIP_RETURN_CODE 77)
  add_test(NAME test_alloc_fail COMMAND test_alloc_fail)
endif()

if (PFFFT_USE_TYPE_DOUBLE)
  add_test(NAME test_pffft_double COMMAND test_pffft_double)
  add_test(NAME test_simd_double COMMAND test_pffft_double --test-simd)
  set_tests_properties(test_simd_double PROPERTIES SKIP_RETURN_CODE 77)
endif()

# The split transforms (src/fft/split.hpp) take over only for arrays of
# megabytes by default. With --split, every setup splits arrays of more than
# 1 KiB if they have three passes or more, so that the tests run them at
# every size, as deep as they go. The prefetches (x86) start at tens of KiB,
# and on some CPUs never:
# --prefetch=all runs the kernels with them at every size, --prefetch=none
# those without, and both options together the split transforms with them.
# The whole-line stores start at hundreds of KiB, or never: --whole-lines=all
# and --whole-lines=none likewise. Split transforms with many blocks move
# their data level by level on some CPUs, in one sweep elsewhere:
# --level-sweeps=all and =none run each way at every size. The [re | im]
# kernels (x86-64, AVX2 and FMA, float) run from 640 bytes: --ri=all and
# --ri=none at every size and at none.
# In a build with PFFFT_DISABLE_LONG_TRANSFORMS, --split, --prefetch, --whole-lines
# and --level-sweeps select no other kernels.
#
# A default library leaves out most of the kernels that no CPU chooses in it
# (src/fft/chosen_kernels.hpp). Where a test asks for such a kernel, another one
# runs, and the test checks that the result is right. Only a build with
# PFFFT_ALL_KERNELS tests all kernels. It also has the tests of the 256-bit row
# kernels (x86-64, AVX2 and FMA, float), which no other build has: --rows=all
# and --rows=none.
foreach( prec float double )
  if (TARGET test_pffft_${prec})
    foreach( option split prefetch=all prefetch=none "split;--prefetch=all"
             whole-lines=all whole-lines=none "split;--whole-lines=all" "prefetch=all;--whole-lines=all"
             "split;--level-sweeps=all" "split;--level-sweeps=none" ri=all ri=none "split;--ri=all"
             rows=all rows=none "split;--rows=all" "rows=all;--prefetch=all" )
      if (option MATCHES "rows=" AND NOT PFFFT_ALL_KERNELS)
        continue()
      endif()
      string( REPLACE "=" "_" name "${option}" )
      string( REPLACE ";--" "_" name "${name}" )
      add_test(NAME test_pffft_${prec}_${name} COMMAND test_pffft_${prec} --${option})
    endforeach()
  endif()
endforeach()

foreach( _t test_pffft_cpp test_pffft_cpp_11 test_fft_factors test_cpu_features test_accuracy )
  add_test(NAME ${_t} COMMAND ${_t})
endforeach()
# only x86 builds have the rows that this test checks
if (PFFFT_TARGET_IS_X86)
  add_test(NAME test_tuning_table COMMAND test_tuning_table)
endif()
add_test(NAME test_accuracy_split COMMAND test_accuracy --split)
add_test(NAME test_accuracy_split_radix8 COMMAND test_accuracy --radix8)
# long transforms in a build without the code for them. The arrays of the second
# length are above every split limit of src/pffft_tuning.h, those of the first one
# above most of them
set(_long_lengths 1048576 2949120)
if (PFFFT_DISABLE_LONG_TRANSFORMS)
  add_test(NAME test_accuracy_long COMMAND test_accuracy ${_long_lengths})
endif()

add_executable( test_simd_variants test_simd_variants.c test_simd_variants_impl.h )
pffft_test_precisions(test_simd_variants)
target_link_libraries(test_simd_variants PFFFT ${ASANLIB} ${MATHLIB})
add_test(NAME test_simd_variants COMMAND test_simd_variants)

# in place and out of place, for all kinds of plans
add_executable( test_in_place test_in_place.c test_in_place_impl.h )
pffft_test_precisions(test_in_place)
target_link_libraries(test_in_place PFFFT ${ASANLIB} ${MATHLIB})
if (EMSCRIPTEN)
  # without a work array, transforms have up to 64 KB of arrays on the stack,
  # which is 64 KB by default
  target_link_options(test_in_place PRIVATE "-sSTACK_SIZE=1MB")
endif()
add_test(NAME test_in_place COMMAND test_in_place)

# the functions for single short lengths against the general code
add_executable( test_short_transforms test_short_transforms.c test_short_transforms_impl.h )
pffft_test_precisions(test_short_transforms)
if (PFFFT_DISABLE_SHORT_TRANSFORMS)
  target_compile_definitions(test_short_transforms PRIVATE PFFFT_DISABLE_SHORT_TRANSFORMS=1)
endif()
target_link_libraries(test_short_transforms PFFFT ${ASANLIB} ${MATHLIB})
add_test(NAME test_short_transforms COMMAND test_short_transforms)

# buffers aligned to 16 bytes, and to less where a variant takes less
add_executable( test_pffft_align16 test_pffft_align16.c test_pffft_align16_impl.h )
pffft_test_precisions(test_pffft_align16)
target_link_libraries(test_pffft_align16 PFFFT ${ASANLIB} ${MATHLIB})
pffft_strict_align_options(_strict)
target_compile_options(test_pffft_align16 PRIVATE ${_strict})
add_test(NAME test_pffft_align16 COMMAND test_pffft_align16)
set_tests_properties(test_pffft_align16 PROPERTIES SKIP_RETURN_CODE 77)

# Whether the kernels, which are C++, are compiled with PFFFT_DISABLE_WIDE:
# the option, or the macro in the flags, options or definitions that they get
# (in one of the configurations is enough). The variants then have no eight
# lanes, and single precision has no 256-bit moves.
set(PFFFT_KERNEL_FLAGS "${CMAKE_CXX_FLAGS}")
foreach (_cfg IN LISTS CMAKE_BUILD_TYPE CMAKE_CONFIGURATION_TYPES)
  string(TOUPPER "${_cfg}" _cfg)
  string(APPEND PFFFT_KERNEL_FLAGS " ${CMAKE_CXX_FLAGS_${_cfg}}")
endforeach()
set(PFFFT_KERNEL_NO_WIDE ${PFFFT_DISABLE_WIDE})
foreach (_p COMPILE_DEFINITIONS COMPILE_OPTIONS)
  get_target_property(_v PFFFT ${_p})
  get_directory_property(_dir_v ${_p})
  if ("${PFFFT_KERNEL_FLAGS};${_v};${_dir_v}" MATCHES "PFFFT_DISABLE_WIDE")
    set(PFFFT_KERNEL_NO_WIDE ON)
  endif()
endforeach()

# whether the library's options tell the compiler that registers have 256 bits
if (PFFFT_TARGET_PROCESSOR STREQUAL "riscv64")
  include(CheckCXXSourceCompiles)
  string(TOUPPER "${CMAKE_BUILD_TYPE}" _cfg)
  get_target_property(_v PFFFT COMPILE_OPTIONS)
  _pffft_eval_compile_options(CXX "${_cfg}" "${_v}" _flags _unevaluated)
  string(REPLACE ";" " " CMAKE_REQUIRED_FLAGS "${_flags}")
  set(CMAKE_TRY_COMPILE_TARGET_TYPE STATIC_LIBRARY)
  unset(PFFFT_RISCV_VLEN256 CACHE) # the options can change
  check_cxx_source_compiles("#if __riscv_v_min_vlen < 256\n#error\n#endif\nint i;" PFFFT_RISCV_VLEN256)
  unset(CMAKE_TRY_COMPILE_TARGET_TYPE)
  unset(CMAKE_REQUIRED_FLAGS)
endif()

# pffft_has_eight_lanes(<out> <F32|F64> [<id>])
# Whether the kernels of a precision must have complex transforms with eight
# lanes, in the variant <id> or in the baseline: 64-bit x86 code for AVX2 and
# FMA (float) or for AVX-512F and FMA (double), 64-bit RISC-V code for vector
# registers of 256 bits or more (float). For a variant, the CPU features that it
# requires say so. For a baseline, the compiler says so on RISC-V
# (PFFFT_RISCV_VLEN256). On x86, only values of TARGET_C_ARCH that say so count
# (not "native", and not flags given in another way).
function(pffft_has_eight_lanes out prec)
  set(_has OFF)
  if (ARGC GREATER 2)
    set(_req "${PFFFT_DISPATCH_REQUIRES_${ARGV2}}")
    if (_req MATCHES "PF_RV_VLEN256" AND prec STREQUAL "F32")
      set(_has ON)
    elseif (_req MATCHES "PF_X86_V4")
      set(_has ON)
    elseif (_req MATCHES "PF_X86_(V3|FMA)")
      if (prec STREQUAL "F32")
        set(_feature "PF_X86_(V3|AVX2)")
      else()
        set(_feature "PF_X86_AVX512F")
      endif()
      if (_req MATCHES "${_feature}")
        set(_has ON)
      endif()
    endif()
  elseif ("${TARGET_C_ARCH}" MATCHES "^(x86-64-v4|AVX512F?)$"
          OR (prec STREQUAL "F32" AND "${TARGET_C_ARCH}" MATCHES "^(haswell|x86-64-v3|AVX2)$")
          OR (prec STREQUAL "F32" AND PFFFT_RISCV_VLEN256))
    set(_has ON)
  endif()
  # a toolchain file may name the processor x86_64 for 32-bit code too
  # (mingw-w32-i686.cmake); CMake before 3.20 reports ARM64EC as x64
  if (PFFFT_KERNEL_NO_WIDE OR NOT PFFFT_USE_SIMD OR NOT PFFFT_TARGET_PROCESSOR MATCHES "^(x86_64|x64|amd64|riscv64)$"
      OR NOT CMAKE_SIZEOF_VOID_P EQUAL 8 OR "${CMAKE_GENERATOR_PLATFORM}" MATCHES "^[Aa][Rr][Mm]64[Ee][Cc]$"
      OR "${PFFFT_KERNEL_FLAGS}" MATCHES "-mno-(avx|fma)")
    set(_has OFF)
  endif()
  # older compilers do not have the RISC-V struct (src/simd/pf_rvv_f32.h)
  if (PFFFT_TARGET_PROCESSOR STREQUAL "riscv64" AND
      ((CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 14) OR
       (CMAKE_CXX_COMPILER_ID STREQUAL "Clang" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 17)))
    set(_has OFF)
  endif()
  set(${out} ${_has} PARENT_SCOPE)
endfunction()

# the baseline; the variants are below
pffft_has_eight_lanes(_eight F32)
if (_eight AND TARGET test_pffft_float)
  add_test(NAME test_eight_lanes_float COMMAND test_pffft_float --eight-lanes)
endif()
pffft_has_eight_lanes(_eight F64)
if (_eight AND TARGET test_pffft_double)
  add_test(NAME test_eight_lanes_double COMMAND test_pffft_double --eight-lanes)
endif()
# Code for AVX2 and FMA has radix 8 at the beginning of split transforms in
# both precisions. test_eight_lanes_float tests this for single precision. In
# double precision AVX2 has no eight lanes, so it needs a test of its own.
pffft_has_eight_lanes(_avx2 F32)
if (_avx2 AND NOT PFFFT_TARGET_PROCESSOR STREQUAL "riscv64" AND TARGET test_pffft_double)
  add_test(NAME test_split_radix8_double COMMAND test_pffft_double --split-radix8)
endif()

# the variants of an x86-64 build that dispatches at run time (all AVX:
# x86-64-v3 and up; unless PFFFT_DISABLE_WIDE is defined, single precision runs
# passes at 256 bits there, and variants run eight lanes): no aligned moves of
# 32 or 64 bytes on memory (check_avx_moves.cmake), in the static library;
# optimised builds only
# (unoptimised code keeps locals where it likes), not with link-time
# optimisation (the objects hold no machine code then), and not with the
# address sanitizer (it moves locals to a stack of its own)
get_target_property(_pffft_ipo PFFFT INTERPROCEDURAL_OPTIMIZATION)
set(_avx_moves_members "")
foreach (_id IN LISTS PFFFT_DISPATCH_IDS_F64)
  list(APPEND _avx_moves_members ${_id}_f64)
endforeach()
if (NOT PFFFT_KERNEL_NO_WIDE)
  foreach (_id IN LISTS PFFFT_DISPATCH_IDS_F32)
    list(APPEND _avx_moves_members ${_id}_f32)
  endforeach()
endif()
if (_avx_moves_members AND PFFFT_TARGET_PROCESSOR MATCHES "^(x86_64|x64|amd64)$" AND NOT BUILD_SHARED_LIBS
    AND NOT CMAKE_INTERPROCEDURAL_OPTIMIZATION AND NOT _pffft_ipo
    AND NOT "${PFFFT_KERNEL_FLAGS}" MATCHES "-flto|/GL"
    AND NOT PFFFT_USE_DEBUG_ASAN AND NOT "${PFFFT_KERNEL_FLAGS}" MATCHES "sanitize=address"
    AND NOT ("${CMAKE_BUILD_TYPE}" MATCHES "^(Debug|)$" AND NOT CMAKE_CONFIGURATION_TYPES))
  set(_objdump "${CMAKE_OBJDUMP}")
  if (NOT _objdump OR MSVC)
    get_filename_component(_cc_dir "${CMAKE_C_COMPILER}" DIRECTORY)
    # clang-cl's LLVM tools: next to it, or in Visual Studio's VC/Tools/Llvm
    find_program(PFFFT_LLVM_OBJDUMP NAMES llvm-objdump
                 HINTS "${_cc_dir}" "${_cc_dir}/../../../../../Llvm/x64/bin" "$ENV{VCINSTALLDIR}Tools/Llvm/x64/bin")
    set(_objdump "${PFFFT_LLVM_OBJDUMP}")
  endif()
  # multi-config: ctest -C picks the configuration, and add_test() limits
  # the test to the optimised ones (a test property cannot)
  set(_avx_moves_configs "")
  if (CMAKE_CONFIGURATION_TYPES)
    set(_avx_moves_configs CONFIGURATIONS Release RelWithDebInfo MinSizeRel)
  endif()
  foreach (_member IN LISTS _avx_moves_members)
    string(REGEX MATCH "^(.*)_f(32|64)$" _id "${_member}")
    pffft_has_eight_lanes(_eight F${CMAKE_MATCH_2} ${CMAKE_MATCH_1})
    add_test(NAME check_avx_moves_${_member} ${_avx_moves_configs}
      COMMAND ${CMAKE_COMMAND} "-DOBJDUMP=${_objdump}" "-DLIB=$<TARGET_FILE:PFFFT>" -DMEMBER=${_member}
              -DEIGHT_LANES=${_eight}
              -P "${CMAKE_CURRENT_SOURCE_DIR}/check_avx_moves.cmake"
    )
    set_tests_properties(check_avx_moves_${_member} PROPERTIES SKIP_REGULAR_EXPRESSION "SKIPPED:")
  endforeach()
endif()

# A build with more than one SIMD variant (one that dispatches at run time)
# runs the tests once per variant, forced through the tuning (--variant=K):
# those of one precision up to its count (PFFFT_SIMD_VARIANT_COUNT_F32,
# _F64), those of both up to the larger (PFFFT_SIMD_VARIANT_COUNT). There, a
# precision without variant K, or whose variant K this CPU cannot run, runs its
# default (test_pffft_cpp) or is left out (test_accuracy). A test is skipped
# (exit 77) if this CPU can run variant K in none of its precisions.
foreach (_v PFFFT_SIMD_VARIANT_COUNT PFFFT_SIMD_VARIANT_COUNT_F32 PFFFT_SIMD_VARIANT_COUNT_F64)
  if (NOT ${_v})
    set(${_v} 1)
  endif()
endforeach()
function(pffft_add_variant_test name k)
  add_test(NAME ${name}_variant${k} COMMAND ${ARGN} --variant=${k})
  set_tests_properties(${name}_variant${k} PROPERTIES SKIP_RETURN_CODE 77)
endfunction()
if (PFFFT_SIMD_VARIANT_COUNT GREATER 1)
  foreach( k RANGE 1 ${PFFFT_SIMD_VARIANT_COUNT} )
    foreach( prec float double )
      if (prec STREQUAL "float")
        set(_p F32)
      else()
        set(_p F64)
      endif()
      set(_count ${PFFFT_SIMD_VARIANT_COUNT_${_p}})
      if (TARGET test_pffft_${prec} AND _count GREATER 1 AND NOT k GREATER _count)
        pffft_add_variant_test(test_pffft_${prec} ${k} test_pffft_${prec})
        pffft_add_variant_test(test_pffft_${prec}_split ${k} test_pffft_${prec} --split)
        pffft_add_variant_test(test_simd_${prec} ${k} test_pffft_${prec} --test-simd)
        # the kernels that only this build has, mostly in the lower variants
        if (PFFFT_ALL_KERNELS)
          pffft_add_variant_test(test_pffft_${prec}_whole_lines_all ${k} test_pffft_${prec} --whole-lines=all)
          pffft_add_variant_test(test_pffft_${prec}_prefetch_all_whole_lines_all ${k}
                                 test_pffft_${prec} --prefetch=all --whole-lines=all)
          pffft_add_variant_test(test_pffft_${prec}_split_whole_lines_all ${k}
                                 test_pffft_${prec} --split --whole-lines=all)
        endif()
        # the variants after the baseline, in the order of the list
        if (k GREATER 1)
          math(EXPR _i "${k} - 2")
          list(GET PFFFT_DISPATCH_IDS_${_p} ${_i} _id)
          pffft_has_eight_lanes(_eight ${_p} ${_id})
          if (_eight)
            pffft_add_variant_test(test_eight_lanes_${prec} ${k} test_pffft_${prec} --eight-lanes)
          endif()
          # as for the baseline
          pffft_has_eight_lanes(_avx2 F32 ${_id})
          if (_avx2 AND prec STREQUAL "double" AND NOT PFFFT_TARGET_PROCESSOR STREQUAL "riscv64")
            pffft_add_variant_test(test_split_radix8_double ${k} test_pffft_double --split-radix8)
          endif()
        endif()
      endif()
    endforeach()
    pffft_add_variant_test(test_pffft_cpp ${k} test_pffft_cpp)
    pffft_add_variant_test(test_pffft_cpp_11 ${k} test_pffft_cpp_11)
    pffft_add_variant_test(test_accuracy ${k} test_accuracy)
    pffft_add_variant_test(test_accuracy_split ${k} test_accuracy --split)
    pffft_add_variant_test(test_accuracy_split_radix8 ${k} test_accuracy --radix8)
    if (PFFFT_DISABLE_LONG_TRANSFORMS)
      pffft_add_variant_test(test_accuracy_long ${k} test_accuracy ${_long_lengths})
    endif()
  endforeach()
endif()

if (PFFFT_USE_FFTPACK)
  add_test(NAME test_fftpack_float COMMAND test_fftpack_float)

  add_test(NAME test_fftpack_double COMMAND test_fftpack_double)
endif()


if (PFFFT_USE_TYPE_FLOAT)

  add_test(NAME test_pfconv_lens_symetric COMMAND test_pffastconv "--no-bench" "--quick" "--sym")

  add_test(NAME test_pfconv_lens_non_sym COMMAND test_pffastconv "--no-bench" "--quick")

  add_test(NAME test_pffastconv_direct COMMAND test_pffastconv_direct)

  add_test(NAME bench_pfconv_symetric COMMAND test_pffastconv "--no-len" "--quick" "--sym")

  add_test(NAME bench_pfconv_non_sym COMMAND test_pffastconv "--no-len" "--quick")

endif()

if (PFFFT_USE_TYPE_FLOAT)
  # the "slow" convolution kernels of bench_pf_conv_float, every architecture
  # variant of benchmarks/pf_conv.cpp against a plain convolution; built here
  # also without the benchmarks, for the SIMD backends of every CI job
  include(${PFFFT_SOURCE_DIR}/benchmarks/pf_conv.cmake)
  add_executable(test_pf_conv test_pf_conv.cpp)
  set_property(TARGET test_pf_conv PROPERTY CXX_STANDARD 11)
  set_property(TARGET test_pf_conv PROPERTY CXX_STANDARD_REQUIRED ON)
  target_compile_definitions(test_pf_conv PRIVATE PFFFT_ENABLE_FLOAT)
  target_include_directories(test_pf_conv PRIVATE ${PFFFT_SOURCE_DIR}/benchmarks)
  target_activate_cxx_compiler_warnings(test_pf_conv)
  # Is pf_conv_arch_dflt (C++) compiled for the same target as PFFFT (C)?
  # Then it must get the same SIMD backend. That needs the same arch options
  # and the same flags, to which CMake adds /GR and /EHsc for C++ with clang-cl.
  set(pf_conv_same_target TRUE)
  if (NOT (("${TARGET_C_ARCH}" STREQUAL "${TARGET_CXX_ARCH}") AND ("${TARGET_C_EXTRA}" STREQUAL "${TARGET_CXX_EXTRA}")))
    set(pf_conv_same_target FALSE)
  endif()
  foreach (cfg "" _DEBUG _RELEASE _RELWITHDEBINFO _MINSIZEREL)
    # as lists of options, which drops the spaces between them
    string(REGEX REPLACE "[ \t]+" ";" c_flags "${CMAKE_C_FLAGS${cfg}}")
    string(REGEX REPLACE "[ \t]+" ";" cxx_flags "${CMAKE_CXX_FLAGS${cfg}}")
    list(REMOVE_ITEM c_flags "")
    list(REMOVE_ITEM cxx_flags "")
    if (MSVC AND cxx_flags)
      list(REMOVE_ITEM cxx_flags /GR -GR /EHsc -EHsc)
    endif()
    if (NOT "${c_flags}" STREQUAL "${cxx_flags}")
      set(pf_conv_same_target FALSE)
    endif()
  endforeach()
  if (pf_conv_same_target)
    target_compile_definitions(test_pf_conv PRIVATE PF_CONV_DFLT_IS_PFFFT_BACKEND=1)
  endif()
  if (PFFFT_USE_DEBUG_ASAN)
    target_compile_options(test_pf_conv PRIVATE "-fsanitize=address")
  endif()
  target_link_libraries(test_pf_conv pf_conv_dispatcher PFFFT ${STDCXXLIB} ${ASANLIB} ${MATHLIB})

  add_test(NAME test_pf_conv COMMAND test_pf_conv)
endif()

if (TARGET PFDSP)
  # pfdsp's mixers, carrier generators and CIC down-converters against
  # references, static or shared (PFDSP_STATIC_DEFINE comes from PFDSP),
  # every SIMD variant through its tables (src/dsp/pfdsp_dispatch.h)
  add_executable(test_pfdsp test_pfdsp.c test_pfdsp.h test_pfdsp_mixer.c test_pfdsp_carrier.c test_pfdsp_cic.c)
  target_include_directories(test_pfdsp PRIVATE ${PFFFT_SOURCE_DIR}/src ${PFFFT_SOURCE_DIR}/include/pffft)
  target_activate_c_compiler_warnings(test_pfdsp)
  if (PFFFT_USE_DEBUG_ASAN)
    target_compile_options(test_pfdsp PRIVATE "-fsanitize=address")
  endif()
  target_link_libraries(test_pfdsp PFDSP ${ASANLIB} ${MATHLIB})

  add_test(NAME test_pfdsp COMMAND test_pfdsp)

  # the objects of pfdsp's variant (x86-64-v3, NEON) in a build that
  # dispatches at run time:
  # no weak or COMDAT definition (check_variant_comdat.cmake), in the
  # static library; not with link-time optimisation (the objects hold no
  # machine code then), and not with the address sanitizer (it adds COMDATs
  # of its own)
  get_target_property(_pfdsp_ipo PFDSP INTERPROCEDURAL_OPTIMIZATION)
  if (PFDSP_DISPATCH_SOURCES AND NOT BUILD_SHARED_LIBS
      AND NOT CMAKE_INTERPROCEDURAL_OPTIMIZATION AND NOT _pfdsp_ipo
      AND NOT "${CMAKE_CXX_FLAGS} ${CMAKE_CXX_FLAGS_RELEASE}" MATCHES "-flto|/GL"
      AND NOT PFFFT_USE_DEBUG_ASAN AND NOT "${PFFFT_KERNEL_FLAGS}" MATCHES "sanitize=address")
    if (WIN32 OR CYGWIN)
      # COFF: objdump -t; clang-cl: the LLVM one, as check_avx_moves
      set(_pfdsp_format COFF)
      set(_pfdsp_tool "${CMAKE_OBJDUMP}")
      if (NOT _pfdsp_tool OR MSVC)
        get_filename_component(_cxx_dir "${CMAKE_CXX_COMPILER}" DIRECTORY)
        find_program(PFFFT_LLVM_OBJDUMP NAMES llvm-objdump
                     HINTS "${_cxx_dir}" "${_cxx_dir}/../../../../../Llvm/x64/bin" "$ENV{VCINSTALLDIR}Tools/Llvm/x64/bin")
        set(_pfdsp_tool "${PFFFT_LLVM_OBJDUMP}")
      endif()
    elseif (APPLE)
      set(_pfdsp_format MACHO)
      set(_pfdsp_tool "${CMAKE_NM}")
    else()
      set(_pfdsp_format ELF)
      set(_pfdsp_tool "${CMAKE_NM}")
    endif()
    string(REPLACE ";" "," _pfdsp_members "${PFDSP_DISPATCH_MEMBERS}")
    add_test(NAME check_pfdsp_variant_comdat
      COMMAND ${CMAKE_COMMAND} "-DTOOL=${_pfdsp_tool}" -DFORMAT=${_pfdsp_format} "-DLIB=$<TARGET_FILE:PFDSP>"
              "-DMEMBERS=${_pfdsp_members}" "-DPREFIX=${PFDSP_DISPATCH_PREFIX}"
              -P "${CMAKE_CURRENT_SOURCE_DIR}/check_variant_comdat.cmake"
    )
    set_tests_properties(check_pfdsp_variant_comdat PROPERTIES SKIP_REGULAR_EXPRESSION "SKIPPED:")
  endif()
endif()

# the link checks of the C libraries, with their fixtures (link/CMakeLists.txt)
add_subdirectory(link)

if (PFFFT_BUILD_BENCHMARKS)
  # Smoke tests of the FFT benchmark: every engine that is built in checks its
  # result and is timed briefly, at powers of two and at another size. One
  # test prints the table, the other the CSV. FFTW_MEASURE is limited to one
  # size: an FFTW without a cycle counter (as Debian's on arm64) takes seconds
  # for every plan.
  add_test(NAME bench_fft_smoke COMMAND bench_fft --sizes 64,96,128 --rounds 10 --fftw-measure-max 64)

  add_test(NAME bench_fft_csv COMMAND bench_fft --sizes 64,96 --rounds 10 --fftw-measure-max 0 --csv -)

  # bench_pfdsp needs pfdsp as a shared library, and a system where
  # platform.c loads one: every function once, briefly
  if (PFFFT_USE_TYPE_FLOAT AND BUILD_SHARED_LIBS AND (WIN32 OR APPLE OR CMAKE_SYSTEM_NAME MATCHES "Linux|Android"))
    add_test(NAME bench_pfdsp_smoke
      COMMAND bench_pfdsp --lib this=$<TARGET_FILE:PFDSP> --sizes 128 --rounds 10 --case-seconds 0 --csv -)
  endif()
endif()
