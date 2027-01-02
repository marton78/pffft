cmake_minimum_required(VERSION 3.10)
project(PRETTY_FAST_FFT VERSION 2.0.0)

# A project that includes pffft may set pffft's options as ordinary
# variables before add_subdirectory(). By the old policy, option() deletes
# such a variable in a new build directory, but not when CMake runs there
# again. By the new policy it always keeps the variable.
if (POLICY CMP0077)
  cmake_policy(SET CMP0077 NEW)
endif()

# prefix this project's messages with [pffft] under cmake --log-context
list(APPEND CMAKE_MESSAGE_CONTEXT pffft)

# Microsoft's compiler (cl.exe) is not supported: on Windows, build with
# clang-cl (Visual Studio's -T ClangCL, or -DCMAKE_C_COMPILER=clang-cl
# -DCMAKE_CXX_COMPILER=clang-cl with Ninja), or with MinGW. Programs that
# use the library, built and installed on its own, may be built with any C
# compiler, cl.exe included.
if (CMAKE_C_COMPILER_ID STREQUAL "MSVC" OR CMAKE_CXX_COMPILER_ID STREQUAL "MSVC")
  message(FATAL_ERROR "pffft is not built with Microsoft's compiler (cl.exe): use clang-cl "
                      "(Visual Studio: -T ClangCL; Ninja: -DCMAKE_C_COMPILER=clang-cl -DCMAKE_CXX_COMPILER=clang-cl) "
                      "or MinGW. Programs that use pffft, built and installed on its own, may be built with cl.exe.")
endif()

include(GNUInstallDirs)

# detect if pffft is the top-level project or built as a dependency
if(CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)
  set(PFFFT_IS_TOPLEVEL ON)
else()
  set(PFFFT_IS_TOPLEVEL OFF)
endif()

# smaller library size?
option(PFFFT_USE_TYPE_FLOAT  "activate single precision 'float'?" ON)
option(PFFFT_USE_TYPE_DOUBLE "activate 'double' precision float?" ON)

# architecture/optimization options
option(PFFFT_USE_SIMD        "use SIMD (SSE/AVX/NEON/ALTIVEC) CPU features? - " ON)
option(PFFFT_USE_SCALAR_VECT "use 4-element vector scalar operations (if no other SIMD)" ON)
option(PFFFT_USE_HELIUM "use the experimental, unbenchmarked Arm Helium (MVE) backend on Armv8.1-M?" OFF)
option(PFFFT_USE_WASM_RELAXED_SIMD "use WebAssembly Relaxed SIMD for higher performance? requires a browser/runtime with Relaxed SIMD support" OFF)
option(PFFFT_DISABLE_PREFETCH "x86: leave the prefetching code out of the build (pffft turns the prefetches off at run time where they do not pay, see README)" OFF)
option(PFFFT_DISABLE_WIDE "x86-64: single precision keeps its passes at 128 bits where the compiler targets AVX2 and FMA (no 256-bit kernels, see README), and neither precision has eight lanes; 64-bit RISC-V: no eight lanes" OFF)
option(PFFFT_DISABLE_SHORT_TRANSFORMS "leave the functions for the shortest transforms out of the build? The library is smaller then, but these transforms are slower (see README)" OFF)
option(PFFFT_DISABLE_LONG_TRANSFORMS "leave out the code that helps only transforms whose data do not fit in the L1 cache? The library is smaller then. All lengths still work, but these transforms are slower (see README)" OFF)
option(PFFFT_ALL_KERNELS "keep the kernels that pffft chooses on no CPU in this build? The library is larger then. benchmarks/tune.py needs them to measure a new CPU (see docs/tuning.md)" OFF)
# A project that includes pffft may set this as an ordinary variable too. Without
# the policy CMP0126, set(... CACHE) would delete that variable.
if (NOT DEFINED PFFFT_LENGTHS)
  set(PFFFT_LENGTHS "" CACHE STRING "the only lengths that the library can transform, for example real:256,1024;complex:512. The library is smaller then. Empty: all lengths (see docs/tuning.md)")
endif()

# what to install?
option(INSTALL_PFFFT      "install pffft to CMAKE_INSTALL_PREFIX?" ON)
option(INSTALL_PFDSP      "install pfdsp to CMAKE_INSTALL_PREFIX?" OFF)
option(INSTALL_PFFASTCONV "install pffastconv to CMAKE_INSTALL_PREFIX?" OFF)

# test options
option(PFFFT_USE_BENCH_FFTW   "use FFTW3 from FFTW3_ROOT (see benchmarks/build_fftw.py) in fft benchmark?" OFF)
option(PFFFT_USE_BENCH_GREEN  "use Green FFT in fft benchmark? - if exists in subdir" ON)
option(PFFFT_USE_BENCH_KISS   "use KissFFT in fft benchmark? - if exists in subdir" ON)
option(PFFFT_USE_BENCH_POCKET "use PocketFFT in fft benchmark? - if exists in subdir" ON)
option(PFFFT_USE_BENCH_OOURA  "use Ooura's FFT in fft benchmark? - if exists in subdir" ON)
option(PFFFT_USE_BENCH_MKL    "use Intel MKL in fft benchmark? needs to be installed" OFF)
option(PFFFT_USE_FFTPACK      "compile and use FFTPACK in fft benchmark & validation?" ON)
if (APPLE)
  option(PFFFT_USE_BENCH_VDSP "use vDSP of Apple's Accelerate framework in fft benchmark?" ON)
endif()

option(PFFFT_USE_DEBUG_ASAN  "use the address sanitizer (gcc, clang)?" OFF)

option(PFFFT_DISABLE_LINK_WITH_M "Disables linking with m library to build with clangCL from MSVC" OFF)

# build control options (default to ON for top-level builds, OFF for subdirectory/FetchContent)
option(PFFFT_BUILD_TESTS      "Build pffft tests?" ${PFFFT_IS_TOPLEVEL})
option(PFFFT_BUILD_BENCHMARKS "Build pffft benchmarks?" ${PFFFT_IS_TOPLEVEL})
option(PFFFT_BUILD_EXAMPLES   "Build pffft examples?" ${PFFFT_IS_TOPLEVEL})

set(CMAKE_C_STANDARD 99)
set(CMAKE_C_EXTENSIONS OFF)

# C++: the standard of the caller or the compiler's default; the libraries
# and programs that need one ask for it (cxx_std_17, CXX_STANDARD 11)
set(CMAKE_CXX_EXTENSIONS OFF)

# root source directory (for subdirectory CMakeLists.txt to reference source files)
set(PFFFT_SOURCE_DIR ${CMAKE_CURRENT_SOURCE_DIR})

# populate what to install
set(INSTALL_TARGETS "")
set(INSTALL_HEADERS "")


if ( (NOT PFFFT_USE_TYPE_FLOAT) AND (NOT PFFFT_USE_TYPE_DOUBLE) )
  message(FATAL_ERROR "activate at least one of PFFFT_USE_TYPE_FLOAT or PFFFT_USE_TYPE_DOUBLE")
endif()

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake/")
include(cmake/target_optimizations.cmake)
include(cmake/compiler_warnings.cmake)
include(cmake/simd_backend_probe.cmake)
include(cmake/simd_dispatch.cmake)
include(cmake/staged_objects.cmake)
include(cmake/kernel_cxx.cmake)
include(cmake/named_lengths.cmake)
find_package(PAPI)


if (PFFFT_USE_DEBUG_ASAN AND NOT MSVC)
  # the compiler driver links its own runtime: libasan for gcc, the
  # compiler-rt one for clang and AppleClang, which have no -lasan
  set(ASANLIB "-fsanitize=address")
else()
  # clang-cl needs /fsanitize=address only when compiling
  set(ASANLIB "")
endif()

message(STATUS "INFO: CMAKE_C_COMPILER_ID is ${CMAKE_C_COMPILER_ID}")
message(STATUS "INFO: CMAKE_CXX_COMPILER_ID is ${CMAKE_CXX_COMPILER_ID}")
if (WIN32)
  message(STATUS "INFO: detected WIN32")
else()
  message(STATUS "INFO: NOT WIN32")
endif()
if (MINGW)
  message(STATUS "INFO: detected MINGW with compiler ${CMAKE_C_COMPILER_ID}")
else()
  message(STATUS "INFO: NOT MINGW")
endif()


########################################################################
# select the release build type by default to get optimization flags
########################################################################
if(NOT CMAKE_BUILD_TYPE)
   set(CMAKE_BUILD_TYPE "Release")
   message(STATUS "Build type not specified: defaulting to release.")
endif(NOT CMAKE_BUILD_TYPE)

if ( MSVC )
  # clang-cl
  add_definitions("/D_CRT_SECURE_NO_WARNINGS")

  set(MSVC_DISABLED_WARNINGS_LIST
      "C4996"
  )
endif()

# The math library is only required on Unix
if(NOT WIN32 AND NOT APPLE)
  find_library(MATH_LIBRARY m)
  if(MATH_LIBRARY)
    if(PFFFT_DISABLE_LINK_WITH_M)
      set(MATHLIB "")
      message(STATUS "INFO: will not link math lib m as it is disabled")
    else()
      message(STATUS "INFO: detected Unix and found library: ${CMAKE_C_COMPILER_ID} will link math lib m")
      set(MATHLIB ${MATH_LIBRARY})
    endif()
  else()
    set(MATHLIB "")
    message(WARNING "Could not find math lib m")
  endif()
else()
  set(MATHLIB "")
  message(STATUS "INFO: will not link math lib m, no need for this target")
endif()

set(STDCXXLIB "")
if (MINGW)
  set(STDCXXLIB "stdc++")
endif()


set( SIMD_FLOAT_HDRS ${PFFFT_SOURCE_DIR}/src/simd/pf_f32.h ${PFFFT_SOURCE_DIR}/src/simd/pf_backend.h ${PFFFT_SOURCE_DIR}/src/simd/pf_ops.h ${PFFFT_SOURCE_DIR}/src/simd/pf_ops_settings.h ${PFFFT_SOURCE_DIR}/src/simd/pf_sse1_f32.h ${PFFFT_SOURCE_DIR}/src/simd/pf_avx_f32.h ${PFFFT_SOURCE_DIR}/src/simd/pf_altivec_f32.h ${PFFFT_SOURCE_DIR}/src/simd/pf_neon_f32.h ${PFFFT_SOURCE_DIR}/src/simd/pf_wasm_f32.h ${PFFFT_SOURCE_DIR}/src/simd/pf_rvv_f32.h ${PFFFT_SOURCE_DIR}/src/simd/pf_rvv_impl.h ${PFFFT_SOURCE_DIR}/src/simd/pf_helium_f32.h ${PFFFT_SOURCE_DIR}/src/simd/pf_scalar_f32.h ${PFFFT_SOURCE_DIR}/src/simd/pf_scalar_impl.h ${PFFFT_SOURCE_DIR}/src/simd/pf_may_alias.h )
set( SIMD_DOUBLE_HDRS ${PFFFT_SOURCE_DIR}/src/simd/pf_f64.h ${PFFFT_SOURCE_DIR}/src/simd/pf_backend.h ${PFFFT_SOURCE_DIR}/src/simd/pf_ops.h ${PFFFT_SOURCE_DIR}/src/simd/pf_ops_settings.h ${PFFFT_SOURCE_DIR}/src/simd/pf_avx_f64.h ${PFFFT_SOURCE_DIR}/src/simd/pf_avx512_f64.h ${PFFFT_SOURCE_DIR}/src/simd/pf_sse2_f64.h ${PFFFT_SOURCE_DIR}/src/simd/pf_neon_f64.h ${PFFFT_SOURCE_DIR}/src/simd/pf_wasm_f64.h ${PFFFT_SOURCE_DIR}/src/simd/pf_rvv_f64.h ${PFFFT_SOURCE_DIR}/src/simd/pf_rvv_impl.h ${PFFFT_SOURCE_DIR}/src/simd/pf_scalar_f64.h ${PFFFT_SOURCE_DIR}/src/simd/pf_scalar_impl.h ${PFFFT_SOURCE_DIR}/src/simd/pf_may_alias.h )

# the public functions that deal with the SIMD variants: a source per precision, so
# that a static link takes only the precision that the program uses
set( PUBLIC_SOURCES )
if (PFFFT_USE_TYPE_FLOAT)
  set( FLOAT_SOURCES src/pffft_f32.cpp src/selftest/selftest_f32.cpp include/pffft/pffft.h ${SIMD_FLOAT_HDRS} )
  list(APPEND PUBLIC_SOURCES src/dispatch/pffft_dispatch_f32.c)
  if (INSTALL_PFFFT)
    set(INSTALL_HEADERS ${INSTALL_HEADERS} include/pffft/pffft.h)
  endif()
else()
  set( FLOAT_SOURCES  )
endif()


if (PFFFT_USE_TYPE_DOUBLE)
  set( DOUBLE_SOURCES src/pffft_f64.cpp src/selftest/selftest_f64.cpp include/pffft/pffft_double.h ${SIMD_DOUBLE_HDRS} )
  list(APPEND PUBLIC_SOURCES src/dispatch/pffft_dispatch_f64.c)
  if (INSTALL_PFFFT)
    set(INSTALL_HEADERS ${INSTALL_HEADERS} include/pffft/pffft_double.h)
  endif()
else()
  set( DOUBLE_SOURCES )
endif()

if (INSTALL_PFFFT)
  set(INSTALL_HEADERS ${INSTALL_HEADERS} include/pffft/pffft_types.h)
endif()

######################################################

# The settings the libraries PFFFT, PFDSP and PFFASTCONV share, in two calls
# around each library's own, which keeps the order of their definitions and
# options. pffft_library_begin(<target> <C|CXX>): the output name (the
# target's name in lower case), _USE_MATH_DEFINES, the compiler's warnings
# and the address sanitizer.
function(pffft_library_begin target lang)
  string(TOLOWER "${target}" _name)
  set_target_properties(${target} PROPERTIES OUTPUT_NAME "${_name}")
  target_compile_definitions(${target} PRIVATE _USE_MATH_DEFINES)
  if (lang STREQUAL "CXX")
    target_activate_cxx_compiler_warnings(${target})
  else()
    target_activate_c_compiler_warnings(${target})
  endif()
  if (PFFFT_USE_DEBUG_ASAN)
    target_compile_options(${target} PRIVATE "-fsanitize=address")
  endif()
endfunction()

# pffft_library_end(<target> <static define> [LINK <libraries>...]
#                   [PRIVATE_INCLUDES <dirs>...]): the libraries it links
# (LINK, then ASan's and the math library), the include directories (the
# public include/, then PRIVATE_INCLUDES), hidden symbols (in C and C++
# sources alike: PFFFT's kernels are C++), and the definition that tells
# the headers of a static library.
function(pffft_library_end target static_define)
  cmake_parse_arguments(_lib "" "" "LINK;PRIVATE_INCLUDES" ${ARGN})
  target_link_libraries( ${target} ${_lib_LINK} ${ASANLIB} ${MATHLIB} )
  target_include_directories(${target}
    PUBLIC
      $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
      $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
    PRIVATE
      ${_lib_PRIVATE_INCLUDES}
  )
  set_target_properties(${target} PROPERTIES
    C_VISIBILITY_PRESET hidden
    CXX_VISIBILITY_PRESET hidden
    VISIBILITY_INLINES_HIDDEN ON
  )
  if(NOT BUILD_SHARED_LIBS)
    target_compile_definitions(${target} PUBLIC ${static_define})
  endif()
endfunction()

# a build that dispatches at run time (cmake/simd_dispatch.cmake) compiles
# pffft_f32.cpp and pffft_f64.cpp each followed by its precision's SIMD variants
# (src/variants/), and the public functions of the self-tests last
# (selftest_dispatch_f32.c, selftest_dispatch_f64.c). The self-test of each
# copy (src/selftest/selftest_f32.cpp and the like) comes right after the copy. It is a source
# of its own, so that a static link takes it only if the program calls it
pffft_simd_dispatch_sources(PFFFT_DISPATCH_FRONT PFFFT_DISPATCH_BACK)
# (CMake before 3.14 refuses REMOVE_ITEM on an empty list)
if (PFFFT_DISPATCH_FRONT AND FLOAT_SOURCES)
  list(REMOVE_ITEM FLOAT_SOURCES src/pffft_f32.cpp src/selftest/selftest_f32.cpp)
endif()
if (PFFFT_DISPATCH_FRONT AND DOUBLE_SOURCES)
  list(REMOVE_ITEM DOUBLE_SOURCES src/pffft_f64.cpp src/selftest/selftest_f64.cpp)
endif()
# the CPU feature detection: pf_cpu_features.h and the file per architecture
# that it includes (listed for IDEs)
set(PF_CPU_FEATURES_HEADERS src/cpu_features/pf_cpu_features.h src/cpu_features/x86.h src/cpu_features/arm32.h
    src/cpu_features/rv64.h src/cpu_features/ppc.h)
# The private object library PFFFT_objects compiles the sources, and PFFFT
# takes its objects, so that programs link the library without the C++
# runtime (cmake/staged_objects.cmake). The kernels (the .cpp sources) are
# C++17 (cmake/kernel_cxx.cmake); the others are C. The kernels come first: the
# speed of short transforms depends on their place (docs/code-layout.md).
set(PFFFT_OBJECT_SOURCES ${PFFFT_DISPATCH_FRONT} ${FLOAT_SOURCES} ${DOUBLE_SOURCES}
    src/pffft_common.c ${PUBLIC_SOURCES} ${PFFFT_DISPATCH_BACK})
set(PFFFT_HEADERS ${PFFFT_OBJECT_SOURCES})
list(FILTER PFFFT_OBJECT_SOURCES INCLUDE REGEX "[.](c|cpp)$")
list(FILTER PFFFT_HEADERS EXCLUDE REGEX "[.](c|cpp)$")
pffft_staged_objects(PFFFT_STAGED_OBJECTS PFFFT_objects ${PFFFT_OBJECT_SOURCES})
# the headers of the implementation, and those of the self-test
set(PFFFT_FFT_HEADERS
  src/fft/short_lengths.hpp
  src/fft/sizes.hpp
  src/fft/math_constants.hpp
  src/fft/direction.hpp
  src/fft/named_lengths.hpp
  src/fft/passes/pass_policy.hpp
  src/fft/passes/butterflies.hpp
  src/fft/passes/radix.hpp
  src/fft/chosen_kernels.hpp
  src/fft/layout.hpp
  src/fft/passes/radix_complex_2_to_5.hpp
  src/fft/passes/radix_complex_8_6.hpp
  src/fft/passes/radix_real_2_3.hpp
  src/fft/passes/radix_real_4.hpp
  src/fft/passes/radix_real_5_8_6.hpp
  src/fft/steps/pair_access.hpp
  src/fft/steps/cplx_block.hpp
  src/fft/steps/cplx_block4.hpp
  src/fft/steps/cplx_block8.hpp
  src/fft/split_top.hpp
  src/fft/factors.hpp
  src/fft/named_radices.hpp
  src/fft/twiddles.hpp
  src/fft/passes/passes.hpp
  src/fft/split.hpp
  src/fft/aligned_memory.hpp
  src/fft/setup.hpp
  src/fft/steps/reorder.hpp
  src/fft/steps/steps_complex.hpp
  src/fft/steps/steps_real.hpp
  src/fft/steps/steps_real4.hpp
  src/fft/steps/steps_real8.hpp
  src/fft/transform.hpp
  src/fft/short_transform.hpp
  src/fft/convolution.hpp
  src/fft/api.hpp
  src/selftest/selftest_ops.hpp
  src/selftest/selftest_simd.hpp)
add_library(PFFFT ${PFFFT_STAGED_OBJECTS} ${PFFFT_HEADERS} src/dispatch/pffft_dispatch.h src/dispatch/pffft_dispatch_impl.h src/dispatch/pffft_dispatch_variant.hpp src/pffft_config.h src/pffft_setup_head.h src/pffft_names.h ${PF_CPU_FEATURES_HEADERS} src/pffft_tuning.h src/pf_concat.h src/pf_stack_array.hpp src/pffft_priv_impl.hpp ${PFFFT_FFT_HEADERS} include/pffft/pffft_types.h include/pffft/pffft.hpp )
add_library(PFFFT::PFFFT ALIAS PFFFT)
if (PFFFT_STAGE)
  add_library(PFFFT_objects OBJECT ${PFFFT_OBJECT_SOURCES})
  # pffft_stage_objects() below gives the object library the compile options of
  # PFFFT, which contain the directory's. If the object library also had the
  # directory's options of its own, those would come first, and CMake drops an
  # option that repeats. A -march of the directory would then stand before that
  # of TARGET_C_ARCH=auto and no longer win.
  set_property(TARGET PFFFT_objects PROPERTY COMPILE_OPTIONS "")
endif()
pffft_library_begin(PFFFT C)
if (PFFFT_USE_SCALAR_VECT)
  target_compile_definitions(PFFFT PRIVATE PFFFT_SCALVEC_ENABLED=1)
endif()
# TARGET_C_ARCH sets the -march of the kernels too, which are C++: auto
# rejects one for C++ as much as one for C
set_target_properties(PFFFT PROPERTIES PFFFT_ARCH_ALSO_CXX ON)
target_set_c_arch_flags(PFFFT)
# GCC's RISC-V vector code fuses multiplies and adds into FMAs even without
# floating-point contraction (the default with -std=c99), and not alike in
# every function (gcc 14 and 15): an ordered transform would then differ in
# its last bits from pffft_transform followed by pffft_zreorder. With
# contraction, GCC fuses them in the source, the same way everywhere.
if (CMAKE_C_COMPILER_ID STREQUAL "GNU" AND CMAKE_SYSTEM_PROCESSOR MATCHES "riscv64")
  target_compile_options(PFFFT PRIVATE "-ffp-contract=fast")
endif()
if (NOT PFFFT_USE_SIMD)
  target_compile_definitions(PFFFT PRIVATE PFFFT_SIMD_DISABLE=1)
endif()
if (PFFFT_DISABLE_PREFETCH)
  target_compile_definitions(PFFFT PRIVATE PFFFT_DISABLE_PREFETCH=1)
endif()
if (PFFFT_DISABLE_WIDE)
  target_compile_definitions(PFFFT PRIVATE PFFFT_DISABLE_WIDE=1)
endif()
if (PFFFT_DISABLE_SHORT_TRANSFORMS)
  target_compile_definitions(PFFFT PRIVATE PFFFT_DISABLE_SHORT_TRANSFORMS=1)
endif()
if (PFFFT_DISABLE_LONG_TRANSFORMS)
  target_compile_definitions(PFFFT PRIVATE PFFFT_DISABLE_LONG_TRANSFORMS=1)
endif()
if (PFFFT_ALL_KERNELS)
  target_compile_definitions(PFFFT PRIVATE PFFFT_ALL_KERNELS=1)
endif()
if (NOT "${PFFFT_LENGTHS}" STREQUAL "")
  pffft_named_lengths(_definitions "${PFFFT_LENGTHS}")
  target_compile_definitions(PFFFT PRIVATE ${_definitions})
  string(REPLACE ";" ", " _definitions "${_definitions}")
  message(STATUS "INFO: PFFFT has only the transforms of PFFFT_LENGTHS (${_definitions})")
endif()
pffft_simd_dispatch_apply(PFFFT)
pffft_report_simd_backend(PFFFT)
pffft_simd_dispatch_report()
pffft_library_end(PFFFT PFFFT_STATIC_DEFINE
  PRIVATE_INCLUDES ${CMAKE_CURRENT_SOURCE_DIR}/src ${CMAKE_CURRENT_SOURCE_DIR}/include/pffft)
if (PFFFT_STAGE)
  # The options of the kernels come last: a parent project may have -fexceptions
  # for all its C++ sources. The library is linked as C, without the C++ runtime.
  pffft_stage_objects(PFFFT PFFFT_objects)
  pffft_kernel_cxx(PFFFT_objects)
else()
  pffft_kernel_cxx(PFFFT)
  # the two precisions define the same names: one object for each source
  set_target_properties(PFFFT PROPERTIES LINKER_LANGUAGE C UNITY_BUILD OFF)
endif()
if (INSTALL_PFFFT)
  set(INSTALL_TARGETS ${INSTALL_TARGETS} PFFFT)
  set(INSTALL_HEADERS ${INSTALL_HEADERS} include/pffft/pffft.hpp)
endif()

######################################################

if (PFFFT_USE_TYPE_FLOAT)
  # the SIMD variants (src/dsp/pfdsp_dispatch.h) after the functions, which
  # keep their place in the library: those of a build that dispatches at
  # run time (cmake/simd_dispatch.cmake), then the dispatcher
  pfdsp_simd_dispatch_sources(PFDSP_DISPATCH_SOURCES)
  add_library(PFDSP src/dsp/pf_mixer.cpp include/pffft/pf_mixer.h include/pffft/pf_cplx.h src/dsp/pf_carrier.cpp include/pffft/pf_carrier.h src/dsp/pf_cic.cpp include/pffft/pf_cic.h
              ${PFDSP_DISPATCH_SOURCES}
              src/dsp/pfdsp_dispatch.cpp src/dsp/pfdsp_dispatch_mixer.cpp src/dsp/pfdsp_dispatch_carrier.cpp
              src/dsp/pfdsp_dispatch.h src/dsp/pfdsp_dispatch_mixer.h src/dsp/pfdsp_dispatch_carrier.h src/dsp/pfdsp_dispatch_names.h ${PF_CPU_FEATURES_HEADERS} include/pffft/pfdsp.h )
  set_property(TARGET PFDSP PROPERTY CXX_STANDARD 11)
  set_property(TARGET PFDSP PROPERTY CXX_STANDARD_REQUIRED ON)
  pffft_library_begin(PFDSP CXX)
  if (PFFFT_USE_SIMD)
      target_set_cxx_arch_flags(PFDSP)
  else()
      target_compile_definitions(PFDSP PRIVATE PFFFT_SIMD_DISABLE=1)
  endif()
  # Without this, sqrtf() may set errno. Then GCC computes the four square roots of a vector one by
  # one on RISC-V, each with a branch to the library's function. Nothing here reads errno.
  if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_SYSTEM_PROCESSOR MATCHES "riscv64")
    target_compile_options(PFDSP PRIVATE $<$<COMPILE_LANGUAGE:CXX>:-fno-math-errno>)
  endif()
  pfdsp_simd_dispatch_apply(PFDSP)
  pfdsp_simd_dispatch_report()
  pffft_library_end(PFDSP PFDSP_STATIC_DEFINE
    PRIVATE_INCLUDES ${CMAKE_CURRENT_SOURCE_DIR}/src ${CMAKE_CURRENT_SOURCE_DIR}/include/pffft)
  if (INSTALL_PFDSP)
      set(INSTALL_TARGETS ${INSTALL_TARGETS} PFDSP)
      set(INSTALL_HEADERS ${INSTALL_HEADERS} include/pffft/pf_mixer.h include/pffft/pf_cplx.h include/pffft/pf_carrier.h include/pffft/pf_cic.h include/pffft/pfdsp.h)
  endif()
endif()

######################################################

if (PFFFT_USE_TYPE_FLOAT)
  # only 'float' supported in PFFASTCONV
  add_library(PFFASTCONV src/pffastconv.c include/pffft/pffastconv.h include/pffft/pffft.h )
  pffft_library_begin(PFFASTCONV C)
  pffft_library_end(PFFASTCONV PFFASTCONV_STATIC_DEFINE
    LINK PFFFT PRIVATE_INCLUDES ${CMAKE_CURRENT_SOURCE_DIR}/include/pffft)
  if (INSTALL_PFFASTCONV)
    # a project that includes pffft may install PFFFT with rules of its own
    if (NOT INSTALL_PFFFT AND PFFFT_IS_TOPLEVEL)
      message(FATAL_ERROR "INSTALL_PFFASTCONV=ON needs INSTALL_PFFFT=ON: libpffastconv uses libpffft, "
                          "and pffastconv.h includes pffft.h")
    endif()
    set(INSTALL_TARGETS ${INSTALL_TARGETS} PFFASTCONV)
    set(INSTALL_HEADERS ${INSTALL_HEADERS} include/pffft/pffastconv.h)
  endif()
endif()


######################################################

if (INSTALL_TARGETS)
  install( TARGETS ${INSTALL_TARGETS}
    EXPORT pffft-targets
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    # a DLL is a RUNTIME artifact; CMake fills in a default destination for
    # it only when neither ARCHIVE nor RUNTIME is given
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
  )
  install( FILES  ${INSTALL_HEADERS}  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/pffft)
  # the text of the licenses that the SPDX lines name
  install( FILES  LICENSE.txt  DESTINATION ${CMAKE_INSTALL_DATADIR}/licenses/pffft)

  # If ${INSTALL_TARGETS} is empty, then the export "pffft-targets" will
  # not exist and the following command will fail so we must make it conditional
  install(EXPORT pffft-targets
    FILE pffft-targets.cmake
    NAMESPACE PFFFT::
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/pffft
  )

  include(CMakePackageConfigHelpers)

  configure_package_config_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/pffft-config.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/pffft-config.cmake"
    INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/pffft
  )

  write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/pffft-config-version.cmake"
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMajorVersion
  )

  install(FILES
    "${CMAKE_CURRENT_BINARY_DIR}/pffft-config.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/pffft-config-version.cmake"
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/pffft
  )
  if (PFFFT_IS_TOPLEVEL AND NOT TARGET uninstall)
    add_custom_target(uninstall
        "${CMAKE_COMMAND}" -P "${CMAKE_SOURCE_DIR}/uninstall.cmake"
    )
  endif()
endif()

######################################################

if (PFFFT_IS_TOPLEVEL AND (PFFFT_BUILD_TESTS OR PFFFT_BUILD_BENCHMARKS))
  enable_testing()
endif()

if (PFFFT_BUILD_TESTS)
  add_subdirectory(tests)
endif()

if (PFFFT_BUILD_BENCHMARKS)
  add_subdirectory(benchmarks)
endif()

if (PFFFT_BUILD_EXAMPLES)
  add_subdirectory(examples)
endif()
