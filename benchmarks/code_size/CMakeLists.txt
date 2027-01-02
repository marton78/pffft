# The programs and libraries whose sizes code_size.py compares. One build
# directory has either one build of pffft, or all the other libraries:
#
#   CODE_SIZE_PFFFT=<dir>   the source tree of a version of pffft. Its options
#                           (TARGET_C_ARCH, ...) work as usual.
#   CODE_SIZE_PFFFT=        the other libraries, and the program without an FFT
#   FFTW3_ROOT=<dir>        FFTW as build_fftw.py installs it; empty: no FFTW
#   CODE_SIZE_PRECISIONS    f32 or f32;f64
#   CODE_SIZE_KINDS         the kinds of programs: real, complex, both
#
# Each library gives the programs bin/<library>-<real|complex|both>-<precision>,
# and a static library in lib/.
cmake_minimum_required(VERSION 3.13)
project(PFFFT_CODE_SIZE C CXX)

set(CODE_SIZE_PFFFT "" CACHE PATH "source tree of pffft; empty: the other libraries")
set(FFTW3_ROOT "" CACHE PATH "FFTW3 install prefix, made by benchmarks/build_fftw.py; empty: no FFTW")
set(CODE_SIZE_PRECISIONS "f32;f64" CACHE STRING "f32 or f32;f64")
set(CODE_SIZE_KINDS "real;complex;both" CACHE STRING "the kinds of programs")

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/lib")
get_filename_component(repo "${CMAKE_CURRENT_SOURCE_DIR}/../.." ABSOLUTE)

# What the linker removes: every function and every object that nothing uses.
# For that, each of them needs a section of its own.
if (MSVC)
  add_compile_options(/Gy /Gw)
  # .bss and .xdata stay out of the sections with data, so that code_size.py can tell them apart
  add_link_options(/OPT:REF /OPT:NOICF /MERGE:.bss=.bss /MERGE:.xdata=.xdata)
  add_compile_definitions(_USE_MATH_DEFINES _CRT_SECURE_NO_WARNINGS)
else()
  add_compile_options(-ffunction-sections -fdata-sections)
  if (APPLE)
    add_link_options(-Wl,-dead_strip)
  else()
    add_link_options(-Wl,--gc-sections)
  endif()
endif()

if (NOT WIN32 AND NOT APPLE)
  set(math m)
endif()

# the compiler, for the table of results
set(compiler "${CMAKE_C_COMPILER_ID} ${CMAKE_C_COMPILER_VERSION}")
if (EMSCRIPTEN)
  set(compiler "Emscripten ${EMSCRIPTEN_VERSION} (${compiler})")
elseif (ANDROID)
  set(compiler "NDK ${ANDROID_NDK_REVISION} (${compiler})")
endif()
file(WRITE "${CMAKE_BINARY_DIR}/compiler.txt" "${compiler}\n")

# code_size_programs(<library> <precision> [<link library>])
function(code_size_programs lib prec)
  string(TOUPPER "${lib}" LIB)
  foreach (kind ${CODE_SIZE_KINDS})
    set(program ${lib}-${kind}-${prec})
    add_executable(${program} ${repo}/benchmarks/code_size/main.c ${repo}/benchmarks/code_size/fft.c)
    target_compile_definitions(${program} PRIVATE FFT_LIB_${LIB})
    if (NOT kind STREQUAL "complex")
      target_compile_definitions(${program} PRIVATE FFT_REAL)
    endif()
    if (NOT kind STREQUAL "real")
      target_compile_definitions(${program} PRIVATE FFT_COMPLEX)
    endif()
    if (prec STREQUAL "f64")
      target_compile_definitions(${program} PRIVATE FFT_F64)
    endif()
    target_link_libraries(${program} PRIVATE ${ARGN} ${math})
    set_target_properties(${program} PROPERTIES LINKER_LANGUAGE C)
  endforeach()
endfunction()

# code_size_library(<library> <precision> <include directory> <source>...)
function(code_size_library lib prec include)
  add_library(${lib}-${prec} STATIC ${ARGN})
  target_include_directories(${lib}-${prec} PUBLIC ${include})
  target_compile_options(${lib}-${prec} PRIVATE -w)
  code_size_programs(${lib} ${prec} ${lib}-${prec})
endfunction()

if (CODE_SIZE_PFFFT)
  add_subdirectory("${CODE_SIZE_PFFFT}" pffft EXCLUDE_FROM_ALL)
  foreach (prec ${CODE_SIZE_PRECISIONS})
    code_size_programs(pffft ${prec} PFFFT)
  endforeach()
  # prints the SIMD instructions of this build, for both precisions
  add_executable(pffft-simd ${repo}/benchmarks/code_size/simd.c)
  target_link_libraries(pffft-simd PRIVATE PFFFT ${math})
  set_target_properties(pffft-simd PROPERTIES LINKER_LANGUAGE C)
  if ("f64" IN_LIST CODE_SIZE_PRECISIONS)
    target_compile_definitions(pffft-simd PRIVATE FFT_F64)
  endif()
  return()
endif()

foreach (prec ${CODE_SIZE_PRECISIONS})
  code_size_programs(none ${prec})

  code_size_library(fftpack ${prec} ${repo}/benchmarks ${repo}/benchmarks/fftpack.c)
  code_size_library(ooura ${prec} ${repo}/ooura/include ${repo}/ooura/fftsg.c)
  if (prec STREQUAL "f32")
    target_compile_definitions(ooura-f32 PUBLIC OOURA_SINGLE_PREC)
    code_size_library(pocketfft f32 ${repo}/pocketfft ${repo}/pocketfft/pocketfft_single.c)
    # KISS FFT and Green FFT: single precision, as in bench_fft
    code_size_library(kissfft f32 "${repo}/kissfft;${repo}/kissfft/tools"
                      ${repo}/kissfft/kiss_fft.c ${repo}/kissfft/tools/kiss_fftr.c)
    if (NOT WIN32)  # Green FFT crashes there
      code_size_library(green f32 ${repo}/greenffts/src ${repo}/greenffts/src/fftlib.c ${repo}/greenffts/src/fftext.c
                        ${repo}/greenffts/src/matlib.c ${repo}/greenffts/src/dxpose.c ${repo}/greenffts/src/fft2d.c)
    endif()
  else()
    target_compile_definitions(fftpack-f64 PUBLIC FFTPACK_DOUBLE_PRECISION)
    code_size_library(pocketfft f64 ${repo}/pocketfft ${repo}/pocketfft/pocketfft_double.c)
  endif()

  if (FFTW3_ROOT)
    if (prec STREQUAL "f32")
      set(name fftw3f)
    else()
      set(name fftw3)
    endif()
    # no find_library(): a cross build looks in its sysroot only
    file(GLOB archive "${FFTW3_ROOT}/lib/lib${name}.a" "${FFTW3_ROOT}/lib/${name}.lib")
    if (archive)
      add_library(fftw-${prec} INTERFACE)
      target_include_directories(fftw-${prec} INTERFACE "${FFTW3_ROOT}/include")
      target_link_libraries(fftw-${prec} INTERFACE "${archive}" ${math})
      code_size_programs(fftw ${prec} fftw-${prec})
    endif()
  endif()
endforeach()
