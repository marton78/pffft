# A consumer of pffft (check_consumers.cmake): a project of C alone, or of
# C and C++ with -DCONSUMER_MIXED=ON; pffft found as an installed package
# (find_package, CMAKE_PREFIX_PATH), or built in the tree with
# -DCONSUMER_PFFFT_SOURCE=<pffft's source directory> (add_subdirectory).
# -DCONSUMER_UNIVERSAL=ON (macOS) builds the program and pffft for two
# architectures, which it sets on the targets after add_subdirectory.
cmake_minimum_required(VERSION 3.10)
set(_langs C)
if (CONSUMER_MIXED)
  list(APPEND _langs CXX)
endif()
project(pffft_consumer LANGUAGES ${_langs})

if (CONSUMER_PFFFT_SOURCE)
  set(PFFFT_BUILD_TESTS OFF CACHE BOOL "")
  set(PFFFT_BUILD_BENCHMARKS OFF CACHE BOOL "")
  set(PFFFT_BUILD_EXAMPLES OFF CACHE BOOL "")
  # an option as an ordinary variable: it must count in a new build directory
  set(PFFFT_DISABLE_PREFETCH ON)
  # many projects have this option for all their C++ sources. The library must
  # still link as C, without the C++ runtime
  if (NOT MSVC)
    add_compile_options("$<$<COMPILE_LANGUAGE:CXX>:-fexceptions>")
  endif()
  add_subdirectory("${CONSUMER_PFFFT_SOURCE}" pffft)
  get_target_property(_defs PFFFT COMPILE_DEFINITIONS)
  if (NOT CMAKE_VERSION VERSION_LESS 3.13 AND NOT "PFFFT_DISABLE_PREFETCH=1" IN_LIST _defs)
    message(FATAL_ERROR "pffft ignores the option PFFFT_DISABLE_PREFETCH, set as an ordinary variable")
  endif()
  set(_pffft PFFFT)
  set(_pffastconv PFFASTCONV)
else()
  find_package(pffft CONFIG REQUIRED)
  set(_pffft PFFFT::PFFFT)
  set(_pffastconv PFFFT::PFFASTCONV)
endif()

add_executable(consumer consumer.c)
set_target_properties(consumer PROPERTIES C_STANDARD 99 C_STANDARD_REQUIRED ON C_EXTENSIONS OFF)
target_link_libraries(consumer ${_pffastconv} ${_pffft})
if (NOT WIN32)
  target_link_libraries(consumer m)
endif()
if (CONSUMER_UNIVERSAL)
  set_target_properties(consumer ${_pffastconv} ${_pffft} PROPERTIES OSX_ARCHITECTURES "arm64;x86_64")
endif()
