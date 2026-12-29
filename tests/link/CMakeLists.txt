# Link checks of the C libraries (pffft, pffastconv), each with a fixture
# that it must fail on:
#
# * check_variant_comdat_pffft: the objects of pffft's SIMD variants
#   define nothing that the linker may take in place of another object's
#   copy (no weak or COMDAT code, no name that another object defines
#   too). Fixtures: a function template that the baseline and the variant both
#   instantiate, in a library of either member order; a function that both
#   define.
# * check_runtime_refs: no reference to the C++ runtime, nothing outside
#   the C runtime's allowlist of the platform. Fixtures: a library with an
#   object that calls operator new, on macOS also for two architectures.
# * check_no_self_test: a program that links the static library and does not call
#   the self-test of the SIMD operations does not contain it. Fixture: the same
#   program with calls of the self-test.
# * check_one_precision_float and _double: a program that links the static
#   library and uses one precision does not contain the transforms of the other.
#   Fixture: a program that uses both.
# * check_exports_pffft (a shared library, ELF or Mach-O): the library
#   exports every function that the public headers of its precisions declare
#   with PFFFT_EXPORT, and the self-tests of the SIMD macros, and nothing
#   else. Fixture: a shared library that exports a name its header does not
#   declare, as it is built without the hidden visibility preset, and lacks
#   a function that the header declares.
# * check_lto_odr_pffft (GCC, link-time optimisation): the library's
#   objects (every variant, both precisions) link with -Werror=odr
#   -Werror=lto-type-mismatch in either order, with a program in C and
#   (check_lto_odr_pffft_cxx) one in C++ through pffft.hpp. Fixtures: two
#   definitions of the setup (C++), and a union declared differently (C).
#
# The other symbol checks read static libraries of machine code: not with
# link-time optimisation (the scripts skip then), not shared libraries.

if (EMSCRIPTEN)
  return()  # WebAssembly objects: not checked here
endif()

# --- the tools and the object format
set(_link_format ELF)
set(_link_platform linux)
set(_link_nm "${CMAKE_NM}")
set(_link_objdump "${CMAKE_OBJDUMP}")
if (WIN32 OR CYGWIN)
  set(_link_format COFF)
  set(_link_platform windows)
  if (MSVC OR NOT _link_nm OR NOT _link_objdump)
    # clang-cl: the LLVM tools next to it, or those of Visual Studio
    get_filename_component(_cc_dir "${CMAKE_C_COMPILER}" DIRECTORY)
    set(_llvm_hints "${_cc_dir}" "${_cc_dir}/../../../../../Llvm/x64/bin" "$ENV{VCINSTALLDIR}Tools/Llvm/x64/bin"
                    "${_cc_dir}/../../../../../Llvm/ARM64/bin" "$ENV{VCINSTALLDIR}Tools/Llvm/ARM64/bin")
    find_program(PFFFT_LLVM_NM NAMES llvm-nm HINTS ${_llvm_hints})
    find_program(PFFFT_LLVM_OBJDUMP NAMES llvm-objdump HINTS ${_llvm_hints})
    set(_link_nm "${PFFFT_LLVM_NM}")
    set(_link_objdump "${PFFFT_LLVM_OBJDUMP}")
  endif()
elseif (APPLE)
  set(_link_format MACHO)
  set(_link_platform apple)
elseif (ANDROID)
  set(_link_platform android)
elseif (CMAKE_SYSTEM_NAME STREQUAL "Generic")
  set(_link_platform newlib)
elseif (NOT CMAKE_SYSTEM_NAME STREQUAL "Linux")
  set(_link_platform other)
endif()

# without link-time optimisation and without the address sanitizer (which
# adds COMDATs and runtime references of its own)
get_target_property(_link_ipo PFFFT INTERPROCEDURAL_OPTIMIZATION)
set(_link_lto FALSE)
if (CMAKE_INTERPROCEDURAL_OPTIMIZATION OR _link_ipo
    OR "${CMAKE_C_FLAGS} ${CMAKE_C_FLAGS_RELEASE} ${PFFFT_KERNEL_FLAGS}" MATCHES "-flto|/GL")
  set(_link_lto TRUE)
endif()
# objects for link-time optimisation: the nm of the compiler, which reads
# them (gcc-nm with GCC's plugin, llvm-nm), as CMake takes its ar
if (_link_lto AND CMAKE_C_COMPILER_AR MATCHES "(gcc-ar|llvm-ar)[^/\\]*$")
  string(REGEX REPLACE "gcc-ar([^/\\]*)$" "gcc-nm\\1" _lto_nm "${CMAKE_C_COMPILER_AR}")
  string(REGEX REPLACE "llvm-ar([^/\\]*)$" "llvm-nm\\1" _lto_nm "${_lto_nm}")
  if (EXISTS "${_lto_nm}")
    set(_link_nm "${_lto_nm}")
  endif()
endif()
set(_link_asan FALSE)
if (PFFFT_USE_DEBUG_ASAN OR "${CMAKE_C_FLAGS} ${PFFFT_KERNEL_FLAGS}" MATCHES "sanitize=")
  set(_link_asan TRUE)
endif()

set(_comdat_tool "${_link_nm}")
if (_link_format STREQUAL "COFF")
  set(_comdat_tool "${_link_objdump}")
endif()
set(_comdat_script "${CMAKE_CURRENT_SOURCE_DIR}/../check_variant_comdat.cmake")

# fixture libraries: static, of machine code, whatever the build
# (not merged by a unity build: the fixtures define names twice on purpose)
function(pffft_link_fixture name)
  add_library(${name} STATIC ${ARGN})
  set_target_properties(${name} PROPERTIES INTERPROCEDURAL_OPTIMIZATION OFF UNITY_BUILD OFF)
endfunction()

# --- variant objects: no weak, COMDAT or duplicate definition; also in a
# debug build, which keeps out of line every inline function it calls
if (PFFFT_DISPATCH_IDS AND NOT BUILD_SHARED_LIBS AND NOT _link_lto AND NOT _link_asan)
  set(_members "")
  foreach (_p f32 f64)
    string(TOUPPER "${_p}" _P)
    foreach (_id IN LISTS PFFFT_DISPATCH_IDS_${_P})
      list(APPEND _members ${_id}_${_p} selftest_${_id}_${_p})
    endforeach()
  endforeach()
  string(REPLACE ";" "|" _ids "${PFFFT_DISPATCH_IDS}")
  string(REPLACE ";" "," _members "${_members}")
  add_test(NAME check_variant_comdat_pffft
    COMMAND ${CMAKE_COMMAND} "-DTOOL=${_comdat_tool}" -DFORMAT=${_link_format} "-DLIB=$<TARGET_FILE:PFFFT>"
            "-DMEMBERS=${_members}" "-DPREFIX=pffftd?_(${_ids})_" -P "${_comdat_script}")
  set_tests_properties(check_variant_comdat_pffft PROPERTIES SKIP_REGULAR_EXPRESSION "SKIPPED:")
endif()

# the fixtures of the check, in every build it can read (one with weak or
# COMDAT code fails in a debug build as much as in an optimised one)
if (NOT _link_asan)
  # a template that both objects instantiate, in either member order
  pffft_link_fixture(pffft_fixture_isa_ab fixture_isa_baseline.cpp fixture_isa_variant.cpp)
  pffft_link_fixture(pffft_fixture_isa_ba fixture_isa_variant.cpp fixture_isa_baseline.cpp)
  # a function that both objects define
  pffft_link_fixture(pffft_fixture_dup fixture_dup_baseline.c fixture_dup_variant.c)
  foreach (_order ab ba)
    add_test(NAME check_variant_comdat_fixture_template_${_order}
      COMMAND ${CMAKE_COMMAND} "-DTOOL=${_comdat_tool}" -DFORMAT=${_link_format}
              "-DLIB=$<TARGET_FILE:pffft_fixture_isa_${_order}>" -DMEMBERS=fixture_isa_variant
              -DPREFIX=pffft_fixture_variant_ -P "${_comdat_script}")
    set_tests_properties(check_variant_comdat_fixture_template_${_order} PROPERTIES
      SKIP_REGULAR_EXPRESSION "SKIPPED:"
      PASS_REGULAR_EXPRESSION
      "weak, COMDAT or duplicate definitions in the variant's objects:.*fixture_isa_variant:.*( [WwVvu] | weak |COMDAT selection)")
  endforeach()
  if (NOT _link_format STREQUAL "COFF")
    add_test(NAME check_variant_comdat_fixture_duplicate
      COMMAND ${CMAKE_COMMAND} "-DTOOL=${_comdat_tool}" -DFORMAT=${_link_format}
              "-DLIB=$<TARGET_FILE:pffft_fixture_dup>" -DMEMBERS=fixture_dup_variant
              -DPREFIX=pffft_fixture_variant_ -P "${_comdat_script}")
    set_tests_properties(check_variant_comdat_fixture_duplicate PROPERTIES
      SKIP_REGULAR_EXPRESSION "SKIPPED:"
      PASS_REGULAR_EXPRESSION "_?pffft_fixture_variant_twice: defined in fixture_dup_variant")
  endif()
endif()

# --- no C++ runtime in the C libraries
if (NOT BUILD_SHARED_LIBS AND NOT _link_asan)
  set(_runtime_libs "$<TARGET_FILE:PFFFT>")
  if (TARGET PFFASTCONV)
    string(APPEND _runtime_libs ",$<TARGET_FILE:PFFASTCONV>")
  endif()
  set(_runtime_args "-DNM=${_link_nm}" "-DOBJDUMP=${_link_objdump}" -DFORMAT=${_link_format}
                    -DPLATFORM=${_link_platform})
  set(_runtime_script "${CMAKE_CURRENT_SOURCE_DIR}/../check_runtime_refs.cmake")
  add_test(NAME check_runtime_refs
    COMMAND ${CMAKE_COMMAND} ${_runtime_args} "-DLIBS=${_runtime_libs}" -P "${_runtime_script}")
  set_tests_properties(check_runtime_refs PROPERTIES SKIP_REGULAR_EXPRESSION "SKIPPED:")

  pffft_link_fixture(pffft_fixture_cxx_runtime fixture_c_object.c fixture_cxx_runtime.cpp)
  add_test(NAME check_runtime_refs_fixture
    COMMAND ${CMAKE_COMMAND} ${_runtime_args} "-DLIBS=$<TARGET_FILE:pffft_fixture_cxx_runtime>"
            -P "${_runtime_script}")
  set_tests_properties(check_runtime_refs_fixture PROPERTIES
    SKIP_REGULAR_EXPRESSION "SKIPPED:"
    PASS_REGULAR_EXPRESSION "C\\+\\+ runtime \\(new or delete\\)")
  # the same library for two architectures: the check must fail for each,
  # though nm reads the host's alone (not with machine options in the flags,
  # which one of the two would refuse)
  _pffft_machine_options(C _link_machine_c)
  _pffft_machine_options(CXX _link_machine_cxx)
  if (CMAKE_SYSTEM_NAME STREQUAL "Darwin" AND NOT _link_machine_c AND NOT _link_machine_cxx
      AND NOT "${CMAKE_C_FLAGS} ${CMAKE_CXX_FLAGS}" MATCHES "(^| )-(arch|-?target)")
    pffft_link_fixture(pffft_fixture_cxx_universal fixture_c_object.c fixture_cxx_runtime.cpp)
    set_target_properties(pffft_fixture_cxx_universal PROPERTIES OSX_ARCHITECTURES "arm64;x86_64")
    add_test(NAME check_runtime_refs_fixture_universal
      COMMAND ${CMAKE_COMMAND} ${_runtime_args} "-DLIBS=$<TARGET_FILE:pffft_fixture_cxx_universal>"
              -P "${_runtime_script}")
    set_tests_properties(check_runtime_refs_fixture_universal PROPERTIES
      PASS_REGULAR_EXPRESSION "\\(new or delete\\).*\\(new or delete\\).*failed for [^ ]+ and ")
  endif()
endif()

# --- the self-test only in the programs that call it. The check reads the
# program, whatever its format is. Not for WebAssembly (above), and not with
# link-time optimisation, which can remove the message that the check looks for.
if (NOT BUILD_SHARED_LIBS AND NOT _link_lto)
  foreach (_t pffft_static_program pffft_static_program_self_test)
    add_executable(${_t} static_program.c)
    pffft_test_precisions(${_t})
    target_link_libraries(${_t} PFFFT ${ASANLIB} ${MATHLIB})
    add_test(NAME ${_t} COMMAND ${_t})
  endforeach()
  target_compile_definitions(pffft_static_program_self_test PRIVATE CALL_SELF_TEST)
  set(_no_self_test_script "${CMAKE_CURRENT_SOURCE_DIR}/../check_no_self_test.cmake")
  add_test(NAME check_no_self_test
    COMMAND ${CMAKE_COMMAND} "-DPROGRAM=$<TARGET_FILE:pffft_static_program>" -P "${_no_self_test_script}")
  add_test(NAME check_no_self_test_fixture
    COMMAND ${CMAKE_COMMAND} "-DPROGRAM=$<TARGET_FILE:pffft_static_program_self_test>" -P "${_no_self_test_script}")
  # (CMake wraps the message: where depends on the length of the path)
  set_tests_properties(check_no_self_test_fixture PROPERTIES
    PASS_REGULAR_EXPRESSION "contains[ \r\n]+the[ \r\n]+self-test")

  # one precision only in the programs that use one: link-time optimisation could
  # hide an object that should not be there. The check looks for names. A program of
  # clang-cl has none: there the linker writes a map file, and the check reads that
  # (/map in lower case: CMake makes /MAP a setting of the project, which Visual
  # Studio does not pass on to lld-link). With /opt:noref the linker keeps unused
  # functions: without it the map would not show that an object brought them in
  if (PFFFT_USE_TYPE_FLOAT AND PFFFT_USE_TYPE_DOUBLE)
    set(_map "")
    if (MSVC)
      set(_map ".map")
      target_link_options(pffft_static_program PRIVATE "/map:$<TARGET_FILE:pffft_static_program>.map" /opt:noref)
    endif()
    set(_one_precision_script "${CMAKE_CURRENT_SOURCE_DIR}/../check_one_precision.cmake")
    foreach (_p float double)
      string(TOUPPER "${_p}" _P)
      set(_t pffft_static_program_${_p})
      add_executable(${_t} static_program.c)
      target_compile_definitions(${_t} PRIVATE PFFFT_ENABLE_${_P})
      target_link_libraries(${_t} PFFFT ${ASANLIB} ${MATHLIB})
      if (MSVC)
        target_link_options(${_t} PRIVATE "/map:$<TARGET_FILE:${_t}>.map" /opt:noref)
      endif()
      add_test(NAME ${_t} COMMAND ${_t})
      add_test(NAME check_one_precision_${_p}
        COMMAND ${CMAKE_COMMAND} "-DPROGRAM=$<TARGET_FILE:${_t}>${_map}" -DPRECISION=${_p} -P "${_one_precision_script}")
      add_test(NAME check_one_precision_fixture_${_p}
        COMMAND ${CMAKE_COMMAND} "-DPROGRAM=$<TARGET_FILE:pffft_static_program>${_map}" -DPRECISION=${_p}
                -P "${_one_precision_script}")
      set_tests_properties(check_one_precision_${_p} check_one_precision_fixture_${_p} PROPERTIES
        SKIP_REGULAR_EXPRESSION "SKIPPED:")
      set_tests_properties(check_one_precision_fixture_${_p} PROPERTIES
        PASS_REGULAR_EXPRESSION "contains[ \r\n]+the[ \r\n]+transforms[ \r\n]+for")
    endforeach()
  endif()
endif()

# --- a shared library exports what the public headers declare, no more, no less
get_property(_link_shared GLOBAL PROPERTY TARGET_SUPPORTS_SHARED_LIBS)
if (_link_shared AND _link_format MATCHES "^(ELF|MACHO)$" AND NOT _link_asan)
  set(_exports_script "${CMAKE_CURRENT_SOURCE_DIR}/../check_exports.cmake")
  if (BUILD_SHARED_LIBS)
    set(_inc "${PFFFT_SOURCE_DIR}/include/pffft")
    set(_exports_headers "${_inc}/pffft_types.h")
    set(_exports_other "")
    set(_exports_also "")
    foreach (_p FLOAT DOUBLE)
      if (_p STREQUAL "FLOAT")
        set(_h pffft.h)
        set(_v validate_pffft)
      else()
        set(_h pffft_double.h)
        set(_v validate_pffftd)
      endif()
      if (PFFFT_USE_TYPE_${_p})
        string(APPEND _exports_headers ",${_inc}/${_h}")
        string(APPEND _exports_also ",${_v}_simd,${_v}_simd_ex,${_v}_simd_variant_ex")
      else()
        set(_exports_other "${_inc}/${_h}")
      endif()
    endforeach()
    add_test(NAME check_exports_pffft
      COMMAND ${CMAKE_COMMAND} "-DNM=${CMAKE_NM}" -DFORMAT=${_link_format} "-DLIB=$<TARGET_FILE:PFFFT>"
              -DMACRO=PFFFT_EXPORT "-DHEADERS=${_exports_headers}" "-DOTHER_HEADERS=${_exports_other}"
              "-DALSO=${_exports_also}" -P "${_exports_script}")
    set_tests_properties(check_exports_pffft PROPERTIES SKIP_REGULAR_EXPRESSION "SKIPPED:")
  endif()
  add_library(pffft_fixture_exports SHARED fixture_exports.c)
  set_target_properties(pffft_fixture_exports PROPERTIES INTERPROCEDURAL_OPTIMIZATION OFF UNITY_BUILD OFF
                        C_VISIBILITY_PRESET default)
  add_test(NAME check_exports_fixture
    COMMAND ${CMAKE_COMMAND} "-DNM=${CMAKE_NM}" -DFORMAT=${_link_format}
            "-DLIB=$<TARGET_FILE:pffft_fixture_exports>" -DMACRO=FIXTURE_EXPORT
            "-DHEADERS=${CMAKE_CURRENT_SOURCE_DIR}/fixture_exports.h" -P "${_exports_script}")
  set_tests_properties(check_exports_fixture PROPERTIES
    SKIP_REGULAR_EXPRESSION "SKIPPED:"
    PASS_REGULAR_EXPRESSION "FIXTURE_EXPORT:[ \n]+pffft_fixture_undeclared[ \n]+functions that[ \n].*[ \n]pffft_fixture_missing")
endif()

# --- GCC: -Werror=odr -Werror=lto-type-mismatch in both object orders
if (CMAKE_C_COMPILER_ID STREQUAL "GNU" AND NOT _link_asan)
  set(_lto_script "${CMAKE_CURRENT_SOURCE_DIR}/../check_lto_link.cmake")
  # the flags and libraries that CMake links a program with
  string(TOUPPER "${CMAKE_BUILD_TYPE}" _cfg)
  set(_lto_link_flags "${CMAKE_EXE_LINKER_FLAGS}")
  if (_cfg)
    string(APPEND _lto_link_flags " ${CMAKE_EXE_LINKER_FLAGS_${_cfg}}")
  endif()
  if (CMAKE_SYSROOT)
    string(APPEND _lto_link_flags " --sysroot=${CMAKE_SYSROOT}")
  endif()
  set(_lto_args "-DCC=${CMAKE_C_COMPILER}" "-DAR=${CMAKE_AR}" "-DFLAGS=${CMAKE_C_FLAGS} ${_lto_link_flags}"
                "-DSTDLIBS=${CMAKE_C_STANDARD_LIBRARIES}")
  # the library's own objects, where it is built for link-time optimisation
  if (_link_ipo OR CMAKE_INTERPROCEDURAL_OPTIMIZATION)
    add_library(pffft_lto_main OBJECT lto_main.c)
    set_target_properties(pffft_lto_main PROPERTIES INTERPROCEDURAL_OPTIMIZATION ON)
    target_include_directories(pffft_lto_main PRIVATE ${PFFFT_SOURCE_DIR}/include/pffft)
    pffft_test_precisions(pffft_lto_main)
    get_target_property(_pffft_type PFFFT TYPE)
    if (_pffft_type STREQUAL "STATIC_LIBRARY")
      target_compile_definitions(pffft_lto_main PRIVATE PFFFT_STATIC_DEFINE)
    endif()
    set(_archives "$<TARGET_FILE:PFFFT>")
    if (TARGET PFFASTCONV)
      get_target_property(_conv_type PFFASTCONV TYPE)
      if (_conv_type STREQUAL "STATIC_LIBRARY")
        string(APPEND _archives ",$<TARGET_FILE:PFFASTCONV>")
      endif()
    endif()
    # and a program in C++11, through pffft.hpp
    add_library(pffft_lto_main_cxx OBJECT lto_main_cxx.cpp)
    target_compile_features(pffft_lto_main_cxx PRIVATE cxx_std_11)
    set_target_properties(pffft_lto_main_cxx PROPERTIES INTERPROCEDURAL_OPTIMIZATION ON)
    target_include_directories(pffft_lto_main_cxx PRIVATE ${PFFFT_SOURCE_DIR}/include/pffft)
    pffft_test_precisions(pffft_lto_main_cxx)
    if (_pffft_type STREQUAL "STATIC_LIBRARY")
      target_compile_definitions(pffft_lto_main_cxx PRIVATE PFFFT_STATIC_DEFINE)
      add_test(NAME check_lto_odr_pffft
        COMMAND ${CMAKE_COMMAND} ${_lto_args} "-DWORK=${CMAKE_CURRENT_BINARY_DIR}/lto_odr_pffft"
                "-DARCHIVES=${_archives}" "-DFIRST=$<TARGET_OBJECTS:pffft_lto_main>" "-DLIBS=${MATHLIB}"
                -P "${_lto_script}")
      add_test(NAME check_lto_odr_pffft_cxx
        COMMAND ${CMAKE_COMMAND} "-DCC=${CMAKE_CXX_COMPILER}" "-DAR=${CMAKE_AR}"
                "-DFLAGS=${CMAKE_CXX_FLAGS} ${_lto_link_flags}" "-DSTDLIBS=${CMAKE_CXX_STANDARD_LIBRARIES}"
                "-DWORK=${CMAKE_CURRENT_BINARY_DIR}/lto_odr_pffft_cxx" "-DARCHIVES=${_archives}"
                "-DFIRST=$<TARGET_OBJECTS:pffft_lto_main_cxx>" "-DLIBS=${MATHLIB}" -P "${_lto_script}")
    endif()
  endif()

  # the fixtures, compiled for link-time optimisation whatever the build
  add_library(pffft_fixture_mismatch OBJECT fixture_mismatch_a.c fixture_mismatch_b.c)
  add_library(pffft_fixture_mismatch_main OBJECT fixture_mismatch_main.c)
  set(_lto_fixtures mismatch)
  if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    add_library(pffft_fixture_odr OBJECT fixture_odr_a.cpp fixture_odr_b.cpp)
    add_library(pffft_fixture_odr_main OBJECT fixture_odr_main.c)
    list(APPEND _lto_fixtures odr)
  endif()
  set(_pass_mismatch "does not match original declaration")
  set(_pass_odr "violates the C\\+\\+ One Definition Rule")
  foreach (_f IN LISTS _lto_fixtures)
    foreach (_t pffft_fixture_${_f} pffft_fixture_${_f}_main)
      target_compile_options(${_t} PRIVATE -flto)
      set_target_properties(${_t} PROPERTIES INTERPROCEDURAL_OPTIMIZATION OFF UNITY_BUILD OFF)
    endforeach()
    add_test(NAME check_lto_odr_fixture_${_f}
      COMMAND ${CMAKE_COMMAND} ${_lto_args} "-DWORK=${CMAKE_CURRENT_BINARY_DIR}/lto_odr_${_f}"
              "-DOBJECTS=$<JOIN:$<TARGET_OBJECTS:pffft_fixture_${_f}>,,>"
              "-DFIRST=$<TARGET_OBJECTS:pffft_fixture_${_f}_main>" -P "${_lto_script}")
    # both orders must fail
    set_tests_properties(check_lto_odr_fixture_${_f} PROPERTIES
      PASS_REGULAR_EXPRESSION "forward order:.*${_pass_${_f}}.*reversed order:.*${_pass_${_f}}")
  endforeach()
endif()
