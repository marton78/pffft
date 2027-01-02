# pffft's kernels as C++17 behind its C interface.
#
# pffft_kernel_cxx(<object target>): compiles the kernel sources of
# <object target> (the .cpp sources; pffft_common.c and the sources
# *pffft_dispatch*.c are C) as C++17, with these flags:
#   - no exceptions and no RTTI: the library links no C++ runtime;
#   - GCC: floating-point contraction within one expression only
#     (-ffp-contract=on), what Clang and clang-cl do by default: GCC's C++
#     default contracts across statements too (fast), which lets an inlined
#     copy of a function round otherwise than another, and the transform in
#     place then gives other bits than out of place. GCC 14 and later fuse
#     a*b+c written in one expression, so its bits are Clang's; earlier GCC
#     takes on as off. Not for RISC-V, where CMakeLists.txt asks for
#     -ffp-contract=fast;
#   - -fno-wrapv for targets with the MSVC ABI, where the compiler has it;
#   - -Werror=align-mismatch where the compiler has it (Clang);
#   - GCC with -mstrict-align: -U__ARM_FEATURE_UNALIGNED
#     (pffft_strict_align_options below);
#   - GCC for 64-bit Windows: -Og in Debug builds, and the option
#     -muse-unaligned-vector-move for the assembler (pffft_gcc_win64 below).
# The SIMD backend and variants follow the kernels' compiler and flags
# (CMAKE_CXX_FLAGS; TARGET_C_ARCH and TARGET_C_EXTRA set pffft's C and C++
# code alike); the C sources take CMAKE_C_FLAGS. The C
# compiler must be the same compiler, and the machine options of
# CMAKE_C_FLAGS those of CMAKE_CXX_FLAGS (a warning says where they are
# not).

include(CheckCXXCompilerFlag)

function(_pffft_check_same_compilers)
  if (NOT CMAKE_C_COMPILER_ID STREQUAL CMAKE_CXX_COMPILER_ID)
    message(FATAL_ERROR "pffft compiles its kernels with the C++ compiler, with the flags the C compiler was "
                        "checked for: the C compiler (${CMAKE_C_COMPILER_ID}) and the C++ compiler "
                        "(${CMAKE_CXX_COMPILER_ID}) must be the same compiler")
  endif()
  if (NOT "${CMAKE_C_COMPILER_FRONTEND_VARIANT}" STREQUAL "${CMAKE_CXX_COMPILER_FRONTEND_VARIANT}")
    message(FATAL_ERROR "pffft: the C compiler (${CMAKE_C_COMPILER_FRONTEND_VARIANT} frontend) and the C++ "
                        "compiler (${CMAKE_CXX_COMPILER_FRONTEND_VARIANT} frontend) must be the same compiler")
  endif()
  if (NOT CMAKE_C_COMPILER_VERSION VERSION_EQUAL CMAKE_CXX_COMPILER_VERSION)
    message(WARNING "pffft: the C compiler is ${CMAKE_C_COMPILER_ID} ${CMAKE_C_COMPILER_VERSION}, the C++ compiler "
                    "${CMAKE_CXX_COMPILER_VERSION}: the kernels are compiled with the C++ one, with the flags "
                    "checked with the C one")
  endif()
endfunction()

# the machine options (-m..., /arch:...) of CMAKE_<lang>_FLAGS and of each
# configuration's
function(_pffft_machine_options lang out_var)
  set(_flags "${CMAKE_${lang}_FLAGS}")
  foreach (_cfg IN LISTS CMAKE_BUILD_TYPE CMAKE_CONFIGURATION_TYPES)
    string(TOUPPER "${_cfg}" _cfg)
    string(APPEND _flags " ${CMAKE_${lang}_FLAGS_${_cfg}}")
  endforeach()
  separate_arguments(_flags)
  set(_m "")
  foreach (_f IN LISTS _flags)
    if (_f MATCHES "^(-m|[/-]arch:)")
      list(APPEND _m "${_f}")
    endif()
  endforeach()
  set(${out_var} "${_m}" PARENT_SCOPE)
endfunction()

function(_pffft_check_machine_options)
  _pffft_machine_options(C _c)
  _pffft_machine_options(CXX _cxx)
  if (NOT "${_c}" STREQUAL "${_cxx}")
    string(REPLACE ";" " " _c "${_c}")
    string(REPLACE ";" " " _cxx "${_cxx}")
    message(WARNING "pffft: its kernels are C++ and take CMAKE_CXX_FLAGS, whose machine options ('${_cxx}') "
                    "choose its SIMD backend and variants; its C sources (pffft_common.c, pffft_dispatch_f32.c, ...) "
                    "take CMAKE_C_FLAGS, whose machine options ('${_c}') differ: the library then needs what "
                    "both enable. Give both the same.")
  endif()
endfunction()

# pffft_strict_align_options(<out_var>): the option that tells the sources of
# a build with -mstrict-align, or nothing. The float vectors of NEON on 64-bit
# Arm are aligned to 16 bytes in such a build, to 4 in others
# (src/simd/pf_neon_f32.h). The sources see the difference by the macro
# __ARM_FEATURE_UNALIGNED: Clang defines it only without -mstrict-align, but
# GCC always. The option is found in CMAKE_CXX_FLAGS, in the flags of the
# configurations and in add_compile_options(), also of a parent project.
function(pffft_strict_align_options out_var)
  _pffft_machine_options(CXX _m)
  get_directory_property(_dir_options COMPILE_OPTIONS)
  list(APPEND _m ${_dir_options})
  if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND "-mstrict-align" IN_LIST _m)
    set(${out_var} -U__ARM_FEATURE_UNALIGNED PARENT_SCOPE)
  else()
    set(${out_var} "" PARENT_SCOPE)
  endif()
endfunction()

# pffft_gcc_win64(<out_var>): true if the C++ compiler is GCC for 64-bit Windows.
# At -O0, this compiler stops with an internal error on a value of 32 or 64
# bytes whose type asks for a smaller alignment (seen with GCC 11 to 16 and
# -mavx2):
#   typedef float M __attribute__((vector_size(32)));
#   typedef M V __attribute__((aligned(16)));
#   void f(const V* a, V* b) { V c = *a; *b = c + c; }
# The AVX and AVX-512 backends have such types, so that a transform accepts
# arrays that are aligned to 16 bytes. With -Og, the error does not occur.
#
# This compiler has a second problem, with every -O option. The stack is
# aligned to 16 bytes only. The compiler puts copies of vectors of 32 or 64
# bytes there, and uses vmovaps for some of them, which needs an aligned
# address. The program then crashes or not, depending on the caller. With
# -muse-unaligned-vector-move, the assembler makes vmovups from vmovaps. Both
# take the same time on aligned data. binutils 2.38 and later have the option.
function(pffft_gcc_win64 out_var)
  if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND (WIN32 OR CYGWIN) AND CMAKE_SIZEOF_VOID_P EQUAL 8)
    set(${out_var} TRUE PARENT_SCOPE)
  else()
    set(${out_var} FALSE PARENT_SCOPE)
  endif()
endfunction()

function(pffft_kernel_cxx target)
  _pffft_check_same_compilers()
  _pffft_check_machine_options()
  pffft_kernel_cxx_flags(${target})
endfunction()

# pffft_kernel_cxx_flags(<target>): the standard and the flags above, for
# the C++ sources of <target> (also tests that compile the kernels
# themselves)
function(pffft_kernel_cxx_flags target)
  target_compile_features(${target} PRIVATE cxx_std_17)

  set(_opts "")
  if (CMAKE_CXX_COMPILER_FRONTEND_VARIANT STREQUAL "MSVC")
    list(APPEND _opts /GR- /EHs-c-)
  else()
    list(APPEND _opts -fno-exceptions -fno-rtti)
  endif()
  # Since version 23, Clang passes -fwrapv for targets with the MSVC ABI, as
  # clang-cl and as clang++. Signed integers then wrap, so the compiler cannot
  # widen the int indices of the kernels to 64 bits, and computes more
  # addresses. No kernel relies on wrapping.
  if (CMAKE_CXX_SIMULATE_ID STREQUAL "MSVC")
    check_cxx_compiler_flag(-fno-wrapv PFFFT_CXX_HAS_NO_WRAPV)
    if (PFFFT_CXX_HAS_NO_WRAPV)
      list(APPEND _opts -fno-wrapv)
    endif()
  endif()
  if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND NOT CMAKE_SYSTEM_PROCESSOR MATCHES "riscv64")
    list(APPEND _opts -ffp-contract=on)
  endif()
  if (CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    check_cxx_compiler_flag(-Werror=align-mismatch PFFFT_CXX_HAS_ALIGN_MISMATCH)
    if (PFFFT_CXX_HAS_ALIGN_MISMATCH)
      list(APPEND _opts -Werror=align-mismatch)
    endif()
  endif()
  pffft_strict_align_options(_strict)
  list(APPEND _opts ${_strict})
  string(REPLACE ";" "$<SEMICOLON>" _opts "${_opts}")
  target_compile_options(${target} PRIVATE "$<$<COMPILE_LANGUAGE:CXX>:${_opts}>")
  pffft_gcc_win64(_gcc_win64)
  if (_gcc_win64)
    target_compile_options(${target} PRIVATE "$<$<AND:$<COMPILE_LANGUAGE:CXX>,$<CONFIG:Debug>>:-Og>")
    check_cxx_compiler_flag(-Wa,-muse-unaligned-vector-move PFFFT_CXX_HAS_UNALIGNED_VECTOR_MOVE)
    if (PFFFT_CXX_HAS_UNALIGNED_VECTOR_MOVE)
      target_compile_options(${target} PRIVATE "$<$<COMPILE_LANGUAGE:CXX>:-Wa,-muse-unaligned-vector-move>")
    endif()
  endif()
endfunction()
