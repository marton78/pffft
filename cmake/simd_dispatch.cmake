# Runtime SIMD dispatch (src/pffft_dispatch.h): one library that runs the
# best SIMD variant the CPU has.
#
# provided:
#   - option PFFFT_RUNTIME_DISPATCH
#   - function: pffft_simd_dispatch_sources(<out_var>)  before add_library(PFFFT):
#       decides whether this build dispatches and gives the sources of the
#       variants above the baseline (empty if it does not)
#   - function: pffft_simd_dispatch_apply(<target>)     after add_library(PFFFT):
#       their flags and the definitions; sets PFFFT_SIMD_VARIANT_COUNT
#   - function: pffft_simd_dispatch_report()            after the backend report
#
# A build dispatches when it chooses no target (TARGET_C_ARCH and
# TARGET_C_EXTRA none), builds x86-64 code with SIMD, and the compiler's
# flags (CMAKE_C_FLAGS included, as distributions pass them) do not enable
# x86-64-v3 already. It then compiles pffft.c and pffft_double.c twice: for
# the compiler's baseline (SSE1 for float, SSE2 for double on x86-64) and
# for x86-64-v3 (-march=x86-64-v3, MSVC and clang-cl /arch:AVX2), as
# src/pffft_variant_x86v3_f32.c and src/pffft_variant_x86v3_f64.c with flags of their own, sources
# of the PFFFT target like the others, after the baseline ones: the layout
# pad of the benchmarks (benchmarks/layout_pad.cmake) then moves every copy.
# Universal macOS builds do not dispatch: each slice builds as without.
#
# The variants above the baseline need the whole x86-64-v3 set, which
# pffft_common.c detects at run time (src/pf_cpu_features.h).

option(PFFFT_RUNTIME_DISPATCH "x86-64 builds without TARGET_C_ARCH: compile for the compiler's baseline and for x86-64-v3 too, and run the best the CPU has" ON)

include(CheckCCompilerFlag)
include(CheckCSourceCompiles)

function(pffft_simd_dispatch_sources out_var)
    set(${out_var} "" PARENT_SCOPE)
    set(PFFFT_DISPATCH_FLAG "" PARENT_SCOPE)
    set(PFFFT_DISPATCH_BASELINE_V3 FALSE PARENT_SCOPE)
    if (NOT PFFFT_RUNTIME_DISPATCH)
        set(_why "PFFFT_RUNTIME_DISPATCH=OFF")
    elseif (NOT PFFFT_USE_SIMD)
        set(_why "PFFFT_USE_SIMD=OFF")
    elseif (NOT ("${TARGET_C_ARCH}" STREQUAL "none" OR "${TARGET_C_ARCH}" STREQUAL "")
            OR NOT ("${TARGET_C_EXTRA}" STREQUAL "none" OR "${TARGET_C_EXTRA}" STREQUAL ""))
        set(_why "TARGET_C_ARCH=${TARGET_C_ARCH} TARGET_C_EXTRA=${TARGET_C_EXTRA}: the build has one target")
    elseif (PFFFT_TARGET_PROCESSOR STREQUAL "universal")
        set(_why "a universal macOS build: each slice builds as without dispatch")
    elseif (NOT (PFFFT_TARGET_PROCESSOR MATCHES "^(x86_64|x64|amd64)$" AND CMAKE_SIZEOF_VOID_P EQUAL 8))
        set(_why "no variants for ${PFFFT_TARGET_PROCESSOR}")
    elseif ("${CMAKE_GENERATOR_PLATFORM}" MATCHES "^[Aa][Rr][Mm]64[Ee][Cc]$")
        # CMake before 3.20 reports ARM64EC as x64
        set(_why "no variants for ARM64EC")
    else()
        if (CMAKE_C_COMPILER_ID STREQUAL "MSVC" OR CMAKE_C_COMPILER_FRONTEND_VARIANT STREQUAL "MSVC")
            set(_flag "/arch:AVX2")
            set(_ok TRUE)
        else()
            set(_flag "-march=x86-64-v3")
            check_c_compiler_flag(${_flag} PFFFT_HAS_MARCH_X86_64_V3)
            set(_ok ${PFFFT_HAS_MARCH_X86_64_V3})
        endif()
        # whether the flags enable x86-64-v3 already, in any configuration
        # built: CMAKE_C_FLAGS, the configuration's flags and the directory's
        # compile options (a parent project's add_compile_options()); the
        # whole set of x86-64-v3 for GCC and Clang, /arch:AVX2 for MSVC (cl)
        _pffft_active_configs(_configs)
        if (NOT _configs)
            set(_configs NONE)
        endif()
        get_directory_property(_dir_opts COMPILE_OPTIONS)
        set(_baseline_v3 FALSE)
        foreach (_cfg IN LISTS _configs)
            _pffft_eval_compile_options(C "${_cfg}" "${_dir_opts}" _applied _unevaluated)
            string(REPLACE ";" " " _applied "${_applied}")
            set(CMAKE_REQUIRED_FLAGS "${CMAKE_C_FLAGS_${_cfg}} ${_applied}")
            string(MD5 _h "${CMAKE_C_COMPILER} ${CMAKE_C_FLAGS} ${CMAKE_REQUIRED_FLAGS}")
            check_c_source_compiles("
#if defined(_MSC_VER) && !defined(__clang__)
#  if !defined(__AVX2__)
#    error not x86-64-v3
#  endif
#elif !(defined(__AVX2__) && defined(__FMA__) && defined(__BMI__) && defined(__BMI2__) && defined(__LZCNT__) && defined(__MOVBE__) && defined(__F16C__))
#  error not x86-64-v3
#endif
int main(void) { return 0; }" PFFFT_BASELINE_IS_X86V3_${_h})
            if (PFFFT_BASELINE_IS_X86V3_${_h})
                set(_baseline_v3 TRUE)
            endif()
        endforeach()
        unset(CMAKE_REQUIRED_FLAGS)
        set(PFFFT_DISPATCH_BASELINE_V3 ${_baseline_v3} PARENT_SCOPE)
        if (NOT _ok)
            set(_why "${CMAKE_C_COMPILER_ID} ${CMAKE_C_COMPILER_VERSION} does not know ${_flag}")
        elseif (_baseline_v3)
            set(_why "the compiler's flags enable x86-64-v3 already")
        else()
            set(_srcs "")
            if (PFFFT_USE_TYPE_FLOAT)
                list(APPEND _srcs src/pffft_variant_x86v3_f32.c)
            endif()
            if (PFFFT_USE_TYPE_DOUBLE)
                list(APPEND _srcs src/pffft_variant_x86v3_f64.c)
            endif()
            set(${out_var} "${_srcs}" PARENT_SCOPE)
            set(PFFFT_DISPATCH_FLAG "${_flag}" PARENT_SCOPE)
            set(_why "")
        endif()
    endif()
    set(PFFFT_DISPATCH_WHY "${_why}" PARENT_SCOPE)
endfunction()

function(pffft_simd_dispatch_apply target)
    set(PFFFT_SIMD_VARIANT_COUNT 1 PARENT_SCOPE)
    if (NOT PFFFT_DISPATCH_SOURCES)
        return()
    endif()
    # COMPILE_FLAGS, not COMPILE_OPTIONS: CMake 3.10 knows only that one
    set_property(SOURCE ${PFFFT_DISPATCH_SOURCES} APPEND_STRING PROPERTY COMPILE_FLAGS " ${PFFFT_DISPATCH_FLAG}")
    set_source_files_properties(${PFFFT_DISPATCH_SOURCES} PROPERTIES SKIP_UNITY_BUILD_INCLUSION ON)
    if (MSVC)
        # the C runtime's inline stdio functions, compiled with /arch:AVX2 in a
        # variant, could be the copy the linker keeps for every caller
        set_property(SOURCE ${PFFFT_DISPATCH_SOURCES} APPEND PROPERTY COMPILE_DEFINITIONS _NO_CRT_STDIO_INLINE)
    endif()
    target_compile_definitions(${target} PRIVATE PFFFT_DISPATCH=1 PFFFT_VARIANT_X86V3=1)
    set(PFFFT_SIMD_VARIANT_COUNT 2 PARENT_SCOPE)
endfunction()

function(pffft_simd_dispatch_report)
    if (PFFFT_DISPATCH_SOURCES)
        set(_parts "")
        if (PFFFT_USE_TYPE_FLOAT)
            list(APPEND _parts "float: ${PFFFT_SIMD_BACKEND_FLOAT} + SSE1+FMA")
        endif()
        if (PFFFT_USE_TYPE_DOUBLE)
            list(APPEND _parts "double: ${PFFFT_SIMD_BACKEND_DOUBLE} + AVX+FMA")
        endif()
        string(REPLACE ";" ", " _parts "${_parts}")
        message(STATUS "Runtime SIMD dispatch for PFFFT: ${_parts} (x86-64-v3: ${PFFFT_DISPATCH_FLAG})")
    else()
        message(STATUS "Runtime SIMD dispatch for PFFFT: off (${PFFFT_DISPATCH_WHY})")
        if (PFFFT_NO_FMA_HINT AND NOT PFFFT_DISPATCH_BASELINE_V3)
            message(STATUS "${PFFFT_NO_FMA_HINT}")
        endif()
    endif()
endfunction()
