# Runtime SIMD dispatch (src/dispatch/pffft_dispatch.h): one library that runs the
# best SIMD variant the CPU has.
#
# The variants come from the table PFFFT_SIMD_VARIANTS_FILE (default: the
# target architecture's, src/variants/x86_64.cmake, which says what a line
# holds, src/variants/armv7.cmake, src/variants/rv64.cmake or
# src/variants/ppc.cmake; a relative path is from the source directory;
# empty: no dispatch). A build dispatches when it chooses no target
# (TARGET_C_ARCH and TARGET_C_EXTRA none), builds x86-64, 32-bit Arm,
# 64-bit RISC-V or big-endian PowerPC code with SIMD (on the latter three,
# with 4xScalar, whose layout NEON's, RVV's and AltiVec's is),
# and some variant of a precision it builds is left: configure leaves out
# one that the compiler does not take with its flags (on RISC-V also one
# that GCC before 14 or Clang before 16 would compile to scalar code), and
# one whose requirements the compiler's
# own flags enable already, in some configuration built (it would be no
# better than the baseline). It checks both with a small source on
# src/cpu_features/pf_cpu_features.h (try_compile). The library then holds pffft_f32.cpp and
# pffft_f64.cpp, the baseline, each followed by the sources of the
# variants of its precision with their flags, and src/dispatch/pffft_dispatch_f32.c and
# src/dispatch/pffft_dispatch_f64.c, the public functions, after them. The self-test of each
# copy (src/selftest/selftest_f32.cpp, src/variants/selftest_<id>_f32.cpp) is a source of its
# own right after the copy, with the same flags, and src/selftest/selftest_dispatch_f32.c and
# src/selftest/selftest_dispatch_f64.c have the public functions of the self-tests.
# Universal macOS builds do not dispatch: each slice builds as without.
# pffft decides with its options (TARGET_C_ARCH, TARGET_C_EXTRA, which set
# its C and its C++ code alike) and with the compiler and flags of its
# kernels, which are C++ (CMAKE_CXX_FLAGS, those of each configuration, the
# directory's compile options for C++). _pffft_simd_dispatch_select()
# applies the same rules to pfdsp, with C++'s options (TARGET_CXX_ARCH,
# TARGET_CXX_EXTRA): its mixers and carrier generators, which PFDSP then
# compiles twice, pf_mixer.cpp and pf_carrier.cpp for the baseline,
# src/dsp/pfdsp_variant_x86v3_mixer.cpp and src/dsp/pfdsp_variant_x86v3_carrier.cpp
# for the table's x86_64_v3 (32-bit Arm: src/dsp/pfdsp_variant_armv7neon_*.cpp
# for armv7_neon). At run time pffft_common.c (pffft) and pfdsp_dispatch.cpp
# (pfdsp) detect the CPU's features (src/cpu_features/pf_cpu_features.h).
#
# provided:
#   - function: pffft_simd_dispatch_sources(<out_front> <out_back>)  before add_library(PFFFT):
#       decides whether this build dispatches; the sources that take the place of
#       pffft_f32.cpp and pffft_f64.cpp, and those that go last (both empty if it does not)
#   - function: pffft_simd_dispatch_apply(<target>)                   after add_library(PFFFT):
#       the variants' flags and definitions, and the header pffft_variants.h with
#       their list (from cmake/pffft_variants.h.in); sets PFFFT_SIMD_VARIANT_COUNT_F32,
#       _F64 (the variants of each precision, the baseline included) and
#       PFFFT_SIMD_VARIANT_COUNT (the larger). pffft_simd_dispatch_sources() sets
#       PFFFT_DISPATCH_IDS (the variants built), PFFFT_DISPATCH_IDS_F32 and _F64
#       (those of each precision built, in order)
#   - function: pffft_simd_dispatch_report()                          after the backend report
#   - functions: pfdsp_simd_dispatch_sources(<out_var>), pfdsp_simd_dispatch_apply(<target>),
#       pfdsp_simd_dispatch_report(): the same for PFDSP (src/dsp/pfdsp_dispatch.h),
#       by the rules of C++, with the table's x86_64_v3 only; apply sets
#       PFDSP_SIMD_VARIANT_COUNT

# a parent project's variable of the name wins (with CMake before 3.21, set()
# of a new cache entry would hide it)
# the table of the target's architecture, if it has one
# 32-bit Arm: arm, armhf, armv6l, armv7l, armv8l (a 32-bit system on a
# 64-bit CPU), armv7 (clang-cl), aarch64 with 4-byte pointers (a 32-bit build
# natively on a 64-bit kernel), ...
set(PFFFT_TARGET_IS_ARM32 FALSE)
if (PFFFT_TARGET_PROCESSOR MATCHES "^(arm|aarch64)" AND CMAKE_SIZEOF_VOID_P EQUAL 4)
    set(PFFFT_TARGET_IS_ARM32 TRUE)
endif()
# big-endian PowerPC, 32- and 64-bit: ppc, ppc64 (Linux), powerpc,
# powerpc64 (FreeBSD); not little-endian ppc64le, powerpc64le, which has
# AltiVec always
set(PFFFT_TARGET_IS_PPC_BE FALSE)
if (PFFFT_TARGET_PROCESSOR MATCHES "^(ppc|ppc64|powerpc|powerpc64)$")
    set(PFFFT_TARGET_IS_PPC_BE TRUE)
endif()
set(_pffft_default_table "")
if (PFFFT_TARGET_PROCESSOR MATCHES "^(x86_64|x64|amd64)$")
    set(_pffft_default_table "${PFFFT_SOURCE_DIR}/src/variants/x86_64.cmake")
elseif (PFFFT_TARGET_IS_ARM32)
    set(_pffft_default_table "${PFFFT_SOURCE_DIR}/src/variants/armv7.cmake")
elseif (PFFFT_TARGET_IS_RISCV64)
    set(_pffft_default_table "${PFFFT_SOURCE_DIR}/src/variants/rv64.cmake")
elseif (PFFFT_TARGET_IS_PPC_BE)
    set(_pffft_default_table "${PFFFT_SOURCE_DIR}/src/variants/ppc.cmake")
endif()
# the default of former versions, one table for every architecture
if ("${PFFFT_SIMD_VARIANTS_FILE}" STREQUAL "${PFFFT_SOURCE_DIR}/src/variants/variants.cmake"
    AND NOT EXISTS "${PFFFT_SIMD_VARIANTS_FILE}")
    message(STATUS "PFFFT_SIMD_VARIANTS_FILE: src/variants/variants.cmake is now one table per architecture "
                   "(src/variants/<architecture>.cmake): the default taken")
    unset(PFFFT_SIMD_VARIANTS_FILE CACHE)
endif()
if (NOT DEFINED PFFFT_SIMD_VARIANTS_FILE)
    set(PFFFT_SIMD_VARIANTS_FILE "${_pffft_default_table}" CACHE FILEPATH
        "the SIMD variants (default: the architecture's, src/variants/x86_64.cmake, armv7.cmake, rv64.cmake or ppc.cmake; empty: no runtime dispatch). Builds without TARGET_C_ARCH")
endif()
# the former list of variants: only its "no dispatch" (empty, or baseline
# alone) is still honoured
if (DEFINED PFFFT_SIMD_VARIANTS)
    message(WARNING "PFFFT_SIMD_VARIANTS is no longer read but for 'baseline' alone (no runtime dispatch): the "
                    "variants are in the file PFFFT_SIMD_VARIANTS_FILE (src/variants/<architecture>.cmake; empty: no "
                    "runtime dispatch). Remove it: cmake -U PFFFT_SIMD_VARIANTS")
endif()

# pffft_variant(<id> <precisions> <requires> <flags> [<clang_cl_flags>]):
# a line of the table (src/variants/x86_64.cmake); older tables have
# <flags> <cl.exe flags> <clang-cl flags>, still read
macro(pffft_variant id precisions requires flags)
    if (NOT "${id}" MATCHES "^[A-Za-z0-9_]+$" OR "${id}" STREQUAL "baseline" OR "${id}" IN_LIST _pffft_table)
        message(FATAL_ERROR "${PFFFT_SIMD_VARIANTS_FILE}: the SIMD variant '${id}' (an id takes letters, "
                            "digits and _, once; not baseline)")
    endif()
    if (NOT "${precisions}" MATCHES "^(f32|f64|f32,f64|f64,f32)$")
        message(FATAL_ERROR "${PFFFT_SIMD_VARIANTS_FILE}: the SIMD variant ${id}: precisions '${precisions}' "
                            "(f32, f64 or f32,f64)")
    endif()
    list(APPEND _pffft_table ${id})
    string(REPLACE "," ";" _pffft_precisions_${id} "${precisions}")
    string(REPLACE " " "" _pffft_requires_${id} "${requires}")
    set(_pffft_gcc_flags_${id} "${flags}")
    set(_pffft_rest "${ARGN}")
    list(LENGTH _pffft_rest _pffft_n)
    if (_pffft_n GREATER 2)
        message(FATAL_ERROR "${PFFFT_SIMD_VARIANTS_FILE}: the SIMD variant ${id}: more than three sets of flags")
    endif()
    set(_pffft_clang_cl_flags_${id} "")
    if (_pffft_n GREATER 0)
        list(GET _pffft_rest 0 _pffft_clang_cl_flags_${id})
    endif()
    # a table of older versions: <flags> <cl.exe flags> <clang-cl flags>,
    # where clang-cl took cl.exe's flags unless it had its own
    if (_pffft_n GREATER 1)
        list(GET _pffft_rest 1 _pffft_own)
        if (NOT "${_pffft_own}" STREQUAL "")
            set(_pffft_clang_cl_flags_${id} "${_pffft_own}")
        endif()
    endif()
endmacro()

# _pffft_variant_flags(<id> <out_var>): the flags of a variant for the C++
# compiler, which compiles the variants
function(_pffft_variant_flags id out_var)
    if (CMAKE_CXX_COMPILER_FRONTEND_VARIANT STREQUAL "MSVC")
        set(${out_var} "${_pffft_clang_cl_flags_${id}}" PARENT_SCOPE)
    else()
        set(${out_var} "${_pffft_gcc_flags_${id}}" PARENT_SCOPE)
    endif()
endfunction()

# _pffft_variant_probe(<requires> <flags> <out_var>): whether the C++
# compiler takes the flags (on top of CMAKE_CXX_FLAGS, as try_compile adds
# them, toolchain flags included) and they enable the requirements
# (pf_cpu_features.h), but those the CPU is only asked for
# (PF_CPU_RUNTIME_ONLY: AVX512-VBMI2 on x86). Cached.
function(_pffft_variant_probe requires flags out_var)
    # pf_cpu_features.h and the files per architecture that it includes
    file(GLOB _hdrs "${PFFFT_SOURCE_DIR}/src/cpu_features/*.h")
    list(SORT _hdrs)
    set(_m "")
    foreach(_f IN LISTS _hdrs)
        file(MD5 "${_f}" _fm)
        string(APPEND _m "${_fm}")
    endforeach()
    string(MD5 _h "${CMAKE_CXX_COMPILER};${CMAKE_CXX_FLAGS};${CMAKE_OSX_ARCHITECTURES};${flags};${requires};${_m}")
    if (NOT DEFINED PFFFT_VARIANT_PROBE_${_h})
        set(_dir "${CMAKE_BINARY_DIR}/CMakeFiles/pffft_variant_probe")
        file(WRITE "${_dir}/probe.cpp" "#define PF_CPU_FEATURES_NO_DETECT\n#include \"cpu_features/pf_cpu_features.h\"\n"
            "#if ((PF_CPU_COMPILED | PF_CPU_RUNTIME_ONLY) & (PFFFT_PROBE_REQUIRES)) != (PFFFT_PROBE_REQUIRES)\n#  error not enabled\n#endif\n"
            "int pffft_probe;\n")
        separate_arguments(_args NATIVE_COMMAND "${flags}")
        set(CMAKE_TRY_COMPILE_TARGET_TYPE STATIC_LIBRARY)
        try_compile(_ok "${_dir}/${_h}" "${_dir}/probe.cpp"
                    CMAKE_FLAGS "-DINCLUDE_DIRECTORIES=${PFFFT_SOURCE_DIR}/src"
                    COMPILE_DEFINITIONS "-DPFFFT_PROBE_REQUIRES=${requires}" ${_args})
        set(PFFFT_VARIANT_PROBE_${_h} ${_ok} CACHE INTERNAL "the C++ flags ${flags} enable ${requires}")
    endif()
    set(${out_var} ${PFFFT_VARIANT_PROBE_${_h}} PARENT_SCOPE)
endfunction()

# _pffft_simd_read_table(): the table (PFFFT_SIMD_VARIANTS_FILE), its ids in
# _pffft_table in the order of the file; a macro, so that the lines'
# variables land in the caller's scope
macro(_pffft_simd_read_table)
    set(_pffft_table "")
    if (PFFFT_SIMD_VARIANTS_FILE)
        # a relative path: from the source directory
        get_filename_component(_pffft_table_file "${PFFFT_SIMD_VARIANTS_FILE}" ABSOLUTE BASE_DIR "${PFFFT_SOURCE_DIR}")
        include("${_pffft_table_file}")
    endif()
endmacro()

# _pffft_simd_dispatch_select(<prefix> <ids> [<source>...]): which of the
# variants <ids> (of the table, in its order) the build compiles, by the
# rules above with the C++ compiler and its flags (CMAKE_CXX_FLAGS, those of
# each configuration, the directory's compile options), and the options of
# <prefix>: TARGET_C_ARCH and TARGET_C_EXTRA for PFFFT, TARGET_CXX_ARCH and
# TARGET_CXX_EXTRA otherwise. Each variant must have the sources (<id> in a
# name stands for its id, <prec> for each of its precisions). Call after
# _pffft_simd_read_table(). Sets in the caller's scope:
#   <prefix>_DISPATCH_IDS          the variants kept, in order (empty: no dispatch)
#   <prefix>_DISPATCH_FLAGS_<id>, <prefix>_DISPATCH_REQUIRES_<id>: of each one kept
#   <prefix>_DISPATCH_WHY          why the build does not dispatch (empty if it does)
#   <prefix>_DISPATCH_NOTES        the variants left out, and why
#   <prefix>_DISPATCH_BASELINE_V3  whether the compiler's flags enable x86_64_v3 already
function(_pffft_simd_dispatch_select prefix ids)
    if (prefix STREQUAL "PFFFT")
        set(_olang C)   # pffft's options set its C and its C++ code alike
    else()
        set(_olang CXX)
    endif()
    set(${prefix}_DISPATCH_IDS "" PARENT_SCOPE)
    set(${prefix}_DISPATCH_BASELINE_V3 FALSE PARENT_SCOPE)
    set(${prefix}_DISPATCH_NOTES "" PARENT_SCOPE)
    set(_legacy "${PFFFT_SIMD_VARIANTS}")
    if (_legacy) # CMake before 3.14 refuses REMOVE_ITEM on an empty list
        list(REMOVE_ITEM _legacy baseline)
    endif()
    set(_why "")
    if (DEFINED PFFFT_SIMD_VARIANTS AND NOT _legacy)
        set(_why "PFFFT_SIMD_VARIANTS='${PFFFT_SIMD_VARIANTS}'")
    elseif (NOT PFFFT_USE_SIMD)
        set(_why "PFFFT_USE_SIMD=OFF")
    elseif (NOT ("${TARGET_${_olang}_ARCH}" STREQUAL "none" OR "${TARGET_${_olang}_ARCH}" STREQUAL "")
            OR NOT ("${TARGET_${_olang}_EXTRA}" STREQUAL "none" OR "${TARGET_${_olang}_EXTRA}" STREQUAL ""))
        set(_why "TARGET_${_olang}_ARCH=${TARGET_${_olang}_ARCH} TARGET_${_olang}_EXTRA=${TARGET_${_olang}_EXTRA}: the build has one target")
    elseif (PFFFT_TARGET_PROCESSOR STREQUAL "universal")
        set(_why "a universal macOS build: each slice builds as without dispatch")
    elseif ((PFFFT_TARGET_IS_ARM32 OR PFFFT_TARGET_IS_RISCV64 OR PFFFT_TARGET_IS_PPC_BE) AND prefix STREQUAL "PFFFT"
            AND NOT PFFFT_USE_SCALAR_VECT)
        # pffft: plain scalar code has another layout than NEON's, RVV's and AltiVec's
        set(_why "PFFFT_USE_SCALAR_VECT=OFF: the baseline is plain scalar code")
    elseif (PFFFT_TARGET_IS_ARM32 AND NOT CMAKE_SYSTEM_NAME MATCHES "^(Linux|Android|FreeBSD)$")
        # the CPU's features come from the kernel (pf_cpu_features.h); bare
        # metal (Cortex-M, Cortex-R) has none
        set(_why "no detection of the CPU's features on ${CMAKE_SYSTEM_NAME}")
    elseif (PFFFT_TARGET_IS_ARM32)
        # 32-bit Arm: no more conditions
    elseif (PFFFT_TARGET_IS_RISCV64 AND NOT CMAKE_SYSTEM_NAME MATCHES "^(Linux|Android)$")
        # the CPU's features come from Linux's riscv_hwprobe (pf_cpu_features.h)
        set(_why "no detection of the CPU's features on ${CMAKE_SYSTEM_NAME}")
    elseif (PFFFT_TARGET_IS_RISCV64)
        # 64-bit RISC-V: no more conditions
    elseif (PFFFT_TARGET_IS_PPC_BE AND NOT CMAKE_SYSTEM_NAME MATCHES "^(Linux|FreeBSD)$")
        # the CPU's features come from the kernel's AT_HWCAP (pf_cpu_features.h)
        set(_why "no detection of the CPU's features on ${CMAKE_SYSTEM_NAME}")
    elseif (PFFFT_TARGET_IS_PPC_BE)
        # big-endian PowerPC: no more conditions
    elseif (NOT PFFFT_TARGET_PROCESSOR MATCHES "^(x86_64|x64|amd64)$")
        set(_why "no variants for ${PFFFT_TARGET_PROCESSOR}")
    elseif (NOT CMAKE_SIZEOF_VOID_P EQUAL 8)
        # an x86-64 processor named for 32-bit code, as by a toolchain file
        set(_why "no variants for 32-bit code")
    elseif ("${CMAKE_GENERATOR_PLATFORM}" MATCHES "^[Aa][Rr][Mm]64[Ee][Cc]$")
        # CMake before 3.20 reports ARM64EC as x64
        set(_why "no variants for ARM64EC")
    endif()
    if (_why)
    elseif (NOT _pffft_table)
        set(_why "PFFFT_SIMD_VARIANTS_FILE has no variant")
    elseif (NOT ids)
        set(_why "no variant of ${PFFFT_SIMD_VARIANTS_FILE} for it")
    endif()
    if (_why)
        set(${prefix}_DISPATCH_WHY "${_why}" PARENT_SCOPE)
        return()
    endif()

    # the flags of each configuration built that may enable features:
    # CMAKE_CXX_FLAGS_<config> and the directory's compile options (a
    # parent project's add_compile_options()); CMAKE_CXX_FLAGS come with
    # try_compile
    _pffft_active_configs(_configs)
    get_directory_property(_dir_opts COMPILE_OPTIONS)
    set(_cfg_flags_list "")
    foreach (_cfg IN LISTS _configs)
        _pffft_eval_compile_options(CXX "${_cfg}" "${_dir_opts}" _applied _unevaluated)
        string(REPLACE ";" " " _applied "${_applied}")
        string(STRIP "${CMAKE_CXX_FLAGS_${_cfg}} ${_applied}" _cfg_flags)
        if (_cfg_flags MATCHES "(^| )(-m|[-/]arch:|-x)")
            list(APPEND _cfg_flags_list "${_cfg_flags}")
        endif()
    endforeach()
    # each probe compiles with the flags its cache key covers, those of a
    # configuration among them, passed explicitly. try_compile() adds the
    # flags of a configuration of its own (CMAKE_TRY_COMPILE_CONFIGURATION,
    # Debug under multi-config generators), which the key does not cover: a
    # cached result would then hold for the wrong flags. So they are emptied
    # here, in this function's scope only.
    string(TOUPPER "${CMAKE_TRY_COMPILE_CONFIGURATION}" _try_cfg)
    foreach (_cfg DEBUG RELEASE RELWITHDEBINFO MINSIZEREL ${_configs} ${_try_cfg})
        set(CMAKE_CXX_FLAGS_${_cfg} "")
    endforeach()

    set(_kept "")
    set(_notes "")
    foreach (_id IN LISTS ids)
        foreach (_src IN LISTS ARGN)
            string(REPLACE "<id>" "${_id}" _src "${_src}")
            foreach (_prec IN LISTS _pffft_precisions_${_id})
                string(REPLACE "<prec>" "${_prec}" _src_p "${_src}")
                if (NOT EXISTS "${PFFFT_SOURCE_DIR}/${_src_p}")
                    message(FATAL_ERROR "the SIMD variant ${_id} (${PFFFT_SIMD_VARIANTS_FILE}) has no source ${_src_p}")
                endif()
            endforeach()
        endforeach()
        set(_req "${_pffft_requires_${_id}}")
        _pffft_variant_flags(${_id} _flags)
        if ("${_flags}" STREQUAL "")
            list(APPEND _notes "${_id}: no flags for ${CMAKE_CXX_COMPILER_ID}")
            continue()
        endif()
        # the compiler's own flags, in some configuration, enable the
        # variant's requirements: it would be no better than the baseline
        _pffft_variant_probe("${_req}" "" _covered)
        foreach (_cfg_flags IN LISTS _cfg_flags_list)
            if (NOT _covered)
                _pffft_variant_probe("${_req}" "${_cfg_flags}" _covered)
            endif()
        endforeach()
        if (_covered)
            list(APPEND _notes "${_id}: the compiler's flags enable it already")
            if (_id STREQUAL "x86_64_v3")
                set(${prefix}_DISPATCH_BASELINE_V3 TRUE PARENT_SCOPE)
            endif()
            continue()
        endif()
        # GCC before 14 and Clang before 16 turn the GCC vector types of
        # pffft's RVV backend into scalar code (cmake/simd_backend_probe.cmake):
        # no better than the baseline
        if (PFFFT_TARGET_IS_RISCV64
            AND ((CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 14)
                 OR (CMAKE_CXX_COMPILER_ID STREQUAL "Clang" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 16)))
            list(APPEND _notes "${_id}: ${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION} compiles the RVV backend to scalar code (GCC 14 and Clang 16 or later do not)")
            continue()
        endif()
        # the compiler takes the variant's flags, and they enable its
        # requirements also after those of each configuration
        _pffft_variant_probe("${_req}" "${_flags}" _ok)
        foreach (_cfg_flags IN LISTS _cfg_flags_list)
            if (_ok)
                _pffft_variant_probe("${_req}" "${_cfg_flags} ${_flags}" _ok)
            endif()
        endforeach()
        if (NOT _ok)
            list(APPEND _notes "${_id}: ${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION} does not enable ${_req} with ${_flags}")
            continue()
        endif()
        set(${prefix}_DISPATCH_FLAGS_${_id} "${_flags}" PARENT_SCOPE)
        set(${prefix}_DISPATCH_REQUIRES_${_id} "${_req}" PARENT_SCOPE)
        list(APPEND _kept ${_id})
    endforeach()
    set(${prefix}_DISPATCH_NOTES "${_notes}" PARENT_SCOPE) # the variants left out, and why
    if (NOT _kept)
        string(REPLACE ";" "; " _notes "${_notes}")
        set(${prefix}_DISPATCH_WHY "${_notes}" PARENT_SCOPE)
        set(${prefix}_DISPATCH_NOTES "" PARENT_SCOPE)
        return()
    endif()
    set(${prefix}_DISPATCH_IDS "${_kept}" PARENT_SCOPE)
    set(${prefix}_DISPATCH_WHY "" PARENT_SCOPE)
endfunction()

function(pffft_simd_dispatch_sources out_front out_back)
    set(${out_front} "" PARENT_SCOPE)
    set(${out_back} "" PARENT_SCOPE)
    _pffft_simd_read_table()
    _pffft_simd_dispatch_select(PFFFT "${_pffft_table}" src/variants/<id>_<prec>.cpp
                                src/variants/selftest_<id>_<prec>.cpp)
    # the variants of each precision built, in order
    set(_kept "")
    foreach (_p F32 F64)
        set(PFFFT_DISPATCH_IDS_${_p} "")
        if ((_p STREQUAL "F32" AND PFFFT_USE_TYPE_FLOAT) OR (_p STREQUAL "F64" AND PFFFT_USE_TYPE_DOUBLE))
            string(TOLOWER "${_p}" _lp)
            foreach (_id IN LISTS PFFFT_DISPATCH_IDS)
                if (_lp IN_LIST _pffft_precisions_${_id})
                    list(APPEND PFFFT_DISPATCH_IDS_${_p} ${_id})
                    list(APPEND _kept ${_id})
                endif()
            endforeach()
        endif()
    endforeach()
    if (PFFFT_DISPATCH_IDS AND NOT _kept)
        set(PFFFT_DISPATCH_WHY "no variant for the precisions built")
        set(PFFFT_DISPATCH_NOTES "")
    endif()
    list(REMOVE_DUPLICATES _kept)
    set(PFFFT_DISPATCH_IDS "${_kept}")
    foreach (_v IN ITEMS IDS IDS_F32 IDS_F64 WHY NOTES BASELINE_V3)
        set(PFFFT_DISPATCH_${_v} "${PFFFT_DISPATCH_${_v}}" PARENT_SCOPE)
    endforeach()
    foreach (_id IN LISTS PFFFT_DISPATCH_IDS)
        set(PFFFT_DISPATCH_FLAGS_${_id} "${PFFFT_DISPATCH_FLAGS_${_id}}" PARENT_SCOPE)
        set(PFFFT_DISPATCH_REQUIRES_${_id} "${PFFFT_DISPATCH_REQUIRES_${_id}}" PARENT_SCOPE)
    endforeach()
    if (NOT PFFFT_DISPATCH_IDS)
        return()
    endif()

    # per precision the baseline, then its variants, each with its self-test;
    # the public functions of the self-tests last
    set(_front "")
    set(_back "")
    foreach (_p f32 f64)
        if (_p STREQUAL "f32" AND PFFFT_USE_TYPE_FLOAT)
            list(APPEND _front src/pffft_f32.cpp src/selftest/selftest_f32.cpp)
            list(APPEND _back src/selftest/selftest_dispatch_f32.c)
        elseif (_p STREQUAL "f64" AND PFFFT_USE_TYPE_DOUBLE)
            list(APPEND _front src/pffft_f64.cpp src/selftest/selftest_f64.cpp)
            list(APPEND _back src/selftest/selftest_dispatch_f64.c)
        else()
            continue()
        endif()
        string(TOUPPER "${_p}" _up)
        foreach (_id IN LISTS PFFFT_DISPATCH_IDS_${_up})
            list(APPEND _front src/variants/${_id}_${_p}.cpp src/variants/selftest_${_id}_${_p}.cpp)
        endforeach()
    endforeach()
    set(${out_front} "${_front}" PARENT_SCOPE)
    set(${out_back} "${_back}" PARENT_SCOPE)
endfunction()

function(pffft_simd_dispatch_apply target)
    set(PFFFT_SIMD_VARIANT_COUNT 1 PARENT_SCOPE)
    set(PFFFT_SIMD_VARIANT_COUNT_F32 1 PARENT_SCOPE)
    set(PFFFT_SIMD_VARIANT_COUNT_F64 1 PARENT_SCOPE)
    if (NOT PFFFT_DISPATCH_IDS)
        return()
    endif()
    # a variant's sources and the self-tests include pffft_f32.cpp or pffft_f64.cpp,
    # the sources pffft_dispatch_*.c and selftest_dispatch_*.c include
    # pffft_dispatch_impl.h: unity builds must not merge them
    set(_all src/pffft_f32.cpp src/pffft_f64.cpp src/selftest/selftest_f32.cpp src/selftest/selftest_f64.cpp
             src/dispatch/pffft_dispatch_f32.c src/dispatch/pffft_dispatch_f64.c
             src/selftest/selftest_dispatch_f32.c src/selftest/selftest_dispatch_f64.c)
    # the list of the variants for the sources (src/dispatch/pffft_dispatch.h)
    foreach (_p F32 F64)
        set(_variants_${_p} "")
        foreach (_id IN LISTS PFFFT_DISPATCH_IDS_${_p})
            string(APPEND _variants_${_p} " X(${_id})")
        endforeach()
    endforeach()
    set(_variants_requires "")
    foreach (_id IN LISTS PFFFT_DISPATCH_IDS)
        string(APPEND _variants_requires "#define PFFFT_REQUIRES_${_id} (${PFFFT_DISPATCH_REQUIRES_${_id}})\n")
    endforeach()
    configure_file("${PFFFT_SOURCE_DIR}/cmake/pffft_variants.h.in"
                   "${CMAKE_CURRENT_BINARY_DIR}/pffft_variants/pffft_variants.h" @ONLY)
    target_include_directories(${target} PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/pffft_variants")
    set(_max 1)
    foreach (_p F32 F64)
        string(TOLOWER "${_p}" _lp)
        foreach (_id IN LISTS PFFFT_DISPATCH_IDS_${_p})
            # the variant and its self-test: the same flags
            set(_src src/variants/${_id}_${_lp}.cpp src/variants/selftest_${_id}_${_lp}.cpp)
            list(APPEND _all ${_src})
            # COMPILE_FLAGS, not COMPILE_OPTIONS: CMake 3.10 knows only that one
            set_property(SOURCE ${_src} APPEND_STRING PROPERTY COMPILE_FLAGS " ${PFFFT_DISPATCH_FLAGS_${_id}}")
            set_property(SOURCE ${_src} APPEND PROPERTY COMPILE_DEFINITIONS PFFFT_VARIANT_ID=${_id})
        endforeach()
        list(LENGTH PFFFT_DISPATCH_IDS_${_p} _k)
        math(EXPR _k "${_k} + 1")
        set(PFFFT_SIMD_VARIANT_COUNT_${_p} ${_k} PARENT_SCOPE)
        if (_k GREATER _max)
            set(_max ${_k})
        endif()
    endforeach()
    set_source_files_properties(${_all} PROPERTIES SKIP_UNITY_BUILD_INCLUSION ON)
    target_compile_definitions(${target} PRIVATE PFFFT_DISPATCH=1)
    set(PFFFT_SIMD_VARIANT_COUNT ${_max} PARENT_SCOPE)
endfunction()

function(pffft_simd_dispatch_report)
    foreach (_note IN LISTS PFFFT_DISPATCH_NOTES)
        message(STATUS "Runtime SIMD dispatch for PFFFT: left out ${_note}")
    endforeach()
    if (PFFFT_DISPATCH_IDS)
        set(_parts "")
        set(_flags "")
        foreach (_p FLOAT DOUBLE)
            string(TOLOWER "${_p}" _label)
            if (_p STREQUAL "FLOAT")
                set(_ids "${PFFFT_DISPATCH_IDS_F32}")
            else()
                set(_ids "${PFFFT_DISPATCH_IDS_F64}")
            endif()
            string(REPLACE ";" " + " _ids "${_ids}")
            if (_ids)
                set(_ids " + ${_ids}")
            endif()
            if (PFFFT_USE_TYPE_${_p})
                list(APPEND _parts "${_label}: ${PFFFT_SIMD_BACKEND_${_p}}${_ids}")
            endif()
        endforeach()
        foreach (_id IN LISTS PFFFT_DISPATCH_IDS)
            list(APPEND _flags "${_id}: ${PFFFT_DISPATCH_FLAGS_${_id}}")
        endforeach()
        string(REPLACE ";" ", " _parts "${_parts}")
        string(REPLACE ";" "; " _flags "${_flags}")
        message(STATUS "Runtime SIMD dispatch for PFFFT: ${_parts} (${_flags})")
    else()
        message(STATUS "Runtime SIMD dispatch for PFFFT: off (${PFFFT_DISPATCH_WHY})")
        if (PFFFT_NO_FMA_HINT AND NOT PFFFT_DISPATCH_BASELINE_V3)
            message(STATUS "${PFFFT_NO_FMA_HINT}")
        endif()
    endif()
endfunction()

# PFDSP: the variant above the baseline of the mixers and the carrier
# generators (pf_cic.cpp has one copy), if the C++ code dispatches: on
# x86-64 the line x86_64_v3 of the table, on 32-bit Arm armv7_neon, with
# its flags and requirements; the variant's sources after the baseline's
# (empty if it does not). pfdsp has no other variant: the table's other
# lines are left out. Sets PFDSP_DISPATCH_TAG (X86V3 or ARMV7NEON: the
# definitions PFDSP_VARIANT_<tag> and PFDSP_REQUIRES_<tag>), _NAMES (the
# variants' names, as pfdsp_variant_name() gives them), _MEMBERS (the
# variant's objects, without extension), _PREFIX (of its functions'
# names), _FLAG and _REQUIRES.
function(pfdsp_simd_dispatch_sources out_var)
    set(${out_var} "" PARENT_SCOPE)
    if (PFFFT_TARGET_IS_RISCV64 OR PFFFT_TARGET_IS_PPC_BE)
        # no variants there: the _sse_ mixers take the SIMD backend of the
        # compiler's flags (simd/pf_f32.h), the rest is scalar code
        set(PFDSP_DISPATCH_WHY "no variants for ${PFFFT_TARGET_PROCESSOR}" PARENT_SCOPE)
        return()
    endif()
    _pffft_simd_read_table()
    if (PFFFT_TARGET_IS_ARM32)
        set(_want armv7_neon)
        set(_tag ARMV7NEON)
        set(_file armv7neon)
        set(_names "scalar;NEON")
        set(_prefix pfdsp_neon_)
    else()
        set(_want x86_64_v3)
        set(_tag X86V3)
        set(_file x86v3)
        set(_names "x86-64;x86-64-v3")
        set(_prefix pfdsp_x86_64_v3_)
    endif()
    set(_ids "")
    foreach (_id IN LISTS _pffft_table)
        if (_id STREQUAL _want)
            list(APPEND _ids ${_id})
        endif()
    endforeach()
    _pffft_simd_dispatch_select(PFDSP "${_ids}")
    set(PFDSP_DISPATCH_WHY "${PFDSP_DISPATCH_WHY}" PARENT_SCOPE)
    if (NOT PFDSP_DISPATCH_IDS)
        return()
    endif()
    set(${out_var} src/dsp/pfdsp_variant_${_file}_mixer.cpp src/dsp/pfdsp_variant_${_file}_carrier.cpp PARENT_SCOPE)
    set(PFDSP_DISPATCH_TAG ${_tag} PARENT_SCOPE)
    set(PFDSP_DISPATCH_NAMES "${_names}" PARENT_SCOPE)
    set(PFDSP_DISPATCH_PREFIX ${_prefix} PARENT_SCOPE)
    set(PFDSP_DISPATCH_MEMBERS pfdsp_variant_${_file}_mixer pfdsp_variant_${_file}_carrier PARENT_SCOPE)
    set(PFDSP_DISPATCH_FLAG "${PFDSP_DISPATCH_FLAGS_${_want}}" PARENT_SCOPE)
    set(PFDSP_DISPATCH_REQUIRES "${PFDSP_DISPATCH_REQUIRES_${_want}}" PARENT_SCOPE)
    set(PFDSP_DISPATCH_NOTES ${PFDSP_DISPATCH_NOTES} PARENT_SCOPE)
endfunction()
function(pfdsp_simd_dispatch_apply target)
    set(PFDSP_SIMD_VARIANT_COUNT 1 PARENT_SCOPE)
    if (NOT PFDSP_DISPATCH_SOURCES)
        return()
    endif()
    # COMPILE_FLAGS, not COMPILE_OPTIONS: CMake 3.10 knows only that one
    set_property(SOURCE ${PFDSP_DISPATCH_SOURCES} APPEND_STRING PROPERTY COMPILE_FLAGS " ${PFDSP_DISPATCH_FLAG}")
    # the copies rename the public functions with macros, and the
    # dispatcher defines them: each needs a translation unit of its own
    set_source_files_properties(${PFDSP_DISPATCH_SOURCES} src/dsp/pf_mixer.cpp src/dsp/pf_carrier.cpp
        src/dsp/pfdsp_dispatch_mixer.cpp src/dsp/pfdsp_dispatch_carrier.cpp
        PROPERTIES SKIP_UNITY_BUILD_INCLUSION ON)
    target_compile_definitions(${target} PRIVATE PFDSP_DISPATCH=1 PFDSP_VARIANT_${PFDSP_DISPATCH_TAG}=1
                               "PFDSP_REQUIRES_${PFDSP_DISPATCH_TAG}=${PFDSP_DISPATCH_REQUIRES}")
    set(PFDSP_SIMD_VARIANT_COUNT 2 PARENT_SCOPE)
endfunction()

function(pfdsp_simd_dispatch_report)
    foreach (_note IN LISTS PFDSP_DISPATCH_NOTES)
        message(STATUS "Runtime SIMD dispatch for PFDSP: left out ${_note}")
    endforeach()
    if (PFDSP_DISPATCH_SOURCES)
        list(GET PFDSP_DISPATCH_NAMES 0 _base)
        list(GET PFDSP_DISPATCH_NAMES 1 _var)
        message(STATUS "Runtime SIMD dispatch for PFDSP: ${_base} + ${_var} (mixer, carrier; ${_var}: ${PFDSP_DISPATCH_FLAG})")
    else()
        message(STATUS "Runtime SIMD dispatch for PFDSP: off (${PFDSP_DISPATCH_WHY})")
    endif()
endfunction()
