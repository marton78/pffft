# check_runtime_refs.cmake: the C libraries of pffft (libpffft,
# libpffastconv) must not depend on a C++ runtime, so that a program in C
# links them with a C compiler and a C linker alone. Every symbol that
# their objects use and do not define must be one of the C runtime, the
# math library or the compiler's support routines (the allowlists below,
# per platform), or be defined by one of LIBS; and none may be one of the
# C++ runtime (the deny-list: new and delete, exceptions and unwinding,
# RTTI, guard variables, static initialisation, the standard library).
# No object may have a global constructor (ELF .init_array/.ctors, COFF
# .CRT$XC*) nor, on Windows, a directive that pulls in the C++ standard
# library (/DEFAULTLIB:msvcprt, libcpmt).
#
#   cmake -DNM=<nm> -DOBJDUMP=<objdump> -DFORMAT=<ELF|MACHO|COFF>
#         -DPLATFORM=<linux|android|apple|windows|newlib|other>
#         -DLIBS=<lib1.a,lib2.a> -P check_runtime_refs.cmake
#
# PLATFORM picks the allowlist: the common one, and that of the C library.
# A static library is read as it is, a universal one of macOS once per
# architecture (macho_slices.cmake); a shared one is not checked here.
cmake_minimum_required(VERSION 3.10)  # if (... IN_LIST ...) in a script (CMP0057)
include("${CMAKE_CURRENT_LIST_DIR}/macho_slices.cmake")
foreach (_v FORMAT LIBS)
  if (NOT ${_v})
    message(FATAL_ERROR "check_runtime_refs: -D${_v}= missing")
  endif()
endforeach()
if (NOT NM)  # not found (Visual Studio without its LLVM tools for the host)
  message("SKIPPED: no nm to read the symbols found")
  return()
endif()
if (NOT PLATFORM)
  set(PLATFORM other)
endif()
string(REPLACE "," ";" LIBS "${LIBS}")
foreach (lib IN LISTS LIBS)
  if (NOT EXISTS "${lib}")
    message(FATAL_ERROR "check_runtime_refs: ${lib} does not exist")
  endif()
endforeach()
check_each_slice(${LIBS})

# --- allowlists: regular expressions, matched against the whole name
# (without Mach-O's leading underscore, and without __imp_ on Windows)
set(allow_common
  # memory and strings
  "mem(cpy|set|move|cmp|chr)" "strn?(cmp|cpy|cat|len)" "str(chr|rchr|str|dup|tol|toul|tod|tof)"
  "(m|c|re)alloc" "free" "posix_memalign" "aligned_alloc" "abort" "exit" "atexit_never"
  "getenv" "atoi" "atol" "qsort" "bzero" "bcmp"
  # assert() of debug builds, per C library
  "__assert_fail" "__assert_rtn" "__assert_func" "__assert2" "_w?assert"
  # stdio (the tests' and validation's messages)
  "v?[sf]?n?printf" "f?puts" "f?putc" "putchar" "fwrite" "fread" "fopen(64)?" "fclose" "fflush" "fgets"
  "s?scanf" "stdout" "stderr" "perror"
  # math
  "(sin|cos|tan|asin|acos|atan|atan2|sincos|exp|exp2|log|log2|log10|pow|sqrt|cbrt|hypot|fabs|floor|ceil|round|lround|trunc|fmod|fma|ldexp|frexp|copysign)[fl]?"
  # compiler support: stack protection, fortified calls, libgcc/compiler-rt
  "__stack_chk_(fail|guard)" "__[a-z_]+_chk" "__(u?(div|mod)|mul|ashl|ashr|lshr|neg|cmp|ucmp|ffs|clz|ctz|popcount|bswap|float|fix|fixuns|extend|trunc|add|sub)[a-z]*[0-9]*"
  "__atomic_[a-z_0-9]+" "__sync_[a-z_0-9]+" "_GLOBAL_OFFSET_TABLE_" "__tls_get_addr" "__dso_handle_never"
)
set(allow_linux "getauxval" "__errno_location" "__cpu_model" "__cpu_features2" "__cpu_indicator_init"
  "__aarch64_(cas|swp|ldadd|ldclr|ldeor|ldset)[0-9]+_(relax|acq|rel|acq_rel)" "__riscv_hwprobe" "syscall"
  "__aeabi_[a-z0-9]+" "__clear_cache" "elf_aux_info" "sysconf"
  # PowerPC: the TOC base, libgcc's register save and restore routines
  "\\.TOC\\." "_(save|rest)(gpr|fpr|vr)[a-z0-9_]*" "_SDA_BASE_")
set(allow_android ${allow_linux} "__errno" "android_getCpuFamily" "android_getCpuFeatures" "__sF")
set(allow_apple "sysctlbyname" "sysctl" "__error" "__stdoutp" "__stderrp" "__memcpy_chk" "__memset_chk"
  "__cpu_model" "__cpu_indicator_init" "_?__chkstk_darwin" "__sincosf?_stret" "_DefaultRuneLocale"
  "__maskrune" "__tolower" "__toupper" "__bzero")
set(allow_windows "_aligned_(malloc|free)" "IsProcessorFeaturePresent" "GetSystemInfo" "GetNativeSystemInfo"
  "__chkstk" "__security_(cookie|check_cookie)" "__GSHandlerCheck" "_fltused" "__acrt_iob_func"
  "__stdio_common_[a-z]+" "_errno" "_(v)?s?n?printf(_s)?" "__report_rangecheckfailure" "_tls_index"
  "Interlocked[A-Za-z]+" "__C_specific_handler" "__cpu_model" "__cpu_indicator_init" "__mingw_[a-z_]+"
  "_?_?ms_[a-z_]+" "__imp__[A-Za-z_]+" "___chkstk_ms" "__security_init_cookie"
  # the registry (advapi32): the cores of Windows on Arm, for the tuning
  # (pffft_common.c)
  "RegGetValueA"
  # the debug runtime's checks (/RTC1, /MDd)
  "_?_RTC_[A-Za-z_]+" "_CrtDbgReportW?" "_CrtSetCheckCount"
  # MinGW's and clang-cl's helpers for 64-bit arithmetic on 32-bit x86
  "_(all|aull)(div|rem|mul|shl|shr|dvrm)")
set(allow_newlib "_impure_ptr" "__errno" "__aeabi_[a-z0-9]+" "_sbrk" "_write" "_read")
set(allow_other ${allow_linux} ${allow_apple} ${allow_windows} ${allow_newlib})
set(allow ${allow_common} ${allow_${PLATFORM}})

# --- the deny-list: the C++ runtime, with a reason each (Itanium and
# Microsoft mangling)
set(deny
  "_Znw|_Zna|_Zdl|_Zda|\\?\\?2@|\\?\\?3@|\\?\\?_U@|\\?\\?_V@=new or delete"
  "__cxa_(allocate|free|throw|begin_catch|end_catch|rethrow|get_exception|current_exception|call_unexpected|bad_)|_CxxThrowException|__CxxFrameHandler|_Unwind_|__gxx_personality|__gcc_personality|__std_terminate|__std_exception=exceptions"
  "_ZTI|_ZTS|_ZTV|__dynamic_cast|\\?\\?_R|type_info=RTTI"
  "__cxa_guard_|_Init_thread_|__cxa_atexit|_GLOBAL__sub_I|__cxa_pure_virtual|_purecall=static initialisation or virtual calls"
  "_ZSt|_ZNSt|_ZNKSt|_ZNSo|_ZNSi|_ZSt9terminate|\\?.*@std@@|__throw_[a-z_]+=the C++ standard library"
)

set(failed "")
set(undefined "")
set(defined "")
foreach (lib IN LISTS LIBS)
  execute_process(COMMAND "${NM}" -u ${NM_ARCH} "${lib}" OUTPUT_VARIABLE u ERROR_VARIABLE err RESULT_VARIABLE rc)
  if (NOT rc EQUAL 0)
    if (err MATCHES "file format not recognized|not recognized as a valid object|plugin needed|no symbols")
      message("SKIPPED: ${NM} cannot read ${lib} (link-time optimisation?): ${err}")
      return()
    endif()
    message(FATAL_ERROR "${NM} -u ${lib} failed: ${err}")
  endif()
  execute_process(COMMAND "${NM}" --defined-only ${NM_ARCH} "${lib}" OUTPUT_VARIABLE d RESULT_VARIABLE rc)
  foreach (_v u d)
    string(REPLACE ";" "," ${_v} "${${_v}}")
    string(REPLACE "[" "<" ${_v} "${${_v}}")
    string(REPLACE "]" ">" ${_v} "${${_v}}")
    string(REPLACE "\n" ";" ${_v} "${${_v}}")
  endforeach()
  foreach (line IN LISTS u)
    # "                 U name", "w name", or the bare name (llvm-nm on
    # Mach-O); not a member's header ("pffft_f32.cpp.o:")
    if (NOT line MATCHES ":$" AND line MATCHES "^ *([Uwv] +)?([^ ]+)$")
      list(APPEND undefined "${CMAKE_MATCH_2}")
    endif()
  endforeach()
  foreach (line IN LISTS d)
    # "address type name"; dashes for the address of bitcode (LLVM)
    if (line MATCHES "^[0-9a-fA-F-]* *[A-Za-z] +([^ ]+)$")
      list(APPEND defined "${CMAKE_MATCH_1}")
    endif()
  endforeach()
  # global constructors, and Windows' directives
  if (OBJDUMP)
    execute_process(COMMAND "${OBJDUMP}" -h ${OBJDUMP_ARCH} "${lib}" OUTPUT_VARIABLE h ERROR_QUIET)
    if (h MATCHES "(\\.init_array|\\.ctors|\\.preinit_array|\\.CRT\\$XC[A-Z])")
      list(APPEND failed "${lib}: a global constructor (section ${CMAKE_MATCH_1})")
    endif()
    if (FORMAT STREQUAL "MACHO" AND h MATCHES "__mod_init_func|__init_offsets")
      list(APPEND failed "${lib}: a global constructor (__mod_init_func)")
    endif()
    if (FORMAT STREQUAL "COFF")
      execute_process(COMMAND "${OBJDUMP}" -s -j .drectve "${lib}" OUTPUT_VARIABLE dir ERROR_QUIET)
      string(REGEX REPLACE "\n[^\n]*  " "" dir "${dir}")  # the text column of the dump
      string(TOLOWER "${dir}" dir)
      if (dir MATCHES "(msvcprt|libcpmt|msvcp[0-9]+)")
        list(APPEND failed "${lib}: a directive for the C++ standard library (${CMAKE_MATCH_1})")
      endif()
    endif()
  endif()
endforeach()
list(REMOVE_DUPLICATES undefined)

set(n 0)
foreach (sym IN LISTS undefined)
  set(name "${sym}")
  # one underscore only (REGEX REPLACE "^_" would take every leading one)
  if (FORMAT STREQUAL "MACHO" AND name MATCHES "^_")
    string(SUBSTRING "${name}" 1 -1 name)
  elseif (FORMAT STREQUAL "COFF")
    string(REGEX REPLACE "^__imp_" "" name "${name}")
  endif()
  if (sym IN_LIST defined)
    continue()
  endif()
  math(EXPR n "${n} + 1")
  set(reason "")
  foreach (d IN LISTS deny)
    string(REGEX REPLACE "=.*" "" re "${d}")
    if (name MATCHES "^(${re})")
      string(REGEX REPLACE "^[^=]*=" "" reason "${d}")
      break()
    endif()
  endforeach()
  if (reason)
    list(APPEND failed "C++ runtime (${reason}): ${sym}")
    continue()
  endif()
  set(ok FALSE)
  foreach (a IN LISTS allow)
    if (name MATCHES "^(${a})$")
      set(ok TRUE)
      break()
    endif()
  endforeach()
  if (FORMAT STREQUAL "COFF" AND NOT ok)
    set(name32 "${name}")
    if (name32 MATCHES "^_")  # 32-bit x86's decoration
      string(SUBSTRING "${name32}" 1 -1 name32)
    endif()
    foreach (a IN LISTS allow)
      if (name32 MATCHES "^(${a})$")
        set(ok TRUE)
        break()
      endif()
    endforeach()
  endif()
  if (NOT ok)
    list(APPEND failed "not on the allowlist of ${PLATFORM}: ${sym}")
  endif()
endforeach()

set(_libs "")
foreach (lib IN LISTS LIBS)
  get_filename_component(_name "${lib}" NAME)
  list(APPEND _libs "${_name}")
endforeach()
string(REPLACE ";" ", " _libs "${_libs}")
message("${_libs}: ${n} symbols from outside, checked against the C runtime of ${PLATFORM}")
if (n EQUAL 0)
  # every library calls into the C runtime (memory, math): none read is a
  # symbol table that was not read
  list(APPEND failed "no symbol from outside read: is ${NM} the tool for these objects?")
endif()
if (failed)
  string(REPLACE ";" "\n  " failed "${failed}")
  message(FATAL_ERROR "references that a C program cannot link with a C linker alone:\n  ${failed}")
endif()
