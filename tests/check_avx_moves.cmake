# check_avx_moves.cmake: an AVX variant of a build that dispatches at run
# time must not load or store vectors with aligned moves of 32 or 64 bytes
# (vmovapd, vmovaps, vmovdqa, the non-temporal moves, on ymm or zmm), which
# fault on the buffers aligned to 16 bytes that the SSE baseline takes.
# Disassembles the object MEMBER (<id>_f64 or <id>_f32) of the static library
# LIB with OBJDUMP; moves on the stack frame (rsp, rbp) and on
# constants (rip) are fine, on rbp with an index register only where rbp holds
# the frame. The self-test, whose arrays are aligned to 64 bytes, has objects of
# its own (selftest_<id>_f64). Fails also if the object has no unaligned ymm
# moves at all: then the check would pass for nothing. EIGHT_LANES says that
# the object must have the code with eight lanes too (Api<8>).
# The functions of the short transforms (short_forward, short_backward) are not
# checked: their arrays on the stack are aligned to 64 bytes, and the compiler
# also uses other registers than rsp and rbp for them. test_pffft_align16
# runs these functions on buffers aligned to 16 bytes.
#   cmake -DOBJDUMP=<objdump> -DLIB=<libpffft.a> -DMEMBER=x86_64_v3_f64 -DEIGHT_LANES=OFF -P check_avx_moves.cmake
if (NOT OBJDUMP)
  message("SKIPPED: no objdump found")
  return()
endif()
execute_process(COMMAND "${OBJDUMP}" -d --no-show-raw-insn "${LIB}"
                OUTPUT_VARIABLE dis ERROR_VARIABLE err RESULT_VARIABLE rc)
if (NOT rc EQUAL 0)
  if (err MATCHES "file format not recognized|not recognized as a valid object")
    message("SKIPPED: ${OBJDUMP} cannot read ${LIB} (link-time optimisation?): ${err}")
    return()
  endif()
  message(FATAL_ERROR "${OBJDUMP} -d ${LIB} failed: ${err}")
endif()
# the member's disassembly: from its "file format" line to the next one
# the member's name whole (x86_64_v3_f64 is not v3_f64): after a separator, before its extension
string(REGEX MATCH "[^\n]*[^A-Za-z0-9_]${MEMBER}[.][^\n]*file format[^\n]*" head "${dis}")
if (NOT head)
  message(FATAL_ERROR "no object ${MEMBER} in ${LIB}")
endif()
string(FIND "${dis}" "${head}" start)
string(LENGTH "${head}" head_len)
math(EXPR body_start "${start} + ${head_len}")
string(SUBSTRING "${dis}" ${body_start} -1 body)
string(FIND "${body}" "file format" next)
if (next GREATER -1)
  string(SUBSTRING "${body}" 0 ${next} body)
endif()
# no instructions at all: an object of link-time optimisation (IR, no code)
string(REGEX MATCHALL "\n[ ]*[0-9a-f]+:[ \t]" insns "${body}")
list(LENGTH insns n_insns)
if (n_insns LESS 100)
  message("SKIPPED: ${MEMBER} holds no machine code (${n_insns} instructions): link-time optimisation?")
  return()
endif()
string(REGEX MATCHALL "vmovup[sd][^\n]*[yz]mm" unaligned "${body}")
list(LENGTH unaligned n_unaligned)
# the moves that fault where memory is not aligned to the register's size:
# vmovaps/pd, vmovdqa (VEX and EVEX) and the non-temporal ones; with them the
# start of each function and the mov of rsp to rbp that sets up its frame
string(REGEX MATCHALL "\n[0-9a-f]+ <[^\n]*>:|movq?[ \t]+%rsp, ?%rbp|mov[ \t]+rbp, ?rsp|(vmovap[sd]|vmovdqa(32|64)?|vmovntp[sd]|vmovntdqa?)[ \t][^\n]*[yz]mm[^\n]*" lines "${body}")
set(bad "")
set(rbp_indexed "") # this function's moves on rbp with an index register
set(rbp_frame FALSE)
set(skip FALSE)
foreach (line IN LISTS lines ITEMS "\nend")
  if (line MATCHES "^\n")
    if (NOT rbp_frame)
      list(APPEND bad ${rbp_indexed})
    endif()
    set(rbp_indexed "")
    set(rbp_frame FALSE)
    set(skip FALSE)
    if (line MATCHES "short_(for|back)ward")
      set(skip TRUE)
    endif()
  elseif (skip)
    continue()
  elseif (line MATCHES "^mov")
    set(rbp_frame TRUE)
  # rbp with an index register: an array on the stack in a function that has
  # its frame there (builds with frame pointers and sanitizers); in any other,
  # rbp is a general register, which may hold the caller's buffer. Without an
  # index register rbp always passes, below: a function's cold part uses the
  # frame that its hot part has set up
  elseif (line MATCHES "\\(%rbp,|\\[rbp ?[+] ?([1248][*])?r")
    list(APPEND rbp_indexed "${line}")
  # the base register: the stack (rsp, rbp) or the constants (rip)
  elseif (line MATCHES "[[(]" AND NOT line MATCHES "\\(%rsp[,)]|%rbp\\)|%rip\\)|\\[rsp|\\[rbp|\\[rip")
    list(APPEND bad "${line}")
  endif()
endforeach()
list(LENGTH bad n_bad)
message("${MEMBER}: ${n_unaligned} unaligned ymm/zmm moves, ${n_bad} aligned ones on memory other than the stack frame and constants")
if (n_bad GREATER 0)
  string(REPLACE ";" "\n  " bad "${bad}")
  message(FATAL_ERROR "aligned moves of 32 or 64 bytes on memory:\n  ${bad}")
endif()
if (n_unaligned LESS 100)
  message(FATAL_ERROR "too few unaligned ymm/zmm moves: is ${MEMBER} the AVX variant?")
endif()
if (EIGHT_LANES AND NOT body MATCHES "\n[0-9a-f]+ <[^\n]*Api(ILi8E|@[$]07|<8>)")
  message(FATAL_ERROR "${MEMBER} has no code with eight lanes")
endif()
