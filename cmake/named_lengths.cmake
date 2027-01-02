# The option PFFFT_LENGTHS: a library that has only the lengths a program needs.
#
# pffft_named_lengths(<out> <lengths>): checks the list of lengths and gives the
# definitions for the kernels. <lengths> looks like real:256,1024;complex:512.
# The result for this list is
#   PFFFT_REAL_LENGTHS=256,1024;PFFFT_COMPLEX_LENGTHS=512
# This function checks how the list is written. Whether a length is possible
# depends on the number of lanes, so the compiler checks that (src/fft/sizes.hpp).
function(pffft_named_lengths out lengths)
  set(_real "")
  set(_complex "")
  foreach (_part IN LISTS lengths)
    if (NOT _part MATCHES "^(real|complex):([1-9][0-9]*(,[1-9][0-9]*)*)$")
      message(FATAL_ERROR "PFFFT_LENGTHS: \"${_part}\" is not a list of lengths. A list looks like "
                          "real:256,1024 or complex:512, without spaces. A semicolon separates two lists: "
                          "-DPFFFT_LENGTHS=\"real:256,1024;complex:512\"")
    endif()
    set(_kind "${CMAKE_MATCH_1}")
    string(REPLACE "," ";" _numbers "${CMAKE_MATCH_2}")
    foreach (_n IN LISTS _numbers)
      if (_n GREATER 67108864)
        message(FATAL_ERROR "PFFFT_LENGTHS: ${_n} is too long. The longest transform has the length 67108864")
      endif()
    endforeach()
    list(APPEND _${_kind} ${_numbers})
  endforeach()
  set(_definitions "")
  foreach (_kind real complex)
    if (_${_kind})
      string(TOUPPER "${_kind}" _name)
      string(REPLACE ";" "," _numbers "${_${_kind}}")
      list(APPEND _definitions "PFFFT_${_name}_LENGTHS=${_numbers}")
    endif()
  endforeach()
  set(${out} "${_definitions}" PARENT_SCOPE)
endfunction()
