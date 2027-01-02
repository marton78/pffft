# check_one_precision.cmake: a program that links the static library, and
# calls the functions of one precision, must not contain the transforms of the
# other. A static link takes whole objects, so no object may refer to both
# precisions (src/dispatch/pffft_dispatch_f32.c and src/dispatch/pffft_dispatch_f64.c are two sources for
# that reason).
#
# Looks for the name of a function that every copy of the transforms has,
# pffft_transform_main_lanes or pffft_<id>_transform_main_lanes, in the file PROGRAM:
# this needs no tool that reads the format. For clang-cl, whose programs have no
# symbol table, PROGRAM is the map file of the linker. PRECISION, float or double, is
# the one that the program uses. Skipped if PROGRAM does not have the name of that one
# either: then the program is stripped (-s).
#   cmake -DPROGRAM=<executable or map file> -DPRECISION=<float|double> -P check_one_precision.cmake
if (PRECISION STREQUAL "float")
  set(used pffft_)
  set(other pffftd_)
  set(other_precision double)
else()
  set(used pffftd_)
  set(other pffft_)
  set(other_precision float)
endif()
foreach (which used other)
  file(STRINGS "${PROGRAM}" found_${which} NO_HEX_CONVERSION
       REGEX "(^|[^A-Za-z0-9])${${which}}([A-Za-z0-9_]+_)?transform_main_lanes")
endforeach()
if (NOT found_used)
  message("SKIPPED: ${PROGRAM} has no symbol table")
  return()
endif()
if (found_other)
  message(FATAL_ERROR "${PROGRAM} contains the transforms for ${other_precision}, and uses those for ${PRECISION} "
                      "only: an object that it links refers to both. Found: ${found_other}")
endif()
message("${PROGRAM}: only the transforms for ${PRECISION}")
