# read_exported_functions(<out_var> <macro> <header>...): the functions that the
# headers declare with the export macro <macro>, a regular expression: the
# identifier before the first parenthesis after the macro. A declaration may
# have several lines. Comments and preprocessor lines (the definition of the
# macro itself) do not count. If headers are given and none of them declares
# such a function, this is an error: a check of no functions would pass.
function(read_exported_functions out_var macro)
  set(names "")
  foreach (h IN LISTS ARGN)
    file(READ "${h}" text)
    string(REGEX REPLACE "/\\*([^*]|\\*+[^*/])*\\*+/" " " text "${text}")
    string(REPLACE "\\\n" " " text "${text}")
    string(REGEX REPLACE "(^|\n)[ \t]*#[^\n]*" "\\1" text "${text}")
    string(REGEX MATCHALL "${macro}[^;(]*\\(" decls "${text}")
    foreach (d IN LISTS decls)
      if (d MATCHES "([A-Za-z_][A-Za-z_0-9]*)[ \t\r\n]*\\($")
        list(APPEND names "${CMAKE_MATCH_1}")
      endif()
    endforeach()
  endforeach()
  if (ARGN AND NOT names)
    message(FATAL_ERROR "no function declared with ${macro} in ${ARGN}")
  endif()
  set(${out_var} "${names}" PARENT_SCOPE)
endfunction()
