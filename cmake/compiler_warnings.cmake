# gcc and clang: -Wall -Wextra -pedantic. clang-cl (Clang with MSVC's command
# line) reads -Wall as MSVC's /Wall, which is clang's -Weverything (every
# warning clang has, -Wunsafe-buffer-usage and the like): it gets /W4, which
# is clang's -Wall -Wextra.
function(target_activate_cxx_compiler_warnings target)
    target_compile_options(${target} PRIVATE $<$<CXX_COMPILER_ID:GNU>:-Wall -Wextra -pedantic>)
    if ("${CMAKE_CXX_COMPILER_FRONTEND_VARIANT}" STREQUAL "MSVC")
        target_compile_options(${target} PRIVATE $<$<CXX_COMPILER_ID:Clang>:/W4>)
    else()
        target_compile_options(${target} PRIVATE $<$<CXX_COMPILER_ID:Clang>:-Wall -Wextra -pedantic>)
    endif()
endfunction()

function(target_activate_c_compiler_warnings target)
    target_compile_options(${target} PRIVATE $<$<C_COMPILER_ID:GNU>:-Wall -Wextra -pedantic>)
    if ("${CMAKE_C_COMPILER_FRONTEND_VARIANT}" STREQUAL "MSVC")
        target_compile_options(${target} PRIVATE $<$<C_COMPILER_ID:Clang>:/W4>)
    else()
        target_compile_options(${target} PRIVATE $<$<C_COMPILER_ID:Clang>:-Wall -Wextra -pedantic>)
    endif()
endfunction()
