# cmake -DOBJECTS=<objects> -DSTAGED=<staged objects> -P stage_objects.cmake
#
# Copies each object of an object library (OBJECTS, as CMake names them:
# pffft_f32.cpp.o, pffft_f32.obj, ...) to its staged object (STAGED, named after its
# source: .../pffft_f32.cpp.o), for staged_objects.cmake. An object goes to the
# staged object of its source's name without extension: pffft_f32.cpp.o and
# pffft_f32.obj both to pffft_f32.cpp.o. Every staged object is written, so that the
# library's archive is newer than each.

# Objects named after their sources (FULL, the default intermediate-directory
# strategy) pair by name; otherwise (SHORT: hashed names) by position, which
# is the order of the sources in both lists.
list(LENGTH STAGED _n_staged)
list(LENGTH OBJECTS _n_objects)
set(_by_name ON)
set(_pairs "")
foreach (_out IN LISTS STAGED)
    get_filename_component(_name "${_out}" NAME)   # pffft_f32.cpp.o
    string(REGEX REPLACE "[.][^.]*[.][^.]*$" "" _stem "${_name}")   # pffft_f32
    set(_found "")
    foreach (_obj IN LISTS OBJECTS)
        get_filename_component(_obj_name "${_obj}" NAME)
        string(FIND "${_obj_name}" "${_stem}." _at)
        if (_at EQUAL 0)
            list(APPEND _found "${_obj}")
        endif()
    endforeach()
    list(LENGTH _found _n)
    if (NOT _n EQUAL 1)
        set(_by_name OFF)
        break()
    endif()
    list(APPEND _pairs "${_found}")
endforeach()
if (NOT _by_name)
    if (NOT _n_staged EQUAL _n_objects)
        message(FATAL_ERROR "stage_objects.cmake: ${_n_objects} objects for ${_n_staged} sources: ${OBJECTS}")
    endif()
    set(_pairs ${OBJECTS})
endif()

set(_i 0)
foreach (_out IN LISTS STAGED)
    list(GET _pairs ${_i} _found)
    math(EXPR _i "${_i} + 1")
    get_filename_component(_dir "${_out}" DIRECTORY)
    file(MAKE_DIRECTORY "${_dir}")
    execute_process(COMMAND "${CMAKE_COMMAND}" -E copy "${_found}" "${_out}" RESULT_VARIABLE _rc)
    if (_rc)
        message(FATAL_ERROR "stage_objects.cmake: could not copy ${_found} to ${_out}")
    endif()
endforeach()
