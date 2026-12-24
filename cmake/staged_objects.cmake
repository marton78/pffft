# A library built from the objects of a private object library: its sources
# compiled with the library's own settings, then copied ("staged") to files
# that the library takes as its sources. The library then has no source of a
# language: CMake links it, and the programs that use it, as C, which a
# library with C++ sources would not be (CMake would link them with the C++
# compiler and its runtime, though the library needs no C++ runtime).
#
# provided:
#   - function: pffft_staged_objects(<out_var> <object_target> <source>...)  before add_library(<target>):
#       the staged objects of the sources, for the sources of the library
#   - function: pffft_stage_objects(<target> <object_target>) after the library's own settings:
#       <object_target> (an object library of the sources) compiles with <target>'s
#       settings, and a custom command stages its objects
#
# The staged objects take the names that CMake's Makefile and Ninja
# generators give the objects (pffft.cpp.o, pffft.cpp.obj), in the order of the
# sources: the library holds the same members in the same order as it
# would have compiled them itself. A generator for several configurations
# (Visual Studio, Ninja Multi-Config) stages each configuration's objects to
# a directory of its own, which needs CMake 3.20.
#
# Xcode takes no sources that differ by configuration, nor the objects of a
# target built for several architectures: there PFFFT_STAGE is OFF, and the
# library is to compile its sources itself (the programs that use it then
# link with the C++ compiler, whose runtime Apple's systems have anyway).

set(_pffft_stage_script "${CMAKE_CURRENT_LIST_DIR}/stage_objects.cmake")
if (CMAKE_GENERATOR STREQUAL "Xcode")
    set(PFFFT_STAGE OFF)
else()
    set(PFFFT_STAGE ON)
endif()

function(_pffft_stage_dir object_target out_var)
    get_property(_multi GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
    if (_multi)
        if (CMAKE_VERSION VERSION_LESS 3.20)
            message(FATAL_ERROR "${object_target}: a generator for several configurations (${CMAKE_GENERATOR}) needs "
                                "CMake 3.20 or later (one directory of objects per configuration)")
        endif()
        set(${out_var} "${CMAKE_CURRENT_BINARY_DIR}/${object_target}_staged/$<CONFIG>" PARENT_SCOPE)
    else()
        set(${out_var} "${CMAKE_CURRENT_BINARY_DIR}/${object_target}_staged" PARENT_SCOPE)
    endif()
endfunction()

function(pffft_staged_objects out_var object_target)
    if (NOT PFFFT_STAGE)
        set(${out_var} ${ARGN} PARENT_SCOPE)   # the sources themselves
        return()
    endif()
    _pffft_stage_dir(${object_target} _dir)
    set(_out "")
    foreach (_src IN LISTS ARGN)
        get_filename_component(_name "${_src}" NAME)
        list(APPEND _out "${_dir}/${_name}${CMAKE_C_OUTPUT_EXTENSION}")
    endforeach()
    set(${out_var} "${_out}" PARENT_SCOPE)
endfunction()

# The properties of the library that change how its sources are compiled,
# besides its definitions, include directories and compile options. The object
# library starts with the values of the CMAKE_<property> variables, as the
# library does. What is set on the library afterwards has to be handed over.
# Left out on purpose: the language standards and their extensions, which the
# object library chooses itself, unity builds and precompiled headers.
function(_pffft_stage_property_names out_var)
    set(_names
        C_VISIBILITY_PRESET CXX_VISIBILITY_PRESET VISIBILITY_INLINES_HIDDEN POSITION_INDEPENDENT_CODE
        COMPILE_FLAGS COMPILE_WARNING_AS_ERROR
        MSVC_RUNTIME_LIBRARY MSVC_RUNTIME_CHECKS MSVC_DEBUG_INFORMATION_FORMAT
        C_COMPILER_LAUNCHER CXX_COMPILER_LAUNCHER C_CLANG_TIDY CXX_CLANG_TIDY C_CPPCHECK CXX_CPPCHECK
        C_CPPLINT CXX_CPPLINT C_INCLUDE_WHAT_YOU_USE CXX_INCLUDE_WHAT_YOU_USE)
    # The following properties also have a form for each configuration.
    foreach (_p INTERPROCEDURAL_OPTIMIZATION OSX_ARCHITECTURES)
        list(APPEND _names ${_p})
        foreach (_cfg IN LISTS CMAKE_BUILD_TYPE CMAKE_CONFIGURATION_TYPES)
            string(TOUPPER "${_cfg}" _cfg)
            list(APPEND _names ${_p}_${_cfg})
        endforeach()
    endforeach()
    set(${out_var} "${_names}" PARENT_SCOPE)
endfunction()

# hands the properties <props> over from <target> to <object_target>; one that
# <target> does not have is unset
function(_pffft_stage_properties target object_target props)
    foreach (_p IN LISTS props)
        get_property(_is_set TARGET ${target} PROPERTY ${_p} SET)
        if (_is_set)
            get_property(_v TARGET ${target} PROPERTY ${_p})
            set_property(TARGET ${object_target} PROPERTY ${_p} "${_v}")
        else()
            set_property(TARGET ${object_target} PROPERTY ${_p})
        endif()
    endforeach()
    get_target_property(_type ${target} TYPE)
    if (_type STREQUAL "SHARED_LIBRARY" OR _type STREQUAL "MODULE_LIBRARY")
        # what CMake gives the sources of a shared library
        set_target_properties(${object_target} PROPERTIES POSITION_INDEPENDENT_CODE ON)
    endif()
endfunction()

function(pffft_stage_objects target object_target)
    get_target_property(_srcs ${object_target} SOURCES)
    pffft_staged_objects(_staged ${object_target} ${_srcs})
    # the compile options of the library in its order: the object library
    # starts with those of the directory, which the library's include
    # already, and CMake keeps the first of options that repeat, so they
    # would come before those that the library puts first (the -march of
    # TARGET_C_ARCH=auto, which one of the directory must follow and win)
    get_directory_property(_dir_opts COMPILE_OPTIONS)
    get_target_property(_own_opts ${object_target} COMPILE_OPTIONS)
    if (NOT _own_opts)
        set(_own_opts "")
    endif()
    if (_dir_opts)
        list(LENGTH _dir_opts _n)
        list(LENGTH _own_opts _n_own)
        math(EXPR _last "${_n} - 1")
        set(_head "")
        if (NOT _n_own LESS _n)
            foreach (_i RANGE ${_last})
                list(GET _own_opts ${_i} _o)
                list(APPEND _head "${_o}")
            endforeach()
        endif()
        if (NOT "${_head}" STREQUAL "${_dir_opts}")
            message(FATAL_ERROR "pffft_stage_objects: ${object_target} must be created in the directory of the call "
                                "and its compile options must start with the directory's")
        endif()
        foreach (_i RANGE ${_last})
            list(REMOVE_AT _own_opts 0)
        endforeach()
        set_property(TARGET ${object_target} PROPERTY COMPILE_OPTIONS ${_own_opts})
    endif()
    # the settings of the library: those it has when it is generated,
    # those a parent project adds after this call included
    target_compile_definitions(${object_target} PRIVATE $<TARGET_PROPERTY:${target},COMPILE_DEFINITIONS>)
    target_include_directories(${object_target} PRIVATE $<TARGET_PROPERTY:${target},INCLUDE_DIRECTORIES>)
    target_compile_options(${object_target} PRIVATE $<TARGET_PROPERTY:${target},COMPILE_OPTIONS>)
    # the library's properties that the object library's compilation needs:
    # now, and again at the end of the top-level directory, after a parent
    # project has set them on the library (CMake 3.19)
    _pffft_stage_property_names(_props)
    _pffft_stage_properties(${target} ${object_target} "${_props}")
    if (NOT CMAKE_VERSION VERSION_LESS 3.19)
        # (EVAL: a deferred call expands its arguments when it runs)
        cmake_language(EVAL CODE "cmake_language(DEFER DIRECTORY [[${CMAKE_SOURCE_DIR}]] CALL _pffft_stage_properties [[${target}]] [[${object_target}]] [[${_props}]])")
    endif()
    get_target_property(_type ${target} TYPE)
    if (_type STREQUAL "SHARED_LIBRARY" OR _type STREQUAL "MODULE_LIBRARY")
        # <target>_EXPORTS (its DEFINE_SYMBOL), as CMake gives the sources of
        # a shared library
        get_target_property(_define ${target} DEFINE_SYMBOL)
        if (NOT _define)
            set(_define ${target}_EXPORTS)
        endif()
        target_compile_definitions(${object_target} PRIVATE ${_define})
    endif()
    # a unity source would hold several sources' objects: one object each
    set_target_properties(${object_target} PROPERTIES UNITY_BUILD OFF)
    add_custom_command(
        OUTPUT ${_staged}
        COMMAND ${CMAKE_COMMAND} "-DOBJECTS=$<TARGET_OBJECTS:${object_target}>" "-DSTAGED=${_staged}"
                -P "${_pffft_stage_script}"
        DEPENDS ${object_target} $<TARGET_OBJECTS:${object_target}> "${_pffft_stage_script}"
        COMMENT "Staging the objects of ${target}"
        VERBATIM)
    # the library has no source that CMake compiles
    set_target_properties(${target} PROPERTIES LINKER_LANGUAGE C)
endfunction()
