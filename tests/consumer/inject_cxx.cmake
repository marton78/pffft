# The fixture that check_consumers.cmake must fail on (-DINJECT_CXX=ON):
# included after pffft's project() (CMAKE_PROJECT_INCLUDE), it adds to the
# library, once the directory is read, an object of C++ that calls
# operator new.
if (NOT TARGET PFFFT AND PROJECT_NAME STREQUAL "PRETTY_FAST_FFT")
  # the path now: a deferred call reads its variables when it runs
  get_filename_component(_fixture "${CMAKE_CURRENT_LIST_DIR}/../link/fixture_cxx_runtime.cpp" ABSOLUTE)
  cmake_language(EVAL CODE "cmake_language(DEFER CALL target_sources PFFFT PRIVATE [[${_fixture}]])")
endif()
