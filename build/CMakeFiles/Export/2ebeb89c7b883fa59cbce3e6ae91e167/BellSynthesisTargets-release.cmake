#----------------------------------------------------------------
# Generated CMake target import file for configuration "Release".
#----------------------------------------------------------------

# Commands may need to know the format version.
set(CMAKE_IMPORT_FILE_VERSION 1)

# Import target "BellSynthesis::bell_synthesis" for configuration "Release"
set_property(TARGET BellSynthesis::bell_synthesis APPEND PROPERTY IMPORTED_CONFIGURATIONS RELEASE)
set_target_properties(BellSynthesis::bell_synthesis PROPERTIES
  IMPORTED_LINK_INTERFACE_LANGUAGES_RELEASE "CXX"
  IMPORTED_LOCATION_RELEASE "${_IMPORT_PREFIX}/lib/libbell_synthesis.a"
  )

list(APPEND _cmake_import_check_targets BellSynthesis::bell_synthesis )
list(APPEND _cmake_import_check_files_for_BellSynthesis::bell_synthesis "${_IMPORT_PREFIX}/lib/libbell_synthesis.a" )

# Commands beyond this point should not need to know the version.
set(CMAKE_IMPORT_FILE_VERSION)
