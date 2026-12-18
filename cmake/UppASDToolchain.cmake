##############################################################################################
# UppASD toolchain helpers
#
#   uppasd_toolchain_defaults()  - call BEFORE project().  Makes the compilers that come
#                                  first on PATH (e.g. from a loaded `module load gcc/14`)
#                                  the default, when the user has not chosen any.
#   uppasd_report_toolchain()    - call after the languages have been enabled.  Prints the
#                                  compilers that were actually selected and warns about
#                                  suspicious combinations.  Never changes anything.
#
# Why uppasd_toolchain_defaults() exists
# --------------------------------------
# For every language CMake first searches *all* of PATH for the platform-preferred name
# (`cc`, `c++`, `f95`) and only afterwards for `gcc`, `g++`, `gfortran`.  A GCC installed
# by an environment module normally ships gcc/g++/gfortran but not cc/c++, so with the
# module loaded CMake still resolves /usr/bin/cc and /usr/bin/f95 (the *system* GCC)
# even though `gfortran --version` in the same shell reports the module's compiler.
# This is plain CMake behaviour (reproducible with a two-line project), not specific to
# UppASD.  The defaults below ask for "the first directory on PATH that provides any of
# the usual names", which is what users expect from a loaded module.
#
# Nothing is changed when the user (or a toolchain file / wrapper) already chose a
# compiler: CMAKE_<LANG>_COMPILER (command line, cache or earlier set()), the FC / CC /
# CXX environment variables, or CMAKE_TOOLCHAIN_FILE.  Set UPPASD_COMPILERS_FROM_PATH=OFF
# to restore CMake's stock search order.
##############################################################################################

include_guard(GLOBAL)

function(_uppasd_default_compiler lang envvar)
   # ARGN: candidate names in preference order *within one directory*
   if(DEFINED CMAKE_${lang}_COMPILER AND NOT "${CMAKE_${lang}_COMPILER}" STREQUAL "")
      return()
   endif()
   if(NOT "$ENV{${envvar}}" STREQUAL "")
      return()
   endif()
   # Search PATH only (not CMAKE_PREFIX_PATH/bin or system prefixes) and take the first
   # directory that holds any candidate, honouring the user's PATH order.
   find_program(_uppasd_cc_${lang} NAMES ${ARGN} NAMES_PER_DIR
      NO_CMAKE_PATH NO_CMAKE_ENVIRONMENT_PATH NO_CMAKE_SYSTEM_PATH NO_PACKAGE_ROOT_PATH)
   if(_uppasd_cc_${lang})
      set(CMAKE_${lang}_COMPILER "${_uppasd_cc_${lang}}" PARENT_SCOPE)
   endif()
   unset(_uppasd_cc_${lang} CACHE)
endfunction()

macro(uppasd_toolchain_defaults)
   option(UPPASD_COMPILERS_FROM_PATH
      "Default to the first gcc/g++/gfortran on PATH (honours loaded modules) when no compiler is chosen" ON)
   if(UPPASD_COMPILERS_FROM_PATH AND NOT CMAKE_TOOLCHAIN_FILE AND NOT CMAKE_CROSSCOMPILING)
      _uppasd_default_compiler(Fortran FC  f95 gfortran)
      _uppasd_default_compiler(C       CC  cc  gcc)
      _uppasd_default_compiler(CXX     CXX c++ g++)
   endif()
endmacro()

# Version string of a GNU-compatible driver, empty if it cannot be determined.
function(_uppasd_gnu_driver_version exe outvar)
   set(${outvar} "" PARENT_SCOPE)
   execute_process(COMMAND "${exe}" -dumpfullversion -dumpversion
      OUTPUT_VARIABLE _v ERROR_QUIET RESULT_VARIABLE _rc OUTPUT_STRIP_TRAILING_WHITESPACE)
   if(_rc EQUAL 0 AND _v MATCHES "^[0-9]")
      string(REGEX REPLACE "\n.*" "" _v "${_v}")
      set(${outvar} "${_v}" PARENT_SCOPE)
   endif()
endfunction()

function(uppasd_report_toolchain)
   message(STATUS "UppASD toolchain:")
   foreach(_lang IN ITEMS Fortran C CXX CUDA HIP)
      if(CMAKE_${_lang}_COMPILER_LOADED OR CMAKE_${_lang}_COMPILER)
         if(CMAKE_${_lang}_COMPILER AND CMAKE_${_lang}_COMPILER_ID)
            message(STATUS "  ${_lang}: ${CMAKE_${_lang}_COMPILER_ID} ${CMAKE_${_lang}_COMPILER_VERSION} (${CMAKE_${_lang}_COMPILER})")
         endif()
      endif()
   endforeach()
   if(CMAKE_CUDA_HOST_COMPILER)
      message(STATUS "  CUDA host compiler: ${CMAKE_CUDA_HOST_COMPILER}")
   endif()

   # Is the compiler in use the one the shell would run?  Only meaningful for GNU.
   # A compiler the user chose (FC in the environment, -DCMAKE_Fortran_COMPILER=..., a
   # toolchain file) is not second-guessed.  What is worth a word is a compiler that was
   # found and *cached* by an earlier configure, before a compiler module was loaded.
   get_property(_uppasd_fc_help CACHE CMAKE_Fortran_COMPILER PROPERTY HELPSTRING)
   set(_uppasd_fc_explicit FALSE)
   if(NOT "$ENV{FC}" STREQUAL "" OR CMAKE_TOOLCHAIN_FILE OR _uppasd_fc_help MATCHES "^No help")
      set(_uppasd_fc_explicit TRUE)
   endif()
   if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU" AND NOT _uppasd_fc_explicit)
      find_program(_uppasd_path_gfortran NAMES gfortran NO_CMAKE_PATH
         NO_CMAKE_ENVIRONMENT_PATH NO_CMAKE_SYSTEM_PATH NO_PACKAGE_ROOT_PATH)
      if(_uppasd_path_gfortran)
         get_filename_component(_a "${CMAKE_Fortran_COMPILER}" REALPATH)
         get_filename_component(_b "${_uppasd_path_gfortran}" REALPATH)
         if(NOT _a STREQUAL _b)
            _uppasd_gnu_driver_version("${_uppasd_path_gfortran}" _pathver)
            if(_pathver AND NOT _pathver VERSION_EQUAL CMAKE_Fortran_COMPILER_VERSION)
               message(WARNING
                  "The Fortran compiler in use (${CMAKE_Fortran_COMPILER}, GNU ${CMAKE_Fortran_COMPILER_VERSION}) "
                  "is not the first gfortran on PATH (${_uppasd_path_gfortran}, GNU ${_pathver}).\n"
                  "It was probably cached by an earlier configure, before a compiler module was loaded.  "
                  "If that is not what you want, configure in a fresh build directory (or delete "
                  "CMakeCache.txt) and/or pass "
                  "-DCMAKE_Fortran_COMPILER=\"$(command -v gfortran)\" -DCMAKE_C_COMPILER=\"$(command -v gcc)\".")
            endif()
         endif()
      endif()
      unset(_uppasd_path_gfortran CACHE)
   endif()

   # Mixed GNU Fortran / C versions are legal but usually unintended.
   if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU" AND CMAKE_C_COMPILER_ID STREQUAL "GNU")
      string(REGEX MATCH "^[0-9]+" _fmaj "${CMAKE_Fortran_COMPILER_VERSION}")
      string(REGEX MATCH "^[0-9]+" _cmaj "${CMAKE_C_COMPILER_VERSION}")
      if(NOT _fmaj STREQUAL _cmaj)
         message(STATUS
            "  note: the Fortran (GNU ${CMAKE_Fortran_COMPILER_VERSION}) and C (GNU ${CMAKE_C_COMPILER_VERSION}) "
            "compilers come from different GCC releases.  This is allowed; if it is unintended select both with "
            "-DCMAKE_Fortran_COMPILER=... -DCMAKE_C_COMPILER=...")
      endif()
   endif()
endfunction()
