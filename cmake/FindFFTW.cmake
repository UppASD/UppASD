# - Find the FFTW library
#
# Usage:
#   find_package(FFTW [REQUIRED] [QUIET] )
#     
# It sets the following variables:
#   FFTW_FOUND               ... true if fftw is found on the system
#   FFTW_LIBRARIES           ... full path to fftw library
#   FFTW_INCLUDES            ... fftw include directory
#
# The following variables will be checked by the function
#   FFTW_USE_STATIC_LIBS    ... if true, only static libraries are found
#   FFTW_ROOT               ... if set (or $FFTW_ROOT / $FFTWDIR), the libraries are
#                               exclusively searched under this path
#   FFTWROOT FFTW_DIR FFTW3_ROOT EBROOTFFTW FFTW_HOME (variable or environment, as
#                               exported by environment modules) ... searched first, with
#                               pkg-config and the system locations as fallback
#   FFTW_LIBRARY            ... fftw library to use
#   FFTW_INCLUDE_DIR        ... fftw include directory
#

# Installation prefixes.
#
#  * FFTW_ROOT (CMake variable or environment) and the older FFTWDIR environment variable
#    name *the* installation to use: only that tree is searched.
#  * The variables exported by environment modules (FFTWROOT, FFTW_DIR, FFTW3_ROOT,
#    EBROOTFFTW, FFTW_HOME) are hints: they are searched first, but the system and
#    pkg-config locations remain as a fallback.
if( NOT FFTW_ROOT AND DEFINED ENV{FFTW_ROOT} )
  set( FFTW_ROOT "$ENV{FFTW_ROOT}" )
endif()
if( NOT FFTW_ROOT AND DEFINED ENV{FFTWDIR} )
  set( FFTW_ROOT "$ENV{FFTWDIR}" )
endif()

set( _fftw_hint_dirs )
foreach( _v IN ITEMS FFTWROOT FFTW_DIR FFTW3_ROOT EBROOTFFTW FFTW_HOME )
  foreach( _d IN ITEMS "${${_v}}" "$ENV{${_v}}" )
    if( _d AND IS_DIRECTORY "${_d}" )
      list( APPEND _fftw_hint_dirs "${_d}" )
    endif()
  endforeach()
endforeach()
if( _fftw_hint_dirs )
  list( REMOVE_DUPLICATES _fftw_hint_dirs )
endif()

# find_library()/find_path() results are cached and do not notice that a different
# module (a different prefix) was loaded since the previous configure.  Forget the
# automatically found entries when the inputs change; entries the user set are kept.
string( MD5 _fftw_sig "${FFTW_ROOT}|${_fftw_hint_dirs}|$ENV{PKG_CONFIG_PATH}|${FFTW_USE_STATIC_LIBS}" )
if( DEFINED UPPASD_FFTW_SIGNATURE AND NOT "${UPPASD_FFTW_SIGNATURE}" STREQUAL "${_fftw_sig}" )
  foreach( _v IN ITEMS FFTW_LIB FFTWF_LIB FFTWL_LIB FFTW_THREADS_LIB FFTW_INCLUDES )
    get_property( _help CACHE ${_v} PROPERTY HELPSTRING )
    if( _help STREQUAL "Path to a library." OR _help STREQUAL "Path to a file." )
      unset( ${_v} CACHE )
    endif()
  endforeach()
endif()
set( UPPASD_FFTW_SIGNATURE "${_fftw_sig}" CACHE INTERNAL "Fingerprint of the FFTW search inputs" )

# Check if we can use PkgConfig
find_package(PkgConfig)

#Determine from PKG
if( PKG_CONFIG_FOUND AND NOT FFTW_ROOT )
  pkg_check_modules( PKG_FFTW QUIET "fftw3" )
endif()

#Check whether to search static or dynamic libs
set( CMAKE_FIND_LIBRARY_SUFFIXES_SAV ${CMAKE_FIND_LIBRARY_SUFFIXES} )

if( ${FFTW_USE_STATIC_LIBS} )
  set( CMAKE_FIND_LIBRARY_SUFFIXES ${CMAKE_STATIC_LIBRARY_SUFFIX} )
else()
  set( CMAKE_FIND_LIBRARY_SUFFIXES ${CMAKE_SHARED_LIBRARY_SUFFIX} )
endif()

if( FFTW_ROOT )

  #find libs
  find_library(
    FFTW_LIB
    NAMES "fftw3"
    PATHS ${FFTW_ROOT}
    PATH_SUFFIXES "lib" "lib64"
    NO_DEFAULT_PATH
  )

  find_library(
    FFTWF_LIB
    NAMES "fftw3f"
    PATHS ${FFTW_ROOT}
    PATH_SUFFIXES "lib" "lib64"
    NO_DEFAULT_PATH
  )

  find_library(
    FFTWL_LIB
    NAMES "fftw3l"
    PATHS ${FFTW_ROOT}
    PATH_SUFFIXES "lib" "lib64"
    NO_DEFAULT_PATH
  )

  find_library(
    FFTW_THREADS_LIB
    NAMES "fftw3_threads" "fftw3_omp"
    PATHS ${FFTW_ROOT}
    PATH_SUFFIXES "lib" "lib64"
    NO_DEFAULT_PATH
  )

  #find includes
  find_path(
    FFTW_INCLUDES
    NAMES "fftw3.h"
    PATHS ${FFTW_ROOT}
    PATH_SUFFIXES "include"
    NO_DEFAULT_PATH
  )

else()

  find_library(
    FFTW_LIB
    NAMES "fftw3"
    HINTS ${_fftw_hint_dirs}
    PATHS ${PKG_FFTW_LIBRARY_DIRS} ${LIB_INSTALL_DIR}
    PATH_SUFFIXES "lib" "lib64"
  )

  find_library(
    FFTWF_LIB
    NAMES "fftw3f"
    HINTS ${_fftw_hint_dirs}
    PATHS ${PKG_FFTW_LIBRARY_DIRS} ${LIB_INSTALL_DIR}
    PATH_SUFFIXES "lib" "lib64"
  )


  find_library(
    FFTWL_LIB
    NAMES "fftw3l"
    HINTS ${_fftw_hint_dirs}
    PATHS ${PKG_FFTW_LIBRARY_DIRS} ${LIB_INSTALL_DIR}
    PATH_SUFFIXES "lib" "lib64"
  )

  find_library(
    FFTW_THREADS_LIB
    NAMES "fftw3_threads" "fftw3_omp"
    HINTS ${_fftw_hint_dirs}
    PATHS ${PKG_FFTW_LIBRARY_DIRS} ${LIB_INSTALL_DIR}
    PATH_SUFFIXES "lib" "lib64"
  )

  find_path(
    FFTW_INCLUDES
    NAMES "fftw3.h"
    HINTS ${_fftw_hint_dirs}
    PATHS ${PKG_FFTW_INCLUDE_DIRS} ${INCLUDE_INSTALL_DIR}
    PATH_SUFFIXES "include"
  )

endif( FFTW_ROOT )

set(FFTW_LIBRARIES ${FFTW_LIB} ${FFTWF_LIB})

# The threaded API is optional. Keep the serial provider available on
# installations that only ship libfftw3, while exposing the threads library
# to the CPU-HAM convolution provider when it exists.
if(FFTW_THREADS_LIB)
  list(APPEND FFTW_LIBRARIES ${FFTW_THREADS_LIB})
  list(APPEND FFTW_LIB ${FFTW_THREADS_LIB})
endif()

if(FFTWL_LIB)
  set(FFTW_LIBRARIES ${FFTW_LIBRARIES} ${FFTWL_LIB})
endif()

set( CMAKE_FIND_LIBRARY_SUFFIXES ${CMAKE_FIND_LIBRARY_SUFFIXES_SAV} )

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(FFTW DEFAULT_MSG
                                  FFTW_INCLUDES FFTW_LIBRARIES)

mark_as_advanced(FFTW_INCLUDES FFTW_LIBRARIES FFTW_LIB FFTW_THREADS_LIB FFTWF_LIB FFTWL_LIB)
