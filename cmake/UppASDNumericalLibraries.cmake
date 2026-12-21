##############################################################################################
# UppASD host BLAS / LAPACK discovery
#
# `include()` this file once, after the languages and the Fortran flags are known.  It
# resolves the *host* linear-algebra provider (independent of the GPU backend: cuBLAS,
# rocBLAS & co. are never considered here) and leaves behind
#
#   uppasd_linalg            INTERFACE target to link against (also UPPASD_LINALG_LIBRARIES)
#   UPPASD_BLAS_PROVIDER     OpenBLAS | Intel MKL | Generic | ...   (what was resolved)
#   UPPASD_LINALG_METHOD     how it was found (FindBLAS / FindBLAS+pkg-config / MKL config / ...)
#   UPPASD_LINALG_ABI        LP64 (verified by running tests/numerics/blas_lapack_check.f90)
#   BLAS_LIBRARIES, LAPACK_LIBRARIES (+ *_LINKER_FLAGS)  as FindBLAS/FindLAPACK report them
#
# and the function uppasd_print_numerical_summary().
#
# Precedence (first match wins; an explicit request is never silently replaced):
#   1. USE_MKL=ON                      -> oneMKL through its CMake config package (LP64).
#   2. BLA_VENDOR given (cache, -D or  -> exactly that vendor, no fallback to another one.
#      environment)                       "All" lets CMake pick, which may include MKL.
#   3. BLAS_LIBRARIES/LAPACK_LIBRARIES -> used as given (and verified).
#      given
#   4. nothing given ("auto")          -> OpenBLAS from the module environment, if one is
#                                         advertised (OPENBLAS_ROOT & co.), then Generic
#                                         (reference BLAS/LAPACK or the system alternative),
#                                         OpenBLAS (system / pkg-config), FlexiBLAS, FLAME,
#                                         Apple.  MKL is never picked implicitly: having
#                                         oneAPI in the environment must not change a build.
#
# Every candidate has to (a) provide BLAS and LAPACK, (b) be the provider that was asked
# for, (c) not be an ILP64 build and (d) link and *pass tests/numerics/blas_lapack_check.f90*
# when executed.  Merely finding a file or a pkg-config entry is not accepted as proof.
#
# Search hints that are consulted (OpenBLAS; scoped to this search, CMAKE_PREFIX_PATH of
# the rest of the build is left alone):
#   CMake variables / environment:  OpenBLAS_ROOT OPENBLAS_ROOT OPENBLASROOT OPENBLAS_DIR
#                                   OPENBLASDIR OpenBLAS_DIR EBROOTOPENBLAS OPENBLAS_HOME
#   Each may name an installation prefix, its lib directory, a pkgconfig directory or the
#   lib/cmake/OpenBLAS config directory.  Non-existent directories are reported and ignored.
#   CMAKE_PREFIX_PATH and (as a last resort) LIBRARY_PATH are searched as well, and
#   pkg-config (`openblas`) is used as a fallback when available.
##############################################################################################

set(UPPASD_NUMERICS_CHECK_SOURCE
    "${CMAKE_CURRENT_LIST_DIR}/../tests/numerics/blas_lapack_check.f90")

set(UPPASD_BLAS_PKGCONFIG "AUTO" CACHE STRING
    "Use pkg-config metadata (module 'openblas') as an OpenBLAS discovery fallback: AUTO, ON or OFF")
set_property(CACHE UPPASD_BLAS_PKGCONFIG PROPERTY STRINGS AUTO ON OFF)
option(UPPASD_DEPENDENCY_DIAGNOSTICS
   "Print detailed BLAS/LAPACK/FFTW discovery diagnostics while configuring" OFF)

set(_UPPASD_OPENBLAS_VARS
    OpenBLAS_ROOT OPENBLAS_ROOT OPENBLASROOT OPENBLAS_DIR OPENBLASDIR OpenBLAS_DIR
    EBROOTOPENBLAS OPENBLAS_HOME)

# Legacy: older UppASD versions wrote BLA_VENDOR=Generic into the cache themselves.  That
# entry carries this help string; a user-supplied one never does.
set(_UPPASD_LEGACY_BLA_HELP "BLAS/LAPACK implementation when USE_MKL=OFF")

function(_uppasd_diag)
   if(UPPASD_DEPENDENCY_DIAGNOSTICS)
      message(STATUS "  [numlib] ${ARGN}")
   endif()
endfunction()

# Reduce whatever a module put into an OpenBLAS variable to an installation prefix.
function(_uppasd_openblas_prefix dir outvar)
   set(${outvar} "" PARENT_SCOPE)
   if("${dir}" STREQUAL "")
      return()
   endif()
   get_filename_component(_d "${dir}" ABSOLUTE)
   if(NOT IS_DIRECTORY "${_d}")
      return()
   endif()
   if(EXISTS "${_d}/OpenBLASConfig.cmake" OR EXISTS "${_d}/openblas-config.cmake"
         OR EXISTS "${_d}/OpenBLAS-config.cmake")
      get_filename_component(_d "${_d}/../../.." ABSOLUTE)          # <prefix>/lib/cmake/OpenBLAS
   elseif(EXISTS "${_d}/openblas.pc" OR EXISTS "${_d}/openblas64.pc")
      get_filename_component(_d "${_d}/../.." ABSOLUTE)             # <prefix>/lib/pkgconfig
   else()
      file(GLOB _libs "${_d}/libopenblas*")
      if(_libs AND NOT IS_DIRECTORY "${_d}/lib" AND NOT IS_DIRECTORY "${_d}/lib64")
         get_filename_component(_d "${_d}/.." ABSOLUTE)             # <prefix>/lib
      endif()
   endif()
   set(${outvar} "${_d}" PARENT_SCOPE)
endfunction()

# Collect OpenBLAS prefixes advertised by CMake variables (UPPASD_OPENBLAS_HINTS_VAR),
# the environment (UPPASD_OPENBLAS_HINTS_ENV) and a human readable account of what was
# looked at (UPPASD_OPENBLAS_HINT_REPORT).
function(_uppasd_collect_openblas_hints)
   set(_var_hints)
   set(_env_hints)
   set(_report)
   set(_invalid)
   foreach(_v IN LISTS _UPPASD_OPENBLAS_VARS)
      if(DEFINED ${_v} AND NOT "${${_v}}" STREQUAL "")
         _uppasd_openblas_prefix("${${_v}}" _p)
         if(_p)
            list(APPEND _var_hints "${_p}")
            list(APPEND _report "${_v}=${${_v}} (CMake variable) -> ${_p}")
         else()
            list(APPEND _report "${_v}=${${_v}} (CMake variable) -> ignored, not an existing directory")
            list(APPEND _invalid "${_v}=${${_v}} (CMake variable)")
         endif()
      endif()
      if(DEFINED ENV{${_v}} AND NOT "$ENV{${_v}}" STREQUAL "")
         _uppasd_openblas_prefix("$ENV{${_v}}" _p)
         if(_p)
            list(APPEND _env_hints "${_p}")
            list(APPEND _report "${_v}=$ENV{${_v}} (environment) -> ${_p}")
         else()
            list(APPEND _report "${_v}=$ENV{${_v}} (environment) -> ignored, not an existing directory")
            list(APPEND _invalid "${_v}=$ENV{${_v}} (environment)")
         endif()
      endif()
   endforeach()
   list(REMOVE_DUPLICATES _var_hints)
   list(REMOVE_DUPLICATES _env_hints)
   set(UPPASD_OPENBLAS_HINTS_VAR "${_var_hints}" PARENT_SCOPE)
   set(UPPASD_OPENBLAS_HINTS_ENV "${_env_hints}" PARENT_SCOPE)
   set(UPPASD_OPENBLAS_HINT_REPORT "${_report}" PARENT_SCOPE)
   set(UPPASD_OPENBLAS_HINTS_INVALID "${_invalid}" PARENT_SCOPE)
endfunction()

# Name -> provider.  Only the *file names* are inspected (never directory names: a
# libblas.so inside .../OpenBLAS/... is still a "Generic" request).
function(_uppasd_classify_provider libs outvar)
   set(_names "")
   foreach(_l IN LISTS libs)
      if(_l MATCHES "^-framework")
         string(APPEND _names " ${_l}")
      elseif(_l MATCHES "^-l")
         string(APPEND _names " ${_l}")
      elseif(NOT _l MATCHES "^-")
         get_filename_component(_n "${_l}" NAME)
         string(APPEND _names " ${_n}")
      endif()
   endforeach()
   string(TOLOWER "${_names}" _n)
   if(_n STREQUAL "")
      set(_p "implicit (compiler/wrapper provided)")
   elseif(_n MATCHES "mkl")
      set(_p "MKL")
   elseif(_n MATCHES "openblas")
      set(_p "OpenBLAS")
   elseif(_n MATCHES "flexiblas")
      set(_p "FlexiBLAS")
   elseif(_n MATCHES "blis|flame|aocl")
      set(_p "AOCL")
   elseif(_n MATCHES "accelerate|veclib")
      set(_p "Apple")
   elseif(_n MATCHES "atlas")
      set(_p "ATLAS")
   elseif(_n MATCHES "nvpl")
      set(_p "NVPL")
   elseif(_n MATCHES "armpl")
      set(_p "ArmPL")
   elseif(_n MATCHES "libsci|lsci")
      set(_p "CrayLibSci")
   elseif(_n MATCHES "essl")
      set(_p "ESSL")
   elseif(_n MATCHES "blas|lapack")
      set(_p "Generic")
   else()
      set(_p "unrecognised")
   endif()
   set(${outvar} "${_p}" PARENT_SCOPE)
endfunction()

# Which providers satisfy a BLA_VENDOR request?  Empty = no check possible / anything goes.
function(_uppasd_vendor_accepts vendor provider outvar)
   set(_ok TRUE)
   if(vendor STREQUAL "OpenBLAS")
      if(NOT provider STREQUAL "OpenBLAS")
         set(_ok FALSE)
      endif()
   elseif(vendor MATCHES "^Intel")
      if(NOT provider STREQUAL "MKL")
         set(_ok FALSE)
      endif()
   elseif(vendor STREQUAL "Generic")
      if(NOT provider MATCHES "^(Generic|implicit.*)$")
         set(_ok FALSE)
      endif()
   elseif(vendor STREQUAL "FlexiBLAS")
      if(NOT provider STREQUAL "FlexiBLAS")
         set(_ok FALSE)
      endif()
   elseif(vendor STREQUAL "FLAME")
      if(NOT provider STREQUAL "AOCL")
         set(_ok FALSE)
      endif()
   elseif(vendor STREQUAL "Apple" OR vendor STREQUAL "NAS")
      if(NOT provider STREQUAL "Apple")
         set(_ok FALSE)
      endif()
   elseif(vendor STREQUAL "ATLAS")
      if(NOT provider STREQUAL "ATLAS")
         set(_ok FALSE)
      endif()
   elseif(vendor MATCHES "^Arm")
      if(NOT provider STREQUAL "ArmPL")
         set(_ok FALSE)
      endif()
   endif()
   set(${outvar} ${_ok} PARENT_SCOPE)
endfunction()

# Does the library list look like an ILP64 build?  (Names only; the run test below is the
# authoritative check, since e.g. some distributions ship ILP64 OpenBLAS with plain names.)
function(_uppasd_looks_ilp64 libs outvar)
   set(_r FALSE)
   foreach(_l IN LISTS libs)
      get_filename_component(_n "${_l}" NAME)
      if(_n MATCHES "ilp64|blas64|lapack64")
         set(_r TRUE)
      endif()
   endforeach()
   set(${outvar} ${_r} PARENT_SCOPE)
endfunction()

# Link and run the numerical acceptance test against `libs` (+ link flags).
# Sets <prefix>_OK (TRUE/FALSE) and <prefix>_LOG (why not / what happened).
function(_uppasd_numerics_check tag libs flags outvar_ok outvar_log)
   set(_ok FALSE)
   set(_log "")
   if(NOT EXISTS "${UPPASD_NUMERICS_CHECK_SOURCE}")
      set(_log "numerical check source not found: ${UPPASD_NUMERICS_CHECK_SOURCE}")
   else()
      set(_run_var  UPPASD_NUMCHK_RUN_${tag})
      set(_comp_var UPPASD_NUMCHK_COMPILE_${tag})
      unset(${_run_var} CACHE)
      unset(${_comp_var} CACHE)
      set(_cmake_flags)
      if(flags)
         list(APPEND _cmake_flags "-DCMAKE_EXE_LINKER_FLAGS:STRING=${flags}")
      endif()
      if(CMAKE_CROSSCOMPILING)
         try_compile(${_comp_var} "${CMAKE_BINARY_DIR}/uppasd_numchk/${tag}"
            SOURCES "${UPPASD_NUMERICS_CHECK_SOURCE}"
            CMAKE_FLAGS ${_cmake_flags}
            LINK_LIBRARIES ${libs}
            OUTPUT_VARIABLE _cout)
         if(${_comp_var})
            set(_ok TRUE)
            set(_log "links (cross-compiling: execution not verified)")
         else()
            set(_log "the test program does not link:\n${_cout}")
         endif()
      else()
         try_run(${_run_var} ${_comp_var} "${CMAKE_BINARY_DIR}/uppasd_numchk/${tag}"
            "${UPPASD_NUMERICS_CHECK_SOURCE}"
            CMAKE_FLAGS ${_cmake_flags}
            LINK_LIBRARIES ${libs}
            COMPILE_OUTPUT_VARIABLE _cout
            RUN_OUTPUT_VARIABLE _rout)
         if(NOT ${_comp_var})
            string(LENGTH "${_cout}" _len)
            if(_len GREATER 1500)
               math(EXPR _off "${_len}-1500")
               string(SUBSTRING "${_cout}" ${_off} -1 _cout)
            endif()
            set(_log "a Fortran test program calling DGEMM/DSYEV/ZHEEV/... does not link (candidate exists but is unusable):\n${_cout}")
         elseif("${${_run_var}}" STREQUAL "0" AND "${_rout}" MATCHES "BLAS_LAPACK_CHECK PASS")
            set(_ok TRUE)
            set(_log "linked and passed the numerical check")
         else()
            string(LENGTH "${_rout}" _len)
            if(_len GREATER 1500)
               string(SUBSTRING "${_rout}" 0 1500 _rout)
            endif()
            set(_log "the test program links but failed at run time (exit status ${${_run_var}}).  This is the signature of an integer-ABI mismatch (ILP64 library used with 32-bit integers) or of a broken installation:\n${_rout}")
         endif()
      endif()
      unset(${_run_var} CACHE)
      unset(${_comp_var} CACHE)
   endif()
   set(${outvar_ok} ${_ok} PARENT_SCOPE)
   set(${outvar_log} "${_log}" PARENT_SCOPE)
endfunction()

# Forget cached FindBLAS/FindLAPACK/pkg-config search results (find_library results and
# *_WORKS link-test verdicts are keyed by library *name*, not by search path, and would
# otherwise survive a change of vendor, module or prefix).  User-supplied entries
# (BLAS_LIBRARIES, LAPACK_LIBRARIES, *_ROOT, *_DIR) are never touched.
function(_uppasd_clear_stale_linalg_cache)
   get_cmake_property(_vars CACHE_VARIABLES)
   set(_n 0)
   foreach(_v IN LISTS _vars)
      if(_v MATCHES "^(BLAS|LAPACK|BLAS95|LAPACK95|PKGC_BLAS|PKGC_LAPACK)_"
            OR _v MATCHES "^__pkg_config_checked_PKGC_(BLAS|LAPACK)")
         if(NOT _v MATCHES "^(BLAS|LAPACK)_(LIBRARIES|ROOT|DIR)$")
            get_property(_type CACHE ${_v} PROPERTY TYPE)
            get_property(_help CACHE ${_v} PROPERTY HELPSTRING)
            if(_type STREQUAL "INTERNAL" OR _help STREQUAL "Path to a library.")
               unset(${_v} CACHE)
               math(EXPR _n "${_n}+1")
            endif()
         endif()
      endif()
   endforeach()
   if(_n GREATER 0)
      message(STATUS "Numerical-library settings changed since the last configure: "
                     "discarded ${_n} cached BLAS/LAPACK search result(s)")
   endif()
endfunction()

# Compose and raise the failure message.
function(_uppasd_linalg_fail headline)
   set(_m "${headline}\n")
   string(APPEND _m "\n  Requested BLAS vendor : ${UPPASD_BLAS_VENDOR_REQUEST}")
   string(APPEND _m "\n  Integer interface     : ${UPPASD_BLAS_INTEGER_REQUEST}")
   if(UPPASD_OPENBLAS_HINT_REPORT)
      string(APPEND _m "\n  OpenBLAS hints seen   :")
      foreach(_r IN LISTS UPPASD_OPENBLAS_HINT_REPORT)
         string(APPEND _m "\n      ${_r}")
      endforeach()
   else()
      string(APPEND _m "\n  OpenBLAS hints seen   : none (OpenBLAS_ROOT/OPENBLAS_ROOT/OPENBLASROOT/OPENBLAS_DIR/OPENBLASDIR unset)")
   endif()
   string(APPEND _m "\n  CMAKE_PREFIX_PATH     : ${CMAKE_PREFIX_PATH}")
   if(NOT "$ENV{LIBRARY_PATH}" STREQUAL "")
      string(APPEND _m "\n  LIBRARY_PATH          : $ENV{LIBRARY_PATH}")
   endif()
   # What does this shell actually export?  (A module that is not loaded in the shell that
   # runs cmake is the most common reason for "nothing found" on a cluster.)
   if("$ENV{LOADEDMODULES}" STREQUAL "")
      string(APPEND _m "\n  Loaded modules        : none (LOADEDMODULES is empty: no environment module is active in this shell)")
   else()
      string(APPEND _m "\n  Loaded modules        : $ENV{LOADEDMODULES}")
   endif()
   execute_process(COMMAND "${CMAKE_COMMAND}" -E environment OUTPUT_VARIABLE _env ERROR_QUIET)
   string(REPLACE "\n" ";" _env_lines "${_env}")
   set(_env_blas "")
   foreach(_line IN LISTS _env_lines)
      if(_line MATCHES "^([^=]*([Bb][Ll][Aa][Ss]|[Ll][Aa][Pp][Aa][Cc][Kk]|MKL)[^=]*)=")
         string(APPEND _env_blas " ${CMAKE_MATCH_1}")
      endif()
   endforeach()
   if(_env_blas)
      string(APPEND _m "\n  BLAS-related env vars : ${_env_blas}")
   else()
      string(APPEND _m "\n  BLAS-related env vars : none exported (nothing with BLAS/LAPACK/MKL in its name)")
   endif()
   find_program(_uppasd_dbg_fc NAMES gfortran NO_CMAKE_PATH NO_CMAKE_ENVIRONMENT_PATH NO_CMAKE_SYSTEM_PATH)
   string(APPEND _m "\n  Fortran compiler      : ${CMAKE_Fortran_COMPILER} (first gfortran on PATH: ${_uppasd_dbg_fc})")
   unset(_uppasd_dbg_fc CACHE)
   if(UPPASD_PKGCONFIG_EXECUTABLE)
      string(APPEND _m "\n  pkg-config            : ${UPPASD_PKGCONFIG_EXECUTABLE} (module 'openblas' "
                       "${UPPASD_PKGCONFIG_OPENBLAS_STATE}; PKG_CONFIG_PATH=$ENV{PKG_CONFIG_PATH})")
   else()
      string(APPEND _m "\n  pkg-config            : not available (optional)")
   endif()
   if(UPPASD_LINALG_ATTEMPTS)
      string(APPEND _m "\n\n  What was tried:")
      foreach(_a IN LISTS UPPASD_LINALG_ATTEMPTS)
         string(APPEND _m "\n    - ${_a}")
      endforeach()
   endif()
   string(APPEND _m "\n\n  Things to try:"
      "\n    * load/point to the library:  -DCMAKE_PREFIX_PATH=/path/to/openblas   or   -DOpenBLAS_ROOT=/path/to/openblas"
      "\n    * choose the provider:        -DBLA_VENDOR=OpenBLAS | Generic | FlexiBLAS | FLAME | Intel10_64lp (or -DUSE_MKL=ON)"
      "\n    * give libraries explicitly:  -DBLAS_LIBRARIES=/path/libopenblas.so -DLAPACK_LIBRARIES=/path/libopenblas.so"
      "\n    * use pkg-config metadata:    -DBLA_VENDOR=OpenBLAS -DBLA_PREFER_PKGCONFIG=ON -DBLA_PKGCONFIG_BLAS=openblas -DBLA_PKGCONFIG_LAPACK=openblas  (CMake >= 3.25)"
      "\n    * after loading a different module, use a fresh build directory (or delete CMakeCache.txt)"
      "\n    * more detail:                -DUPPASD_DEPENDENCY_DIAGNOSTICS=ON, and ${CMAKE_BINARY_DIR}/CMakeFiles/CMakeError.log"
      "\n    UppASD needs the LP64 interface (32-bit integers); ILP64 libraries are not supported.")
   message(FATAL_ERROR "${_m}")
endfunction()

##############################################################################################
# 0. What is requested?
##############################################################################################
set(UPPASD_LINALG_ATTEMPTS "")
set(UPPASD_BLAS_PROVIDER "")
set(UPPASD_LINALG_METHOD "")
set(UPPASD_LINALG_ABI "LP64")
set(UPPASD_LINALG_THREADING "unknown")
set(UPPASD_LINALG_ABI_NOTE "")

# --- integer interface ----------------------------------------------------------------------
# The Fortran sources use default INTEGER everywhere (including every BLAS/LAPACK call),
# i.e. the LP64 interface, whatever UPPASD_PRECISION is.  FindBLAS can express this from
# CMake 3.22; older versions have no such switch, so the run test below is the safeguard.
if(CMAKE_VERSION VERSION_GREATER_EQUAL "3.22")
   if(NOT DEFINED BLA_SIZEOF_INTEGER)
      set(BLA_SIZEOF_INTEGER 4 CACHE STRING "BLAS/LAPACK integer interface size (UppASD requires 4 = LP64)")
   endif()
endif()
if(DEFINED BLA_SIZEOF_INTEGER AND NOT "${BLA_SIZEOF_INTEGER}" STREQUAL "")
   set(UPPASD_BLAS_INTEGER_REQUEST "BLA_SIZEOF_INTEGER=${BLA_SIZEOF_INTEGER}")
   if("${BLA_SIZEOF_INTEGER}" STREQUAL "8")
      message(FATAL_ERROR
         "BLA_SIZEOF_INTEGER=8 requests an ILP64 BLAS/LAPACK, which UppASD does not support: its "
         "Fortran sources pass default (32-bit) INTEGER arguments to BLAS/LAPACK.  Use BLA_SIZEOF_INTEGER=4 "
         "(the default with CMake >= 3.22) and an LP64 library build.  (This is unrelated to "
         "UPPASD_PRECISION, which selects the floating-point kind.)")
   elseif(NOT "${BLA_SIZEOF_INTEGER}" STREQUAL "4" AND NOT "${BLA_SIZEOF_INTEGER}" STREQUAL "ANY")
      message(FATAL_ERROR "BLA_SIZEOF_INTEGER must be 4 (LP64; required by UppASD) or ANY, got '${BLA_SIZEOF_INTEGER}'")
   endif()
else()
   set(UPPASD_BLAS_INTEGER_REQUEST "LP64 required (CMake ${CMAKE_VERSION} cannot express it to FindBLAS; verified by the run test)")
endif()

# A compiler flag that widens default INTEGER silently turns every BLAS call into an ILP64
# call, and contradicts any LP64 library.
set(_uppasd_i8_flags "")
string(TOUPPER "${CMAKE_BUILD_TYPE}" _uppasd_bt)
foreach(_f IN ITEMS "${CMAKE_Fortran_FLAGS}" "${CMAKE_Fortran_FLAGS_${_uppasd_bt}}")
   if(_f MATCHES "(^| )(-fdefault-integer-8|-fdefault-integer=8|-i8|-integer-size[ =]+64|-qintsize=8|-Mi8|-fi8|/integer-size:64|/4I8)( |$)")
      set(_uppasd_i8_flags "${_uppasd_i8_flags} ${CMAKE_MATCH_2}")
   endif()
endforeach()
if(_uppasd_i8_flags)
   message(FATAL_ERROR
      "The Fortran flags contain${_uppasd_i8_flags}, which makes default INTEGER 64-bit.  UppASD calls "
      "LP64 BLAS/LAPACK with default INTEGER arguments and is not supported with 64-bit default integers.  "
      "Remove the flag (CMAKE_Fortran_FLAGS / FFLAGS environment variable).")
endif()
unset(_uppasd_i8_flags)

# --- pkg-config -----------------------------------------------------------------------------
set(UPPASD_PKGCONFIG_EXECUTABLE "")
set(UPPASD_PKGCONFIG_OPENBLAS_STATE "")
if(NOT UPPASD_BLAS_PKGCONFIG STREQUAL "OFF")
   find_program(UPPASD_PKGCONFIG_BIN NAMES pkg-config pkgconf DOC "pkg-config executable (optional)")
   mark_as_advanced(UPPASD_PKGCONFIG_BIN)
   if(UPPASD_PKGCONFIG_BIN)
      set(UPPASD_PKGCONFIG_EXECUTABLE "${UPPASD_PKGCONFIG_BIN}")
      # Not pkg_check_modules(): its results are cached and survive a changed PKG_CONFIG_PATH.
      execute_process(COMMAND "${UPPASD_PKGCONFIG_BIN}" --exists openblas
         RESULT_VARIABLE _rc OUTPUT_QUIET ERROR_QUIET)
      if(_rc EQUAL 0)
         set(UPPASD_PKGCONFIG_OPENBLAS_STATE "found")
         execute_process(COMMAND "${UPPASD_PKGCONFIG_BIN}" --variable=libdir openblas
            OUTPUT_VARIABLE UPPASD_PKGCONFIG_OPENBLAS_LIBDIR OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
      else()
         set(UPPASD_PKGCONFIG_OPENBLAS_STATE "not found")
      endif()
   endif()
endif()

# --- explicit requests --------------------------------------------------------------------
set(UPPASD_BLAS_VENDOR_REQUEST "auto")
set(_uppasd_req "")
if(DEFINED BLA_VENDOR AND NOT "${BLA_VENDOR}" STREQUAL "")
   get_property(_help CACHE BLA_VENDOR PROPERTY HELPSTRING)
   if("${_help}" STREQUAL "${_UPPASD_LEGACY_BLA_HELP}" AND "${BLA_VENDOR}" STREQUAL "Generic")
      message(STATUS "Ignoring BLA_VENDOR=Generic cached by an older UppASD configure; "
                     "treating the vendor as 'auto' (pass -DBLA_VENDOR=Generic to force it)")
      unset(BLA_VENDOR CACHE)
   else()
      set(_uppasd_req "${BLA_VENDOR}")
   endif()
elseif(NOT "$ENV{BLA_VENDOR}" STREQUAL "")
   set(_uppasd_req "$ENV{BLA_VENDOR}")
endif()
if(_uppasd_req)
   set(UPPASD_BLAS_VENDOR_REQUEST "${_uppasd_req}")
endif()

set(_uppasd_user_libs FALSE)
get_property(_bl CACHE BLAS_LIBRARIES PROPERTY VALUE)
get_property(_ll CACHE LAPACK_LIBRARIES PROPERTY VALUE)
if(_bl OR _ll)
   set(_uppasd_user_libs TRUE)
endif()

_uppasd_collect_openblas_hints()
foreach(_r IN LISTS UPPASD_OPENBLAS_HINT_REPORT)
   _uppasd_diag("hint: ${_r}")
endforeach()

# Environment/state fingerprint: when it changes, cached search results are stale.
string(MD5 _uppasd_sig
   "${_uppasd_req}|${BLA_SIZEOF_INTEGER}|${USE_MKL}|${UPPASD_OPENBLAS_HINTS_VAR}|${UPPASD_OPENBLAS_HINTS_ENV}|${CMAKE_PREFIX_PATH}|$ENV{PKG_CONFIG_PATH}|$ENV{LIBRARY_PATH}|${BLA_PREFER_PKGCONFIG}|${BLA_PKGCONFIG_BLAS}|${BLA_PKGCONFIG_LAPACK}|${_bl}|${_ll}|${CMAKE_Fortran_COMPILER}")
if(NOT "${UPPASD_LINALG_SIGNATURE}" STREQUAL "${_uppasd_sig}")
   if(DEFINED UPPASD_LINALG_SIGNATURE)
      _uppasd_clear_stale_linalg_cache()
   endif()
   set(UPPASD_LINALG_SIGNATURE "${_uppasd_sig}" CACHE INTERNAL "Fingerprint of the BLAS/LAPACK search inputs")
endif()

##############################################################################################
# 1. Intel oneMKL (explicit USE_MKL=ON only)
##############################################################################################
if(USE_MKL)
   if(_uppasd_req AND NOT _uppasd_req MATCHES "^(Intel|All)")
      message(FATAL_ERROR
         "Conflicting linear-algebra requests: USE_MKL=ON selects Intel MKL but BLA_VENDOR=${_uppasd_req}.  "
         "Drop one of them (USE_MKL=ON uses MKL's own CMake config package; BLA_VENDOR is only for USE_MKL=OFF).")
   endif()
   if(_uppasd_user_libs)
      message(WARNING "USE_MKL=ON: BLAS_LIBRARIES/LAPACK_LIBRARIES are ignored; MKL provides both.")
   endif()
   if(CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
      set(_uppasd_mkl_interface gf_lp64)
   else()
      set(_uppasd_mkl_interface intel_lp64)
   endif()
   # Let UppASD own OpenMP parallelism.  This avoids loading a second libiomp5 from an MKL
   # installation that differs from the compiler's oneAPI release.  Advanced users can
   # select intel_thread explicitly.
   set(UPPASD_MKL_THREADING "sequential" CACHE STRING
       "MKL threading layer (sequential, intel_thread, or gnu_thread)")
   set_property(CACHE UPPASD_MKL_THREADING PROPERTY STRINGS sequential intel_thread gnu_thread)
   set(MKL_THREADING "${UPPASD_MKL_THREADING}" CACHE STRING "MKL threading layer" FORCE)
   set(MKL_INTERFACE_FULL "${_uppasd_mkl_interface}" CACHE STRING "MKL Fortran interface" FORCE)
   set(_uppasd_mkl_hints)
   foreach(_h IN ITEMS "${MKLROOT}" "$ENV{MKLROOT}" "$ENV{MKL_ROOT}" "$ENV{EBROOTIMKL}/mkl/latest")
      if(_h AND IS_DIRECTORY "${_h}")
         list(APPEND _uppasd_mkl_hints "${_h}")
      endif()
   endforeach()
   list(REMOVE_DUPLICATES _uppasd_mkl_hints)
   find_package(MKL CONFIG QUIET HINTS ${_uppasd_mkl_hints})
   if(NOT TARGET MKL::MKL)
      message(FATAL_ERROR
         "USE_MKL=ON, but the oneMKL CMake package (MKLConfig.cmake, providing MKL::MKL) was not found.\n"
         "  MKLROOT=$ENV{MKLROOT}\n"
         "  CMAKE_PREFIX_PATH=${CMAKE_PREFIX_PATH}\n"
         "Source the oneAPI environment (setvars.sh / `module load mkl`), or pass -DMKL_DIR=<mkl>/lib/cmake/mkl "
         "or -DMKLROOT=<mkl prefix>.  To build without MKL use -DUSE_MKL=OFF (optionally -DBLA_VENDOR=...).")
   endif()
   add_library(uppasd_linalg INTERFACE)
   target_link_libraries(uppasd_linalg INTERFACE MKL::MKL)
   set(UPPASD_BLAS_PROVIDER "Intel MKL (${MKL_INTERFACE_FULL}, ${UPPASD_MKL_THREADING} threading)")
   set(UPPASD_LINALG_METHOD "MKL CMake config package (MKL_DIR=${MKL_DIR})")
   set(BLAS_LIBRARIES "MKL::MKL")
   set(LAPACK_LIBRARIES "MKL::MKL")
   _uppasd_numerics_check(mkl "MKL::MKL" "" _ok _log)
   if(_ok)
      set(UPPASD_LINALG_ABI "LP64 (verified: ${_log})")
   else()
      message(WARNING "The MKL numerical check did not pass; the build may still work, but check the MKL "
                      "environment (setvars.sh) and threading layer.\n${_log}")
      set(UPPASD_LINALG_ABI "LP64 (MKL ${MKL_INTERFACE_FULL}; numerical check FAILED, see warning)")
   endif()
   if(UPPASD_MKL_THREADING STREQUAL "sequential")
      set(UPPASD_LINALG_THREADING "sequential")
   else()
      set(UPPASD_LINALG_THREADING "${UPPASD_MKL_THREADING}")
   endif()
   set(UPPASD_MKL_FUNCTIONALITY ON)

##############################################################################################
# 2. Host BLAS/LAPACK through CMake's FindBLAS / FindLAPACK
##############################################################################################
else()
   set(UPPASD_MKL_FUNCTIONALITY OFF)

   foreach(_r IN LISTS UPPASD_OPENBLAS_HINTS_INVALID)
      message(WARNING "OpenBLAS location hint ${_r} is not an existing directory; ignoring it.")
   endforeach()

   # --- candidate vendors ---------------------------------------------------------------
   if(_uppasd_req)
      set(_uppasd_cands "${_uppasd_req}")
   elseif(_uppasd_user_libs)
      set(_uppasd_cands "All")          # FindBLAS keeps the cached BLAS_LIBRARIES; verified below
      set(UPPASD_BLAS_VENDOR_REQUEST "libraries given explicitly")
   else()
      set(_uppasd_cands)
      if(UPPASD_OPENBLAS_HINTS_VAR OR UPPASD_OPENBLAS_HINTS_ENV)
         list(APPEND _uppasd_cands OpenBLAS)       # advertised by the environment -> preferred
      endif()
      list(APPEND _uppasd_cands Generic OpenBLAS FlexiBLAS FLAME Apple)
      list(REMOVE_DUPLICATES _uppasd_cands)
   endif()

   set(_uppasd_found FALSE)
   foreach(_cand IN LISTS _uppasd_cands)
      foreach(_stage IN ITEMS search pkgconfig)
         if(NOT _uppasd_found)
            # pkg-config is only a second stage, only for OpenBLAS-capable requests, and
            # never when the user already switched FindBLAS to pkg-config themselves.
            set(_uppasd_run_stage TRUE)
            if(_stage STREQUAL "pkgconfig")
               if(NOT (_cand STREQUAL "OpenBLAS" OR _cand STREQUAL "All")
                     OR _uppasd_user_libs
                     OR NOT UPPASD_PKGCONFIG_OPENBLAS_STATE STREQUAL "found"
                     OR BLA_PREFER_PKGCONFIG)
                  set(_uppasd_run_stage FALSE)
               endif()
            endif()
         else()
            set(_uppasd_run_stage FALSE)
         endif()

         if(_uppasd_run_stage)
            set(_uppasd_label "${_cand} (${_stage})")
            # clean slate for this attempt; entries the user cached stay visible
            set(BLA_VENDOR "${_cand}")
            unset(BLAS_LIBRARIES)
            unset(LAPACK_LIBRARIES)
            unset(BLAS_LINKER_FLAGS)
            unset(LAPACK_LINKER_FLAGS)
            unset(BLAS_FOUND)
            unset(LAPACK_FOUND)

            # Scoped search hints.  Order: explicit CMake variables, the user's own
            # CMAKE_PREFIX_PATH, then what environment modules export.
            set(_uppasd_saved_prefix "${CMAKE_PREFIX_PATH}")
            set(_uppasd_saved_libpath "${CMAKE_LIBRARY_PATH}")
            if(_cand STREQUAL "OpenBLAS" OR _cand STREQUAL "All")
               set(CMAKE_PREFIX_PATH ${UPPASD_OPENBLAS_HINTS_VAR} ${CMAKE_PREFIX_PATH} ${UPPASD_OPENBLAS_HINTS_ENV})
               if(_stage STREQUAL "pkgconfig" AND UPPASD_PKGCONFIG_OPENBLAS_LIBDIR)
                  list(APPEND CMAKE_LIBRARY_PATH "${UPPASD_PKGCONFIG_OPENBLAS_LIBDIR}")
               endif()
            endif()
            # LIBRARY_PATH is what the compiler itself would search for -lopenblas
            if(NOT "$ENV{LIBRARY_PATH}" STREQUAL "")
               file(TO_CMAKE_PATH "$ENV{LIBRARY_PATH}" _uppasd_libpath_env)
               list(APPEND CMAKE_LIBRARY_PATH ${_uppasd_libpath_env})
            endif()
            list(REMOVE_DUPLICATES CMAKE_PREFIX_PATH)
            list(REMOVE_DUPLICATES CMAKE_LIBRARY_PATH)

            set(_uppasd_pkg_vars FALSE)
            if(_stage STREQUAL "pkgconfig")
               set(BLA_PREFER_PKGCONFIG ON)
               if(CMAKE_VERSION VERSION_GREATER_EQUAL "3.25")
                  set(BLA_PKGCONFIG_BLAS openblas)
                  set(BLA_PKGCONFIG_LAPACK openblas)
               endif()
               set(_uppasd_pkg_vars TRUE)
            endif()

            _uppasd_diag("trying ${_uppasd_label}")
            find_package(BLAS QUIET)
            if(BLAS_FOUND)
               find_package(LAPACK QUIET)
            endif()

            set(CMAKE_PREFIX_PATH "${_uppasd_saved_prefix}")
            set(CMAKE_LIBRARY_PATH "${_uppasd_saved_libpath}")
            if(_uppasd_pkg_vars)
               unset(BLA_PREFER_PKGCONFIG)
               unset(BLA_PKGCONFIG_BLAS)
               unset(BLA_PKGCONFIG_LAPACK)
            endif()

            # ---- evaluate the candidate ------------------------------------------------
            if(NOT BLAS_FOUND)
               list(APPEND UPPASD_LINALG_ATTEMPTS "${_uppasd_label}: no BLAS library found")
            elseif(NOT LAPACK_FOUND)
               list(APPEND UPPASD_LINALG_ATTEMPTS
                  "${_uppasd_label}: BLAS found (${BLAS_LIBRARIES}) but no LAPACK that links with it")
            else()
               set(_uppasd_all_libs ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES})
               _uppasd_classify_provider("${_uppasd_all_libs}" _uppasd_prov)
               _uppasd_vendor_accepts("${_cand}" "${_uppasd_prov}" _uppasd_vendor_ok)
               _uppasd_looks_ilp64("${_uppasd_all_libs}" _uppasd_ilp64)
               if(NOT _uppasd_vendor_ok)
                  list(APPEND UPPASD_LINALG_ATTEMPTS
                     "${_uppasd_label}: resolved to ${_uppasd_prov} (${BLAS_LIBRARIES}), which is not what BLA_VENDOR=${_cand} asks for "
                     "(BLA_PREFER_PKGCONFIG or explicit *_LIBRARIES override the vendor?)")
               elseif(_uppasd_ilp64)
                  list(APPEND UPPASD_LINALG_ATTEMPTS
                     "${_uppasd_label}: ${BLAS_LIBRARIES} looks like an ILP64 build, which UppASD does not support")
               else()
                  set(_uppasd_flags "${BLAS_LINKER_FLAGS} ${LAPACK_LINKER_FLAGS}")
                  string(STRIP "${_uppasd_flags}" _uppasd_flags)
                  _uppasd_numerics_check(host "${_uppasd_all_libs}" "${_uppasd_flags}" _uppasd_ok _uppasd_log)
                  if(_uppasd_ok)
                     set(_uppasd_found TRUE)
                     set(UPPASD_BLAS_PROVIDER "${_uppasd_prov}")
                     set(UPPASD_LINALG_ABI "LP64 (verified: ${_uppasd_log})")
                     if(_uppasd_user_libs)
                        set(UPPASD_LINALG_METHOD "explicit BLAS_LIBRARIES / LAPACK_LIBRARIES")
                     elseif(_stage STREQUAL "pkgconfig" OR BLA_PREFER_PKGCONFIG)
                        set(UPPASD_LINALG_METHOD "CMake FindBLAS/FindLAPACK via pkg-config")
                     else()
                        set(UPPASD_LINALG_METHOD "CMake FindBLAS/FindLAPACK (BLA_VENDOR=${_cand})")
                     endif()
                     _uppasd_diag("accepted ${_uppasd_label}: ${_uppasd_all_libs}")
                  else()
                     list(APPEND UPPASD_LINALG_ATTEMPTS
                        "${_uppasd_label}: ${_uppasd_prov} libraries ${_uppasd_all_libs} were found but are not usable: ${_uppasd_log}")
                  endif()
               endif()
            endif()
         endif()
      endforeach()
   endforeach()

   unset(BLA_VENDOR)     # drop the loop's normal variable; a cached user value is untouched again

   if(NOT _uppasd_found)
      _uppasd_linalg_fail("Could not find a usable BLAS/LAPACK pair for UppASD.")
   endif()

   # --- the target everything links against ---------------------------------------------
   # Built from the validated library lists, not from the BLAS::BLAS / LAPACK::LAPACK
   # imported targets: those are created by whichever candidate FindBLAS saw first and
   # cannot be redefined if a later candidate is the one that passed validation.  Linker
   # flags that FindBLAS reports separately (e.g. -qmkl, -framework) are carried along.
   add_library(uppasd_linalg INTERFACE)
   target_link_libraries(uppasd_linalg INTERFACE ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES})
   if(_uppasd_flags)
      separate_arguments(_uppasd_flag_list UNIX_COMMAND "${_uppasd_flags}")
      target_link_options(uppasd_linalg INTERFACE ${_uppasd_flag_list})
   endif()

   # --- runtime considerations ---------------------------------------------------------------
   set(_uppasd_real_names "")
   foreach(_l IN LISTS BLAS_LIBRARIES LAPACK_LIBRARIES)
      if(EXISTS "${_l}")
         get_filename_component(_rp "${_l}" REALPATH)
         get_filename_component(_rn "${_rp}" NAME)
         string(APPEND _uppasd_real_names " ${_rn} ${_rp}")
      endif()
   endforeach()
   string(TOLOWER "${_uppasd_real_names}" _uppasd_rl)
   if(_uppasd_rl MATCHES "iomp5")
      set(UPPASD_LINALG_THREADING "OpenMP (Intel runtime)")
      if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
         message(WARNING "The selected BLAS/LAPACK links the Intel OpenMP runtime (libiomp5) while UppASD is "
                         "compiled with GNU Fortran (libgomp): two OpenMP runtimes in one process.  Prefer a "
                         "sequential or GNU-threaded BLAS (e.g. MKL gnu_thread/sequential, OpenBLAS-openmp).")
      endif()
   elseif(_uppasd_rl MATCHES "openmp|gomp|[-_/]omp[-_/]|libopenblaso")
      set(UPPASD_LINALG_THREADING "OpenMP (inferred from library name/path)")
   elseif(_uppasd_rl MATCHES "pthread|libopenblasp")
      set(UPPASD_LINALG_THREADING "pthreads (inferred from library name/path)")
   elseif(_uppasd_rl MATCHES "seq|serial")
      set(UPPASD_LINALG_THREADING "sequential (inferred from library name/path)")
   endif()
   _uppasd_diag("real files: ${_uppasd_real_names}")
   if(UPPASD_BLAS_PROVIDER STREQUAL "Generic" AND _uppasd_rl MATCHES "openblas")
      set(UPPASD_BLAS_PROVIDER "Generic (libblas/liblapack; implemented by OpenBLAS here)")
   endif()
endif()

# Existing code (and CMakeLists.txt.local overrides) refer to this variable.
set(UPPASD_LINALG_LIBRARIES uppasd_linalg)


##############################################################################################
# Configuration summary (call at the end of the configure step, when FFTW, OpenMP and the
# GPU backend are known).  Prints only what was determined or verified above.
##############################################################################################
function(uppasd_print_numerical_summary)
   set(_blas ${BLAS_LIBRARIES})
   set(_lapack ${LAPACK_LIBRARIES})
   list(REMOVE_DUPLICATES _blas)
   list(REMOVE_DUPLICATES _lapack)
   set(_hints ${UPPASD_OPENBLAS_HINTS_VAR} ${UPPASD_OPENBLAS_HINTS_ENV})
   list(REMOVE_DUPLICATES _hints)
   message(STATUS "UppASD numerical library configuration:")
   message(STATUS "  Requested BLAS vendor : ${UPPASD_BLAS_VENDOR_REQUEST}")
   message(STATUS "  BLAS/LAPACK provider  : ${UPPASD_BLAS_PROVIDER}")
   message(STATUS "  Discovery method      : ${UPPASD_LINALG_METHOD}")
   message(STATUS "  Integer ABI           : ${UPPASD_LINALG_ABI}")
   message(STATUS "  BLAS libraries        : ${_blas}")
   message(STATUS "  LAPACK libraries      : ${_lapack}")
   message(STATUS "  Library threading     : ${UPPASD_LINALG_THREADING}")
   if(_hints AND NOT USE_MKL)
      message(STATUS "  OpenBLAS prefix hints : ${_hints}")
   endif()
   message(STATUS "  MKL-specific features : ${UPPASD_MKL_FUNCTIONALITY} (VSL=${USE_VSL}, MKL FFT=${USE_MKL_FFT})")
   if(FFTW_FOUND)
      message(STATUS "  FFTW                  : ${FFTW_LIB} (include ${FFTW_INCLUDES}; USE_FFTW=${USE_FFTW})")
   else()
      message(STATUS "  FFTW                  : not found (USE_FFTW=${USE_FFTW})")
   endif()
   if(USE_OPENMP AND OpenMP_Fortran_FOUND)
      message(STATUS "  OpenMP                : ON (${OpenMP_Fortran_FLAGS}, runtime ${OpenMP_Fortran_LIB_NAMES} ${OpenMP_Fortran_SPEC_DATE})")
   else()
      message(STATUS "  OpenMP                : OFF")
   endif()
   message(STATUS "  GPU backend           : ${UPPASD_GPU_BACKEND}")
   if(UPPASD_GPU_BACKEND STREQUAL "CUDA" AND CMAKE_CUDA_COMPILER)
      if(CMAKE_CUDA_HOST_COMPILER)
         set(_cuda_host "${CMAKE_CUDA_HOST_COMPILER}")
      else()
         set(_cuda_host "nvcc default")
      endif()
      message(STATUS "  GPU compiler          : ${CMAKE_CUDA_COMPILER_ID} ${CMAKE_CUDA_COMPILER_VERSION} (${CMAKE_CUDA_COMPILER}), host compiler ${_cuda_host}, architectures ${CMAKE_CUDA_ARCHITECTURES}")
   elseif(UPPASD_GPU_BACKEND STREQUAL "HIP" AND CMAKE_HIP_COMPILER)
      message(STATUS "  GPU compiler          : ${CMAKE_HIP_COMPILER_ID} ${CMAKE_HIP_COMPILER_VERSION} (${CMAKE_HIP_COMPILER}), architectures ${CMAKE_HIP_ARCHITECTURES}")
   endif()
   message(STATUS "  Precision             : ${UPPASD_PRECISION}")
endfunction()
