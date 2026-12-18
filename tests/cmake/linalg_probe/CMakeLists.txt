# Minimal project that exercises cmake/UppASDNumericalLibraries.cmake in isolation (no UppASD
# sources are compiled).  Used by tests/cmake/run_numlib_discovery_tests.sh; prints one
# machine-readable lines:  PROBE_COMPILERS fortran=... c=...   and   PROBE provider=... method=... blas=... lapack=...
cmake_minimum_required(VERSION 3.13)
list(INSERT CMAKE_MODULE_PATH 0 "${CMAKE_CURRENT_LIST_DIR}/../../../cmake")
include(UppASDToolchain)
uppasd_toolchain_defaults()
project(UppASDLinalgProbe Fortran C)
message(STATUS "PROBE_COMPILERS fortran=[${CMAKE_Fortran_COMPILER}] c=[${CMAKE_C_COMPILER}]")
option(USE_MKL "Use Intel MKL for BLAS/LAPACK" OFF)
include(UppASDNumericalLibraries)
message(STATUS "PROBE provider=[${UPPASD_BLAS_PROVIDER}] method=[${UPPASD_LINALG_METHOD}] blas=[${BLAS_LIBRARIES}] lapack=[${LAPACK_LIBRARIES}] threading=[${UPPASD_LINALG_THREADING}]")
add_executable(probe_numerics ${CMAKE_CURRENT_LIST_DIR}/../../numerics/blas_lapack_check.f90)
target_link_libraries(probe_numerics PRIVATE ${UPPASD_LINALG_LIBRARIES})
