# Exercises cmake/FindFFTW.cmake through the standard find_package() mechanism.
# Prints   PROBE_FFTW found=[..] lib=[..] include=[..]
cmake_minimum_required(VERSION 3.13)
list(INSERT CMAKE_MODULE_PATH 0 "${CMAKE_CURRENT_LIST_DIR}/../../../cmake")
project(UppASDFFTWProbe Fortran)
find_package(FFTW QUIET)
message(STATUS "PROBE_FFTW found=[${FFTW_FOUND}] lib=[${FFTW_LIB}] include=[${FFTW_INCLUDES}]")
