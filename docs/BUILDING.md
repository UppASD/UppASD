# Building UppASD with CMake

```sh
cmake -S . -B build
cmake --build build -j
```

is all that is needed on a correctly configured workstation or HPC login node. This page
explains what CMake does to find BLAS/LAPACK, FFTW and the compilers, how to override it, and
what to do when it fails. GPU specifics (CUDA/HIP presets) are in [BUILDING_GPU.md](BUILDING_GPU.md).

## Requirements

| Component | Minimum | Notes |
| --- | --- | --- |
| CMake | 3.13 (CPU) | The global minimum is unchanged. Individual features are version-guarded: CUDA needs 3.24 (`CMAKE_CUDA_ARCHITECTURES=native`), native HIP language support needs 3.21 (enforced at configure time), `BLA_SIZEOF_INTEGER` is only passed to `FindBLAS` from 3.22, and `BLA_PKGCONFIG_BLAS/LAPACK` (pkg-config module `openblas`) from 3.25. Only CMake 3.28 has been exercised on this branch; older versions are expected, not verified, to work. |
| Fortran compiler | gfortran, ifx/ifort, nvfortran, Cray `ftn` | |
| BLAS + LAPACK | **LP64** (32-bit integers) | OpenBLAS, MKL, reference BLAS/LAPACK, FlexiBLAS, AOCL, Apple Accelerate, Cray LibSci, ... |
| FFTW | optional (`USE_FFTW`) | |

UppASD calls BLAS/LAPACK with default `INTEGER` arguments everywhere, so it needs the LP64
interface regardless of `UPPASD_PRECISION` (which only selects the floating-point kind). ILP64
libraries (`libopenblas64`, `mkl_*_ilp64`, `-fdefault-integer-8`) are not supported and are
rejected at configure time.

## Compiler selection

CMake looks for `cc`, `c++` and `f95` **anywhere on `PATH`** before it tries `gcc`, `g++` and
`gfortran`. A compiler module normally provides only the latter names, so a plain
`cmake -S . -B build` used to pick the system `/usr/bin/cc` and `/usr/bin/f95` even with
`module load gcc/14` active. UppASD now makes the first compiler on `PATH` the default
(`cmake/UppASDToolchain.cmake`), unless a compiler has been chosen explicitly:

* `-DCMAKE_Fortran_COMPILER=...` / `-DCMAKE_C_COMPILER=...`, a toolchain file, or `FC`/`CC`/`CXX`
  in the environment always win (also compiler wrappers such as `ftn`, `mpifort`).
* `-DUPPASD_COMPILERS_FROM_PATH=OFF` restores CMake's stock search order.
* CUDA/HIP compilers keep their own mechanisms (`CMAKE_CUDA_HOST_COMPILER`, `ROCM_PATH`, presets).

The selected compilers are printed during configuration. A compiler that was *cached* by an
earlier configure (before a module was loaded) is not replaced; a warning tells you when it
differs from the `gfortran` on `PATH`. After loading or changing modules, **use a fresh build
directory** (or delete `CMakeCache.txt`):

```sh
cmake -S . -B build-gcc \
    -DCMAKE_Fortran_COMPILER="$(command -v gfortran)" \
    -DCMAKE_C_COMPILER="$(command -v gcc)" \
    -DCMAKE_CXX_COMPILER="$(command -v g++)"
```

## BLAS and LAPACK

The host linear-algebra provider is chosen independently of the GPU backend
(`cmake/UppASDNumericalLibraries.cmake`); cuBLAS/rocBLAS/hipBLAS are never considered.

### Precedence (an explicit request is never silently replaced)

1. `-DUSE_MKL=ON` — oneMKL through its CMake package (LP64, sequential by default;
   `-DUPPASD_MKL_THREADING=intel_thread|gnu_thread`). `MKLROOT` is used as a search hint.
   Combining it with `-DBLA_VENDOR=<non-Intel>` is an error.
2. `-DBLA_VENDOR=<vendor>` (or `BLA_VENDOR` in the environment) — exactly that vendor, any
   CMake `FindBLAS` vendor (`OpenBLAS`, `Generic`, `FlexiBLAS`, `FLAME` (AOCL), `Intel10_64lp`,
   `Apple`, `ATLAS`, `Arm*`, `All`, ...). If it cannot be found, configuration stops with a
   report; it does not fall back to another provider. `All` lets CMake choose and may pick MKL.
3. `-DBLAS_LIBRARIES=... -DLAPACK_LIBRARIES=...` — used as given (and verified).
4. Nothing given ("auto"): OpenBLAS from the module environment if one is advertised (see
   below), then `Generic` (reference BLAS/LAPACK or the system's `libblas`/`liblapack`),
   OpenBLAS, FlexiBLAS, AOCL/FLAME, Apple. **MKL is never chosen implicitly**: having oneAPI
   in the environment does not change a non-MKL build.

(Older UppASD versions wrote `BLA_VENDOR=Generic` into the cache, which made OpenBLAS-only
systems fail with "Could NOT find BLAS (missing: BLAS_LIBRARIES)". Such a stale entry is
recognised and ignored; pass `-DBLA_VENDOR=Generic` explicitly if you really want it.)

### What counts as "found"

A candidate is accepted only if it (a) provides both BLAS and LAPACK, (b) is the provider that
was asked for, (c) is not recognisably ILP64, and (d) links **and passes**
`tests/numerics/blas_lapack_check.f90` when run: `DGEMM`, `DGESV`, `DSYEV`, `DGEEV`, `ZGEMM`,
`ZHEEV`, `ZPOTRF`, `SGEMM`, `SSYEV` against analytic results, using default `INTEGER`
arguments. (d) matters: some ILP64 builds export unsuffixed symbol names, link without
complaint and crash only when called. The same test is installed as the ctest
`blas-lapack-numerics`. When cross-compiling, the program is only linked, not run.

### HPC modules and non-standard prefixes

OpenBLAS locations are taken from, in this order: CMake variables (`-DOpenBLAS_ROOT=...`), your
own `CMAKE_PREFIX_PATH`, then the environment exported by modules:
`OpenBLAS_ROOT`, `OPENBLAS_ROOT`, `OPENBLASROOT`, `OPENBLAS_DIR`, `OPENBLASDIR`, `OpenBLAS_DIR`,
`EBROOTOPENBLAS`, `OPENBLAS_HOME`. Each may point to the installation prefix, its `lib`
directory, `lib/pkgconfig` or `lib/cmake/OpenBLAS`. `LIBRARY_PATH` is searched too, and
`pkg-config` (module `openblas`, via `PKG_CONFIG_PATH`) is a fallback when available
(`-DUPPASD_BLAS_PKGCONFIG=OFF` disables it; pkg-config is never required). The hints are scoped
to this one search: `CMAKE_PREFIX_PATH` is not modified for any other dependency. Directories
that do not exist are reported and ignored.

So, with the module loaded, on the motivating cluster this is enough:

```sh
module load gcc openblas fftw                 # site-specific names
cmake -S . -B build && cmake --build build -j
```

and the explicit equivalent, with no absolute paths hard-coded in the build files:

```sh
cmake -S . -B build-openblas \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_Fortran_COMPILER="$(command -v gfortran)" \
    -DCMAKE_C_COMPILER="$(command -v gcc)" \
    -DCMAKE_PREFIX_PATH="$OPENBLAS_ROOT" \
    -DBLA_VENDOR=OpenBLAS \
    -DBLA_SIZEOF_INTEGER=4
```

pkg-config (CMake >= 3.25 for the module names; the `openblas` module provides BLAS and LAPACK):

```sh
cmake -S . -B build -DBLA_VENDOR=OpenBLAS -DBLA_PREFER_PKGCONFIG=ON \
    -DBLA_PKGCONFIG_BLAS=openblas -DBLA_PKGCONFIG_LAPACK=openblas
```

CMake's own pkg-config branch ignores `BLA_VENDOR`; UppASD checks the result against the
requested vendor and stops with an explanation if, say, `-DBLA_VENDOR=Generic` came back as
OpenBLAS.

### Other providers

```sh
cmake -S . -B build -DUSE_MKL=ON                          # oneMKL (source setvars.sh / module load mkl)
cmake -S . -B build -DBLA_VENDOR=Intel10_64lp             # MKL through FindBLAS, no MKL-specific features
cmake -S . -B build -DBLA_VENDOR=FLAME                    # AMD AOCL (libflame/BLIS)
cmake -S . -B build -DBLA_VENDOR=Generic                  # reference or system libblas/liblapack
cmake -S . -B build -DBLAS_LIBRARIES=/path/libblas.so -DLAPACK_LIBRARIES=/path/liblapack.so
```

* **Cray**: the `ftn` wrapper supplies LibSci; configure with `-DCMAKE_Fortran_COMPILER=ftn
  -DBLA_VENDOR=Generic` (nothing is searched; the wrapper provides it, and the run test checks it).
* **Apple**: `-DBLA_VENDOR=Apple` (Accelerate).
* Finding MKL as a *BLAS* provider (`BLA_VENDOR=Intel10_64lp`) does not enable the MKL-specific
  options (`USE_VSL`, `USE_MKL_FFT`); those require `-DUSE_MKL=ON`.
* The numerical libraries are linked through the INTERFACE target `uppasd_linalg` (a PRIVATE
  dependency of `asdlib`; consumers of the static library inherit it). It is built from the
  validated library lists rather than from `BLAS::BLAS`/`LAPACK::LAPACK`, which FindBLAS binds to
  the first candidate it sees and cannot rebind if a later candidate is the one that passed.

### Configuration summary and troubleshooting

Every configure prints what was *requested* and what was *resolved*:

```text
-- UppASD numerical library configuration:
--   Requested BLAS vendor : auto
--   BLAS/LAPACK provider  : OpenBLAS
--   Discovery method      : CMake FindBLAS/FindLAPACK (BLA_VENDOR=OpenBLAS)
--   Integer ABI           : LP64 (verified: linked and passed the numerical check)
--   BLAS libraries        : <prefix>/lib/libopenblas.so
--   Library threading     : pthreads (inferred from library name/path)
--   MKL-specific features : OFF
--   FFTW / OpenMP / GPU backend / GPU compiler / Precision ...
```

If discovery fails, the error lists the requested vendor and integer interface, every OpenBLAS
hint that was seen (and whether it was usable), `CMAKE_PREFIX_PATH`, `LIBRARY_PATH`, whether
pkg-config exists and knows `openblas`, each candidate that was tried and *why it was rejected*
(not found / BLAS without LAPACK / wrong provider / ILP64 / found but does not link / links but
fails at run time), and suggested command lines. `-DUPPASD_DEPENDENCY_DIAGNOSTICS=ON` adds the
step-by-step search; `<build>/CMakeFiles/CMakeError.log` holds the compiler output.

Cached search results (`BLAS_*_LIBRARY`, pkg-config look-ups, FFTW paths) are keyed by library
name, not by search path, so they would survive loading a different module. UppASD fingerprints
the inputs (vendor, hints, `CMAKE_PREFIX_PATH`, `PKG_CONFIG_PATH`, `LIBRARY_PATH`, compiler) and
discards the automatically cached results when the fingerprint changes. Entries you passed with
`-D` are never touched. Still prefer a fresh build directory after changing modules.

## FFTW

`find_package(FFTW)` uses `cmake/FindFFTW.cmake`. `FFTW_ROOT` (variable or environment) and
`FFTWDIR` name *the* installation (only that tree is searched). `FFTWROOT`, `FFTW_DIR`,
`FFTW3_ROOT`, `EBROOTFFTW`, `FFTW_HOME` are hints that are searched first, with pkg-config and
the system locations as fallback.

## Runtime considerations

* Link-time and run-time must see the same libraries: CMake records the directory of each
  library it links by full path in the executable's RPATH, so a library from a non-standard
  prefix is found at run time without `LD_LIBRARY_PATH`. Check with
  `ldd build/bin/sd.*` that exactly one BLAS provider is listed.
* **Threading.** UppASD parallelises with OpenMP itself; a threaded BLAS underneath can
  oversubscribe. The build system does not set any threading variable. Choose at run time:
  * pthread OpenBLAS (verified here, 0.3.26): `OPENBLAS_NUM_THREADS=n` sets the BLAS threads;
    `OMP_NUM_THREADS` is used as the fallback when it is unset.
  * OpenMP OpenBLAS (e.g. a `.../openmp/lp64` module): per the OpenBLAS documentation
    `OPENBLAS_NUM_THREADS` is ignored and `OMP_NUM_THREADS` governs both UppASD's loops and
    BLAS (this build flavour could not be exercised on the machine used to develop this
    change — confirm with `openblas_get_parallel()` / `openblas_get_num_threads()` on the target).
  * Sequential libraries (MKL `sequential`, the default for `USE_MKL=ON`): nothing to set.
  * Mixing the Intel OpenMP runtime (`libiomp5`, MKL `intel_thread`) with GNU Fortran loads two
    OpenMP runtimes; configure warns.
* Static OpenBLAS may additionally need `-lgomp`/`-lpthread`/`-lgfortran`; the run test
  catches an incomplete link line.
* Building the library with a newer GCC than the Fortran compiler you use may fail at link
  time for lack of `libgfortran` symbols; use the same GCC (module) for both.

## Python bindings (`BUILD_PYTHON=ON`)

`f2py` is still invoked with `--link-blas_opt --link-lapack_opt`, i.e. numpy.distutils decides
the BLAS for the Python extension independently of the CMake result. Make sure it resolves to
the same library (`BLAS=`/`LAPACK=` environment variables, `site.cfg`). This path was not
exercised while making the numerical-library changes.

## Tests

```sh
ctest --test-dir build -R blas-lapack-numerics          # in every build with BUILD_TESTING=ON
tests/cmake/run_numlib_discovery_tests.sh               # discovery, vendor precedence, negative tests
```

The second script stages a relocated copy of the system OpenBLAS (and FFTW) in a temporary
prefix and checks, in fresh build directories, which library each scenario resolved:
root hints (variable, each environment spelling), `CMAKE_PREFIX_PATH`, pkg-config, explicit
vendors against conflicting environment hints, missing/partial/unusable/ILP64 libraries, stale
caches, and compiler selection with a PATH-only "module".
