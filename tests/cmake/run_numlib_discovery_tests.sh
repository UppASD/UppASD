#!/usr/bin/env bash
# Regression tests for cmake/UppASDNumericalLibraries.cmake.
#
# Configures the small project in tests/cmake/linalg_probe (the real module, no UppASD
# sources) in fresh build directories under many conditions and checks WHICH library was
# resolved, not merely that something was.  A genuine OpenBLAS installation is staged into a
# non-standard prefix, so a pass means the hint (and not a system copy) was honoured.
#
#   tests/cmake/run_numlib_discovery_tests.sh [workdir]
#
# Needs: cmake, gfortran, and an installed OpenBLAS discoverable via `pkg-config openblas`
# (e.g. libopenblas-dev).  Optional: libopenblas64-dev (ILP64 negative test), oneMKL with
# MKLROOT set (MKL scenarios are skipped without it).  Exit status = number of failures.
set -u
here=$(cd "$(dirname "$0")" && pwd)
probe="$here/linalg_probe"
work=${1:-$(mktemp -d)}
mkdir -p "$work"
pass=0; fail=0; skip=0

command -v pkg-config >/dev/null && pkg-config --exists openblas || { echo "SKIP: no system OpenBLAS (pkg-config openblas) to stage"; exit 0; }
sysdir=$(pkg-config --variable=libdir openblas); sysdir=${sysdir%/}
sysinc=$(pkg-config --variable=includedir openblas)

stage_openblas() {   # <prefix> [real library file]  -> a relocated OpenBLAS install
   local p=$1 real=${2:-$(readlink -f "$sysdir/libopenblas.so")}
   mkdir -p "$p/lib/pkgconfig" "$p/include"
   cp -L "$real" "$p/lib/$(basename "$real")"
   ln -sf "$(basename "$real")" "$p/lib/libopenblas.so"
   ln -sf "$(basename "$real")" "$p/lib/libopenblas.so.0"
   cp -L "$sysinc"/*.h "$p/include/" 2>/dev/null
   cat > "$p/lib/pkgconfig/openblas.pc" <<PC
prefix=$p
libdir=\${prefix}/lib
includedir=\${prefix}/include
Name: openblas
Description: relocated OpenBLAS for tests
Version: 0.0
Libs: -L\${libdir} -lopenblas
Libs.private: -lm -lpthread -lgfortran
Cflags: -I\${includedir}
PC
}

P1="$work/prefix/openblas-lp64";  P2="$work/prefix/openblas-lp64-b"
stage_openblas "$P1"; stage_openblas "$P2"
# ILP64 build that exports unsuffixed symbol names (as e.g. Debian/Ubuntu's libopenblas64):
# links fine, fails when executed with 32-bit integers.
ilp64=$(ls "$sysdir"/../openblas64-*/libopenblas64p-r*.so "$sysdir"/libopenblas64p-r*.so /usr/lib/*/libopenblas64p-r*.so 2>/dev/null | head -1)
[ -n "$ilp64" ] && stage_openblas "$work/prefix/openblas-ilp64" "$ilp64"
# BLAS only (no LAPACK), and a library that is found but unusable
mkdir -p "$work/prefix/blas-only/lib" "$work/prefix/unusable/lib"
cat > "$work/stub_sgemm.f90" <<'F90'
subroutine sgemm(a,b,c,d,e,f,g,h,i,j,k,l,m)
  character :: a,b
  integer :: c,d,e,h,j,m
  real :: f,g(*),i(*),k,l(*)
end subroutine
F90
gfortran -shared -fPIC "$work/stub_sgemm.f90" -o "$work/prefix/blas-only/lib/libopenblas.so"
cat > "$work/stub_cheev.f90" <<'F90'
subroutine cheev()
end subroutine
subroutine sgemm()
end subroutine
F90
gfortran -shared -fPIC "$work/stub_cheev.f90" -o "$work/prefix/unusable/lib/libopenblas.so"

# directories hidden from find_library to emulate a machine without system BLAS/LAPACK
EMPTYPC="$work/empty-pkgconfig"; mkdir -p "$EMPTYPC"
HIDE="/usr/lib/x86_64-linux-gnu;/usr/lib/x86_64-linux-gnu/openblas-pthread;/usr/lib;/usr/lib64;/lib/x86_64-linux-gnu;/lib;/usr/local/lib"

# clean module-environment baseline (MKLROOT is deliberately kept)
cleanenv=(env -u CMAKE_PREFIX_PATH -u OpenBLAS_ROOT -u OPENBLAS_ROOT -u OPENBLASROOT -u OPENBLAS_DIR
          -u OPENBLASDIR -u EBROOTOPENBLAS -u OPENBLAS_HOME -u PKG_CONFIG_PATH -u LIBRARY_PATH -u BLA_VENDOR)

# t <name> <rc: 0|fail> <must match regex> <must NOT match regex ('-' = none)> [VAR=val ...] -- <cmake args>
t() {
   local name=$1 rc_expect=$2 want=$3 unwant=$4; shift 4
   local envs=()
   while [ "$1" != "--" ]; do envs+=("$1"); shift; done; shift
   local dir="$work/b/$name"; rm -rf "$dir"
   "${cleanenv[@]}" "${envs[@]}" cmake -S "$probe" -B "$dir" "$@" > "$work/$name.log" 2>&1; local rc=$?
   local ok=1 why=""
   if [ "$rc_expect" = 0 ] && [ $rc -ne 0 ]; then ok=0; why="configure failed"; fi
   if [ "$rc_expect" = fail ] && [ $rc -eq 0 ]; then ok=0; why="configure unexpectedly succeeded"; fi
   grep -Eq -- "$want" "$work/$name.log" || { ok=0; why="$why; missing /$want/"; }
   if [ "$unwant" != "-" ] && grep -Eq -- "$unwant" "$work/$name.log"; then ok=0; why="$why; found forbidden /$unwant/"; fi
   if [ $ok = 1 ]; then echo "PASS  $name"; pass=$((pass+1)); else echo "FAIL  $name  ($why)  log: $work/$name.log"; fail=$((fail+1)); fi
}
skip() { echo "SKIP  $1 ($2)"; skip=$((skip+1)); }

OB1="blas=\[$P1/lib/libopenblas\.so"

echo "== discovery of OpenBLAS in a non-standard prefix ($P1)"
t control-no-hint              0 "provider=\[Generic.*blas=\[/usr/lib"      "$P1" --
t root-cmake-var               0 "provider=\[OpenBLAS\].*$OB1"              -  -- -DOpenBLAS_ROOT="$P1"
t root-env-OpenBLAS_ROOT       0 "provider=\[OpenBLAS\].*$OB1"              -  OpenBLAS_ROOT="$P1" -- 
t root-env-OPENBLAS_ROOT       0 "provider=\[OpenBLAS\].*$OB1"              -  OPENBLAS_ROOT="$P1" --
t root-env-OPENBLASROOT        0 "provider=\[OpenBLAS\].*$OB1"              -  OPENBLASROOT="$P1" --
t root-env-OPENBLAS_DIR        0 "provider=\[OpenBLAS\].*$OB1"              -  OPENBLAS_DIR="$P1" --
t root-env-OPENBLASDIR         0 "provider=\[OpenBLAS\].*$OB1"              -  OPENBLASDIR="$P1" --
t root-env-is-lib-dir          0 "provider=\[OpenBLAS\].*$OB1"              -  OPENBLAS_ROOT="$P1/lib" --
t root-env-is-pkgconfig-dir    0 "provider=\[OpenBLAS\].*$OB1"              -  OPENBLAS_DIR="$P1/lib/pkgconfig" --
t prefix-path-explicit-vendor  0 "provider=\[OpenBLAS\].*$OB1"              -  -- -DCMAKE_PREFIX_PATH="$P1" -DBLA_VENDOR=OpenBLAS -DBLA_SIZEOF_INTEGER=4
t library-path-env             0 "provider=\[OpenBLAS\].*$OB1"              -  LIBRARY_PATH="$P1/lib" -- -DBLA_VENDOR=OpenBLAS
t explicit-vendor-no-hint      0 "provider=\[OpenBLAS\].*blas=\[/usr/lib"   "$P1" -- -DBLA_VENDOR=OpenBLAS
t explicit-vendor-env-vendor   0 "provider=\[OpenBLAS\].*$OB1"              -  BLA_VENDOR=OpenBLAS OPENBLAS_ROOT="$P1" --
t two-prefixes-first-var-wins  0 "provider=\[OpenBLAS\].*blas=\[$P2/lib"    "blas=\[$P1/lib" OPENBLAS_ROOT="$P1" -- -DOpenBLAS_ROOT="$P2"
echo "== pkg-config"
t pkgconfig-user-prefer        0 "via pkg-config.*$OB1"                     -  PKG_CONFIG_PATH="$P1/lib/pkgconfig" -- -DBLA_VENDOR=OpenBLAS -DBLA_PREFER_PKGCONFIG=ON -DBLA_PKGCONFIG_BLAS=openblas -DBLA_PKGCONFIG_LAPACK=openblas
t pkgconfig-fallback-stage     0 "provider=\[OpenBLAS\].*via pkg-config.*$OB1" - PKG_CONFIG_PATH="$P1/lib/pkgconfig" PKG_CONFIG_LIBDIR="$P1/lib/pkgconfig" -- -DBLA_VENDOR=OpenBLAS -DCMAKE_IGNORE_PATH="$HIDE"
t pkgconfig-disabled           fail "Could not find a usable BLAS/LAPACK"  - PKG_CONFIG_PATH="$P1/lib/pkgconfig" PKG_CONFIG_LIBDIR="$P1/lib/pkgconfig" -- -DBLA_VENDOR=OpenBLAS -DCMAKE_IGNORE_PATH="$HIDE" -DUPPASD_BLAS_PKGCONFIG=OFF
echo "== explicit vendor stays authoritative"
t vendor-Generic-despite-env   0 "provider=\[Generic.*blas=\[/usr/lib"      "$P1" OPENBLAS_ROOT="$P1" -- -DBLA_VENDOR=Generic
if [ -n "${MKLROOT:-}" ] && [ -d "$MKLROOT" ]; then
   t vendor-MKL-despite-env    0 "provider=\[MKL\]"                         "$P1" OPENBLAS_ROOT="$P1" -- -DBLA_VENDOR=Intel10_64lp
   t USE_MKL-despite-env       0 "provider=\[Intel MKL \(gf_lp64" "$P1" OPENBLAS_ROOT="$P1" -- -DUSE_MKL=ON
   t auto-never-picks-MKL      0 "provider=\[(Generic|OpenBLAS)"            "provider=\[.*MKL" -- 
else
   skip vendor-MKL-despite-env "MKLROOT not set"; skip USE_MKL-despite-env "MKLROOT not set"
fi
t USE_MKL-vs-OpenBLAS-vendor   fail "Conflicting linear-algebra requests"   - -- -DUSE_MKL=ON -DBLA_VENDOR=OpenBLAS
echo "== negative tests"
t nonexistent-root-warns       0 "not an existing directory; ignoring"      -  OPENBLAS_ROOT=/nonexistent/openblas -- -DBLA_VENDOR=OpenBLAS
t nonexistent-root-no-system   fail "OPENBLAS_ROOT=/nonexistent/openblas \(environment\) -> ignored" - OPENBLAS_ROOT=/nonexistent/openblas PKG_CONFIG_LIBDIR="$EMPTYPC" -- -DBLA_VENDOR=OpenBLAS -DCMAKE_IGNORE_PATH="$HIDE"
t no-blas-at-all               fail "no BLAS library found" -  PKG_CONFIG_LIBDIR="$EMPTYPC" -- -DBLA_VENDOR=OpenBLAS -DCMAKE_IGNORE_PATH="$HIDE"
t blas-without-lapack          fail "BLAS found .* but no LAPACK that links" - PKG_CONFIG_LIBDIR="$EMPTYPC" -- -DBLA_VENDOR=OpenBLAS -DCMAKE_PREFIX_PATH="$work/prefix/blas-only" -DCMAKE_IGNORE_PATH="$HIDE"
t found-but-unusable           fail "found but are not usable.*does not link" - PKG_CONFIG_LIBDIR="$EMPTYPC" -- -DBLA_VENDOR=OpenBLAS -DCMAKE_PREFIX_PATH="$work/prefix/unusable" -DCMAKE_IGNORE_PATH="$HIDE"
t ilp64-requested              fail "requests an ILP64 BLAS/LAPACK" - -- -DBLA_SIZEOF_INTEGER=8
t ilp64-by-name-explicit-libs  fail "looks like an ILP64 build"             -  -- -DBLAS_LIBRARIES=/usr/lib/x86_64-linux-gnu/libopenblas64.so -DLAPACK_LIBRARIES=/usr/lib/x86_64-linux-gnu/libopenblas64.so
if [ -n "$ilp64" ]; then
   t ilp64-library-fails-run   fail "failed at run time.*integer-ABI mismatch" "PROBE provider" -- -DBLA_VENDOR=OpenBLAS -DOpenBLAS_ROOT="$work/prefix/openblas-ilp64"
else skip ilp64-library-fails-run "no ILP64 OpenBLAS installed"; fi
t pkgconfig-overrides-vendor   fail "not what BLA_VENDOR=Generic asks for"  - PKG_CONFIG_PATH="$P1/lib/pkgconfig" -- -DBLA_VENDOR=Generic -DBLA_PREFER_PKGCONFIG=ON -DBLA_PKGCONFIG_BLAS=openblas -DBLA_PKGCONFIG_LAPACK=openblas
t integer8-compiler-flag       fail "-fdefault-integer-8, which makes"          -  -- -DCMAKE_Fortran_FLAGS=-fdefault-integer-8
t bad-vendor-name              fail "Could not find a usable BLAS/LAPACK"  -  -- -DBLA_VENDOR=NoSuchVendor
echo "== stale cache"
d="$work/b/stale"; rm -rf "$d"
"${cleanenv[@]}" cmake -S "$probe" -B "$d" -DBLA_VENDOR=OpenBLAS -DOpenBLAS_ROOT="$P1" > "$work/stale1.log" 2>&1
"${cleanenv[@]}" cmake -S "$probe" -B "$d" -DOpenBLAS_ROOT="$P2" > "$work/stale2.log" 2>&1
if grep -q "blas=\[$P1/lib" "$work/stale1.log" && grep -q "blas=\[$P2/lib" "$work/stale2.log" && ! grep -q "blas=\[$P1/lib" "$work/stale2.log" && grep -q "discarded .* cached" "$work/stale2.log"
then echo "PASS  reconfigure-with-other-prefix-drops-stale-cache"; pass=$((pass+1))
else echo "FAIL  reconfigure-with-other-prefix (logs: $work/stale1.log $work/stale2.log)"; fail=$((fail+1)); fi
d="$work/b/legacy"; rm -rf "$d"
echo 'set(BLA_VENDOR Generic CACHE STRING "BLAS/LAPACK implementation when USE_MKL=OFF")' > "$work/legacy.cmake"
OPENBLAS_ROOT="$P1" "${cleanenv[@]}" OPENBLAS_ROOT="$P1" cmake -C "$work/legacy.cmake" -S "$probe" -B "$d" > "$work/legacy.log" 2>&1
if grep -q "Ignoring BLA_VENDOR=Generic cached by an older UppASD" "$work/legacy.log" && grep -q "$OB1" "$work/legacy.log"
then echo "PASS  legacy-cached-BLA_VENDOR-Generic-is-ignored"; pass=$((pass+1))
else echo "FAIL  legacy-cached-BLA_VENDOR (log: $work/legacy.log)"; fail=$((fail+1)); fi

echo "== resolved library is the one that runs"
for n in root-env-OPENBLAS_ROOT; do
   if (cd "$work/b/$n" && cmake --build . >/dev/null 2>&1 && ldd ./probe_numerics | grep -q "$P1/lib" && ./probe_numerics | grep -q "BLAS_LAPACK_CHECK PASS")
   then echo "PASS  $n: probe_numerics loads $P1/lib/libopenblas and passes"; pass=$((pass+1))
   else echo "FAIL  $n: executable does not use the staged library"; fail=$((fail+1)); fi
done

echo "== compiler selection (a 'module' that provides only gfortran/gcc, no f95/cc)"
fake="$work/fakemodule/bin"; mkdir -p "$fake"
ln -sf "$(command -v gfortran)" "$fake/gfortran"; ln -sf "$(command -v gcc)" "$fake/gcc"; ln -sf "$(command -v g++)" "$fake/g++"
t compilers-follow-PATH        0 "PROBE_COMPILERS fortran=\[$fake/gfortran\] c=\[$fake/gcc\]" - PATH="$fake:$PATH" --
t compilers-FC-CC-env-wins     0 "PROBE_COMPILERS fortran=\[$(command -v gfortran)\] c=\[$(command -v gcc)\]" "$fake/" PATH="$fake:$PATH" FC="$(command -v gfortran)" CC="$(command -v gcc)" --
t compilers-explicit-var-wins  0 "PROBE_COMPILERS fortran=\[$(command -v gfortran)\] c=\[$(command -v gcc)\]" "$fake/" PATH="$fake:$PATH" -- -DCMAKE_Fortran_COMPILER="$(command -v gfortran)" -DCMAKE_C_COMPILER="$(command -v gcc)"
t compilers-opt-out-is-stock   0 "PROBE_COMPILERS fortran=\[[^]]*/f95\] c=\[[^]]*/cc\]" "$fake/" PATH="$fake:$PATH" -- -DUPPASD_COMPILERS_FROM_PATH=OFF

echo "== FFTW"
fftwlib=$(readlink -f "$(pkg-config --variable=libdir fftw3 2>/dev/null)/libfftw3.so" 2>/dev/null)
if [ -f "$fftwlib" ] && [ -f /usr/include/fftw3.h ]; then
   F1="$work/prefix/fftw-a"; mkdir -p "$F1/lib" "$F1/include"
   cp -L "$(dirname "$fftwlib")"/libfftw3.so* "$(dirname "$fftwlib")"/libfftw3f.so* "$F1/lib/" 2>/dev/null; cp /usr/include/fftw3.h "$F1/include/"
   fcl=(env -u FFTW_ROOT -u FFTWDIR -u FFTWROOT -u FFTW_DIR -u FFTW3_ROOT -u EBROOTFFTW -u FFTW_HOME -u PKG_CONFIG_PATH)
   f() { # name regex forbidden [ENV..] -- args
      local name=$1 want=$2 unwant=$3; shift 3; local envs=(); while [ "$1" != "--" ]; do envs+=("$1"); shift; done; shift
      rm -rf "$work/b/$name"; "${fcl[@]}" "${envs[@]}" cmake -S "$here/fftw_probe" -B "$work/b/$name" "$@" > "$work/$name.log" 2>&1
      if grep -Eq -- "$want" "$work/$name.log" && { [ "$unwant" = - ] || ! grep -Eq -- "$unwant" "$work/$name.log"; }
      then echo "PASS  $name"; pass=$((pass+1)); else echo "FAIL  $name (log: $work/$name.log)"; fail=$((fail+1)); fi; }
   f fftw-system-default      "found=\[TRUE\] lib=\[/usr/lib"                       "$F1" --
   f fftw-EBROOTFFTW          "found=\[TRUE\] lib=\[$F1/lib/libfftw3.so"            -     EBROOTFFTW="$F1" --
   f fftw-FFTWROOT-env        "found=\[TRUE\] lib=\[$F1/lib/libfftw3.so"            -     FFTWROOT="$F1" --
   f fftw-FFTW_DIR-env        "found=\[TRUE\] lib=\[$F1/lib/libfftw3.so"            -     FFTW_DIR="$F1" --
   f fftw-FFTW_ROOT-var       "found=\[TRUE\] lib=\[$F1/lib/libfftw3.so"            -     -- -DFFTW_ROOT="$F1"
   f fftw-FFTW_ROOT-env       "found=\[TRUE\] lib=\[$F1/lib/libfftw3.so"            -     FFTW_ROOT="$F1" --
   f fftw-FFTWDIR-env         "found=\[TRUE\] lib=\[$F1/lib/libfftw3.so"            -     FFTWDIR="$F1" --
   f fftw-bogus-hint-falls-back "found=\[TRUE\] lib=\[/usr/lib"                    "$F1" EBROOTFFTW=/nonexistent --
   f fftw-bogus-exclusive-root-not-found "found=\[FALSE\]"                          -     FFTW_ROOT=/nonexistent --
   d="$work/b/fftw-stale"; rm -rf "$d"
   "${fcl[@]}" cmake -S "$here/fftw_probe" -B "$d" > "$work/fftw-stale1.log" 2>&1
   "${fcl[@]}" EBROOTFFTW="$F1" cmake -S "$here/fftw_probe" -B "$d" > "$work/fftw-stale2.log" 2>&1
   if grep -q "lib=\[/usr/lib" "$work/fftw-stale1.log" && grep -q "lib=\[$F1/lib" "$work/fftw-stale2.log"
   then echo "PASS  fftw-stale-cache-follows-module-change"; pass=$((pass+1)); else echo "FAIL  fftw-stale-cache (logs $work/fftw-stale?.log)"; fail=$((fail+1)); fi
else skip fftw "no system FFTW to stage"; fi

echo; echo "passed=$pass failed=$fail skipped=$skip   (work dir: $work)"
exit $fail
