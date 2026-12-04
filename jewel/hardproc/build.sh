#!/bin/bash
# Builds the hardproc-patched JEWEL (hardproc.patch on top of the installed src/jewel-2.6.0) into
# build/. The patch only writes the PYTHIA 2->2 of each event to hardproc.dat; it draws no random
# numbers, so a rerun with a production seed reproduces that production's HepMC byte for byte.
set -euo pipefail
here=$(dirname "$(readlink -f "$0")")
set +u; source "$here/../env.sh"; set -u
src="$JEWEL_ROOT/src/jewel-${JEWEL_VERSION}"
[[ -f "$src/jewel-${JEWEL_VERSION}.f" ]] || { echo "run ../install.sh first" >&2; exit 1; }
rm -rf "$here/build"; mkdir -p "$here/build"
cp "$src"/*.f "$src"/*.C "$src/Makefile" "$here/build/"
patch -d "$here/build" -p1 < <(sed -e "s|^--- .*jewel-2.6.0.f|--- a/jewel-2.6.0.f|" -e "s|^+++ .*|+++ b/jewel-2.6.0.f|" "$here/hardproc.patch")
GCC_LIB=$(dirname "$(readlink -f "$(gfortran -print-file-name=libgfortran.so)")")
make -C "$here/build" FC="gfortran -Wl,-rpath,${LHAPDF6_PREFIX}/lib -Wl,-rpath,${GCC_LIB}" \
  LHAPDF_PATH="${LHAPDF6_PREFIX}/lib" > "$here/build/build.log" 2>&1
ls -l "$here"/build/jewel-${JEWEL_VERSION}-{vac,simple}
