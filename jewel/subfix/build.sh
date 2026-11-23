#!/bin/bash
# Builds JEWEL with subtraction.patch applied (on top of the installed src/jewel-2.6.0) into
# build/, and links it as bin/jewel-2.6.0-simple-subfix (config.sh: JEWEL_BINARY=simple-subfix).
#
# Why: DOSUBTRACTION T (JEWEL's event-wise constituent subtraction of the thermal momenta, needed
# when recoils are kept) has an indexing bug in the stock 2.6.0 subtraction.C. The offset meant
# for the boson/leptons of the PPYJ/PPZJ/PPWJ processes is (a) always 2, because the strcmp tests
# are inverted, and (b) applied to the list of final-state particles when the subtracted event is
# written back, so the first two final-state hadrons of every event are dropped whenever they
# survive the subtraction (checked 2026-11-18 against an independent implementation on the
# WRITESCATCEN output of the same events). The patch fixes both; nothing else changes, and the
# physics without DOSUBTRACTION is untouched (the stock binaries are byte-for-byte reproducible).
set -euo pipefail
here=$(dirname "$(readlink -f "$0")")
set +u; source "$here/../env.sh"; set -u
src="$JEWEL_ROOT/src/jewel-${JEWEL_VERSION}"
[[ -f "$src/jewel-${JEWEL_VERSION}.f" ]] || { echo "run ../install.sh first" >&2; exit 1; }
rm -rf "$here/build"; mkdir -p "$here/build"
cp "$src"/*.f "$src"/*.C "$src/Makefile" "$here/build/"
patch -d "$here/build" -p1 < "$here/subtraction.patch"
GCC_LIB=$(dirname "$(readlink -f "$(gfortran -print-file-name=libgfortran.so)")")
make -C "$here/build" FC="gfortran -Wl,-rpath,${LHAPDF6_PREFIX}/lib -Wl,-rpath,${GCC_LIB}" \
  LHAPDF_PATH="${LHAPDF6_PREFIX}/lib" > "$here/build/build.log" 2>&1
ln -sfn "$here/build/jewel-${JEWEL_VERSION}-simple" "$JEWEL_ROOT/bin/jewel-${JEWEL_VERSION}-simple-subfix"
ls -l "$here/build/jewel-${JEWEL_VERSION}-simple" "$JEWEL_ROOT/bin/jewel-${JEWEL_VERSION}-simple-subfix"
