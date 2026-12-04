#!/bin/bash
# Reruns one production JEWEL job with the hardproc-patched binary and keeps only its hard-process
# log, after checking that the regenerated HepMC is identical to the production file.
#
#   hardproc/run_hardproc.sh <config> <njob> <production dir> <outdir>
#
# Writes <outdir>/hardproc_<config>_<njob>.dat, one line per event of the production file
# <production dir>/raw/<config>_<njob>.hepmc, in the same order:
#   ngood subprocess(MSTI1) in1 in2 (MSTI15,16) out1 out2 (MSTI21,22) pthat(PARI17) weight(PARI10)
#   out-parton flavours (event record lines 7, 8)  pt1 eta1 phi1  pt2 eta2 phi2
# Exits non-zero (and writes nothing) if the HepMC differs.
set -euo pipefail
HP_DIR=$(dirname "$(readlink -f "$0")")
source "$HP_DIR/../scripts/common.sh"
[[ $# -eq 4 ]] || die "usage: $0 <config> <njob> <production dir> <outdir>"
load_config "$1"; NJOB=$2; PROD=$3; OUT=$4
EXE="$HP_DIR/build/jewel-${JEWEL_VERSION}-${JEWEL_BINARY}"
[[ -x "$EXE" ]] || die "$EXE not found -- run hardproc/build.sh"
name="${CONFIG_NAME}_$(printf '%06d' "$NJOB")"
ref="$PROD/raw/$name.hepmc"
[[ -f "$ref" ]] || die "no production file $ref"
nevent=$(grep -m1 '^NEVENT' "$PROD/logs/$name.log" | awk '{print $2}')
[[ -n "$nevent" ]] || die "cannot read NEVENT from $PROD/logs/$name.log"

if [[ -n "${_CONDOR_SCRATCH_DIR:-}" && -d "${_CONDOR_SCRATCH_DIR}" ]]; then
  work="$_CONDOR_SCRATCH_DIR"
else
  work=$(mktemp -d); trap 'rm -rf "$work"' EXIT
fi
cd "$work"
cp "$CONFIG_DIR"/tables/{xsecs,pdfs,splitint}.dat .
[[ -f "$CONFIG_DIR/medium.params.dat" ]] && cp "$CONFIG_DIR/medium.params.dat" .
write_params params.dat "$NJOB" "$nevent" "$name.hepmc" "$name.log"
start=$SECONDS
"$EXE" params.dat < /dev/null > jewel.stdout 2>&1 || { tail -20 jewel.stdout; die "JEWEL failed"; }
echo ">> $name: JEWEL done in $((SECONDS - start)) s"
cmp -s "$name.hepmc" "$ref" || die "$name: regenerated HepMC differs from $ref"
[[ $(wc -l < hardproc.dat) -eq $(grep -c '^E ' "$ref") ]] || die "$name: hardproc.dat has the wrong number of lines"
mkdir -p "$OUT"
cp hardproc.dat "$OUT/.hardproc_$name.dat.part"
mv "$OUT/.hardproc_$name.dat.part" "$OUT/hardproc_$name.dat"
echo ">> $name: IDENTICAL to production, wrote $OUT/hardproc_$name.dat"
