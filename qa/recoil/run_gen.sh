#!/bin/bash
# One condor job of the recoil QA, generator level:
#   run_gen.sh <sample> <outdir>
# Runs qa/jewel/jetqa on the tag's hepmc/<sample>_all.hepmc (every simulated event; selection =
# leading R=0.4 jet in |eta|<0.7 with pT > 20 GeV) -> <outdir>/gen_<sample>.root, and writes the
# JEWEL event weight of every event, in file order (= global event order of the trees), to
# <outdir>/weights_<sample>.txt for sim_hists.C.
set -euo pipefail
set +u; source /sphenix/user/tmengel/cycleGAN/jewel/env.sh; set -u
TAG=/sphenix/tg/tg01/jets/tmengel/JEWEL_pp200_signal/v3_2026-10-03
S=$1; OUT=$2
H=$TAG/hepmc/${S}_all.hepmc
mkdir -p "$OUT"
/sphenix/user/tmengel/cycleGAN/qa/jewel/jetqa "$H" "$OUT/gen_$S.root" -1 20 &
awk '/^E / {print $NF}' "$H" > "$OUT/weights_$S.txt.part"
wait
mv "$OUT/weights_$S.txt.part" "$OUT/weights_$S.txt"
echo "weights: $(wc -l < "$OUT/weights_$S.txt") events"
