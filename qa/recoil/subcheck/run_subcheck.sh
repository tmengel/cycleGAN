#!/bin/bash
# One job of the subtraction check: generate <nevent> medium_recoil_scat events with seed <njob>,
# then run subcheck on them.   run_subcheck.sh <njob> <nevent> <outdir>
set -euo pipefail
J=/sphenix/user/tmengel/cycleGAN/jewel
"$J/scripts/run_jewel.sh" medium_recoil_scat "$1" "$2" "$3"
set +u; source "$J/env.sh"; set -u
n=$(printf '%06d' "$1")
/sphenix/user/tmengel/cycleGAN/qa/recoil/subcheck/subcheck "$3/raw/medium_recoil_scat_$n.hepmc" "$3/hists/.subcheck_$n.root.part"
mv "$3/hists/.subcheck_$n.root.part" "$3/hists/subcheck_$n.root"
