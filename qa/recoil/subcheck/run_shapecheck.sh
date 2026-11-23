#!/bin/bash
# One job of the shape check on an existing medium_recoil_scat file: run_shapecheck.sh <njob> <outdir>
set -euo pipefail
set +u; source /sphenix/user/tmengel/cycleGAN/jewel/env.sh; set -u
n=$(printf '%06d' "$1")
/sphenix/user/tmengel/cycleGAN/qa/recoil/subcheck/shapecheck "$2/raw/medium_recoil_scat_$n.hepmc" "$2/shapes/.shapes_$n.root.part"
mv "$2/shapes/.shapes_$n.root.part" "$2/shapes/shapes_$n.root"
