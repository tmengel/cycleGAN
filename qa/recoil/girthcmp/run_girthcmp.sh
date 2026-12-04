#!/bin/bash
# run_girthcmp.sh <sample> <run> <first> <nseg>: leading-jet girth at tower and truth level (see girthcmp.C)
# Writes the tag's qa/recoil/girthcmp/chunks/girth_<sample>_<first>.root.
source /sphenix/user/tmengel/cycleGAN/fun4all/env.sh
V=/sphenix/tg/tg01/jets/tmengel/JEWEL_pp200_signal/v3_2026-10-03
mkdir -p "$V/qa/recoil/girthcmp/chunks"
cd "${_CONDOR_SCRATCH_DIR:-/tmp}" && cp /sphenix/user/tmengel/cycleGAN/qa/recoil/girthcmp/girthcmp.C .
root -b -q -l "girthcmp.C+(\"$1\",$2,$3,$4,\"$V/code/production/fun4all_$1/condor/pass1_jobs.list\",\"$V/qa/recoil/data/weights_$1.txt\",\"$V/qa/recoil/girthcmp/chunks/girth_$1_$3.root\")"
