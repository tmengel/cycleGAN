#!/bin/bash
# One condor job of the recoil QA, simulation level: run_sim.sh <sample> <run> <first> <last> <joblist> <weights> <out>
source /sphenix/user/tmengel/cycleGAN/fun4all/env.sh
cd /sphenix/user/tmengel/cycleGAN/qa/recoil
root.exe -b -q -l "sim_hists.C+(\"$1\",$2,$3,$4,\"$5\",\"$6\",\"$7\")"
