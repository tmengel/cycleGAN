#!/bin/bash
# One condor job of split_by_class.C: run_split.sh <tag dir> <sample> <run> <chunk> <chunk size> <labels.root> <outdir>
# (ACLiC writes its build products next to the macro, so each job compiles a private copy.)
set -euo pipefail
HP_DIR=$(dirname "$(readlink -f "$0")")
set +u; source /sphenix/user/tmengel/cycleGAN/fun4all/env.sh; set -u
work=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
cp "$HP_DIR/split_by_class.C" "$work/"
cd "$work"
root.exe -l -b -q "split_by_class.C+(\"$1\", \"$2\", $3, $4, $5, \"$6\", \"$7\")" 2>&1 | tee split.log
grep -q "SPLIT OK\|no segments" split.log
