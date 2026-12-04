#!/bin/bash
# Splits the four v3 samples into qq / qg / gg on condor (split_by_class.C, one job per sample and chunk).
#
#   hardproc/submit_split.sh <tag dir> <labelled dir> [chunk size = 1000]
#
# Expects <labelled dir>/labels/labels_{vacuum,medium}.root (make_labels.C). Output goes to
# <labelled dir>/<sample>/{qq,qg,gg}/, job files and logs to <labelled dir>/condor/split/.
set -euo pipefail
HP_DIR=$(dirname "$(readlink -f "$0")")
[[ $# -ge 2 ]] || { echo "usage: $0 <tag dir> <labelled dir> [chunk size]" >&2; exit 1; }
TAG=$1; OUT=$2; CS=${3:-1000}
C="$OUT/condor/split"
mkdir -p "$C/out"
list="$C/jobs.list"
: > "$list"
for s in vacuum medium vacuum_hijing medium_hijing; do
  j=${s%_hijing}
  run=$([[ $j == vacuum ]] && echo 1000 || echo 2000)
  lab="$OUT/labels/labels_$j.root"
  [[ -f "$lab" ]] || { echo "missing $lab" >&2; exit 1; }
  nseg=$(wc -l < "$TAG/code/production/fun4all_$j/condor/pass1_jobs.list")
  for ((c = 0; c * CS < nseg; ++c)); do echo "$s $run $c $lab" >> "$list"; done
done
cat > "$C/split.job" <<JOB
universe            = vanilla
executable          = $HP_DIR/run_split.sh
transfer_executable = False
arguments           = $TAG \$(sample) \$(run) \$(chunk) $CS \$(labels) $OUT
output              = $C/out/\$(sample)_\$(chunk).out
error               = $C/out/\$(sample)_\$(chunk).err
log                 = /tmp/tmengel_hardproc_split.log
request_memory      = 2GB
notification        = Never
queue sample, run, chunk, labels from $list
JOB
echo "$(wc -l < "$list") jobs"
condor_submit "$C/split.job"
