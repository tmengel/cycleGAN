#!/bin/bash
# Submits run_hardproc.sh on condor for jobs <first>..<last> of a production.
#
#   hardproc/submit_hardproc.sh <config> <production dir> <outdir> <first> <last>
#
# Job files and condor logs go to <outdir>/condor/; jobs whose hardproc file already exists are skipped.
set -euo pipefail
here=$(dirname "$(readlink -f "$0")")
[[ $# -eq 5 ]] || { echo "usage: $0 <config> <production dir> <outdir> <first> <last>" >&2; exit 1; }
CONFIG=$1; PROD=$2; OUT=$3; FIRST=$4; LAST=$5
mkdir -p "$OUT/condor/out"
list="$OUT/condor/jobs_${CONFIG}.list"
: > "$list"
for j in $(seq "$FIRST" "$LAST"); do
  [[ -f "$OUT/hardproc_${CONFIG}_$(printf '%06d' "$j").dat" ]] || echo "$j" >> "$list"
done
[[ -s "$list" ]] || { echo "nothing to do"; exit 0; }
cat > "$OUT/condor/hardproc_${CONFIG}.job" <<JOB
universe            = vanilla
executable          = $here/run_hardproc.sh
transfer_executable = False
arguments           = $CONFIG \$(job) $PROD $OUT
output              = $OUT/condor/out/${CONFIG}_\$(job).out
error               = $OUT/condor/out/${CONFIG}_\$(job).err
log                 = /tmp/tmengel_hardproc_${CONFIG}.log
request_memory      = 2GB
notification        = Never
queue job from $list
JOB
echo "$(wc -l < "$list") jobs -> $OUT"
condor_submit "$OUT/condor/hardproc_${CONFIG}.job"
