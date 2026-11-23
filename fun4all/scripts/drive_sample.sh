#!/bin/bash
# Carries one sample from a submitted pass 1 to the finished overlay, unattended:
#   1. while pass 1 jobs are queued, tops up pass 2 for the DSTs that exist (never twice per DST),
#      staying under the scheduler's 100,000-queued-jobs-per-user cap;
#   2. once pass 1 has drained, extends it to ALL events of the given HepMC files (--extend; a
#      first submission is limited by the cap) and resubmits missing segments, up to 3 rounds;
#   3. hands over to feed_production.sh for the rest of pass 2, its retries and the HIJING overlay.
# Held pass 1 jobs of this sample (PeriodicHold: a job that was evicted once) are removed before
# each resubmission; --only-missing queues them again.
#
#   nohup scripts/drive_sample.sh <sample> <tag> <runnumber> <events_per_job> <hepmc>... > drive.log 2>&1 &
#
# events_per_job must be the value pass 1 was submitted with.

set -uo pipefail
source "$(dirname "$(readlink -f "$0")")/common.sh"

[[ $# -ge 5 ]] || die "usage: $0 <sample> <tag> <runnumber> <events_per_job> <hepmc>..."
SAMPLE=$1; TAG=$2; RUN=$3; NPER=$4; shift 4
FILES=("$@")
OUT="$F4A_OUTPUT_ROOT/$TAG/$SAMPLE"
CAP=98000; SLEEP=1200
log() { echo "[$(date '+%F %T')] $*"; }

# condor_q can time out on a busy schedd: an empty answer means "unknown", never "zero"
p1_jobs() { timeout 600 condor_q "$USER" -constraint "regexp(\"run_pass1.sh\", Cmd) && regexp(\"^$SAMPLE $RUN \", Args)" -af JobStatus 2>/dev/null; }
queued_total() { timeout 600 condor_q "$USER" -totals 2>/dev/null | awk '/Total for query/ {print $4; exit}'; }
count_root() { dir_names "$1" | grep -c '\.root$' || true; }

wait_pass1() {
  while :; do
    st=$(p1_jobs; echo "rc=$?")
    if [[ "$st" != *"rc=0" ]]; then log "condor_q failed, retrying"; sleep 300; continue; fi
    active=$(grep -c -E '^(1|2)$' <<< "$st" || true); held=$(grep -c '^5$' <<< "$st" || true)
    Q=$(queued_total); ndst=$(count_root "$OUT/G4Hits"); ntrees=$(count_root "$OUT/trees")
    log "pass1 active $active, held $held; DSTs $ndst, trees $ntrees; queue total ${Q:-?}"
    (( active == 0 )) && return 0
    if [[ -n "$Q" ]] && (( CAP - Q > 1000 && ndst > 0 )); then
      "$F4A_SCRIPTS/submit_pass2.sh" --only-missing --skip-submitted --max-jobs $(( CAP - Q )) "$SAMPLE" "$TAG" 2>&1 | grep -E "^>> .*queue|submitted to|ERROR"
    fi
    sleep $SLEEP
  done
}

wait_pass1
for round in 1 2 3; do
  timeout 600 condor_rm "$USER" -constraint "JobStatus == 5 && regexp(\"run_pass1.sh\", Cmd) && regexp(\"^$SAMPLE $RUN \", Args)" 2>&1 | tail -1
  sleep 60
  Q=$(queued_total)
  while [[ -z "$Q" ]] || (( CAP - Q < 12000 )); do log "waiting for queue room (total ${Q:-?})"; sleep $SLEEP; Q=$(queued_total); done
  log "pass1 round $round: extend to all events + resubmit missing"
  "$F4A_SCRIPTS/submit_pass1.sh" --extend --only-missing "$SAMPLE" "$TAG" "$RUN" "$NPER" 0 "${FILES[@]}" 2>&1 | grep -E "^>>|submitted to|ERROR"
  nseg=$(wc -l < "$OUT/condor/pass1_jobs.list"); ndst=$(count_root "$OUT/G4Hits")
  if (( ndst >= nseg )); then break; fi
  sleep 120
  wait_pass1
  nseg=$(wc -l < "$OUT/condor/pass1_jobs.list"); ndst=$(count_root "$OUT/G4Hits")
  log "pass1 after round $round: $ndst / $nseg DSTs"
  (( ndst >= nseg )) && break
done
log "pass1 finished with $(count_root "$OUT/G4Hits") / $(wc -l < "$OUT/condor/pass1_jobs.list") DSTs; handing over to feed_production.sh"
exec "$F4A_SCRIPTS/feed_production.sh" "$TAG" "$SAMPLE:$RUN"
