# Source this file (". ./slot2.sh" from us_runs/). `slot2 N` returns when an N-process job may start:
# with it, at most 16 hermes-3 processes are RUNNING on the 24 cores, so that 8 stay free (user, 1 Dec 2026).
# Unlike slot.sh it does not count stopped processes (state T: another session's job paused with SIGSTOP
# uses no core). Same lock as slot.sh, so the two take turns.
SLOT_LOCK=/home/shanahan/hermes-3-unstructured/us_runs/.slot.lock
slot2() {
  local n=${1:-8}
  exec 9> "$SLOT_LOCK"
  flock 9
  while [ $(( $(ps -eo stat=,comm= | awk '$2 == "hermes-3" && $1 !~ /^T/' | wc -l) + n )) -gt 16 ]; do sleep 20; done
  ( sleep 45 ) &
  exec 9>&-
}
