# Source this file (". ./slot.sh" from us_runs/). `slot` returns when an 8-process job may start:
# at most 8 hermes-3 processes are running, so that with the new job 8 of the 24 cores stay free
# (user, 1 Dec 2026). A lock makes two queues take turns: the one that got the go-ahead keeps the
# lock for 45 s, until its job is in the process list, before the other one counts.
SLOT_LOCK=/home/shanahan/hermes-3-unstructured/us_runs/.slot.lock
slot() {
  exec 9> "$SLOT_LOCK"
  flock 9
  while [ "$(pgrep -c -x hermes-3)" -gt 8 ]; do sleep 20; done
  ( sleep 45 ) &
  exec 9>&-
}
