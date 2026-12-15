# Source this file (". ./own8.sh" from us_runs/). `own N` returns when an N-process job of this worktree may
# start: with it, at most 8 hermes-3 processes of this worktree are running (user rule: always 8 cores or
# fewer for everything of mine) AND at most 16 on the machine (8 cores stay free). Stopped processes (state T)
# use no core and are not counted. slot2.sh checks only the second condition, which let 12 of mine run at once
# on 15 Dec 2026 when the other sessions' jobs were paused. Same lock as slot.sh and slot2.sh.
SLOT_LOCK=/home/shanahan/hermes-3-unstructured/us_runs/.slot.lock
OWN_CWD=/home/shanahan/hermes-3-unstructured/us_runs
# A one-core analysis of mine next to a waiting chain: `bash analysis.sh <command>` writes its PID to
# $OWN_HOLD; while that process lives, `own` does not let a run start (8 ranks + 1 script would be 9 cores).
OWN_HOLD=/home/shanahan/hermes-3-unstructured/us_runs/.own_hold
own_held() {
  local p
  [ -e "$OWN_HOLD" ] || return 1
  p=$(cat "$OWN_HOLD" 2>/dev/null)
  [ -n "$p" ] && [ -d /proc/$p ]
}
own() {
  local n=${1:-8} mine all p state
  exec 9> "$SLOT_LOCK"
  flock 9
  while :; do
    mine=0; all=0
    for p in $(pgrep -x hermes-3); do
      state=$(awk '{print $3}' /proc/$p/stat 2>/dev/null)
      case "$state" in T|t|"") continue ;; esac
      all=$((all + 1))
      [ "$(readlink /proc/$p/cwd 2>/dev/null)" = "$OWN_CWD" ] && mine=$((mine + 1))
    done
    [ $((mine + n)) -le 8 ] && [ $((all + n)) -le 16 ] && ! own_held && break
    sleep ${OWN_POLL:-3}   # 3 s since 15 Dec 2026 17:10: with 20 s the gaps between the other sessions' back-to-back runs were missed
  done
  ( sleep 45 ) &
  exec 9>&-
}
