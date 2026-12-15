#!/bin/bash
# usage (from us_runs/): bash analysis.sh <command ...>
# Runs a one-core analysis command of mine so that no 8-rank run of mine starts next to it: writes its PID to
# the hold file that `own` (own8.sh) respects, waits one polling period of `own` (a run that was just let
# through shows up by then), does nothing if a run of mine is active, and removes the hold file at the end.
# Replaces hold_run.sh: stopping a waiting chain with SIGSTOP ended the chain's background task (15 Dec 2026).
cd /home/shanahan/hermes-3-unstructured/us_runs
. ./own8.sh
echo $$ > "$OWN_HOLD"; trap 'rm -f "$OWN_HOLD"' EXIT
mine() { pgrep -x hermes-3 | while read p; do [ "$(readlink /proc/$p/cwd 2>/dev/null)" = "$OWN_CWD" ] && echo x; done | /usr/bin/grep -c x; }
[ "${ANALYSIS_NOWAIT:-0}" = 1 ] || sleep 10
# ANALYSIS_WAIT=1: wait for the run of mine that is active to end (the hold keeps the next one from starting)
if [ "${ANALYSIS_WAIT:-0}" = 1 ]; then while [ "$(mine)" != 0 ]; do sleep 5; done; fi
if [ "$(mine)" != 0 ]; then echo "a run of mine is active: nothing done"; exit 3; fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg HDF5_USE_FILE_LOCKING=FALSE
"$@"
