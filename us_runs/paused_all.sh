#!/bin/bash
# usage (from us_runs/): bash paused_all.sh <short one-core command ...>   (paused.sh <pattern> <command> is the older, per-run form)
# For a command of a few seconds (a page build) while a run of mine is active: stops the hermes-3 processes of
# this worktree with SIGSTOP (stopped processes use no core), runs the command, and continues them whatever
# happens. Only the rank processes are stopped, never mpirun or the chain script (stopping the chain script ended
# its background task on 15 Dec 2026). The hold file keeps `own` from starting another run meanwhile.
cd /home/shanahan/hermes-3-unstructured/us_runs
. ./own8.sh
echo $$ > "$OWN_HOLD"
P=$(pgrep -x hermes-3 | while read p; do [ "$(readlink /proc/$p/cwd 2>/dev/null)" = "$OWN_CWD" ] && echo $p; done)
trap '[ -n "$P" ] && kill -CONT $P 2>/dev/null; rm -f "$OWN_HOLD"' EXIT
[ -n "$P" ] && kill -STOP $P
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg HDF5_USE_FILE_LOCKING=FALSE
"$@"
