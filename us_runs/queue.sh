#!/bin/bash
# Run queue (from us_runs/), one job at a time:
#   job = dir|input|nranks|extra options|binary dir|restart from (dir, or empty for a cold start)|time limit [s] (default 3600)
# Start and end lines go to $QLOG (default queue.log).
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
LOG=${QLOG:-queue.log}
BIG=${BIGDISK:-/mnt/transfer-disk/hermes-3-unstructured/us_runs}
export HDF5_USE_FILE_LOCKING=FALSE   # the big disk is a Windows mount; each rank writes its own file
for job in "$@"; do
  IFS='|' read -r dir input np extra bin from limit <<< "$job"
  bin=${bin:-bin/v19}; limit=${limit:-3600}
  # Run output goes to the 8 TB disk (14 Dec 2026: the WSL disk file is on C:, which filled up).
  # A new run directory is created there and linked here, so every path stays the same.
  if [ ! -e "$dir" ]; then
    [ -d "$BIG" ] || { echo "$(date '+%F %T') big disk not mounted ($BIG): $dir NOT started" >> $LOG; continue; }
    mkdir -p "$BIG/$dir" "$(dirname "$dir")" && ln -s "$BIG/$dir" "$dir"
  fi
  mkdir -p "$dir"
  cp "$input" "$dir/BOUT.inp"
  rm -f "$dir"/BOUT.dmp.*.nc "$dir"/BOUT.log.* "$dir"/BOUT.restart.*.nc
  rst=""
  if [ -n "$from" ]; then cp "$from"/BOUT.restart.*.nc "$dir"/; rst="restart"; fi
  echo "$(date '+%F %T') start $dir np=$np bin=$bin from=[$from] extra=[$extra] load: $(cut -d' ' -f1-3 /proc/loadavg)" >> $LOG
  t0=$(date +%s.%N)
  timeout "$limit" mpirun -np "$np" "$bin/hermes-3" -d "$dir" $rst $extra > "$dir/run.log" 2>&1
  rc=$?
  t1=$(date +%s.%N)
  echo "$(date '+%F %T') end   $dir exit=$rc wall=$(echo "$t1 - $t0" | bc) s failures=$(grep -a -c 'reason: -' "$dir/BOUT.log.0") steps=$(grep -a -c 'reason: [0-9]' "$dir/BOUT.log.0") $(grep -a 'Run time' "$dir/run.log" | tail -1) load: $(cut -d' ' -f1-3 /proc/loadavg)" >> $LOG
done
echo "$(date '+%F %T') queue finished: $*" | cut -c1-200 >> $LOG
