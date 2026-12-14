#!/bin/bash
# Audit reruns, after chain2 (replaces chain5/chain6, stopped before they started anything). One thing at a
# time: a run of 8 ranks, OR the build, OR an analysis on one core; never more than 8 cores of mine.
#   analysis        t57_audit/analyse.sh (tables, figures) on what has finished
#   build           bin/v26 = v25 + option sheath_boundary_unstructured:sheath_electron_energy
#   par             numerics/par_convergence.py (parallel operators on the annulus)
#   Steadiness: the corrected reversed case (rev) and the forward case with turbulence coefficients (turb_fwd)
#   keep changing in a few per cent of the far scrape-off-layer cells (psi_N 1.3 to 1.4), where the density is
#   near the 1e17 m^-3 of the low-density switches. Is that the cause?
#   rev_fade, turb_fwd_fade   both switches at 1e16
#   rev2                      rev continued unchanged for another 100 ms
cd /home/shanahan/hermes-3-unstructured/us_runs
echo $$ > t57_audit/chainA.pid
while kill -0 $(cat t57_audit/chain2.pid) 2>/dev/null; do sleep 20; done
busy() { ps -eo pcpu,args --no-headers | awk '$1 > 50 && $0 !~ /t57_audit/ {n++} END {print n + 0}'; }
slot() { while :; do if [ "$(busy)" -le 8 ]; then sleep 30; [ "$(busy)" -le 8 ] && break; fi; sleep 30; done; }
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1
q() { local j; for j in "$@"; do slot; bash queue.sh "$j"; done; }
an() { slot; echo "$(date '+%F %T') analysis $1 start" >> $QLOG; bash t57_audit/analyse.sh > t57_audit/analyse_$1.out 2>&1; echo "$(date '+%F %T') analysis $1 exit=$?" >> $QLOG; }
D=t57_audit
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python

an 1

slot
echo "$(date '+%F %T') build v26 start" >> $QLOG
if ( cd ../build && make -j8 hermes-3 ) > $D/build_v26.log 2>&1; then
  mkdir -p bin/v26
  cp ../build/hermes-3 ../build/libhermes-3-lib.so ../build/external/BOUT-dev/lib/libbout++.so.5.2.0 bin/v26/
  echo "$(date '+%F %T') build v26 done" >> $QLOG
else
  echo "$(date '+%F %T') build v26 FAILED (see $D/build_v26.log)" >> $QLOG
fi

slot
echo "$(date '+%F %T') par_convergence start" >> $QLOG
$PY -I numerics/par_convergence.py numerics/par_convergence.json > $D/par_convergence.log 2>&1
echo "$(date '+%F %T') par_convergence exit=$?" >> $QLOG

C="electron_share=0.5 neutral_limiter=1.5 d+:neutral_pump=false nout=20 timestep=478940 drifts:second_order_exb=true"
F="n_core=9.42e18 field=1 $C"
R="n_core=7.8e18 field=-1 $C"
FADE="sheath_boundary_unstructured:float_density=1e16 drifts:drift_density=1e16"
q "$D/rev_fade|$D/sheath.inp|8|$R $FADE|bin/v25|$D/rev|1500" \
  "$D/turb_fwd_fade|$D/turb.inp|8|$F mesh:file=$D/turb_forward.grd.nc $FADE|bin/v25|$D/turb_fwd|1500" \
  "$D/rev2|$D/sheath.inp|8|$R|bin/v25|$D/rev|1500"

an 2
echo "$(date '+%F %T') chainA finished" >> $QLOG
