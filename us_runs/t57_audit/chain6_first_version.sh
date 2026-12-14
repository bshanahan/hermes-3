#!/bin/bash
# After chain5: the turbulence-derived coefficient profiles WITHOUT drifts (the run with drifts, turb_fwd,
# did not settle: time steps stayed near 15 us for the whole 100 ms). Same rules as chain5: one thing at a time.
cd /home/shanahan/hermes-3-unstructured/us_runs
echo $$ > t57_audit/chain6.pid
while kill -0 $(cat t57_audit/chain5.pid) 2>/dev/null; do sleep 20; done
busy() { ps -eo pcpu,args --no-headers | awk '$1 > 50 && $0 !~ /t57_audit/ {n++} END {print n + 0}'; }
slot() { while :; do if [ "$(busy)" -le 8 ]; then sleep 30; [ "$(busy)" -le 8 ] && break; fi; sleep 30; done; }
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1
q() { local j; for j in "$@"; do slot; bash queue.sh "$j"; done; }
an() { slot; echo "$(date '+%F %T') analysis $1 start" >> $QLOG; bash t57_audit/analyse.sh > t57_audit/analyse_$1.out 2>&1; echo "$(date '+%F %T') analysis $1 exit=$?" >> $QLOG; }
D=t57_audit
FROM=$D/nodrift; [ -e $FROM/BOUT.restart.0.nc ] || FROM=t55_carli/nodrift
q "$D/turb_nd|$D/turb_nodrift.inp|8|n_core=9.42e18 electron_share=0.5 neutral_limiter=1.5 d+:neutral_pump=false nout=30 timestep=957880 mesh:file=$D/turb_forward.grd.nc|bin/v25|$FROM|2400"
an 5
echo "$(date '+%F %T') chain6 finished" >> $QLOG
