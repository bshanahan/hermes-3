#!/bin/bash
# Audit reruns, fourth chain (starts when chain3 has ended): the two grids with the same corrected
# physics and drifts off (the reviewer asks for the hypnotoad grid against the GOAT grid).
#   nodrift   wall-conforming grid: t57_audit/goat_nodrift.inp, from the draft's no-drift state
#   struct    orthogonal grid 32x128: t57_audit/struct.inp, core particle source tuned to the same
#             boundary density (t57_audit/struct_case.sh, up to 8 passes)
cd /home/shanahan/hermes-3-unstructured/us_runs
echo $$ > t57_audit/chain4.pid
while kill -0 $(cat t57_audit/chain3.pid) 2>/dev/null; do sleep 20; done
busy() { ps -eo pcpu,args --no-headers | awk '$1 > 50 && $0 !~ /t57_audit/ {n++} END {print n + 0}'; }
slot() { while :; do if [ "$(busy)" -le 8 ]; then sleep 30; [ "$(busy)" -le 8 ] && break; fi; sleep 30; done; }
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1
q() { local j; for j in "$@"; do slot; bash queue.sh "$j"; done; }
D=t57_audit
q "$D/nodrift|$D/goat_nodrift.inp|8|n_core=9.42e18 electron_share=0.5 neutral_limiter=1.5 d+:neutral_pump=false nout=30 timestep=957880|bin/v25|t55_carli/nodrift|3600"
A="recycling:pump_target_surface_area=true d:neutral_boundary_target_surface_area=true neutral_limiter=1.5 electron_share=0.5"
echo "$(date '+%F %T') start $D/struct (tuned passes)" >> $QLOG
bash $D/struct_case.sh $D/struct 9.42e18 8.8e19 "$A d+:neutral_pump=false" 8 bin/v25 $D/struct.inp
echo "$(date '+%F %T') end   $D/struct: $(tail -n1 $D/struct/tune.log)" >> $QLOG
echo "$(date '+%F %T') chain4 finished" >> $QLOG
