#!/bin/bash
# 14 Dec 02:32. After chainF2: the orthogonal grid with the corrected physics again (the first attempt stopped
# on an unused option in struct.inp, now removed).
cd /home/shanahan/hermes-3-unstructured/us_runs
echo $$ > t57_audit/chainF2c.pid
while kill -0 $(cat t57_audit/chainF2.pid) 2>/dev/null; do sleep 20; done
busy() { ps -eo pcpu,args --no-headers | awk '$1 > 50 && $0 !~ /t57_audit/ {n++} END {print n + 0}'; }
slot() { while :; do if [ "$(busy)" -le 8 ]; then sleep 30; [ "$(busy)" -le 8 ] && break; fi; sleep 30; done; }
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1
an() { slot; echo "$(date '+%F %T') analysis $1 start" >> $QLOG; bash t57_audit/analyse.sh > t57_audit/analyse_$1.out 2>&1; echo "$(date '+%F %T') analysis $1 exit=$?" >> $QLOG; }
D=t57_audit
A="recycling:pump_target_surface_area=true d:neutral_boundary_target_surface_area=true neutral_limiter=1.5 electron_share=0.5"
slot
echo "$(date '+%F %T') start $D/struct (tuned passes)" >> $QLOG
bash $D/struct_case.sh $D/struct 9.42e18 8.8e19 "$A d+:neutral_pump=false" 8 bin/v28 $D/struct.inp
echo "$(date '+%F %T') end   $D/struct: $(tail -n1 $D/struct/tune.log)" >> $QLOG
an 7
echo "$(date '+%F %T') chainF2c finished" >> $QLOG
