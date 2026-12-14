#!/bin/bash
# 14 Dec 01:57. Corrected cases with Carli's three flux limits (electrons 0.2, ions 10, viscosity 0.5).
# bin/v27: on flat cells the limit acts on the flux through each face, with the limiter factor kept while the
# solver works on one time step (the form in upstream, limiting kappa in the cells, stalled: see queue.log 00:06-01:07).
cd /home/shanahan/hermes-3-unstructured/us_runs
echo $$ > t57_audit/chainE1.pid
busy() { ps -eo pcpu,args --no-headers | awk '$1 > 50 && $0 !~ /t57_audit/ {n++} END {print n + 0}'; }
slot() { while :; do if [ "$(busy)" -le 8 ]; then sleep 30; [ "$(busy)" -le 8 ] && break; fi; sleep 30; done; }
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1
q() { local j; for j in "$@"; do slot; bash queue.sh "$j"; done; }
an() { slot; echo "$(date '+%F %T') analysis $1 start" >> $QLOG; bash t57_audit/analyse.sh > t57_audit/analyse_$1.out 2>&1; echo "$(date '+%F %T') analysis $1 exit=$?" >> $QLOG; }
D=t57_audit
C="electron_share=0.5 neutral_limiter=1.5 nout=20 timestep=478940 drifts:second_order_exb=true"
F="n_core=9.42e18 field=1 $C d+:neutral_pump=false"
R="n_core=7.8e18 field=-1 $C d+:neutral_pump=false"
KL="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10"
EL="braginskii_ion_viscosity:eta_limit_alpha=0.5"
q "$D/lim_fwd|$D/sheath.inp|8|$F $KL $EL|bin/v27|$D/sheath|2400" \
  "$D/lim_rev|$D/sheath.inp|8|$R $KL $EL|bin/v27|$D/rev|2400"
an 2
echo "$(date '+%F %T') chainE1 finished" >> $QLOG
