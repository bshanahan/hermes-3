#!/bin/bash
# Audit reruns of the Carli case, forward field: one correction at a time (see the inputs).
cd /home/shanahan/hermes-3-unstructured/us_runs
. ./slot.sh
echo $$ > t57_audit/chain1.pid
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1
q() { local j; for j in "$@"; do slot; bash queue.sh "$j"; done; }
D=t57_audit
O="n_core=9.42e18 electron_share=0.5 neutral_limiter=1.5 d+:neutral_pump=false field=1 nout=20 timestep=478940 drifts:second_order_exb=true"
q \
  "$D/visc|$D/visc.inp|8|$O|bin/v25|$D/kappa|3600" \
  "$D/sheath|$D/sheath.inp|8|$O|bin/v25|$D/visc|3600"
echo "$(date '+%F %T') chain1 finished" >> $QLOG
