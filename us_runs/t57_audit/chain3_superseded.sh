#!/bin/bash
# Audit reruns, third chain (starts when chain2 has ended). One thing at a time, never more than 8 cores:
#   build      bin/v26 = v25 + option sheath_boundary_unstructured:sheath_electron_energy
#   par        numerics/par_convergence.py (parallel operators on the annulus), one core
#   cm_fwd, cm_rev   the corrected case with the electron sheath energy that SOLPS-ITER has in Carli's output (3 T_e + e phi)
#   one change at a time on the corrected forward case: nu002 (anomalous viscosity 0.02, Carli's input),
#   etalim (viscosity flux limit 0.5), klim (heat-flux limiters 0.2 / 10; the draft says this stalls)
cd /home/shanahan/hermes-3-unstructured/us_runs
echo $$ > t57_audit/chain3.pid
while kill -0 $(cat t57_audit/chain2.pid) 2>/dev/null; do sleep 20; done
busy() { ps -eo pcpu,args --no-headers | awk '$1 > 50 && $0 !~ /t57_audit/ {n++} END {print n + 0}'; }
slot() { while :; do if [ "$(busy)" -le 8 ]; then sleep 30; [ "$(busy)" -le 8 ] && break; fi; sleep 30; done; }
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1
q() { local j; for j in "$@"; do slot; bash queue.sh "$j"; done; }
D=t57_audit
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python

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
q "$D/cm_fwd|$D/sheath.inp|8|$F sheath_boundary_unstructured:sheath_electron_energy=3.0|bin/v26|$D/sheath|3600" \
  "$D/cm_rev|$D/sheath.inp|8|$R sheath_boundary_unstructured:sheath_electron_energy=3.0|bin/v26|$D/rev|3600" \
  "$D/nu002|$D/sheath.inp|8|$F d+:anomalous_nu=0.02|bin/v25|$D/sheath|2400" \
  "$D/etalim|$D/sheath.inp|8|$F braginskii_ion_viscosity:eta_limit_alpha=0.5|bin/v25|$D/sheath|2400" \
  "$D/klim|$D/sheath.inp|8|$F e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10|bin/v25|$D/sheath|1500"
echo "$(date '+%F %T') chain3 finished" >> $QLOG
