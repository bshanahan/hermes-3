#!/bin/bash
# 14 Dec 02:25. After chainF2c. The flux limits turned out to decide the result, so:
#   lim_fwd_f16   the same limits with the low-density floor of the limiter ten times lower (1e16): does the floor matter?
#   cmall_fwd     limits + Carli's other two settings that the code can take: electron sheath energy 3 T_e + e phi,
#                 anomalous viscosity 0.02 m^2/s (his input file)
#   cmall_rev     the same in reversed field
cd /home/shanahan/hermes-3-unstructured/us_runs
echo $$ > t57_audit/chainF2b.pid
while kill -0 $(cat t57_audit/chainF2c.pid) 2>/dev/null; do sleep 20; done
busy() { ps -eo pcpu,args --no-headers | awk '$1 > 50 && $0 !~ /t57_audit/ {n++} END {print n + 0}'; }
slot() { while :; do if [ "$(busy)" -le 8 ]; then sleep 30; [ "$(busy)" -le 8 ] && break; fi; sleep 30; done; }
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1
q() { local j; for j in "$@"; do slot; bash queue.sh "$j"; done; }
an() { slot; echo "$(date '+%F %T') analysis $1 start" >> $QLOG; bash t57_audit/analyse.sh > t57_audit/analyse_$1.out 2>&1; echo "$(date '+%F %T') analysis $1 exit=$?" >> $QLOG; }
D=t57_audit
C="electron_share=0.5 neutral_limiter=1.5 nout=20 timestep=478940 drifts:second_order_exb=true"
F="n_core=9.42e18 field=1 $C d+:neutral_pump=false"
R="n_core=7.8e18 field=-1 $C d+:neutral_pump=false"
L="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=0.5"
F17="e:kappa_limit_min_density=1e17 d+:kappa_limit_min_density=1e17 braginskii_ion_viscosity:eta_limit_min_density=1e17"
F16="e:kappa_limit_min_density=1e16 d+:kappa_limit_min_density=1e16 braginskii_ion_viscosity:eta_limit_min_density=1e16"
CM="sheath_boundary_unstructured:sheath_electron_energy=3.0 d+:anomalous_nu=0.02"
q "$D/lim_fwd_f16|$D/sheath.inp|8|$F $L $F16|bin/v28|$D/lim_fwd|1500" \
  "$D/cmall_fwd|$D/sheath.inp|8|$F $L $F17 $CM|bin/v28|$D/lim_fwd|1500" \
  "$D/cmall_rev|$D/sheath.inp|8|$R $L $F17 $CM|bin/v28|$D/lim_rev|1800"
an 6
echo "$(date '+%F %T') chainF2b finished" >> $QLOG
