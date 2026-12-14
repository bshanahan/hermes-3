#!/bin/bash
# 14 Dec 04:08. As chainJ, with bin/v30: the limit on the viscous flux through a wall face uses the
# density of its cell without the floor (with the floor, near-vacuum wall cells in reversed field made
# the Newton solve fail: t57_audit/dgw_rev). The v29 results are kept as limw_fwd_v29 / limw_rev_v29.
#   limw_rev, limw_fwd    corrected + flux limits + target flux, from lim_rev / lim_fwd
#   turbw_fwd, turbw_rev  the same with the coefficients from the turbulence simulations
#   nodriftw              drifts off, no limits: the partner of the structured run t57_audit/struct
#   sheathw               corrected, no limits (to see the effect without limits)
cd /home/shanahan/hermes-3-unstructured/us_runs
echo $$ > t57_audit/chainK.pid
busy() { ps -eo pcpu,args --no-headers | awk '$1 > 50 && $0 !~ /t57_audit/ {n++} END {print n + 0}'; }
slot() { while :; do if [ "$(busy)" -le 8 ]; then sleep 20; [ "$(busy)" -le 8 ] && break; fi; sleep 30; done; }
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
q() { local j; for j in "$@"; do slot; bash queue.sh "$j"; done; }
D=t57_audit
C="electron_share=0.5 neutral_limiter=1.5 nout=20 timestep=478940 drifts:second_order_exb=true"
F="n_core=9.42e18 field=1 $C d+:neutral_pump=false"
R="n_core=7.8e18 field=-1 $C d+:neutral_pump=false"
L="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=0.5 e:kappa_limit_min_density=1e17 d+:kappa_limit_min_density=1e17 braginskii_ion_viscosity:eta_limit_min_density=1e17"
W="braginskii_ion_viscosity:wall_flux=true"
q "$D/limw_rev|$D/sheath.inp|8|$R $L $W|bin/v30|$D/lim_rev|2400" \
  "$D/limw_fwd|$D/sheath.inp|8|$F $L $W|bin/v30|$D/lim_fwd|1500"
slot
echo "$(date '+%F %T') analysis 8 start" >> $QLOG
bash t57_audit/analyse.sh > t57_audit/analyse_8.out 2>&1; a=$?
echo "$(date '+%F %T') analysis 8 exit $a" >> $QLOG
q "$D/turbw_fwd|$D/turb.inp|8|$F mesh:file=$D/turb_forward.grd.nc $L $W|bin/v30|$D/turb_fwd_lim|2400" \
  "$D/turbw_rev|$D/turb.inp|8|$R mesh:file=$D/turb_reversed.grd.nc $L $W|bin/v30|$D/turb_rev_lim|2400" \
  "$D/nodriftw|$D/goat_nodrift.inp|8|n_core=9.42e18 electron_share=0.5 neutral_limiter=1.5 d+:neutral_pump=false nout=30 timestep=957880 $W|bin/v30|$D/nodrift|900" \
  "$D/sheathw|$D/sheath.inp|8|$F $W|bin/v30|$D/sheath|900"
slot
echo "$(date '+%F %T') analysis 9 start" >> $QLOG
bash t57_audit/analyse.sh > t57_audit/analyse_9.out 2>&1; a=$?
echo "$(date '+%F %T') analysis 9 exit $a" >> $QLOG
echo "$(date '+%F %T') chainK finished" >> $QLOG
