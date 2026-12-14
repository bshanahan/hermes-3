#!/bin/bash
# Audit reruns from 00:10 on 14 Dec (replaces chains A and B, stopped while idle; bin/v26 is built).
# One thing at a time: a run of 8 ranks OR an analysis on one core; never more than 8 cores of mine.
#
# Why this order. The corrected runs have Braginskii conduction and viscosity WITHOUT flux limits. In the
# near-vacuum cells of the far scrape-off layer the conducted heat flux then exceeds the free-streaming flux
# by orders of magnitude (results/limiter.txt: 99th percentile of q/(n T v_t) is 300 for electrons, 45000 for
# ions), and that is where the corrected reversed case (rev) and the forward case with turbulence coefficients
# (turb_fwd) do not settle. SOLPS-ITER has limits of 0.2 (electrons), 10 (ions) and 0.5 (viscosity) in Carli's
# input. So: the corrected cases with those three limits come first.
#   lim_fwd, lim_rev             corrected case + the three flux limits
#   turb_fwd_lim, turb_rev_lim   the same with the coefficients from turbulence
#   rev_fade                     other hypothesis: the low-density switches (both at 1e16) on the reversed case
#   par                          numerics/par_convergence.py (parallel operators on the annulus)
#   nodrift, struct, flat_same_* the two grids with the same corrected physics; flat-cell code on the orthogonal cells
#   one change at a time on the corrected forward case: klim (heat-flux limits only), etalim (viscosity limit
#     only), cm_fwd (electron sheath energy 3 T_e + e phi, as in Carli's output), nu002 (anomalous viscosity
#     0.02), seplim (separate neutral limiters), fade15 (switches 1e15), pump (walls absorb 1 % of neutrals)
cd /home/shanahan/hermes-3-unstructured/us_runs
echo $$ > t57_audit/chainC.pid
while kill -0 $(cat t57_audit/chain2.pid) 2>/dev/null; do sleep 20; done
busy() { ps -eo pcpu,args --no-headers | awk '$1 > 50 && $0 !~ /t57_audit/ {n++} END {print n + 0}'; }
slot() { while :; do if [ "$(busy)" -le 8 ]; then sleep 30; [ "$(busy)" -le 8 ] && break; fi; sleep 30; done; }
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1
q() { local j; for j in "$@"; do slot; bash queue.sh "$j"; done; }
an() { slot; echo "$(date '+%F %T') analysis $1 start" >> $QLOG; bash t57_audit/analyse.sh > t57_audit/analyse_$1.out 2>&1; echo "$(date '+%F %T') analysis $1 exit=$?" >> $QLOG; }
D=t57_audit
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python
C="electron_share=0.5 neutral_limiter=1.5 nout=20 timestep=478940 drifts:second_order_exb=true"
F="n_core=9.42e18 field=1 $C d+:neutral_pump=false"
R="n_core=7.8e18 field=-1 $C d+:neutral_pump=false"
KL="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10"
EL="braginskii_ion_viscosity:eta_limit_alpha=0.5"
FADE="sheath_boundary_unstructured:float_density=1e16 drifts:drift_density=1e16"

q "$D/lim_fwd|$D/sheath.inp|8|$F $KL $EL|bin/v25|$D/sheath|1800" \
  "$D/lim_rev|$D/sheath.inp|8|$R $KL $EL|bin/v25|$D/rev|1800"
an 2
q "$D/turb_fwd_lim|$D/turb.inp|8|$F mesh:file=$D/turb_forward.grd.nc $KL $EL|bin/v25|$D/turb_fwd|1800" \
  "$D/turb_rev_lim|$D/turb.inp|8|$R mesh:file=$D/turb_reversed.grd.nc $KL $EL|bin/v25|$D/turb_rev|1800" \
  "$D/rev_fade|$D/sheath.inp|8|$R $FADE|bin/v25|$D/rev|1200"
an 3

slot
echo "$(date '+%F %T') par_convergence start" >> $QLOG
$PY -I numerics/par_convergence.py numerics/par_convergence.json > $D/par_convergence.log 2>&1
echo "$(date '+%F %T') par_convergence exit=$?" >> $QLOG

q "$D/nodrift|$D/goat_nodrift.inp|8|n_core=9.42e18 electron_share=0.5 neutral_limiter=1.5 d+:neutral_pump=false nout=30 timestep=957880|bin/v25|t55_carli/nodrift|3600"
A="recycling:pump_target_surface_area=true d:neutral_boundary_target_surface_area=true neutral_limiter=1.5 electron_share=0.5"
echo "$(date '+%F %T') start $D/struct (tuned passes)" >> $QLOG
bash $D/struct_case.sh $D/struct 9.42e18 8.8e19 "$A d+:neutral_pump=false" 8 bin/v25 $D/struct.inp
echo "$(date '+%F %T') end   $D/struct: $(tail -n1 $D/struct/tune.log)" >> $QLOG
SAME="unstructured:skew_correction=false power_core=125179 electron_share=0.5 neutral_limiter=1.5 d+:neutral_pump=false recycling:wall_normal_launch=false nout=30 timestep=9578800"
SRC=grids/tcvx21_struct128_flat_metric_core_source.grd.nc
slot
$PY -I $D/scale_source.py $SRC $D/same128_old.grd.nc 8.815878e+19 >> $D/scale_source.log 2>&1
FLUXNEW=$(grep "^final core_flux" $D/struct/tune.log | awk '{print $3}' | tr -d ,)
[ -n "$FLUXNEW" ] && $PY -I $D/scale_source.py $SRC $D/same128_new.grd.nc $FLUXNEW >> $D/scale_source.log 2>&1
q "$D/flat_same_old|$D/flat_same_old.inp|8|mesh:file=$D/same128_old.grd.nc $SAME|bin/v25|t39_meshes/flat_same_bc|3600"
[ -e $D/same128_new.grd.nc ] && q "$D/flat_same_new|$D/flat_same_new.inp|8|mesh:file=$D/same128_new.grd.nc $SAME|bin/v25|$D/flat_same_old|3600"
an 4

q "$D/klim|$D/sheath.inp|8|$F $KL|bin/v25|$D/sheath|1500" \
  "$D/etalim|$D/sheath.inp|8|$F $EL|bin/v25|$D/sheath|1500" \
  "$D/cm_fwd|$D/sheath.inp|8|$F sheath_boundary_unstructured:sheath_electron_energy=3.0|bin/v26|$D/sheath|1500" \
  "$D/nu002|$D/sheath.inp|8|$F d+:anomalous_nu=0.02|bin/v25|$D/sheath|1500" \
  "$D/seplim|$D/sheath.inp|8|$F d:combined_limiters=false|bin/v25|$D/sheath|1500" \
  "$D/fade15|$D/sheath.inp|8|$F sheath_boundary_unstructured:float_density=1e15 drifts:drift_density=1e15|bin/v25|$D/fade|1500" \
  "$D/pump|$D/sheath.inp|8|n_core=9.42e18 field=1 $C d+:neutral_pump=true|bin/v25|$D/sheath|1500"
an 5
echo "$(date '+%F %T') chainC finished" >> $QLOG
