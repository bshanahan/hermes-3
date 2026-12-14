#!/bin/bash
# Audit reruns, the rest of the night in one ordered chain (replaces chain3/chain4, which were stopped
# before they did anything). Starts when chain2 has ended. One thing at a time: a run of 8 ranks, OR
# the build, OR an analysis on one core; never more than 8 cores of mine.
#   analysis   t57_audit/analyse.sh (tables, figures) on what has finished
#   build      bin/v26 = v25 + option sheath_boundary_unstructured:sheath_electron_energy
#   par        numerics/par_convergence.py (parallel operators on the annulus)
#   cm_fwd, cm_rev   corrected case with the electron sheath energy that SOLPS-ITER has in Carli's output (3 T_e + e phi)
#   nodrift, struct  the two grids with the same corrected physics, drifts off
#   one change at a time on the corrected forward case: nu002 (anomalous viscosity 0.02, Carli's input),
#     etalim (viscosity flux limit 0.5), seplim (separate neutral limiters), fade15 (low-density switches 1e15),
#     klim (heat-flux limiters 0.2 / 10; the draft says this stalls)
#   cmall_fwd, cmall_rev   everything of Carli's set-up that the code has, together
#   cold       the corrected case from the initial profiles of the input (how long does a cold start take?)
cd /home/shanahan/hermes-3-unstructured/us_runs
echo $$ > t57_audit/chain5.pid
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
G3="sheath_boundary_unstructured:sheath_electron_energy=3.0"
q "$D/cm_fwd|$D/sheath.inp|8|$F $G3|bin/v26|$D/sheath|3600" \
  "$D/cm_rev|$D/sheath.inp|8|$R $G3|bin/v26|$D/rev|3600" \
  "$D/nodrift|$D/goat_nodrift.inp|8|n_core=9.42e18 electron_share=0.5 neutral_limiter=1.5 d+:neutral_pump=false nout=30 timestep=957880|bin/v25|t55_carli/nodrift|3600"
A="recycling:pump_target_surface_area=true d:neutral_boundary_target_surface_area=true neutral_limiter=1.5 electron_share=0.5"
echo "$(date '+%F %T') start $D/struct (tuned passes)" >> $QLOG
bash $D/struct_case.sh $D/struct 9.42e18 8.8e19 "$A d+:neutral_pump=false" 8 bin/v25 $D/struct.inp
echo "$(date '+%F %T') end   $D/struct: $(tail -n1 $D/struct/tune.log)" >> $QLOG

# the same two physics sets by the flat-cell code on the cells of the orthogonal grid (checks tonight's
# flat-cell viscosity and sheath options against the structured components): the particle source of each
# structured run is written into a copy of the same-cells grid file
SAME="unstructured:skew_correction=false power_core=125179 electron_share=0.5 neutral_limiter=1.5 d+:neutral_pump=false recycling:wall_normal_launch=false nout=30 timestep=9578800"
SRC=grids/tcvx21_struct128_flat_metric_core_source.grd.nc
slot
$PY -I $D/scale_source.py $SRC $D/same128_old.grd.nc 8.815878e+19 >> $D/scale_source.log 2>&1
FLUXNEW=$(grep "^final core_flux" $D/struct/tune.log | awk '{print $3}' | tr -d ,)
[ -n "$FLUXNEW" ] && $PY -I $D/scale_source.py $SRC $D/same128_new.grd.nc $FLUXNEW >> $D/scale_source.log 2>&1
q "$D/flat_same_old|$D/flat_same_old.inp|8|mesh:file=$D/same128_old.grd.nc $SAME|bin/v25|t39_meshes/flat_same_bc|3600"
[ -e $D/same128_new.grd.nc ] && q "$D/flat_same_new|$D/flat_same_new.inp|8|mesh:file=$D/same128_new.grd.nc $SAME|bin/v25|$D/flat_same_old|3600"

an 2

q "$D/nu002|$D/sheath.inp|8|$F d+:anomalous_nu=0.02|bin/v25|$D/sheath|2400" \
  "$D/etalim|$D/sheath.inp|8|$F braginskii_ion_viscosity:eta_limit_alpha=0.5|bin/v25|$D/sheath|2400" \
  "$D/seplim|$D/sheath.inp|8|$F d:combined_limiters=false|bin/v25|$D/sheath|2400" \
  "$D/fade15|$D/sheath.inp|8|$F sheath_boundary_unstructured:float_density=1e15 drifts:drift_density=1e15|bin/v25|$D/fade|2400" \
  "$D/klim|$D/sheath.inp|8|$F e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10|bin/v25|$D/sheath|1500"
ALL="$G3 d+:anomalous_nu=0.02 braginskii_ion_viscosity:eta_limit_alpha=0.5 braginskii_collisions:neutral_neutral=true d:flux_limiter_sharpness=2"
q "$D/cmall_fwd|$D/sheath.inp|8|$F $ALL|bin/v26|$D/cm_fwd|3600" \
  "$D/cmall_rev|$D/sheath.inp|8|$R $ALL|bin/v26|$D/cm_rev|3600"

an 3

q "$D/cold|$D/sheath.inp|8|n_core=9.42e18 field=1 electron_share=0.5 neutral_limiter=1.5 d+:neutral_pump=false drifts:second_order_exb=true nout=100 timestep=957880|bin/v25||3600"

an 4
echo "$(date '+%F %T') chain5 finished" >> $QLOG
