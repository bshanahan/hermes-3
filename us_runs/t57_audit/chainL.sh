#!/bin/bash
# 14 Dec 04:42. Variants on the NEW reference runs (limw_fwd / limw_rev: corrected physics, Carli's flux limits,
# viscous flux through the target faces; bin/v30), so that the page no longer mixes runs with and without that flux.
#   cmallw_fwd, cmallw_rev   + Carli's electron sheath energy (3 Te) and anomalous viscosity 0.02
#   limw_fwd_f16             limiter floor 1e16 instead of 1e17
#   reflw, pumpw             reflection 40 % fast / 50 % energy; 1 % of the neutrals absorbed at the walls
#   structL, nodriftwL       the two grids, drifts off, WITH flux limits (structured: Hermes-3's own cell limiter)
#   same_f3w2                the identical-cells run continued for 3 s more: is the 2 % difference a transient?
#   nnw, sharpw, seplimw, nu002w, fadew   the remaining one-at-a-time sensitivities
cd /home/shanahan/hermes-3-unstructured/us_runs
echo $$ > t57_audit/chainL.pid
busy() { ps -eo pcpu,args --no-headers | awk '$1 > 50 && $0 !~ /t57_audit/ {n++} END {print n + 0}'; }
slot() { while :; do if [ "$(busy)" -le 8 ]; then sleep 15; [ "$(busy)" -le 8 ] && break; fi; sleep 30; done; }
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
q() { local j; for j in "$@"; do slot; bash queue.sh "$j"; done; }
an() { slot; echo "$(date '+%F %T') analysis $1 start" >> $QLOG; bash t57_audit/analyse.sh > t57_audit/analyse_$1.out 2>&1; local a=$?; echo "$(date '+%F %T') analysis $1 exit $a" >> $QLOG; }
D=t57_audit
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python
C="electron_share=0.5 neutral_limiter=1.5 nout=20 timestep=478940 drifts:second_order_exb=true"
F0="n_core=9.42e18 field=1 $C"
F="$F0 d+:neutral_pump=false"
R="n_core=7.8e18 field=-1 $C d+:neutral_pump=false"
LA="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=0.5"
L="$LA e:kappa_limit_min_density=1e17 d+:kappa_limit_min_density=1e17 braginskii_ion_viscosity:eta_limit_min_density=1e17"
L16="$LA e:kappa_limit_min_density=1e16 d+:kappa_limit_min_density=1e16 braginskii_ion_viscosity:eta_limit_min_density=1e16"
W="braginskii_ion_viscosity:wall_flux=true"
CM="sheath_boundary_unstructured:sheath_electron_energy=3.0 d+:anomalous_nu=0.02"
q "$D/cmallw_fwd|$D/sheath.inp|8|$F $L $W $CM|bin/v30|$D/limw_fwd|900" \
  "$D/cmallw_rev|$D/sheath.inp|8|$R $L $W $CM|bin/v30|$D/limw_rev|900" \
  "$D/limw_fwd_f16|$D/sheath.inp|8|$F $L16 $W|bin/v30|$D/limw_fwd|900" \
  "$D/reflw|$D/sheath.inp|8|$F $L $W d:target_fast_refl_fraction=0.4 d:sol_fast_refl_fraction=0.4 d:target_energy_refl_factor=0.5 d:sol_energy_refl_factor=0.5|bin/v30|$D/limw_fwd|900" \
  "$D/pumpw|$D/sheath.inp|8|$F0 d+:neutral_pump=true $L $W|bin/v30|$D/limw_fwd|900"
an 10
# the two grids with flux limits
A="recycling:pump_target_surface_area=true d:neutral_boundary_target_surface_area=true neutral_limiter=1.5 electron_share=0.5"
slot
echo "$(date '+%F %T') start $D/structL (tuned passes, flux limits, from $D/struct)" >> $QLOG
timeout 2400 bash $D/struct_case_from.sh $D/structL 9.42e18 4.799621e19 "$A d+:neutral_pump=false $LA" 8 bin/v30 $D/struct.inp $D/struct; s=$?
echo "$(date '+%F %T') end   $D/structL exit $s: $(tail -n1 $D/structL/tune.log)" >> $QLOG
q "$D/nodriftwL|$D/goat_nodrift.inp|8|n_core=9.42e18 electron_share=0.5 neutral_limiter=1.5 d+:neutral_pump=false nout=30 timestep=957880 $L $W|bin/v30|$D/nodriftw|1200"
# identical cells, continued
FA="mesh:file=$D/same128_new_wallk.grd.nc unstructured:skew_correction=false power_core=125179 electron_share=0.5 neutral_limiter=1.5 d+:neutral_pump=false recycling:wall_normal_launch=false nout=30 timestep=9578800 braginskii_ion_viscosity:wall_flux=true"
q "$D/same_f3w2|$D/flat_same_new.inp|8|$FA|bin/v30|$D/same_f3w|900"
slot
$PY -I numerics/fig_same_cells.py $D/struct $D/same_f3w2 $D/same128_new_wallk.grd.nc figs_audit/fig_same_cells_v3w2 > $D/results/same_cells_v3w2.txt 2>&1
an 11
q "$D/nnw|$D/sheath.inp|8|$F $L $W braginskii_collisions:neutral_neutral=true|bin/v30|$D/limw_fwd|900" \
  "$D/sharpw|$D/sheath.inp|8|$F $L $W d:flux_limiter_sharpness=2|bin/v30|$D/limw_fwd|900" \
  "$D/seplimw|$D/sheath.inp|8|$F $L $W d:combined_limiters=false|bin/v30|$D/limw_fwd|900" \
  "$D/nu002w|$D/sheath.inp|8|$F $L $W d+:anomalous_nu=0.02|bin/v30|$D/limw_fwd|900" \
  "$D/fadew|$D/sheath.inp|8|$F $L $W sheath_boundary_unstructured:float_density=1e16 drifts:drift_density=1e16|bin/v30|$D/limw_fwd|900"
an 12
echo "$(date '+%F %T') chainL finished" >> $QLOG
