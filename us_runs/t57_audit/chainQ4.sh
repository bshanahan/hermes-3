#!/bin/bash
# 14 Dec 11:00. Do the faces of the irregular cells (triangles and their neighbours) carry the sensitivity of
# the result to the wave speed of the advection flux? Experiment binary bin/x35 (patches/x35_irregular_wave.patch
# on bin/v34): unstructured:par_irregular_wave multiplies the wave speed at the 1046 faces with an irregular
# cell; 0 leaves only the flow speed in the dissipation term there. Reconstruction as in every other run (old).
#   wtest_own   each equation's own speed elsewhere (continues limw_fwd)
#   wtest_one   one speed, the sound speed, elsewhere (continues laxA)
#   wtest_oneC  one speed, the electron thermal speed, elsewhere (continues laxC)
# If the irregular faces carry the sensitivity, the three agree.
cd /home/shanahan/hermes-3-unstructured/us_runs
echo $$ > t57_audit/chainQ4.pid
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
D=t57_audit
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python
G=grids/tcvx21_goat_drifts_geom.grd.nc
X="mesh:file=$G unstructured:par_irregular_wave=${1:-0}"
C="n_core=9.42e18 field=1 electron_share=0.5 neutral_limiter=1.5 nout=20 timestep=478940 drifts:second_order_exb=true d+:neutral_pump=false"
L="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=0.5 e:kappa_limit_min_density=1e17 d+:kappa_limit_min_density=1e17 braginskii_ion_viscosity:eta_limit_min_density=1e17 braginskii_ion_viscosity:wall_flux=true"
S="hermes:components=(d+,d,e,sound_speed,drifts,sheath_boundary_unstructured,braginskii_collisions,braginskii_ion_viscosity,braginskii_friction,braginskii_heat_exchange,braginskii_thermal_force,reactions,electron_force_balance,braginskii_conduction,recycling,puff_d)"
echo "$(date '+%F %T') chainQ4 start: wave speed times ${1:-0} at the faces of irregular cells" >> $QLOG
bash queue.sh "$D/wtest_own|$D/sheath.inp|8|$C $L $X|bin/x35|$D/limw_fwd|900"
bash queue.sh "$D/wtest_one|$D/sheath.inp|8|$C $L $X $S sound_speed:electron_dynamics=false|bin/x35|$D/laxA|900"
bash queue.sh "$D/wtest_oneC|$D/sheath.inp|8|$C $L $X $S sound_speed:electron_dynamics=true|bin/x35|$D/laxC|900"
clean() { grep -v "Warning\|warn\|nx = \|^[0-9]*$"; }
T=("own speeds=$D/limw_fwd:forward" "sound speed=$D/laxA:forward" "electron speed=$D/laxC:forward")
for t in "own speeds, none at irregular faces=$D/wtest_own" "sound speed, none at irregular faces=$D/wtest_one" "electron speed, none at irregular faces=$D/wtest_oneC"; do
  [ -f "${t#*=}/BOUT.dmp.0.nc" ] && T+=("$t:forward")
done
$PY -I tcvx21/dtable.py json=$D/results/d_wtest.json "${T[@]}" 2>&1 | clean > $D/results/d_wtest.txt; a=${PIPESTATUS[0]}
$PY -I $D/steady.py $D/wtest_own $D/wtest_one $D/wtest_oneC > $D/results/steady_wtest.txt 2>&1; b=$?
echo "$(date '+%F %T') chainQ4 finished (table exit $a, steady exit $b)" >> $QLOG
