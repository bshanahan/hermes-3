#!/bin/bash
# 16 Dec 2026. Density floor of the parallel flux limits 1e16 instead of 1e17 on the corrected forward reference
# (settings of t60_visc/vref_fwd: viscosity limit 2/3, TRIM tables for neutrals and ions, bin/v38, from pumpw2).
# Starts after chain_visc.sh has finished (one job of mine at a time). Then tables and the floor census.
cd /home/shanahan/hermes-3-unstructured/us_runs
. ./own8.sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
export OMPI_MCA_hwloc_base_binding_policy=none HDF5_USE_FILE_LOCKING=FALSE
D=t60_visc; A=t57_audit; TAB=t59_trim/D_on_C_reflection.dat
export QLOG=$D/queue.log
while pgrep -f "t60_visc/chain_visc.sh" > /dev/null; do sleep 30; done
V=0.6666666666666666; FL=1e16
L16="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=$V e:kappa_limit_min_density=$FL d+:kappa_limit_min_density=$FL braginskii_ion_viscosity:eta_limit_min_density=$FL"
W="braginskii_ion_viscosity:wall_flux=true"
C="electron_share=0.5 neutral_limiter=1.5 timestep=478940 drifts:second_order_exb=true d+:neutral_pump=true nout=40"
F="n_core=9.42e18 field=1"
TN="d:reflection_table=$TAB"; TI="d+:reflection_table=$TAB"
echo "$(date '+%F %T') chain_floor start" >> $QLOG
own 8; bash queue.sh "$D/floor16_fwd|$A/sheath.inp|8|$F $C $L16 $W $TN $TI|bin/v38|$A/pumpw2|3600"
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python; Rs=$D/results; mkdir -p $Rs
S=tcvx21/solps_carli2026; SF="solps:$S/calibration/Model_1::$S/baserun/b2fgmtry"
clean() { /usr/bin/grep -v "Warning\|warn\|nx = \|^[0-9]*$"; }
$PY -I tcvx21/dtable.py json=$Rs/d_floor16.json "limiter floor 1e16=$D/floor16_fwd:forward" "limiter floor 1e17 (reference)=$D/vref_fwd:forward" \
    "SOLPS-ITER, Model 1=$SF:forward" 2>&1 | clean > $Rs/d_floor16.txt
$PY -I $A/steady.py $D/floor16_fwd $D/vref_fwd 2>&1 | clean > $Rs/steady_floor16.txt
$PY -I $A/peaks.py "floor 1e16=$D/floor16_fwd" "floor 1e17=$D/vref_fwd" 2>&1 | clean > $Rs/peaks_floor16.txt
for run in vref_fwd vref_rev floor16_fwd; do $PY -I $D/floor_census.py $D/$run $V 2>&1 | clean; done > $Rs/floor_census_corrected.txt
echo "$(date '+%F %T') chain_floor finished" >> $QLOG
