#!/bin/bash
# chainH (14 Dec 2026): the reference Carli case with 1 % of the neutrals absorbed at every wall face, as in
# Carli's SOLPS-ITER run (his output: the boundaries remove 1.8e20 neutrals/s; t57_audit/results/solps_wall_balance.txt).
# Forward with own speeds exists (pumpw, 100 ms from limw_fwd) and with the electron speed (pumpC).
#   pumpw2      pumpw continued 100 ms (is it steady?)
#   pumpw_rev   reversed field, own speeds, 200 ms from limw_rev
#   pumpA       forward, one speed (sound speed), 200 ms from laxA
#   pumpA_rev   reversed, one speed (sound speed), 200 ms from laxA_rev
# Waits for chainG (PID $1), then for a slot before each 8-process run. bin/v35 (= v30 for these inputs, chainG checks it).
cd /home/shanahan/hermes-3-unstructured/us_runs
echo $$ > t57_audit/chainH.pid
. ./slot.sh
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
export OMPI_MCA_hwloc_base_binding_policy=none HDF5_USE_FILE_LOCKING=FALSE
D=t57_audit
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python
PREV=${1:-0}
while [ "$PREV" -gt 0 ] && kill -0 "$PREV" 2>/dev/null; do sleep 10; done
C="electron_share=0.5 neutral_limiter=1.5 timestep=478940 drifts:second_order_exb=true d+:neutral_pump=true"
F0="n_core=9.42e18 field=1 $C"
R0="n_core=7.8e18 field=-1 $C"
L="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=0.5 e:kappa_limit_min_density=1e17 d+:kappa_limit_min_density=1e17 braginskii_ion_viscosity:eta_limit_min_density=1e17"
W="braginskii_ion_viscosity:wall_flux=true"
S="hermes:components=(d+,d,e,sound_speed,drifts,sheath_boundary_unstructured,braginskii_collisions,braginskii_ion_viscosity,braginskii_friction,braginskii_heat_exchange,braginskii_thermal_force,reactions,electron_force_balance,braginskii_conduction,recycling,puff_d) sound_speed:electron_dynamics=false"
clean() { grep -v "Warning\|warn\|nx = \|^[0-9]*$"; }
echo "$(date '+%F %T') chainH start: reference case with 1 % of the neutrals absorbed at the walls" >> $QLOG
slot; bash queue.sh "$D/pumpw2|$D/sheath.inp|8|$F0 nout=20 $L $W|bin/v35|$D/pumpw|1500"
slot; bash queue.sh "$D/pumpw_rev|$D/sheath.inp|8|$R0 nout=40 $L $W|bin/v35|$D/limw_rev|2400"
slot; bash queue.sh "$D/pumpA|$D/sheath.inp|8|$F0 nout=40 $L $W $S|bin/v35|$D/laxA|2400"
slot; bash queue.sh "$D/pumpA_rev|$D/sheath.inp|8|$R0 nout=40 $L $W $S|bin/v35|$D/laxA_rev|2400"
$PY -I $D/steady.py $D/pumpw $D/pumpw2 $D/pumpw_rev $D/pumpA $D/pumpA_rev 2>&1 | clean > $D/results/steady_pump.txt
$PY -I tcvx21/dtable.py json=$D/results/d_pump.json "ref=$D/limw_fwd:forward" "absorb=$D/pumpw2:forward" "one speed=$D/laxA:forward" "1sp absorb=$D/pumpA:forward" 2>&1 | clean > $D/results/d_pump.txt
$PY -I tcvx21/dtable.py json=$D/results/d_pump_rev.json "ref=$D/limw_rev:reversed" "absorb=$D/pumpw_rev:reversed" "one speed=$D/laxA_rev:reversed" "1sp absorb=$D/pumpA_rev:reversed" 2>&1 | clean > $D/results/d_pump_rev.txt
echo "$(date '+%F %T') chainH finished" >> $QLOG
