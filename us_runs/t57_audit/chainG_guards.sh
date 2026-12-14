#!/bin/bash
# chainG (14 Dec 2026): checks of bin/v35 = v34 + (a) `no_core_radiation` acting on flat cells (closed flux
# tubes), (b) `source_only_in_core` likewise, (c) options without a flat-cell implementation are refused.
#   gchk_v35   reference input, 1000 units from limw_fwd: must equal pchk_lim_v30 (v30) bit for bit
#   crad_old   draft's forward carbon run (3.5 % fixed fraction), 1000 units, bin/v34 (switch ignored)
#   crad_off   the same with bin/v35 and c:no_core_radiation=false: must equal crad_old bit for bit
#   crad_fwd, crad_rev   the draft's two carbon runs continued 100 ms with bin/v35 (switch acting)
# Waits for the data move (PID given as $1) to end, then for a slot before each 8-process run.
cd /home/shanahan/hermes-3-unstructured/us_runs
echo $$ > t57_audit/chainG.pid
. ./slot.sh
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
export OMPI_MCA_hwloc_base_binding_policy=none HDF5_USE_FILE_LOCKING=FALSE
D=t57_audit; B=t54_bohm
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python
MOVE=${1:-0}
while [ "$MOVE" -gt 0 ] && kill -0 "$MOVE" 2>/dev/null; do sleep 10; done
K="field=1 n_core=9.42e18"
C="electron_share=0.5 neutral_limiter=1.5 drifts:second_order_exb=true d+:neutral_pump=false"
L="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=0.5 e:kappa_limit_min_density=1e17 d+:kappa_limit_min_density=1e17 braginskii_ion_viscosity:eta_limit_min_density=1e17 braginskii_ion_viscosity:wall_flux=true"
F="drifts:second_order_exb=true neutral_limiter=2 d+:us_low_density_floor=1e12 e:us_low_density_floor=1e12"
XF="mesh:file=$B/b70_fwd_c3.5/g5.grd.nc n_core=11.19e18 field=1 $F"
XR="mesh:file=$B/b70_rev_c3.5/g4.grd.nc n_core=8.36e18 field=-1 $F"
clean() { grep -v "Warning\|warn\|nx = \|^[0-9]*$"; }
R=$D/results/guards_check.txt
echo "$(date '+%F %T') chainG start: checks of bin/v35" >> $QLOG
slot; bash queue.sh "$D/gchk_v35|$D/sheath.inp|8|n_core=9.42e18 field=1 $C nout=1 timestep=1000 $L|bin/v35|$D/limw_fwd|3000"
$PY -I $D/restart_same.py $D/gchk_v35 $D/pchk_lim_v30 > $R 2>&1
slot; bash queue.sh "$D/crad_old|$B/bohm70_drifts_cfrac.inp|8|$XF nout=1 timestep=1000|bin/v34|$B/b70_fwd_c3.5/final|3000"
slot; bash queue.sh "$D/crad_off|$B/bohm70_drifts_cfrac.inp|8|$XF nout=1 timestep=1000 c:no_core_radiation=false|bin/v35|$B/b70_fwd_c3.5/final|3000"
$PY -I $D/restart_same.py $D/crad_off $D/crad_old >> $R 2>&1
slot; bash queue.sh "$D/crad_fwd|$B/bohm70_drifts_cfrac.inp|8|$XF nout=20 timestep=478940|bin/v35|$B/b70_fwd_c3.5/final|1800"
slot; bash queue.sh "$D/crad_rev|$B/bohm70_drifts_cfrac.inp|8|$XR nout=20 timestep=478940|bin/v35|$B/b70_rev_c3.5/final|1800"
$PY -I $D/core_radiation.py "$B/b70_fwd_c3.5/final" "$D/crad_fwd@@$B/b70_fwd_c3.5/g5.grd.nc" "$B/b70_rev_c3.5/final" "$D/crad_rev@@$B/b70_rev_c3.5/g4.grd.nc" 2>&1 | clean > $D/results/core_radiation_fixed.txt
$PY -I $D/steady.py "$D/crad_fwd@@$B/b70_fwd_c3.5/g5.grd.nc" "$D/crad_rev@@$B/b70_rev_c3.5/g4.grd.nc" 2>&1 | clean > $D/results/steady_crad.txt
$PY -I tcvx21/dtable.py json=$D/results/d_crad.json "draft=$B/b70_fwd_c3.5/final:forward" "fixed=$D/crad_fwd@@$B/b70_fwd_c3.5/g5.grd.nc:forward" "draft rev=$B/b70_rev_c3.5/final:reversed" "fixed rev=$D/crad_rev@@$B/b70_rev_c3.5/g4.grd.nc:reversed" 2>&1 | clean > $D/results/d_crad.txt
echo "$(date '+%F %T') chainG finished" >> $QLOG
