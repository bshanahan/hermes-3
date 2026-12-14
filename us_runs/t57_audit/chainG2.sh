#!/bin/bash
# chainG2 (14 Dec 2026): the part of chainG that was stopped. The draft's two carbon runs (3.5 % fixed fraction)
# continued 100 ms with bin/v35, in which `no_core_radiation` acts on flat cells (closed flux tubes).
# Checks made first (t57_audit/results/guards_check.txt): v35 differs from v30/v34 at round-off level only.
cd /home/shanahan/hermes-3-unstructured/us_runs
echo $$ > t57_audit/chainG2.pid
. ./slot.sh
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
export OMPI_MCA_hwloc_base_binding_policy=none HDF5_USE_FILE_LOCKING=FALSE
D=t57_audit; B=t54_bohm
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python
F="drifts:second_order_exb=true neutral_limiter=2 d+:us_low_density_floor=1e12 e:us_low_density_floor=1e12"
XF="mesh:file=$B/b70_fwd_c3.5/g5.grd.nc n_core=11.19e18 field=1 $F"
XR="mesh:file=$B/b70_rev_c3.5/g4.grd.nc n_core=8.36e18 field=-1 $F"
clean() { grep -v "Warning\|warn\|nx = \|^[0-9]*$"; }
echo "$(date '+%F %T') chainG2 start: carbon runs with no_core_radiation acting" >> $QLOG
slot; bash queue.sh "$D/crad_fwd|$B/bohm70_drifts_cfrac.inp|8|$XF nout=20 timestep=478940|bin/v35|$B/b70_fwd_c3.5/final|1800"
slot; bash queue.sh "$D/crad_rev|$B/bohm70_drifts_cfrac.inp|8|$XR nout=20 timestep=478940|bin/v35|$B/b70_rev_c3.5/final|1800"
$PY -I $D/core_radiation.py "$B/b70_fwd_c3.5/final" "$D/crad_fwd@@$B/b70_fwd_c3.5/g5.grd.nc" "$B/b70_rev_c3.5/final" "$D/crad_rev@@$B/b70_rev_c3.5/g4.grd.nc" 2>&1 | clean > $D/results/core_radiation_fixed.txt
$PY -I $D/steady.py "$D/crad_fwd@@$B/b70_fwd_c3.5/g5.grd.nc" "$D/crad_rev@@$B/b70_rev_c3.5/g4.grd.nc" 2>&1 | clean > $D/results/steady_crad.txt
$PY -I tcvx21/dtable.py json=$D/results/d_crad.json "draft=$B/b70_fwd_c3.5/final:forward" "fixed=$D/crad_fwd@@$B/b70_fwd_c3.5/g5.grd.nc:forward" "draft rev=$B/b70_rev_c3.5/final:reversed" "fixed rev=$D/crad_rev@@$B/b70_rev_c3.5/g4.grd.nc:reversed" 2>&1 | clean > $D/results/d_crad.txt
echo "$(date '+%F %T') chainG2 finished" >> $QLOG
