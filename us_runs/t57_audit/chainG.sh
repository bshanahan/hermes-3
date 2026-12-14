#!/bin/bash
# 14 Dec 03:25. The same-cells pair with the corrected physics (dropped from chainF2 because the structured run
# had failed then): the flat-cell code on the cells of the orthogonal grid, with Braginskii conduction, parallel
# ion viscosity and the sheath heat transmission of sheath_boundary, against t57_audit/struct (structured code,
# tuned core flux 4.799621e19 /s). This tests tonight's flat-cell viscosity and sheath code against Hermes-3's own.
cd /home/shanahan/hermes-3-unstructured/us_runs
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
D=t57_audit
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python
SRC=grids/tcvx21_struct128_flat_metric_core_source.grd.nc
FLUXNEW=$(grep "^final core_flux" $D/struct/tune.log | awk '{print $3}' | tr -d ,)
$PY -I $D/scale_source.py $SRC $D/same128_new.grd.nc $FLUXNEW >> $D/scale_source.log 2>&1; s=$?
echo "$(date '+%F %T') chainG: source scaled to $FLUXNEW /s, exit $s" >> $QLOG
[ $s -eq 0 ] || exit 1
SAME="unstructured:skew_correction=false power_core=125179 electron_share=0.5 neutral_limiter=1.5 d+:neutral_pump=false recycling:wall_normal_launch=false nout=30 timestep=9578800"
bash queue.sh "$D/flat_same_new|$D/flat_same_new.inp|8|mesh:file=$D/same128_new.grd.nc $SAME|bin/v28|$D/flat_same_old|3600"
$PY -I numerics/fig_same_cells.py $D/struct $D/flat_same_new $D/same128_new.grd.nc figs_audit/fig_same_cells_new > $D/results/same_cells_new.txt 2>&1; f=$?
echo "$(date '+%F %T') chainG finished: comparison exit $f" >> $QLOG
