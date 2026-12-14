#!/bin/bash
# 14 Dec 05:22. With flux limits the orthogonal grid lands at d 4.17 (structL, Hermes-3's own cell limiter) and
# the wall-conforming grid at 2.30 (nodriftwL, the new face limiter). Is that the grid, or the two limiter forms?
# Test on identical cells: the flat-cell code with its face limiter (no density floor) on the recast orthogonal
# grid, with structL's particle source, against structL.
cd /home/shanahan/hermes-3-unstructured/us_runs
echo $$ > t57_audit/chainM.pid
while kill -0 $(cat t57_audit/chainL.pid) 2>/dev/null; do sleep 10; done
busy() { ps -eo pcpu,args --no-headers | awk '$1 > 50 && $0 !~ /t57_audit/ {n++} END {print n + 0}'; }
slot() { while :; do if [ "$(busy)" -le 8 ]; then sleep 15; [ "$(busy)" -le 8 ] && break; fi; sleep 30; done; }
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
D=t57_audit
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python
SRC=grids/tcvx21_struct128_flat_metric_core_source.grd.nc
FLUX=$(grep "^final core_flux" $D/structL/tune.log | awk '{print $3}' | tr -d ,)
$PY -I $D/scale_source.py $SRC $D/same128_lim.grd.nc $FLUX >> $D/scale_source.log 2>&1; s=$?
$PY -I $D/wall_kpar.py $D/same128_lim.grd.nc $D/same128_lim_wallk.grd.nc >> $D/scale_source.log 2>&1; w=$?
echo "$(date '+%F %T') chainM: source scaled to $FLUX /s (exit $s), wall coefficients (exit $w)" >> $QLOG
[ $s -eq 0 -a $w -eq 0 ] || exit 1
LA="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=0.5"
FA="mesh:file=$D/same128_lim_wallk.grd.nc unstructured:skew_correction=false power_core=125179 electron_share=0.5 neutral_limiter=1.5 d+:neutral_pump=false recycling:wall_normal_launch=false nout=30 timestep=9578800 braginskii_ion_viscosity:wall_flux=true"
slot
bash queue.sh "$D/same_f4w|$D/flat_same_new.inp|8|$FA $LA|bin/v30|$D/same_f3w2|1500"
$PY -I numerics/fig_same_cells.py $D/structL $D/same_f4w $D/same128_lim_wallk.grd.nc figs_audit/fig_same_cells_v4w > $D/results/same_cells_v4w.txt 2>&1; f=$?
echo "$(date '+%F %T') chainM finished: comparison exit $f" >> $QLOG
