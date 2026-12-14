#!/bin/bash
# 14 Dec 03:33. Test: does the viscous flux through the target faces explain the difference between the two codes
# with viscosity on (step 2 of chainH: 4 % median density against 1 % without viscosity)? Structured Hermes-3 has
# that flux (boundary flux of FV::Div_par_K_Grad_par, from the sheath-edge velocity); the flat-cell path did not.
# bin/v29 = v28 + option braginskii_ion_viscosity:wall_flux. The recast grid had zero parallel coefficients at
# wall faces; wall_kpar.py fills them in (same128_new_wallk.grd.nc).
#   same_f2w  step 2 with wall_flux        against same_s2
#   same_f3w  step 3 with wall_flux        against struct
cd /home/shanahan/hermes-3-unstructured/us_runs
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
D=t57_audit
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python
FA="mesh:file=$D/same128_new_wallk.grd.nc unstructured:skew_correction=false power_core=125179 electron_share=0.5 neutral_limiter=1.5 d+:neutral_pump=false recycling:wall_normal_launch=false nout=30 timestep=9578800 braginskii_ion_viscosity:wall_flux=true"
bash queue.sh "$D/same_f2w|$D/flat_same_new.inp|8|$FA sheath_boundary_unstructured:heat_transmission=prescribed|bin/v29|$D/same_f2|1800"
$PY -I numerics/fig_same_cells.py $D/same_s2 $D/same_f2w $D/same128_new_wallk.grd.nc figs_audit/fig_same_cells_v2w > $D/results/same_cells_v2w.txt 2>&1
bash queue.sh "$D/same_f3w|$D/flat_same_new.inp|8|$FA|bin/v29|$D/flat_same_new|1800"
$PY -I numerics/fig_same_cells.py $D/struct $D/same_f3w $D/same128_new_wallk.grd.nc figs_audit/fig_same_cells_v3w > $D/results/same_cells_v3w.txt 2>&1
echo "$(date '+%F %T') chainI finished" >> $QLOG
