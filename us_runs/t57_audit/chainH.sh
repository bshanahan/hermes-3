#!/bin/bash
# 14 Dec 03:27. Why do the two codes differ by 7 % (median density) on identical cells with the corrected physics,
# when they agreed to 1 % with the draft's physics? One correction at a time, same core flux in both codes:
#   step 1  Braginskii conduction only           (structured: sheath_boundary_simple; flat: prescribed gammas)
#   step 2  + parallel ion viscosity             (tests tonight's flat-cell viscosity against Hermes-3's own)
#   step 3  + sheath_boundary / heat_transmission = sheath   = t57_audit/struct against t57_audit/flat_same_new (done)
cd /home/shanahan/hermes-3-unstructured/us_runs
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
D=t57_audit
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python
T="nout=30 timestep=9578800"
BR="d+:conduction_collisions_mode=braginskii e:conduction_collisions_mode=braginskii"
SA="core_flux=4.799621e+19 recycling:pump_target_surface_area=true d:neutral_boundary_target_surface_area=true neutral_limiter=1.5 electron_share=0.5 d+:neutral_pump=false $T"
FA="mesh:file=$D/same128_new.grd.nc unstructured:skew_correction=false power_core=125179 electron_share=0.5 neutral_limiter=1.5 d+:neutral_pump=false recycling:wall_normal_launch=false $T"
bash queue.sh "$D/same_s1|t55_carli/struct_100_long/BOUT.inp|8|$SA $BR|bin/v28|$D/struct|1800"
bash queue.sh "$D/same_f1|$D/flat_same_old.inp|8|$FA $BR|bin/v28|$D/flat_same_new|1800"
$PY -I numerics/fig_same_cells.py $D/same_s1 $D/same_f1 $D/same128_new.grd.nc figs_audit/fig_same_cells_v1 > $D/results/same_cells_v1.txt 2>&1
bash queue.sh "$D/same_s2|$D/struct_v2.inp|8|$SA $BR|bin/v28|$D/struct|1800"
bash queue.sh "$D/same_f2|$D/flat_same_new.inp|8|$FA sheath_boundary_unstructured:heat_transmission=prescribed|bin/v28|$D/flat_same_new|1800"
$PY -I numerics/fig_same_cells.py $D/same_s2 $D/same_f2 $D/same128_new.grd.nc figs_audit/fig_same_cells_v2 > $D/results/same_cells_v2.txt 2>&1
echo "$(date '+%F %T') chainH finished" >> $QLOG
