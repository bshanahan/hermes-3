#!/bin/bash
# 15 Dec 2026. Hermes-3 on Carli's cells with his edge conditions and the reference physics (bin/v37).
#   $1 = fwd | rev. A cold start of one tiny step makes the restart files; the state of our reference run on the
#   wall-conforming grid (pumpw2 / pumpw_rev) is copied onto his cells (tools/unstructured/regrid_restart.py);
#   then 300 ms. 4 processes each, so that both directions run side by side within 8 cores.
cd /home/shanahan/hermes-3-unstructured/us_runs
. ./slot2.sh
export QLOG=t58_carli_cells/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
export OMPI_MCA_hwloc_base_binding_policy=none HDF5_USE_FILE_LOCKING=FALSE
PY="/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python -I"
D=t58_carli_cells; G=$D/carli_cells_sep0.grd.nc
L="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=0.5 e:kappa_limit_min_density=1e17 d+:kappa_limit_min_density=1e17 braginskii_ion_viscosity:eta_limit_min_density=1e17"
W="braginskii_ion_viscosity:wall_flux=true"
C="electron_share=0.5 neutral_limiter=1.5 drifts:second_order_exb=true d+:neutral_pump=true"
if [ "$1" = fwd ]; then N="n_core=9.42e18 field=1"; SRC=t57_audit/pumpw2; else N="n_core=7.8e18 field=-1"; SRC=t57_audit/pumpw_rev; fi
echo "$(date '+%F %T') chain_cc1 $1 start" >> $QLOG
slot2 4; bash queue.sh "$D/cc_init_$1|$D/cc.inp|4|$N $C nout=1 timestep=1 $L $W|bin/v37||600"
/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python ../tools/unstructured/regrid_restart.py $SRC grids/tcvx21_goat_drifts.grd.nc $D/cc_init_$1 $G > $D/regrid_$1.log 2>&1 || { echo "$(date '+%F %T') regrid $1 FAILED" >> $QLOG; exit 1; }
slot2 4; bash queue.sh "$D/cc_$1|$D/cc.inp|4|$N $C nout=60 timestep=478940 $L $W|bin/v37|$D/cc_init_$1|3000"
echo "$(date '+%F %T') chain_cc1 $1 finished" >> $QLOG
