#!/bin/bash
# 15 Dec 2026. The cross-field coefficients of Carli's SOLPS-ITER Models 2 and 3 on our grid (as
# t57_audit/chain_carli.sh: grids t57_audit/carli2.grd.nc, carli3.grd.nc, his core densities) with the NEW
# REFERENCE physics: wall reflection of neutrals and ions from the TRIM table for deuterium on carbon
# (t59_trim/D_on_C_reflection.dat) instead of the constants 0.8 / 0.75. 200 ms each from the runs with the
# constants (t57_audit/carli2_fwd ...), 8 ranks, one at a time.
cd /home/shanahan/hermes-3-unstructured/us_runs
. ./own8.sh
export QLOG=t59_trim/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
export OMPI_MCA_hwloc_base_binding_policy=none HDF5_USE_FILE_LOCKING=FALSE
D=t59_trim; A=t57_audit; TAB=t59_trim/D_on_C_reflection.dat
L="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=0.5 e:kappa_limit_min_density=1e17 d+:kappa_limit_min_density=1e17 braginskii_ion_viscosity:eta_limit_min_density=1e17"
W="braginskii_ion_viscosity:wall_flux=true"
C="electron_share=0.5 neutral_limiter=1.5 timestep=478940 drifts:second_order_exb=true d+:neutral_pump=true nout=40"
T="d:reflection_table=$TAB d+:reflection_table=$TAB"
echo "$(date '+%F %T') chain_carli_trim start" >> $QLOG
own 8; bash queue.sh "$D/carli2_trim_fwd|$A/turb.inp|8|n_core=9.852e18 field=1 $C mesh:file=$A/carli2.grd.nc $L $W $T|bin/v38|$A/carli2_fwd|3000"
own 8; bash queue.sh "$D/carli2_trim_rev|$A/turb.inp|8|n_core=8.9e18 field=-1 $C mesh:file=$A/carli2.grd.nc $L $W $T|bin/v38|$A/carli2_rev|3000"
own 8; bash queue.sh "$D/carli3_trim_fwd|$A/turb.inp|8|n_core=9.852e18 field=1 $C mesh:file=$A/carli3.grd.nc $L $W $T|bin/v38|$A/carli3_fwd|3000"
own 8; bash queue.sh "$D/carli3_trim_rev|$A/turb.inp|8|n_core=6.85e18 field=-1 $C mesh:file=$A/carli3.grd.nc $L $W $T|bin/v38|$A/carli3_rev|3000"
echo "$(date '+%F %T') chain_carli_trim finished" >> $QLOG
