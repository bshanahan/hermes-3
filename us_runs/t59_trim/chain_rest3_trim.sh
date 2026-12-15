#!/bin/bash
# 15 Dec 2026, 17:00. Continues chain_rest2_trim.sh, which ended after turb_trim_fwd when I stopped its waiting
# shell for an analysis. Remaining reruns with the TRIM table: turbulence coefficients in reversed field and
# Carli's Model 3 coefficients in reversed field (200 ms each, 8 ranks, from the runs with the reflection
# constants). In between, three short legs on the forward Model 3 case, which stalls with the table
# (solver failures in the potential equation where the separatrix meets the inner target):
#   c3out_fwd  both tables, output every 0.05 ms for 0.5 ms: how the state at those cells moves
#   c3n_fwd    table for the neutrals only (ions with the constants)
#   c3i_fwd    table for the ions only (neutrals with the constants)
#   usage (from us_runs/): bash t59_trim/chain_rest3_trim.sh > t59_trim/chain_rest3_trim.out 2>&1
cd /home/shanahan/hermes-3-unstructured/us_runs
. ./own8.sh
export QLOG=t59_trim/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
export OMPI_MCA_hwloc_base_binding_policy=none HDF5_USE_FILE_LOCKING=FALSE
D=t59_trim; A=t57_audit; TAB=t59_trim/D_on_C_reflection.dat
L="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=0.5 e:kappa_limit_min_density=1e17 d+:kappa_limit_min_density=1e17 braginskii_ion_viscosity:eta_limit_min_density=1e17"
W="braginskii_ion_viscosity:wall_flux=true"
P="electron_share=0.5 neutral_limiter=1.5 drifts:second_order_exb=true d+:neutral_pump=true"
C="$P timestep=478940 nout=40"
T="d:reflection_table=$TAB d+:reflection_table=$TAB"
M3="n_core=9.852e18 field=1 mesh:file=$A/carli3.grd.nc"
echo "$(date '+%F %T') chain_rest3_trim start" >> $QLOG
own 8; bash queue.sh "$D/turb_trim_rev|$A/turb.inp|8|n_core=7.8e18 field=-1 $C mesh:file=$A/turb_reversed.grd.nc $L $W $T|bin/v38|$A/pumpT_rev|3000"
own 8; bash queue.sh "$D/c3out_fwd|$A/turb.inp|8|$M3 $P timestep=4789.4 nout=10 $L $W $T|bin/v38|$A/carli3_fwd|330"
own 8; bash queue.sh "$D/c3n_fwd|$A/turb.inp|8|$M3 $C $L $W d:reflection_table=$TAB|bin/v38|$A/carli3_fwd|150"
own 8; bash queue.sh "$D/c3i_fwd|$A/turb.inp|8|$M3 $C $L $W d+:reflection_table=$TAB|bin/v38|$A/carli3_fwd|150"
own 8; bash queue.sh "$D/carli3_trim_rev|$A/turb.inp|8|n_core=6.85e18 field=-1 $C mesh:file=$A/carli3.grd.nc $L $W $T|bin/v38|$A/carli3_rev|3000"
echo "$(date '+%F %T') chain_rest3_trim finished" >> $QLOG
