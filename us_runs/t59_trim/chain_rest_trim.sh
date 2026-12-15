#!/bin/bash
# 15 Dec 2026. The runs of chain_carli_trim.sh and chain_turb_trim.sh that had not started when WSL was paused
# (those chains were stopped while waiting for cores): Carli's Model 3 coefficients in both field directions and
# the coefficients from the turbulence simulations in both, all with the reference physics (TRIM wall reflection).
# 200 ms each from the runs with the reflection constants, 8 ranks, one at a time.
#   usage (from us_runs/): nohup bash t59_trim/chain_rest_trim.sh > t59_trim/chain_rest_trim.out 2>&1 &
cd /home/shanahan/hermes-3-unstructured/us_runs
. ./own8.sh
export QLOG=t59_trim/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
export OMPI_MCA_hwloc_base_binding_policy=none HDF5_USE_FILE_LOCKING=FALSE
D=t59_trim; A=t57_audit; TAB=t59_trim/D_on_C_reflection.dat
L="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=0.5 e:kappa_limit_min_density=1e17 d+:kappa_limit_min_density=1e17 braginskii_ion_viscosity:eta_limit_min_density=1e17"
W="braginskii_ion_viscosity:wall_flux=true"
C="electron_share=0.5 neutral_limiter=1.5 timestep=478940 drifts:second_order_exb=true d+:neutral_pump=true nout=40"
T="d:reflection_table=$TAB d+:reflection_table=$TAB"
echo "$(date '+%F %T') chain_rest_trim start" >> $QLOG
own 8; bash queue.sh "$D/carli3_trim_fwd|$A/turb.inp|8|n_core=9.852e18 field=1 $C mesh:file=$A/carli3.grd.nc $L $W $T|bin/v38|$A/carli3_fwd|3000"
own 8; bash queue.sh "$D/carli3_trim_rev|$A/turb.inp|8|n_core=6.85e18 field=-1 $C mesh:file=$A/carli3.grd.nc $L $W $T|bin/v38|$A/carli3_rev|3000"
own 8; bash queue.sh "$D/turb_trim_fwd|$A/turb.inp|8|n_core=9.42e18 field=1 $C mesh:file=$A/turb_forward.grd.nc $L $W $T|bin/v38|$A/pumpT_fwd|3000"
own 8; bash queue.sh "$D/turb_trim_rev|$A/turb.inp|8|n_core=7.8e18 field=-1 $C mesh:file=$A/turb_reversed.grd.nc $L $W $T|bin/v38|$A/pumpT_rev|3000"
echo "$(date '+%F %T') chain_rest_trim finished" >> $QLOG
