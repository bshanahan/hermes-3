#!/bin/bash
# 15 Dec 2026. The runs with the coefficients from the Hermes-3 turbulence simulations (t57_audit/pumpT_fwd,
# pumpT_rev: reference physics, 1 % of the neutrals absorbed) with the NEW REFERENCE wall reflection: TRIM table
# for deuterium on carbon. 200 ms each from the runs with the constants, 8 ranks, one at a time, after
# chain_carli_trim.sh has finished.
cd /home/shanahan/hermes-3-unstructured/us_runs
. ./own8.sh
export QLOG=t59_trim/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
export OMPI_MCA_hwloc_base_binding_policy=none HDF5_USE_FILE_LOCKING=FALSE
until grep -q "chain_carli_trim finished" $QLOG; do sleep 20; done
D=t59_trim; A=t57_audit; TAB=t59_trim/D_on_C_reflection.dat
L="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=0.5 e:kappa_limit_min_density=1e17 d+:kappa_limit_min_density=1e17 braginskii_ion_viscosity:eta_limit_min_density=1e17"
W="braginskii_ion_viscosity:wall_flux=true"
C="electron_share=0.5 neutral_limiter=1.5 timestep=478940 drifts:second_order_exb=true d+:neutral_pump=true nout=40"
T="d:reflection_table=$TAB d+:reflection_table=$TAB"
echo "$(date '+%F %T') chain_turb_trim start" >> $QLOG
own 8; bash queue.sh "$D/turb_trim_fwd|$A/turb.inp|8|n_core=9.42e18 field=1 $C mesh:file=$A/turb_forward.grd.nc $L $W $T|bin/v38|$A/pumpT_fwd|3000"
own 8; bash queue.sh "$D/turb_trim_rev|$A/turb.inp|8|n_core=7.8e18 field=-1 $C mesh:file=$A/turb_reversed.grd.nc $L $W $T|bin/v38|$A/pumpT_rev|3000"
echo "$(date '+%F %T') chain_turb_trim finished" >> $QLOG
