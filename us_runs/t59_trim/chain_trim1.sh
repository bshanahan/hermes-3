#!/bin/bash
# 15 Dec 2026. The reference on the wall-conforming grid with the wall reflection of neutrals and ions taken
# from the TRIM file for D on C (t59_trim/D_on_C_reflection.dat) instead of the constants 80 % / 75 %.
# 8 ranks, bin/v38. ref_fwd = the reference continued with the same binary and no table (control).
cd /home/shanahan/hermes-3-unstructured/us_runs
. ./slot2.sh
export QLOG=t59_trim/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
export OMPI_MCA_hwloc_base_binding_policy=none HDF5_USE_FILE_LOCKING=FALSE
D=t59_trim; A=t57_audit; TAB=t59_trim/D_on_C_reflection.dat
L="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=0.5 e:kappa_limit_min_density=1e17 d+:kappa_limit_min_density=1e17 braginskii_ion_viscosity:eta_limit_min_density=1e17"
W="braginskii_ion_viscosity:wall_flux=true"
C="electron_share=0.5 neutral_limiter=1.5 timestep=478940 drifts:second_order_exb=true d+:neutral_pump=true nout=40"
F="n_core=9.42e18 field=1"; R="n_core=7.8e18 field=-1"
TN="d:reflection_table=$TAB"; TI="d+:reflection_table=$TAB"
echo "$(date '+%F %T') chain_trim1 start" >> $QLOG
slot2 8; bash queue.sh "$D/trim_fwd|$A/sheath.inp|8|$F $C $L $W $TN $TI|bin/v38|$A/pumpw2|3000"
slot2 8; bash queue.sh "$D/ref_fwd|$A/sheath.inp|8|$F $C $L $W|bin/v38|$A/pumpw2|3000"
slot2 8; bash queue.sh "$D/trimn_fwd|$A/sheath.inp|8|$F $C $L $W $TN|bin/v38|$A/pumpw2|3000"
slot2 8; bash queue.sh "$D/trim_rev|$A/sheath.inp|8|$R $C $L $W $TN $TI|bin/v38|$A/pumpw_rev|3000"
echo "$(date '+%F %T') chain_trim1 finished" >> $QLOG
