#!/bin/bash
# 15 Dec 2026. Hermes-3 on Carli's cells, forward field, TRIM wall reflection (as ccT_fwd), with the limit on
# the diffusive neutral flux raised from 1.5 to 3 and 5 times n vbar/4. Each 300 ms from ccT_fwd, 4 ranks.
cd /home/shanahan/hermes-3-unstructured/us_runs
. ./slot2.sh
export QLOG=t58_carli_cells/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
export OMPI_MCA_hwloc_base_binding_policy=none HDF5_USE_FILE_LOCKING=FALSE
D=t58_carli_cells; TAB=t59_trim/D_on_C_reflection.dat
L="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=0.5 e:kappa_limit_min_density=1e17 d+:kappa_limit_min_density=1e17 braginskii_ion_viscosity:eta_limit_min_density=1e17"
W="braginskii_ion_viscosity:wall_flux=true"
C="electron_share=0.5 drifts:second_order_exb=true d+:neutral_pump=true nout=60 timestep=478940"
N="n_core=9.42e18 field=1"
T="d:reflection_table=$TAB d+:reflection_table=$TAB"
echo "$(date '+%F %T') chain_cc3 start" >> $QLOG
for lim in 3 5; do
  slot2 4; bash queue.sh "$D/ccTL${lim}_fwd|$D/cc.inp|4|$N $C neutral_limiter=$lim $L $W $T|bin/v38|$D/ccT_fwd|3000"
done
echo "$(date '+%F %T') chain_cc3 finished" >> $QLOG
