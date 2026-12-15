#!/bin/bash
# 15 Dec 2026. Hermes-3 from Carli's state on his cells, forward field, TRIM reflection, neutrals held at the
# ion temperature (as in his model): outputs after 5 and 50 microseconds, so that the potential has relaxed to
# Hermes-3's own current balance (his potential, loaded as it is, drives spurious parallel currents) while
# the profiles are still his. ccS1 = without the temperature coupling.
cd /home/shanahan/hermes-3-unstructured/us_runs
. ./slot2.sh
export QLOG=t58_carli_cells/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
export OMPI_MCA_hwloc_base_binding_policy=none HDF5_USE_FILE_LOCKING=FALSE
D=t58_carli_cells; TAB=t59_trim/D_on_C_reflection.dat
L="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=0.5 e:kappa_limit_min_density=1e17 d+:kappa_limit_min_density=1e17 braginskii_ion_viscosity:eta_limit_min_density=1e17"
W="braginskii_ion_viscosity:wall_flux=true"
C="electron_share=0.5 neutral_limiter=1.5 drifts:second_order_exb=true d+:neutral_pump=true"
N="n_core=9.42e18 field=1"
T="d:reflection_table=$TAB d+:reflection_table=$TAB"
echo "$(date '+%F %T') chain_cc6 start" >> $QLOG
slot2 4; bash queue.sh "$D/ccS1t_fwd|$D/cc_tn.inp|4|$N $C nout=10 timestep=479 $L $W $T|bin/v39|$D/ccS_state|900"
slot2 4; bash queue.sh "$D/ccS1_fwd|$D/cc.inp|4|$N $C nout=10 timestep=479 $L $W $T|bin/v38|$D/ccS_state|900"
echo "$(date '+%F %T') chain_cc6 finished" >> $QLOG
