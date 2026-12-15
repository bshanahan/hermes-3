#!/bin/bash
# 15 Dec 2026. Hermes-3 started from Carli's own solution on his cells (t58_carli_cells/ccS_state, written by
# solps_to_restart.py), forward field, TRIM wall reflection.
#   ccS0   one very short step: the saved sources and time derivatives are Hermes-3's terms at his state
#   ccS0t  the same with the neutral temperature tied to the ion temperature (as in his model)
#   ccSt   300 ms from his state with the neutral temperature tied to the ions: does Hermes-3 stay there?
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
echo "$(date '+%F %T') chain_cc5 start" >> $QLOG
slot2 4; bash queue.sh "$D/ccS0_fwd|$D/cc.inp|4|$N $C nout=1 timestep=1 $L $W $T|bin/v38|$D/ccS_state|600"
slot2 4; bash queue.sh "$D/ccS0t_fwd|$D/cc_tn.inp|4|$N $C nout=1 timestep=1 $L $W $T|bin/v39|$D/ccS_state|600"
slot2 4; bash queue.sh "$D/ccSt_fwd|$D/cc_tn.inp|4|$N $C nout=60 timestep=478940 $L $W $T|bin/v39|$D/ccS_state|3000"
echo "$(date '+%F %T') chain_cc5 finished" >> $QLOG
