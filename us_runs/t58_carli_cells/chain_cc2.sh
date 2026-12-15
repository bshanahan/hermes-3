#!/bin/bash
# 15 Dec 2026. Hermes-3 on Carli's cells, forward field, with the wall reflection from the TRIM file for
# D on C (t59_trim/D_on_C_reflection.dat, tools/trim_reflection_table.py; bin/v38). Each 300 ms from cc_fwd.
#   ccT    neutrals and ions from the table        ccTn   neutrals only        ccTi   ions only
#   ccTC   as ccT with his electron sheath energy (3 T_e + potential), anomalous viscosity 0.02 m^2/s,
#          neutral-neutral collisions and limiter sharpness 2
# $1 = fwd | rev
cd /home/shanahan/hermes-3-unstructured/us_runs
. ./slot2.sh
export QLOG=t58_carli_cells/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
export OMPI_MCA_hwloc_base_binding_policy=none HDF5_USE_FILE_LOCKING=FALSE
D=t58_carli_cells; TAB=t59_trim/D_on_C_reflection.dat
L="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=0.5 e:kappa_limit_min_density=1e17 d+:kappa_limit_min_density=1e17 braginskii_ion_viscosity:eta_limit_min_density=1e17"
W="braginskii_ion_viscosity:wall_flux=true"
C="electron_share=0.5 neutral_limiter=1.5 drifts:second_order_exb=true d+:neutral_pump=true nout=60 timestep=478940"
if [ "$1" = fwd ]; then N="n_core=9.42e18 field=1"; else N="n_core=7.8e18 field=-1"; fi
TN="d:reflection_table=$TAB"; TI="d+:reflection_table=$TAB"
CARLI="sheath_boundary_unstructured:sheath_electron_energy=3.0 d+:anomalous_nu=0.02 braginskii_collisions:neutral_neutral=true d:flux_limiter_sharpness=2"
echo "$(date '+%F %T') chain_cc2 $1 start" >> $QLOG
slot2 4; bash queue.sh "$D/ccT_$1|$D/cc.inp|4|$N $C $L $W $TN $TI|bin/v38|$D/cc_$1|3000"
if [ "$1" = fwd ]; then
  slot2 4; bash queue.sh "$D/ccTn_$1|$D/cc.inp|4|$N $C $L $W $TN|bin/v38|$D/cc_$1|3000"
  slot2 4; bash queue.sh "$D/ccTi_$1|$D/cc.inp|4|$N $C $L $W $TI|bin/v38|$D/cc_$1|3000"
fi
slot2 4; bash queue.sh "$D/ccTC_$1|$D/cc.inp|4|$N $C $L $W $TN $TI $CARLI|bin/v38|$D/ccT_$1|3000"
echo "$(date '+%F %T') chain_cc2 $1 finished" >> $QLOG
