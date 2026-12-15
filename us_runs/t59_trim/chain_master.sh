#!/bin/bash
# 15 Dec 2026, 12:05. The remaining runs of the day in ONE chain, one job at a time (own8.sh: 8 processes of
# mine at most). It replaces chain_cc5.sh, chain_cc6.sh and the rest of chain_trim1.sh, which I stopped when
# 12 of my processes ran at once.
cd /home/shanahan/hermes-3-unstructured/us_runs
. ./own8.sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
export OMPI_MCA_hwloc_base_binding_policy=none HDF5_USE_FILE_LOCKING=FALSE
TAB=t59_trim/D_on_C_reflection.dat
L="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=0.5 e:kappa_limit_min_density=1e17 d+:kappa_limit_min_density=1e17 braginskii_ion_viscosity:eta_limit_min_density=1e17"
W="braginskii_ion_viscosity:wall_flux=true"
TN="d:reflection_table=$TAB"; TI="d+:reflection_table=$TAB"
# on Carli's cells, from his state (4 ranks)
D=t58_carli_cells; export QLOG=$D/queue.log
C="electron_share=0.5 neutral_limiter=1.5 drifts:second_order_exb=true d+:neutral_pump=true"
N="n_core=9.42e18 field=1"
echo "$(date '+%F %T') chain_master start" >> $QLOG
own 4; bash queue.sh "$D/ccS1t_fwd|$D/cc_tn.inp|4|$N $C nout=10 timestep=479 $L $W $TN $TI|bin/v39|$D/ccS_state|900"
own 4; bash queue.sh "$D/ccS1_fwd|$D/cc.inp|4|$N $C nout=10 timestep=479 $L $W $TN $TI|bin/v38|$D/ccS_state|900"
own 4; bash queue.sh "$D/ccSt_fwd|$D/cc_tn.inp|4|$N $C nout=60 timestep=478940 $L $W $TN $TI|bin/v39|$D/ccS_state|3000"
echo "$(date '+%F %T') chain_master: runs on Carli's cells finished" >> $QLOG
# on the wall-conforming grid (8 ranks)
D=t59_trim; A=t57_audit; export QLOG=$D/queue.log
C="electron_share=0.5 neutral_limiter=1.5 timestep=478940 drifts:second_order_exb=true d+:neutral_pump=true nout=40"
F="n_core=9.42e18 field=1"; R="n_core=7.8e18 field=-1"
own 8; bash queue.sh "$D/trimn_fwd|$A/sheath.inp|8|$F $C $L $W $TN|bin/v38|$A/pumpw2|3000"
own 8; bash queue.sh "$D/trim_rev|$A/sheath.inp|8|$R $C $L $W $TN $TI|bin/v38|$A/pumpw_rev|3000"
echo "$(date '+%F %T') chain_master finished" >> $QLOG
