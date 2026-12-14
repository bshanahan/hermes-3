#!/bin/bash
# 14 Dec 2026 15:27. After the chain of wall-absorption runs (PID $1): the case with the coefficients from the
# turbulence simulations, with 1 % of the neutrals absorbed at the walls as the reference now has (user decision 15:05).
#   pumpT_fwd, pumpT_rev     own wave speeds, 200 ms from turbw_fwd / turbw_rev
#   pumpTA_fwd, pumpTA_rev   one speed (sound speed), 200 ms from turbC_fwd / turbC_rev
# bin/v35, the binary of the other runs with absorption. Analysis is done by hand afterwards.
cd /home/shanahan/hermes-3-unstructured/us_runs
echo $$ > t57_audit/chain_absorb_runs.pid
. ./slot.sh
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
export OMPI_MCA_hwloc_base_binding_policy=none HDF5_USE_FILE_LOCKING=FALSE
D=t57_audit
PREV=${1:-0}
while [ "$PREV" -gt 0 ] && kill -0 "$PREV" 2>/dev/null; do sleep 10; done
L="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=0.5 e:kappa_limit_min_density=1e17 d+:kappa_limit_min_density=1e17 braginskii_ion_viscosity:eta_limit_min_density=1e17"
W="braginskii_ion_viscosity:wall_flux=true"
S="hermes:components=(d+,d,e,sound_speed,drifts,sheath_boundary_unstructured,braginskii_collisions,braginskii_ion_viscosity,braginskii_friction,braginskii_heat_exchange,braginskii_thermal_force,reactions,electron_force_balance,braginskii_conduction,recycling,puff_d) sound_speed:electron_dynamics=false"
C="electron_share=0.5 neutral_limiter=1.5 timestep=478940 drifts:second_order_exb=true d+:neutral_pump=true"
F0="n_core=9.42e18 field=1 $C"
R0="n_core=7.8e18 field=-1 $C"
echo "$(date '+%F %T') chain_absorb_runs start" >> $QLOG
slot; bash queue.sh "$D/pumpT_fwd|$D/turb.inp|8|$F0 nout=40 mesh:file=$D/turb_forward.grd.nc $L $W|bin/v35|$D/turbw_fwd|2400"
slot; bash queue.sh "$D/pumpT_rev|$D/turb.inp|8|$R0 nout=40 mesh:file=$D/turb_reversed.grd.nc $L $W|bin/v35|$D/turbw_rev|2400"
slot; bash queue.sh "$D/pumpTA_fwd|$D/turb.inp|8|$F0 nout=40 mesh:file=$D/turb_forward.grd.nc $L $W $S|bin/v35|$D/turbC_fwd|2400"
slot; bash queue.sh "$D/pumpTA_rev|$D/turb.inp|8|$R0 nout=40 mesh:file=$D/turb_reversed.grd.nc $L $W $S|bin/v35|$D/turbC_rev|2400"
echo "$(date '+%F %T') chain_absorb_runs finished" >> $QLOG
