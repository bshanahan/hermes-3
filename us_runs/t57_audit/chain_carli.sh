#!/bin/bash
# 14 Dec 2026 15:55. The reference physics (absorbing walls, own wave speeds, bin/v35) with the cross-field
# coefficients of Carli's SOLPS-ITER Models 2 and 3 on our grid (tcvx21/carli_profile.py, grids
# t57_audit/carli2.grd.nc, carli3.grd.nc: the same coefficients for both field directions, as in his runs)
# and the core boundary densities of his runs:
#   carli2_fwd 9.852e18   carli2_rev 8.9e18   carli3_fwd 9.852e18   carli3_rev 6.85e18
# 200 ms each from the reference runs pumpw2 (forward) and pumpw_rev (reversed). Analysis by hand afterwards.
cd /home/shanahan/hermes-3-unstructured/us_runs
echo $$ > t57_audit/chain_carli.pid
. ./slot.sh
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
export OMPI_MCA_hwloc_base_binding_policy=none HDF5_USE_FILE_LOCKING=FALSE
D=t57_audit
L="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=0.5 e:kappa_limit_min_density=1e17 d+:kappa_limit_min_density=1e17 braginskii_ion_viscosity:eta_limit_min_density=1e17"
W="braginskii_ion_viscosity:wall_flux=true"
C="electron_share=0.5 neutral_limiter=1.5 timestep=478940 drifts:second_order_exb=true d+:neutral_pump=true"
echo "$(date '+%F %T') chain_carli start" >> $QLOG
slot; bash queue.sh "$D/carli2_fwd|$D/turb.inp|8|n_core=9.852e18 field=1 $C nout=40 mesh:file=$D/carli2.grd.nc $L $W|bin/v35|$D/pumpw2|2400"
slot; bash queue.sh "$D/carli2_rev|$D/turb.inp|8|n_core=8.9e18 field=-1 $C nout=40 mesh:file=$D/carli2.grd.nc $L $W|bin/v35|$D/pumpw_rev|2400"
slot; bash queue.sh "$D/carli3_fwd|$D/turb.inp|8|n_core=9.852e18 field=1 $C nout=40 mesh:file=$D/carli3.grd.nc $L $W|bin/v35|$D/pumpw2|2400"
slot; bash queue.sh "$D/carli3_rev|$D/turb.inp|8|n_core=6.85e18 field=-1 $C nout=40 mesh:file=$D/carli3.grd.nc $L $W|bin/v35|$D/pumpw_rev|2400"
echo "$(date '+%F %T') chain_carli finished" >> $QLOG
