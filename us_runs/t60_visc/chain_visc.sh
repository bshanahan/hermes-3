#!/bin/bash
# 16 Dec 2026. The TRIM reference with B2.5's viscosity limit, then the electron flux-limit scan.
# B2.5 (SOLPS-ITER manual App. C, eqs. C.95-C.99; fitted on Carli's own output: 0.4993) limits eta0 |dV/ds|,
# eta0 = 0.96 p tau_i WITHOUT the 4/3, to cflmv p. Hermes-3 limits the full (4/3) eta0 flux to alpha p, so
# Carli's cflmv = 0.5 is eta_limit_alpha = 2/3 here (the reference of 15 Dec used 0.5: 25 % tighter).
# Everything else exactly as t59_trim/trim_fwd, trim_rev: bin/v38, TRIM D-on-C reflection tables for neutrals
# AND ions, same restart sources, same length. The electron limit means the same in both codes (fit 0.2018),
# so the alpha_e scan (0.1, 0.3, 1.0; 0.2 = vref_fwd) is a sensitivity test only.
# One job at a time; own8.sh keeps everything of mine at 8 processes or fewer and 8 cores free on the machine.
cd /home/shanahan/hermes-3-unstructured/us_runs
. ./own8.sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
export OMPI_MCA_hwloc_base_binding_policy=none HDF5_USE_FILE_LOCKING=FALSE
D=t60_visc; A=t57_audit; TAB=t59_trim/D_on_C_reflection.dat
export QLOG=$D/queue.log
V=0.6666666666666666
lim() { echo "e:kappa_limit_alpha=$1 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=$V e:kappa_limit_min_density=1e17 d+:kappa_limit_min_density=1e17 braginskii_ion_viscosity:eta_limit_min_density=1e17"; }
W="braginskii_ion_viscosity:wall_flux=true"
C="electron_share=0.5 neutral_limiter=1.5 timestep=478940 drifts:second_order_exb=true d+:neutral_pump=true nout=40"
F="n_core=9.42e18 field=1"; R="n_core=7.8e18 field=-1"
TN="d:reflection_table=$TAB"; TI="d+:reflection_table=$TAB"
echo "$(date '+%F %T') chain_visc start" >> $QLOG
own 8; bash queue.sh "$D/vref_fwd|$A/sheath.inp|8|$F $C $(lim 0.2) $W $TN $TI|bin/v38|$A/pumpw2|3000"
own 8; bash queue.sh "$D/vref_rev|$A/sheath.inp|8|$R $C $(lim 0.2) $W $TN $TI|bin/v38|$A/pumpw_rev|3000"
bash $D/analyse_visc.sh pair
for a in 0.1 0.3 1.0; do
  own 8; bash queue.sh "$D/ae${a/./}_fwd|$A/sheath.inp|8|$F $C $(lim $a) $W $TN $TI|bin/v38|$A/pumpw2|3000"
done
bash $D/analyse_visc.sh scan
echo "$(date '+%F %T') chain_visc finished" >> $QLOG
