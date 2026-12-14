#!/bin/bash
# Audit reruns, second chain (starts when chain1 has ended):
#   rev        the corrected Carli case in reversed field (all three corrections)
#   fade       the low-density switches 10 times lower (sheath float_density, drift_density): do they matter?
#   turb_fwd, turb_rev   coefficients from the Hermes-3 turbulence simulations (tcvx21/turb_profile.py), nothing else changed
#   one change at a time on the corrected forward case: nn (neutral-neutral collisions), sharp (limiter
#   sharpness 2), refl (lower wall reflection of neutrals: 0.4 fast, 0.5 of the energy), pump (walls absorb 1 % of neutrals)
cd /home/shanahan/hermes-3-unstructured/us_runs
echo $$ > t57_audit/chain2.pid
while kill -0 $(cat t57_audit/chain1.pid) 2>/dev/null; do sleep 20; done
echo $$ > t57_audit/chain2.pid
# A job of 8 ranks starts only when the other busy processes on the machine (any program above
# 50 % of a core, not only hermes-3: other sessions also run Python jobs) number 8 or fewer, so
# that 8 of the 24 cores stay free. Checked twice, 30 s apart.
busy() { ps -eo pcpu,args --no-headers | awk '$1 > 50 && $0 !~ /t57_audit/ {n++} END {print n + 0}'; }
slot() { while :; do if [ "$(busy)" -le 8 ]; then sleep 30; [ "$(busy)" -le 8 ] && break; fi; sleep 30; done; }
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1
q() { local j; for j in "$@"; do slot; bash queue.sh "$j"; done; }
D=t57_audit
C="electron_share=0.5 neutral_limiter=1.5 d+:neutral_pump=false nout=20 timestep=478940 drifts:second_order_exb=true"
F="n_core=9.42e18 field=1 $C"
R="n_core=7.8e18 field=-1 $C"
q "$D/rev|$D/sheath.inp|8|$R|bin/v25|t53_lim2/carli_rev|3600" \
  "$D/fade|$D/sheath.inp|8|$F sheath_boundary_unstructured:float_density=1e16 drifts:drift_density=1e16|bin/v25|$D/sheath|3600" \
  "$D/turb_fwd|$D/turb.inp|8|$F mesh:file=$D/turb_forward.grd.nc|bin/v25|$D/sheath|3600" \
  "$D/turb_rev|$D/turb.inp|8|$R mesh:file=$D/turb_reversed.grd.nc|bin/v25|$D/rev|3600" \
  "$D/nn|$D/sheath.inp|8|$F braginskii_collisions:neutral_neutral=true|bin/v25|$D/sheath|2400" \
  "$D/sharp|$D/sheath.inp|8|$F d:flux_limiter_sharpness=2|bin/v25|$D/sheath|2400" \
  "$D/refl|$D/sheath.inp|8|$F d:target_fast_refl_fraction=0.4 d:sol_fast_refl_fraction=0.4 d:target_energy_refl_factor=0.5 d:sol_energy_refl_factor=0.5|bin/v25|$D/sheath|2400" \
  "$D/pump|$D/sheath.inp|8|$F d+:neutral_pump=true|bin/v25|$D/sheath|2400"
echo "$(date '+%F %T') chain2 finished" >> $QLOG
