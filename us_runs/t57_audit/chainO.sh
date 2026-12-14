#!/bin/bash
# 14 Dec 07:12. The one-at-a-time sensitivities repeated WITH Hermes-3's sound_speed component (one wave speed in the
# advection flux for all equations; the component's default, the electron thermal speed), each from the matching
# run with the component (laxC forward, laxC_rev reversed). Same settings as chainL otherwise; bin/v30.
cd /home/shanahan/hermes-3-unstructured/us_runs
echo $$ > t57_audit/chainO.pid
busy() { ps -eo pcpu,args --no-headers | awk '$1 > 50 && $0 !~ /t57_audit/ {n++} END {print n + 0}'; }
slot() { while :; do if [ "$(busy)" -le 8 ]; then sleep 15; [ "$(busy)" -le 8 ] && break; fi; sleep 30; done; }
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
q() { local j; for j in "$@"; do slot; bash queue.sh "$j"; done; }
D=t57_audit
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python
C="electron_share=0.5 neutral_limiter=1.5 nout=20 timestep=478940 drifts:second_order_exb=true"
F0="n_core=9.42e18 field=1 $C"
F="$F0 d+:neutral_pump=false"
R="n_core=7.8e18 field=-1 $C d+:neutral_pump=false"
LA="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=0.5"
L="$LA e:kappa_limit_min_density=1e17 d+:kappa_limit_min_density=1e17 braginskii_ion_viscosity:eta_limit_min_density=1e17"
L16="$LA e:kappa_limit_min_density=1e16 d+:kappa_limit_min_density=1e16 braginskii_ion_viscosity:eta_limit_min_density=1e16"
W="braginskii_ion_viscosity:wall_flux=true"
CM="sheath_boundary_unstructured:sheath_electron_energy=3.0 d+:anomalous_nu=0.02"
S="hermes:components=(d+,d,e,sound_speed,drifts,sheath_boundary_unstructured,braginskii_collisions,braginskii_ion_viscosity,braginskii_friction,braginskii_heat_exchange,braginskii_thermal_force,reactions,electron_force_balance,braginskii_conduction,recycling,puff_d) sound_speed:electron_dynamics=true"
echo "$(date '+%F %T') chainO start: sensitivities with the sound_speed component (from laxC / laxC_rev)" >> $QLOG
q "$D/reflC|$D/sheath.inp|8|$F $L $W $S d:target_fast_refl_fraction=0.4 d:sol_fast_refl_fraction=0.4 d:target_energy_refl_factor=0.5 d:sol_energy_refl_factor=0.5|bin/v30|$D/laxC|900" \
  "$D/cmallC_fwd|$D/sheath.inp|8|$F $L $W $S $CM|bin/v30|$D/laxC|900" \
  "$D/pumpC|$D/sheath.inp|8|$F0 d+:neutral_pump=true $L $W $S|bin/v30|$D/laxC|900" \
  "$D/sharpC|$D/sheath.inp|8|$F $L $W $S d:flux_limiter_sharpness=2|bin/v30|$D/laxC|900" \
  "$D/seplimC|$D/sheath.inp|8|$F $L $W $S d:combined_limiters=false|bin/v30|$D/laxC|900" \
  "$D/nnC|$D/sheath.inp|8|$F $L $W $S braginskii_collisions:neutral_neutral=true|bin/v30|$D/laxC|900" \
  "$D/nu002C|$D/sheath.inp|8|$F $L $W $S d+:anomalous_nu=0.02|bin/v30|$D/laxC|900" \
  "$D/fadeC|$D/sheath.inp|8|$F $L $W $S sheath_boundary_unstructured:float_density=1e16 drifts:drift_density=1e16|bin/v30|$D/laxC|900" \
  "$D/cmallC_rev|$D/sheath.inp|8|$R $L $W $S $CM|bin/v30|$D/laxC_rev|900" \
  "$D/laxC_f16|$D/sheath.inp|8|$F $L16 $W $S|bin/v30|$D/laxC|1200"
slot
ok() { [ -f "$1/BOUT.dmp.0.nc" ] && grep -q "exit=0" <(grep "end   $1 " $QLOG | tail -n1); }
clean() { grep -v "Warning\|warn\|nx = \|^[0-9]*$"; }
T=("reference=$D/laxC:forward")
for r in "limiter floor 1e16=$D/laxC_f16" "sheath 3Te, nu 0.02=$D/cmallC_fwd" "reflection 0.4/0.5=$D/reflC" "walls absorb 1%=$D/pumpC" "n-n collisions=$D/nnC" \
         "sharpness 2=$D/sharpC" "separate limiters=$D/seplimC" "nu 0.02=$D/nu002C" "switches 1e16=$D/fadeC"; do
  ok ${r#*=} && T+=("$r:forward"); done
$PY -I tcvx21/dtable.py json=$D/results/d_sens_ss.json "${T[@]}" 2>&1 | clean > $D/results/d_sens_ss.txt; a=$?
TR=("reference=$D/laxC_rev:reversed")
ok $D/cmallC_rev && TR+=("sheath 3Te, nu 0.02=$D/cmallC_rev:reversed")
$PY -I tcvx21/dtable.py json=$D/results/d_sens_ss_rev.json "${TR[@]}" 2>&1 | clean > $D/results/d_sens_ss_rev.txt; b=$?
$PY -I $D/steady.py $D/laxC $D/laxC_rev $D/reflC $D/cmallC_fwd $D/pumpC $D/sharpC $D/seplimC $D/nnC $D/nu002C $D/fadeC $D/cmallC_rev $D/laxC_f16 > $D/results/steady_sens_ss.txt 2>&1; c=$?
echo "$(date '+%F %T') chainO finished (tables exit $a $b, steady exit $c)" >> $QLOG
