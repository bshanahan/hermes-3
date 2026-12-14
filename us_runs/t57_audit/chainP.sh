#!/bin/bash
# 14 Dec 09:35. Which wave-speed setting of the advection flux holds when the grid is refined along the field?
# The forward reference case on GOAT's finer grid (tcvx21_goat_fine_v2: same 86 flux tubes, 6595 cells instead
# of 3555), started from the steady state on the standard grid copied cell by cell (regrid_restart.py):
#   fineO   each equation with its own species' thermal speed (the inputs as they are; standard grid: limw_fwd)
#   fineA   one speed for all equations (sound_speed component, sound speed; standard grid: laxA)
# 300 ms each, bin/v30.
cd /home/shanahan/hermes-3-unstructured/us_runs
echo $$ > t57_audit/chainP.pid
busy() { ps -eo pcpu,args --no-headers | awk '$1 > 50 && $0 !~ /t57_audit/ {n++} END {print n + 0}'; }
slot() { while :; do if [ "$(busy)" -le 8 ]; then sleep 15; [ "$(busy)" -le 8 ] && break; fi; sleep 30; done; }
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
D=t57_audit
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python
G0=grids/tcvx21_goat_drifts.grd.nc
G=grids/tcvx21_goat_fine_v2.grd.nc
P="n_core=9.42e18 field=1 electron_share=0.5 neutral_limiter=1.5 drifts:second_order_exb=true d+:neutral_pump=false mesh:file=$G"
L="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=0.5 e:kappa_limit_min_density=1e17 d+:kappa_limit_min_density=1e17 braginskii_ion_viscosity:eta_limit_min_density=1e17 braginskii_ion_viscosity:wall_flux=true"
S="hermes:components=(d+,d,e,sound_speed,drifts,sheath_boundary_unstructured,braginskii_collisions,braginskii_ion_viscosity,braginskii_friction,braginskii_heat_exchange,braginskii_thermal_force,reactions,electron_force_balance,braginskii_conduction,recycling,puff_d) sound_speed:electron_dynamics=false"
SHORT="nout=1 timestep=1"
LONG="nout=30 timestep=957880"
echo "$(date '+%F %T') chainP start: resolution test of the wave-speed setting (fine grid along the field)" >> $QLOG
one() {  # name, source run, extra options
  slot
  bash queue.sh "$D/$1_init|$D/sheath.inp|8|$P $L $3 $SHORT|bin/v30||600"
  [ -f $D/$1_init/BOUT.restart.0.nc ] || { echo "$(date '+%F %T') chainP: $1_init made no restart files" >> $QLOG; return 1; }
  $PY ../tools/unstructured/regrid_restart.py $D/$2 $G0 $D/$1_init $G > $D/$1_init/regrid.log 2>&1; local a=$?
  echo "$(date '+%F %T') chainP: state of $2 copied onto the fine grid (exit $a)" >> $QLOG
  [ $a -eq 0 ] || return 1
  slot
  bash queue.sh "$D/$1|$D/sheath.inp|8|$P $L $3 $LONG|bin/v30|$D/$1_init|3600"
}
one fineO limw_fwd ""
one fineA laxA "$S"
slot
clean() { grep -v "Warning\|warn\|nx = \|^[0-9]*$"; }
T=("standard, own speeds=$D/limw_fwd:forward" "standard, one speed=$D/laxA:forward")
[ -f $D/fineO/BOUT.dmp.0.nc ] && T+=("fine, own speeds=$D/fineO@@$G:forward")
[ -f $D/fineA/BOUT.dmp.0.nc ] && T+=("fine, one speed=$D/fineA@@$G:forward")
$PY -I tcvx21/dtable.py json=$D/results/d_lax_fine.json "${T[@]}" 2>&1 | clean > $D/results/d_lax_fine.txt; a=$?
$PY -I $D/steady.py $D/fineO@@$G $D/fineA@@$G > $D/results/steady_fine.txt 2>&1; b=$?
echo "$(date '+%F %T') chainP finished (table exit $a, steady exit $b)" >> $QLOG
