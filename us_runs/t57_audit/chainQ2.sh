#!/bin/bash
# 14 Dec 10:30. The reference runs with the reconstruction of parallel advection from the cell geometry
# (bin/v33, unstructured:par_geometric=true, grid file with the distances). Question: does the result still
# depend on the wave speed of the advection flux? Each run continues the corresponding run without the
# correction for 100 ms:
#   geo_fwd    own speeds (continues limw_fwd)           geo_rev    (continues limw_rev)
#   geoA_fwd   one speed, the sound speed (laxA)         geoA_rev   (laxA_rev)
#   geoC_fwd   one speed, electron thermal (laxC)        geoC_rev   (laxC_rev)
# Eight ranks each; every run waits until the other sessions' jobs leave eight cores free for it.
# Not started unless the checks of chainQ1 passed (argument "checked").
# usage: bash t57_audit/chainQ2.sh checked [now|wait] [fwd|rev|both]
#   now   do not wait for free cores (14 Dec 10:28, the user: "Yes start the re-runs", with the machine full)
[ "$1" = checked ] || { echo "run chainQ1 first, then: bash t57_audit/chainQ2.sh checked"; exit 1; }
cd /home/shanahan/hermes-3-unstructured/us_runs
NOW=${2:-wait}; WHICH=${3:-both}
echo $$ > t57_audit/chainQ2_$WHICH.pid
busy() { ps -eo pcpu,args --no-headers | awk '$1 > 50 && $0 !~ /t57_audit/ {n++} END {print n + 0}'; }
slot() { [ "$NOW" = now ] && return 0; while :; do if [ "$(busy)" -le 8 ]; then sleep 15; [ "$(busy)" -le 8 ] && break; fi; sleep 30; done; }
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
D=t57_audit
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python
G=grids/tcvx21_goat_drifts_geom.grd.nc
GEO="mesh:file=$G unstructured:par_geometric=true"
C="electron_share=0.5 neutral_limiter=1.5 nout=20 timestep=478940 drifts:second_order_exb=true d+:neutral_pump=false"
L="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=0.5 e:kappa_limit_min_density=1e17 d+:kappa_limit_min_density=1e17 braginskii_ion_viscosity:eta_limit_min_density=1e17 braginskii_ion_viscosity:wall_flux=true"
S="hermes:components=(d+,d,e,sound_speed,drifts,sheath_boundary_unstructured,braginskii_collisions,braginskii_ion_viscosity,braginskii_friction,braginskii_heat_exchange,braginskii_thermal_force,reactions,electron_force_balance,braginskii_conduction,recycling,puff_d)"
FWD="n_core=9.42e18 field=1"
REV="n_core=7.8e18 field=-1"
echo "$(date '+%F %T') chainQ2 start ($NOW, $WHICH): reference runs with the geometric reconstruction" >> $QLOG
run() {  # name, source run, field options, wave-speed options
  slot
  bash queue.sh "$D/$1|$D/sheath.inp|8|$3 $C $L $GEO $4|bin/v33|$D/$2|2400"
}
clean() { grep -v "Warning\|warn\|nx = \|^[0-9]*$"; }
table() {  # direction, name of the result, then label=run pairs; only runs that wrote output
  local dir=$1 out=$2; shift 2
  local T=()
  for t in "$@"; do [ -f "${t#*=}/BOUT.dmp.0.nc" ] && T+=("$t:$dir"); done
  slot
  $PY -I tcvx21/dtable.py json=$D/results/$out.json "${T[@]}" 2>&1 | clean > $D/results/$out.txt
  local a=${PIPESTATUS[0]}
  echo "$(date '+%F %T') chainQ2: table $out (exit $a)" >> $QLOG
}
if [ "$WHICH" != rev ]; then
run geo_fwd limw_fwd "$FWD" ""
run geoA_fwd laxA "$FWD" "$S sound_speed:electron_dynamics=false"
run geoC_fwd laxC "$FWD" "$S sound_speed:electron_dynamics=true"
table forward d_geo "own speeds=$D/limw_fwd" "sound speed=$D/laxA" "electron speed=$D/laxC" \
  "own speeds, geometric=$D/geo_fwd" "sound speed, geometric=$D/geoA_fwd" "electron speed, geometric=$D/geoC_fwd"
slot
$PY -I $D/steady.py $D/geo_fwd $D/geoA_fwd $D/geoC_fwd > $D/results/steady_geo.txt 2>&1
fi
if [ "$WHICH" != fwd ]; then
run geo_rev limw_rev "$REV" ""
run geoA_rev laxA_rev "$REV" "$S sound_speed:electron_dynamics=false"
run geoC_rev laxC_rev "$REV" "$S sound_speed:electron_dynamics=true"
table reversed d_geo_rev "own speeds=$D/limw_rev" "sound speed=$D/laxA_rev" "electron speed=$D/laxC_rev" \
  "own speeds, geometric=$D/geo_rev" "sound speed, geometric=$D/geoA_rev" "electron speed, geometric=$D/geoC_rev"
slot
$PY -I $D/steady.py $D/geo_rev $D/geoA_rev $D/geoC_rev > $D/results/steady_geo_rev.txt 2>&1
fi
echo "$(date '+%F %T') chainQ2 finished ($WHICH)" >> $QLOG
