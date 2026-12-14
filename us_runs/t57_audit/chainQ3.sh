#!/bin/bash
# 14 Dec 10:45. The first rerun with the geometric reconstruction (geo_fwd, bin/v33) advanced 13 of 100 ms in
# 5.5 minutes with shrinking steps: its hard bound on the face states acts on a quarter of the face states of
# the irregular cells (results/clamp_count.txt) and is not differentiable. bin/v34 has
# unstructured:par_overshoot (0 = the hard bound; > 0 = a bound with continuous derivative; < 0 = none).
# Speed test: the forward reference continued with each variant, four minutes each. How far does it get?
#   usage: bash t57_audit/chainQ3.sh [seconds per variant] [variants, e.g. "soft|0.5 none|-1"]
cd /home/shanahan/hermes-3-unstructured/us_runs
echo $$ > t57_audit/chainQ3.pid
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
D=t57_audit
LIMIT=${1:-240}
VARIANTS=${2:-"soft|0.5 none|-1"}
G=grids/tcvx21_goat_drifts_geom.grd.nc
GEO="mesh:file=$G unstructured:par_geometric=true"
C="n_core=9.42e18 field=1 electron_share=0.5 neutral_limiter=1.5 nout=20 timestep=478940 drifts:second_order_exb=true d+:neutral_pump=false"
L="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=0.5 e:kappa_limit_min_density=1e17 d+:kappa_limit_min_density=1e17 braginskii_ion_viscosity:eta_limit_min_density=1e17 braginskii_ion_viscosity:wall_flux=true"
echo "$(date '+%F %T') chainQ3 start: speed of the bound variants ($VARIANTS), $LIMIT s each" >> $QLOG
progress() {  # run directory: ms done, steps, last time step
  grep -a '^Time:' $1/BOUT.log.0 | awk -v n="$1" '{gsub(",", "", $2); gsub(",", "", $4); if (NR == 1) t0 = $2; t = $2; dt = $4; if ($0 ~ /failures/) f++}
    END {printf "%-22s %6.1f of 100 ms in %4d steps, %d of them after a failure, last time step %.0f units\n", n, (t - t0) / 95788.0, NR, f, dt}'
}
: > $D/results/bound_speed.txt
progress $D/geo_fwd | sed 's/$/   (hard bound, bin\/v33, stopped after 5.5 min)/' >> $D/results/bound_speed.txt
for v in $VARIANTS; do
  name=${v%|*}; ov=${v#*|}
  bash queue.sh "$D/gtest_$name|$D/sheath.inp|8|$C $L $GEO unstructured:par_overshoot=$ov|bin/v34|$D/limw_fwd|$LIMIT"
  progress $D/gtest_$name | sed "s/\$/   (par_overshoot = $ov, at most $LIMIT s)/" >> $D/results/bound_speed.txt
done
echo "$(date '+%F %T') chainQ3 finished" >> $QLOG
