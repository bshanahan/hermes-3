#!/bin/bash
# 14 Dec 2026 15:15. After the chain of wall-absorption runs (PID $1). User decision 15:05: the reference absorbs
# 1 % of the neutrals at the walls, as Carli's SOLPS-ITER run does.
#   1. bin/v36 = v35 + refusal of <species>:p_div_v on flat cells (one line in src/evolve_pressure.cxx)
#   2. refusal tests: d+:low_n_diffuse=true and e:p_div_v=true must stop the run with
#      "has no implementation for flat cells"
#   3. gchk_v36: reference input (no absorption), 1000 units from limw_fwd, against gchk_v35 and pchk_lim_v30
#   4. unit tests (C++) and the flat-cell tool tests (Python) on this source
#   5. pumpw_rev2            reversed reference with absorption, continued 100 ms (is it steady?)
#      pumpT_fwd, pumpT_rev  coefficients from the turbulence simulations + absorption, own speeds, 200 ms from turbw_*
#      pumpTA_fwd, pumpTA_rev  the same with one speed (sound speed), 200 ms from turbC_*
# The runs of step 5 use bin/v35, the binary of the other runs with absorption. Analysis is done by hand afterwards.
cd /home/shanahan/hermes-3-unstructured/us_runs
echo $$ > t57_audit/chain_absorb_followup.pid
. ./slot.sh
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
export OMPI_MCA_hwloc_base_binding_policy=none HDF5_USE_FILE_LOCKING=FALSE
D=t57_audit
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python
PREV=${1:-0}
while [ "$PREV" -gt 0 ] && kill -0 "$PREV" 2>/dev/null; do sleep 10; done
clean() { grep -v "Warning\|warn\|nx = \|^[0-9]*$"; }
L="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=0.5 e:kappa_limit_min_density=1e17 d+:kappa_limit_min_density=1e17 braginskii_ion_viscosity:eta_limit_min_density=1e17"
W="braginskii_ion_viscosity:wall_flux=true"
S="hermes:components=(d+,d,e,sound_speed,drifts,sheath_boundary_unstructured,braginskii_collisions,braginskii_ion_viscosity,braginskii_friction,braginskii_heat_exchange,braginskii_thermal_force,reactions,electron_force_balance,braginskii_conduction,recycling,puff_d) sound_speed:electron_dynamics=false"
echo "$(date '+%F %T') chain_absorb_followup start" >> $QLOG

# ---- 1. build
if ( cd ../build && nice -n 10 make -j6 hermes-3 ) > $D/build_v36.log 2>&1 && [ ! -e bin/v36 ]; then
  mkdir bin/v36
  cp ../build/hermes-3 ../build/libhermes-3-lib.so ../build/external/BOUT-dev/lib/libbout++.so.5.2.0 bin/v36/
  echo "$(date '+%F %T') build v36 done" >> $QLOG
else
  echo "$(date '+%F %T') build v36 FAILED (see $D/build_v36.log): chain stopped" >> $QLOG; exit 1
fi

# ---- 2. refusal tests and 3. identity check (the check input: reference without absorption, as gchk_v35)
K="n_core=9.42e18 field=1 electron_share=0.5 neutral_limiter=1.5 drifts:second_order_exb=true d+:neutral_pump=false nout=1 timestep=1000 $L $W"
R=$D/results/refuse_check.txt
: > $R
for t in "refuse_lown|d+:low_n_diffuse=true" "refuse_pdivv|e:p_div_v=true"; do
  n=${t%%|*}; o=${t#*|}
  slot; bash queue.sh "$D/$n|$D/sheath.inp|8|$K $o|bin/v36|$D/limw_fwd|300"
  echo "== $o : $(grep -a " end   $D/$n " $QLOG | tail -1 | grep -o 'exit=[0-9]*')" >> $R
  grep -a -h "no implementation for flat cells" $D/$n/run.log $D/$n/BOUT.log.0 2>/dev/null | sort -u | head -3 >> $R
done
slot; bash queue.sh "$D/gchk_v36|$D/sheath.inp|8|$K|bin/v36|$D/limw_fwd|3000"
{
  echo "== gchk_v36 against gchk_v35"; $PY -I $D/restart_same.py $D/gchk_v36 $D/gchk_v35 2>&1 | tail -3
  echo "== gchk_v36 against pchk_lim_v30"; $PY -I $D/restart_same.py $D/gchk_v36 $D/pchk_lim_v30 2>&1 | tail -3
  $PY -I $D/restart_diff.py $D/gchk_v36 $D/gchk_v35 2>&1 | tail -12
  md5sum <(grep -a "reason:" $D/gchk_v36/BOUT.log.0) <(grep -a "reason:" $D/gchk_v35/BOUT.log.0) | cut -c1-34
} > $D/results/v36_check.txt 2>&1

# ---- 4. unit tests
bash $D/unit_build.sh
cp $D/unit_tests.log $D/unit_tests_v36.log
( cd .. && timeout 900 $PY tests/unstructured/test_operators.py > us_runs/$D/unit_operators_v36.log 2>&1 )
echo "$(date '+%F %T') flat-cell tool tests: exit=$? $(tail -n 1 $D/unit_operators_v36.log | cut -c1-120)" >> $QLOG

# ---- 5. runs with absorption
C="electron_share=0.5 neutral_limiter=1.5 timestep=478940 drifts:second_order_exb=true d+:neutral_pump=true"
F0="n_core=9.42e18 field=1 $C"
R0="n_core=7.8e18 field=-1 $C"
slot; bash queue.sh "$D/pumpw_rev2|$D/sheath.inp|8|$R0 nout=20 $L $W|bin/v35|$D/pumpw_rev|2400"
slot; bash queue.sh "$D/pumpT_fwd|$D/turb.inp|8|$F0 nout=40 mesh:file=$D/turb_forward.grd.nc $L $W|bin/v35|$D/turbw_fwd|2400"
slot; bash queue.sh "$D/pumpT_rev|$D/turb.inp|8|$R0 nout=40 mesh:file=$D/turb_reversed.grd.nc $L $W|bin/v35|$D/turbw_rev|2400"
slot; bash queue.sh "$D/pumpTA_fwd|$D/turb.inp|8|$F0 nout=40 mesh:file=$D/turb_forward.grd.nc $L $W $S|bin/v35|$D/turbC_fwd|2400"
slot; bash queue.sh "$D/pumpTA_rev|$D/turb.inp|8|$R0 nout=40 mesh:file=$D/turb_reversed.grd.nc $L $W $S|bin/v35|$D/turbC_rev|2400"
echo "$(date '+%F %T') chain_absorb_followup finished" >> $QLOG
