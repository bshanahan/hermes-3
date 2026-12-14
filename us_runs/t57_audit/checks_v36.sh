#!/bin/bash
# 14 Dec 2026 15:25. Checks of bin/v36 = v35 + refusal of <species>:p_div_v on flat cells (one line in
# src/evolve_pressure.cxx). Run under response/build_paused.sh, i.e. while my running 8-process job is paused,
# so that everything of mine stays at eight cores or fewer (no `slot`: it would count the paused processes).
#   1. build and store bin/v36
#   2. refusal tests: d+:low_n_diffuse=true and e:p_div_v=true must stop the run with
#      "has no implementation for flat cells"
#   3. gchk_v36: baseline input (no absorption), 1000 units from limw_fwd, against gchk_v35 and pchk_lim_v30
#   4. unit tests (C++) and the flat-cell tool tests (Python) on this source
cd /home/shanahan/hermes-3-unstructured/us_runs
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
export OMPI_MCA_hwloc_base_binding_policy=none HDF5_USE_FILE_LOCKING=FALSE
D=t57_audit
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python
L="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=0.5 e:kappa_limit_min_density=1e17 d+:kappa_limit_min_density=1e17 braginskii_ion_viscosity:eta_limit_min_density=1e17"
W="braginskii_ion_viscosity:wall_flux=true"
echo "$(date '+%F %T') checks_v36 start" >> $QLOG
if ( cd ../build && nice -n 10 make -j6 hermes-3 ) > $D/build_v36.log 2>&1 && [ ! -e bin/v36 ]; then
  mkdir bin/v36
  cp ../build/hermes-3 ../build/libhermes-3-lib.so ../build/external/BOUT-dev/lib/libbout++.so.5.2.0 bin/v36/
  echo "$(date '+%F %T') build v36 done" >> $QLOG
else
  echo "$(date '+%F %T') build v36 FAILED (see $D/build_v36.log): checks stopped" >> $QLOG; exit 1
fi
K="n_core=9.42e18 field=1 electron_share=0.5 neutral_limiter=1.5 drifts:second_order_exb=true d+:neutral_pump=false nout=1 timestep=1000 $L $W"
R=$D/results/refuse_check.txt
: > $R
for t in "refuse_lown|d+:low_n_diffuse=true" "refuse_pdivv|e:p_div_v=true"; do
  n=${t%%|*}; o=${t#*|}
  bash queue.sh "$D/$n|$D/sheath.inp|8|$K $o|bin/v36|$D/limw_fwd|300"
  echo "== $o : $(grep -a " end   $D/$n " $QLOG | tail -1 | grep -o 'exit=[0-9]*')" >> $R
  grep -a -h "no implementation for flat cells" $D/$n/run.log $D/$n/BOUT.log.0 2>/dev/null | sort -u | head -3 >> $R
done
bash queue.sh "$D/gchk_v36|$D/sheath.inp|8|$K|bin/v36|$D/limw_fwd|3000"
{
  echo "== gchk_v36 against gchk_v35"; $PY -I $D/restart_same.py $D/gchk_v36 $D/gchk_v35 2>&1 | tail -3
  echo "== gchk_v36 against pchk_lim_v30"; $PY -I $D/restart_same.py $D/gchk_v36 $D/pchk_lim_v30 2>&1 | tail -3
  $PY -I $D/restart_diff.py $D/gchk_v36 $D/gchk_v35 2>&1 | tail -12
  md5sum <(grep -a "reason:" $D/gchk_v36/BOUT.log.0) <(grep -a "reason:" $D/gchk_v35/BOUT.log.0) | cut -c1-34
} > $D/results/v36_check.txt 2>&1
bash $D/unit_build.sh
cp $D/unit_tests.log $D/unit_tests_v36.log
( cd .. && timeout 900 $PY tests/unstructured/test_operators.py > us_runs/$D/unit_operators_v36.log 2>&1 )
echo "$(date '+%F %T') flat-cell tool tests: exit=$? $(tail -n 1 $D/unit_operators_v36.log | cut -c1-120)" >> $QLOG
echo "$(date '+%F %T') checks_v36 finished" >> $QLOG
