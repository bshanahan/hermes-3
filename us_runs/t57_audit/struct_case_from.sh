#!/bin/bash
# As t55_carli/struct_case_slot.sh, with LONG passes (3 s, then 2 s each): with the pump off the
# only particle sinks are the 1 % wall losses, the particle content adjusts over about a second,
# and 200 ms passes made the secant search chase a transient (t55_carli/struct_100/tune.log).
# One case on the orthogonal grid, as t26_base/struct_case.sh, but the core particle source is
# found by the secant method to 0.1 % of the wanted boundary density (8 passes at most).
#   bash t39_meshes/struct_case.sh <run dir> <target density m^-3> <first core_flux> "<options>" [np] [binary dir] [input file]
cd /home/shanahan/hermes-3-unstructured/us_runs
busy() { ps -eo pcpu,args --no-headers | awk '$1 > 50 && $0 !~ /t57_audit/ {n++} END {print n + 0}'; }
slot() { while :; do if [ "$(busy)" -le 8 ]; then sleep 30; [ "$(busy)" -le 8 ] && break; fi; sleep 30; done; }
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
dir=$1; target=$2; flux=$3; opts=$4; np=${5:-8}; bin=${6:-bin/v22}; input=${7:-t38_standard/struct.inp}
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python
GRID=tcvx21/structured8/tcvx21_32x128.grd.nc
echo $$ > $dir.pid
mkdir -p $dir; cp $input $dir/BOUT.inp
rm -f $dir/BOUT.dmp.*.nc $dir/BOUT.restart.*.nc $dir/BOUT.log.* $dir/tune.log
from=$8
rst=""; T="nout=30 timestep=9578800"; fp=""; np_=""
if [ -n "$from" ]; then cp $from/BOUT.restart.*.nc $dir/; rst="restart"; fi     # start from another run of the same grid
for pass in 1 2 3 4 5 6 7 8; do
  t0=$(date +%s)
  slot
  timeout 3600 mpirun -np $np $bin/hermes-3 -d $dir $rst $T core_flux=$flux $opts > $dir/run.log 2>&1 || { echo "pass $pass failed" >> $dir/tune.log; exit 1; }
  n=$($PY tcvx21/struct_core.py $dir $GRID --value)
  echo "pass $pass: core_flux $flux -> boundary density $n (target $target), $(( $(date +%s) - t0 )) s" >> $dir/tune.log
  ok=$($PY -c "print(int(abs($n/$target - 1) < 0.001))")
  [ "$ok" = 1 ] && break
  if [ -z "$fp" ]; then new=$($PY -c "print('%.6e' % ($flux*($target/$n)**2))")
  else new=$($PY -c "
f0, n0, f1, n1, t = $fp, $np_, $flux, $n, $target
s = (n1 - n0)/(f1 - f0) if f1 != f0 else 0.0
f = f1 + (t - n1)/s if s > 0 else f1*(t/n1)**2
print('%.6e' % min(max(f, 0.5*f1), 2*f1))")
  fi
  fp=$flux; np_=$n; flux=$new
  rst="restart"; T="nout=20 timestep=9578800"
done
echo "final core_flux $flux, boundary density $n" >> $dir/tune.log
