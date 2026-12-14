#!/bin/bash
# 14 Dec 11:40. Direct test of the mechanism found with lax_split.py: with each equation's own wave speed, is it
# the unmatched density part of the electron-pressure dissipation that moves the result? Experiment binary bin/x36
# (v34 + Div_par_mod_split + the switch in evolve_pressure.cxx; not for commit): unstructured:par_split_density
# gives the density part, T (n_L - n_R), the wave speed of the ion density equation; the temperature part keeps
# the electron speed, every other equation its own speed. Old reconstruction, original grid file.
#   schk_off    x36, switch off, 1000 units from limw_fwd: must equal pchk_lim_v30 (v30) bit for bit
#   schk_on     the same with the switch on: C++ against numpy (split_check.py)
#   stest_own   forward field, 100 ms from limw_fwd.   Expect 1.80 to 1.82 if the mechanism holds, 1.73 if not
#   stest_rev   reversed field, 100 ms from limw_rev.  Expect 1.65 to 1.67 if it holds, 1.80 if not
# usage: nice -n 19 bash chainQ5b.sh [time limit per run in s]. Each run waits for room (slot.sh: at most 8 other
# hermes-3 processes on the machine, so that 8 of the 24 cores stay free) and then uses 8 cores, not pinned.
cd /home/shanahan/hermes-3-unstructured/us_runs
echo $$ > t57_audit/chainQ5b.pid
. ./slot.sh
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
export OMPI_MCA_hwloc_base_binding_policy=none
D=t57_audit
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python
LIM=${1:-1800}
X="unstructured:par_split_density=true"
K="field=1 n_core=9.42e18"
C="electron_share=0.5 neutral_limiter=1.5 drifts:second_order_exb=true d+:neutral_pump=false"
L="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=0.5 e:kappa_limit_min_density=1e17 d+:kappa_limit_min_density=1e17 braginskii_ion_viscosity:eta_limit_min_density=1e17 braginskii_ion_viscosity:wall_flux=true"
clean() { grep -v "Warning\|warn\|nx = \|^[0-9]*$"; }
echo "$(date '+%F %T') chainQ5b start: density part of the electron-pressure dissipation at the ion speed" >> $QLOG
slot; bash queue.sh "$D/schk_off|$D/sheath.inp|8|n_core=9.42e18 field=1 $C nout=1 timestep=1000 $L|bin/x36|$D/limw_fwd|3000"
$PY -I $D/restart_same.py $D/schk_off $D/pchk_lim_v30 > $D/results/split_check.txt 2>&1
slot; bash queue.sh "$D/schk_on|$D/sheath.inp|8|n_core=9.42e18 field=1 $C nout=1 timestep=1000 $L $X|bin/x36|$D/limw_fwd|3000"
grep -a "EXPERIMENT" $D/schk_on/BOUT.log.0 | cut -c1-200 >> $D/results/split_check.txt
$PY -I $D/split_check.py $D/schk_on >> $D/results/split_check.txt 2>&1
echo "$(date '+%F %T') chainQ5b checks done" >> $QLOG
slot; bash queue.sh "$D/stest_own|$D/sheath.inp|8|n_core=9.42e18 field=1 $C nout=20 timestep=478940 $L $X|bin/x36|$D/limw_fwd|$LIM"
T=("own speeds=$D/limw_fwd:forward" "sound speed=$D/laxA:forward" "electron speed=$D/laxC:forward")
[ -f $D/stest_own/BOUT.dmp.0.nc ] && T+=("own speeds, density part at the ion speed=$D/stest_own:forward")
$PY -I tcvx21/dtable.py json=$D/results/d_stest.json "${T[@]}" 2>&1 | clean > $D/results/d_stest.txt
$PY -I $D/steady.py $D/stest_own > $D/results/steady_stest.txt 2>&1
echo "$(date '+%F %T') chainQ5b forward done" >> $QLOG
slot; bash queue.sh "$D/stest_rev|$D/sheath.inp|8|n_core=7.8e18 field=-1 $C nout=20 timestep=478940 $L $X|bin/x36|$D/limw_rev|$LIM"
T=("own speeds=$D/limw_rev:reversed" "sound speed=$D/laxA_rev:reversed" "electron speed=$D/laxC_rev:reversed")
[ -f $D/stest_rev/BOUT.dmp.0.nc ] && T+=("own speeds, density part at the ion speed=$D/stest_rev:reversed")
$PY -I tcvx21/dtable.py json=$D/results/d_stest_rev.json "${T[@]}" 2>&1 | clean > $D/results/d_stest_rev.txt
$PY -I $D/steady.py $D/stest_rev >> $D/results/steady_stest.txt 2>&1
echo "$(date '+%F %T') chainQ5b finished" >> $QLOG
