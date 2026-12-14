#!/bin/bash
# 14 Dec 10:35. Checks of the reconstruction from the cell geometry (bin/v33, unstructured:par_geometric),
# before any rerun. All eight ranks pinned to ONE core at low priority (other sessions hold 16 of 24 cores).
#   gchk_off   v33, grid file with the new arrays, option off: must equal v30 on the original grid bit for bit
#              (pchk_lim_v30: 1000 time units from limw_fwd)
#   gchk_on    the same with the option on: the C++ advection against the numpy reference (adv_check.py)
cd /home/shanahan/hermes-3-unstructured/us_runs
echo $$ > t57_audit/chainQ1.pid
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
export OMPI_MCA_hwloc_base_binding_policy=none
D=t57_audit
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python
G=grids/tcvx21_goat_drifts_geom.grd.nc
P="n_core=9.42e18 field=1 electron_share=0.5 neutral_limiter=1.5 nout=1 timestep=1000 drifts:second_order_exb=true d+:neutral_pump=false"
L="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=0.5 e:kappa_limit_min_density=1e17 d+:kappa_limit_min_density=1e17 braginskii_ion_viscosity:eta_limit_min_density=1e17 braginskii_ion_viscosity:wall_flux=true"
echo "$(date '+%F %T') chainQ1 start: checks of the geometric reconstruction on one core" >> $QLOG
bash queue.sh "$D/gchk_off|$D/sheath.inp|8|$P $L mesh:file=$G unstructured:par_geometric=false|bin/v33|$D/limw_fwd|3000"
n=0; for i in 0 1 2 3 4 5 6 7; do cmp -s $D/gchk_off/BOUT.restart.$i.nc $D/pchk_lim_v30/BOUT.restart.$i.nc && n=$((n + 1)); done
echo "option off: $n of 8 restart files of gchk_off (v33, new grid file) identical to pchk_lim_v30 (v30, original grid file)" > $D/results/geo_check.txt
grep -a "Reconstruction along" $D/gchk_off/BOUT.log.0 | cut -c1-300 >> $D/results/geo_check.txt
bash queue.sh "$D/gchk_on|$D/sheath.inp|8|$P $L mesh:file=$G unstructured:par_geometric=true|bin/v33|$D/limw_fwd|3000"
grep -a "Reconstruction along" $D/gchk_on/BOUT.log.0 | cut -c1-300 >> $D/results/geo_check.txt
$PY -I $D/adv_check.py $D/gchk_on $G -1 geometric >> $D/results/geo_check.txt 2>&1; a=$?
echo "$(date '+%F %T') chainQ1 finished (identical restart files $n of 8, numpy check exit $a)" >> $QLOG
