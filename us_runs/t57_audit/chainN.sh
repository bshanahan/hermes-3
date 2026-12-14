#!/bin/bash
# 14 Dec 06:50. The comparisons that would have to be repeated if the reference gets Hermes-3's sound_speed
# component (one wave speed in the advection flux for all equations; default: electron thermal speed):
#   structLs    orthogonal grid, structured Hermes-3, flux limits, with the component (core source retuned)
#   same_f5w    the flat-cell code on the same cells, with the component and structLs's particle source
#   nodriftwLs  GOAT grid, drifts off, flux limits, with the component
cd /home/shanahan/hermes-3-unstructured/us_runs
echo $$ > t57_audit/chainN.pid
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1 MPLBACKEND=Agg
D=t57_audit
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python
SG=tcvx21/structured8/tcvx21_32x128.grd.nc
SRC=grids/tcvx21_struct128_flat_metric_core_source.grd.nc
LA="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10 braginskii_ion_viscosity:eta_limit_alpha=0.5"
A="recycling:pump_target_surface_area=true d:neutral_boundary_target_surface_area=true neutral_limiter=1.5 electron_share=0.5"
REST="braginskii_collisions,braginskii_ion_viscosity,braginskii_friction,braginskii_heat_exchange,braginskii_thermal_force,reactions,electron_force_balance,braginskii_conduction,recycling"
SS="hermes:components=(d+,d,e,sound_speed,sheath_boundary,$REST)"
SF="hermes:components=(d+,d,e,sound_speed,sheath_boundary_unstructured,$REST,puff_d)"
SD="hermes:components=(d+,d,e,sound_speed,drifts,sheath_boundary_unstructured,$REST,puff_d)"
echo "$(date '+%F %T') chainN start: $D/structLs (tuned passes, flux limits, sound_speed component, from $D/structL)" >> $QLOG
timeout 1500 bash $D/struct_case_from.sh $D/structLs 9.42e18 6.665476e19 "$A d+:neutral_pump=false $LA $SS" 8 bin/v30 $D/struct.inp $D/structL; s=$?
echo "$(date '+%F %T') end   $D/structLs exit $s: $(tail -n1 $D/structLs/tune.log)" >> $QLOG
[ $s -eq 0 ] || exit 1
FLUX=$(grep "^final core_flux" $D/structLs/tune.log | awk '{print $3}' | tr -d ,)
$PY -I $D/scale_source.py $SRC $D/same128_ss.grd.nc $FLUX >> $D/scale_source.log 2>&1; a=$?
$PY -I $D/wall_kpar.py $D/same128_ss.grd.nc $D/same128_ss_wallk.grd.nc >> $D/scale_source.log 2>&1; w=$?
echo "$(date '+%F %T') chainN: source scaled to $FLUX /s (exit $a), wall coefficients (exit $w)" >> $QLOG
[ $a -eq 0 -a $w -eq 0 ] || exit 1
FA="mesh:file=$D/same128_ss_wallk.grd.nc unstructured:skew_correction=false power_core=125179 electron_share=0.5 neutral_limiter=1.5 d+:neutral_pump=false recycling:wall_normal_launch=false nout=30 timestep=9578800 braginskii_ion_viscosity:wall_flux=true"
bash queue.sh "$D/same_f5w|$D/flat_same_new.inp|8|$FA $LA $SF|bin/v30|$D/same_f4w2|1200"
$PY -I numerics/fig_same_cells.py $D/structLs $D/same_f5w $D/same128_ss_wallk.grd.nc figs_audit/fig_same_cells_v5w > $D/results/same_cells_v5w.txt 2>&1; f=$?
echo "$(date '+%F %T') chainN: identical-cells comparison exit $f" >> $QLOG
L="$LA e:kappa_limit_min_density=1e17 d+:kappa_limit_min_density=1e17 braginskii_ion_viscosity:eta_limit_min_density=1e17"
bash queue.sh "$D/nodriftwLs|$D/goat_nodrift.inp|8|n_core=9.42e18 electron_share=0.5 neutral_limiter=1.5 d+:neutral_pump=false nout=30 timestep=957880 $L braginskii_ion_viscosity:wall_flux=true $SF|bin/v30|$D/nodriftwL|1200"
$PY -I tcvx21/dtable.py json=$D/results/d_grids_ss.json "GOAT, flux limits=$D/nodriftwL:forward" "orthogonal, flux limits=$D/structL::$SG:forward" "GOAT, one wave speed=$D/nodriftwLs:forward" "orthogonal, one wave speed=$D/structLs::$SG:forward" 2>&1 | grep -v "Warning\|warn\|nx = \|^[0-9]*$" > $D/results/d_grids_ss.txt; g=$?
$PY -I $D/steady.py $D/structLs $D/same_f5w $D/nodriftwLs > $D/results/steady_ss.txt 2>&1
echo "$(date '+%F %T') chainN finished (grid table exit $g)" >> $QLOG
