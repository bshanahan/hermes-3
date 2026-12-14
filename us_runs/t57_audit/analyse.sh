#!/bin/bash
# Analysis of the audit reruns (13-14 Dec 2026): tables of the distance d to the TCV-X21 measurements,
# one-line summaries, limiter estimate and figures. ONE core; reads only runs that have finished.
# Run from anywhere:  bash t57_audit/analyse.sh        Output: t57_audit/results/*.txt|json, figs_audit/
cd /home/shanahan/hermes-3-unstructured/us_runs
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python
D=t57_audit; O=$D/results; FIG=figs_audit; mkdir -p $O $FIG
S=tcvx21/solps_carli2026
SF="solps:$S/calibration/Model_1::$S/baserun/b2fgmtry"
SR="solps:$S/reversed_field/Model_1::$S/baserun/b2fgmtry_rev"
SG=tcvx21/structured8/tcvx21_32x128.grd.nc
B=t54_bohm
bg() { echo $1/final@@$1/g$(readlink $1/final | tr -d p).grd.nc; }
# a run counts when it has output and no hermes-3 process is working in its directory
ok() { local d=${1%%@@*}; d=${d%%::*}; d=${d%/final}; [ -e ${1%%@@*}/BOUT.dmp.0.nc -o -e $d/BOUT.dmp.0.nc ] && ! ps -eo args | grep -q "[h]ermes-3 -d $d\( \|/\|$\)"; }
tuned() { grep -q "^final " $1/tune.log 2> /dev/null; }
clean() { grep -v "^ *nx = \|^[0-9]*$\|(structured): t = "; }

# ---- distance tables -------------------------------------------------------------------------
FW=("SOLPS-ITER=$SF:forward" "draft=t55_carli/ref:forward")
for r in "+conduction=$D/kappa" "+viscosity=$D/visc" "+sheath=$D/sheath" "+flux limits=$D/lim_fwd" "+target flux=$D/limw_fwd" "target flux, v29=$D/limw_fwd_v29" "limits, floor 1e16=$D/lim_fwd_f16" "sheath 3Te=$D/cm_fwd" "all Carli=$D/cmall_fwd" "turbulence D,chi=$D/turb_fwd" "same, 100 ms more=$D/turb_fwd2" "same, switches 1e16=$D/turb_fwd_fade" "turbulence + limits=$D/turb_fwd_lim" "turbulence, target flux=$D/turbw_fwd"; do
  ok ${r#*=} && FW+=("$r:forward"); done
FW+=("Bohm (draft)=$(bg $B/b70_fwd):forward")
$PY -I tcvx21/dtable.py json=$O/d_forward.json "${FW[@]}" 2>&1 | clean > $O/d_forward.txt

RV=("SOLPS-ITER=$SR:reversed" "draft=t53_lim2/carli_rev:reversed")
for r in "+all three=$D/rev" "+flux limits=$D/lim_rev" "+target flux=$D/limw_rev" "same, 100 ms more=$D/rev2" "switches 1e16=$D/rev_fade" "sheath 3Te=$D/cm_rev" "all Carli=$D/cmall_rev" "all Carli, target flux=$D/cmallw_rev" "turbulence D,chi=$D/turb_rev" "turbulence + limits=$D/turb_rev_lim" "turbulence, target flux=$D/turbw_rev"; do
  ok ${r#*=} && RV+=("$r:reversed"); done
RV+=("Bohm (draft)=$(bg $B/b70_rev):reversed")
$PY -I tcvx21/dtable.py json=$O/d_reversed.json "${RV[@]}" 2>&1 | clean > $O/d_reversed.txt

SE=("corrected=$D/sheath:forward")
for r in "switches 1e16=$D/fade" "switches 1e15=$D/fade15" "n-n collisions=$D/nn" "sharpness 2=$D/sharp" "reflection 0.4/0.5=$D/refl" \
         "walls absorb 1%=$D/pump" "nu 0.02=$D/nu002" "eta limit 0.5=$D/etalim" "kappa limits=$D/klim" "separate limiters=$D/seplim" "target visc. flux=$D/sheathw" "cold start=$D/cold"; do
  ok ${r#*=} && SE+=("$r:forward"); done
$PY -I tcvx21/dtable.py json=$O/d_sensitivity.json "${SE[@]}" 2>&1 | clean > $O/d_sensitivity.txt

SR2=("reference=$D/limw_fwd:forward")
for r in "limiter floor 1e16=$D/limw_fwd_f16" "sheath 3Te, nu 0.02=$D/cmallw_fwd" "reflection 0.4/0.5=$D/reflw" "walls absorb 1%=$D/pumpw" "n-n collisions=$D/nnw" \
         "sharpness 2=$D/sharpw" "separate limiters=$D/seplimw" "nu 0.02=$D/nu002w" "switches 1e16=$D/fadew"; do
  ok ${r#*=} && SR2+=("$r:forward"); done
$PY -I tcvx21/dtable.py json=$O/d_sens_ref.json "${SR2[@]}" 2>&1 | clean > $O/d_sens_ref.txt

GR=("GOAT old=t55_carli/nodrift:forward" "orthogonal old=t55_carli/struct_100_long::$SG:forward")
ok $D/nodrift && GR+=("GOAT corrected=$D/nodrift:forward")
tuned $D/struct && GR+=("orthogonal corrected=$D/struct::$SG:forward")
ok $D/nodriftw && GR+=("GOAT, target flux=$D/nodriftw:forward")
ok $D/nodriftwL && GR+=("GOAT, flux limits=$D/nodriftwL:forward")
tuned $D/structL && GR+=("orthogonal, flux limits=$D/structL::$SG:forward")
ok $D/turb_nd && GR+=("GOAT, turbulence D,chi=$D/turb_nd:forward")
$PY -I tcvx21/dtable.py json=$O/d_grids.json "${GR[@]}" 2>&1 | clean > $O/d_grids.txt

# ---- one line per run ------------------------------------------------------------------------
SU=("draft_fwd=t55_carli/ref" "draft_rev=t53_lim2/carli_rev" "bohm_fwd=$(bg $B/b70_fwd)" "bohm_rev=$(bg $B/b70_rev)" "nodrift_old=t55_carli/nodrift" "struct_old=t55_carli/struct_100_long::$SG")
for r in kappa visc sheath lim_fwd lim_fwd_f16 rev lim_rev rev2 rev_fade turb_fwd_lim turb_rev_lim fade fade15 turb_fwd turb_fwd2 turb_fwd_fade turb_rev nn sharp refl pump cm_fwd cm_rev cmall_fwd cmall_rev nu002 etalim klim seplim nodrift turb_nd cold limw_fwd limw_fwd_v29 limw_rev turbw_fwd turbw_rev nodriftw sheathw cmallw_fwd cmallw_rev limw_fwd_f16 reflw pumpw nnw sharpw seplimw nu002w fadew nodriftwL; do
  ok $D/$r && SU+=("$r=$D/$r"); done
tuned $D/struct && SU+=("struct=$D/struct::$SG")
tuned $D/structL && SU+=("structL=$D/structL::$SG")
$PY -I tcvx21/summary.py "${SU[@]}" 2>&1 | clean > $O/summary.txt

# ---- steadiness, power balance, limiter estimate -----------------------------------------------
: > $O/limiter.txt
for r in t55_carli/ref $D/sheath $D/rev $D/lim_fwd $D/lim_rev $D/turb_fwd $D/turb_fwd_lim $D/klim; do
  ok $r && { echo "== $r"; $PY -I tcvx21/limiter_estimate.py $r 2>&1 | clean; } >> $O/limiter.txt
done
RUNS=""; for r in kappa visc sheath lim_fwd lim_fwd_f16 rev lim_rev rev2 rev_fade turb_fwd_lim turb_rev_lim fade fade15 turb_fwd turb_fwd2 turb_fwd_fade turb_rev nn sharp refl pump cm_fwd cm_rev cmall_fwd cmall_rev nu002 etalim klim seplim nodrift turb_nd cold limw_fwd limw_fwd_v29 limw_rev turbw_fwd turbw_rev nodriftw sheathw cmallw_fwd cmallw_rev limw_fwd_f16 reflw pumpw nnw sharpw seplimw nu002w fadew nodriftwL; do ok $D/$r && RUNS="$RUNS $D/$r"; done
$PY -I $D/steady.py t55_carli/ref t53_lim2/carli_rev $RUNS 2>&1 | clean > $O/steady.txt
$PY -I $D/unsteady.py t55_carli/ref t53_lim2/carli_rev $RUNS 2>&1 | clean > $O/unsteady.txt

# ---- figures -----------------------------------------------------------------------------------
F="$PY -I tcvx21/paperfigs.py"
# the runs the figures show: defaults, replaced by t57_audit/reference.sh once the reference set is decided
CF=$D/sheath; CR=$D/rev; TF=$D/turb_fwd; TR=$D/turb_rev
[ -e $D/reference.sh ] && . $D/reference.sh
{
$F grids $FIG/fig_tcv_grids grids/tcvx21_goat_drifts.grd.nc $SG
ok $CF && $F profiles $FIG/fig_tcv_carli_forward "Hermes-3, corrected=$CF" "Hermes-3, draft=t55_carli/ref" "SOLPS-ITER=$SF" --field forward
ok $CR && $F profiles $FIG/fig_tcv_carli_reversed "Hermes-3, corrected=$CR" "Hermes-3, draft=t53_lim2/carli_rev" "SOLPS-ITER=$SR" --field reversed
ok $CF && ok $CR && $F drifts $FIG/fig_tcv_carli_observables "Hermes-3, forward=$CF" "Hermes-3, reversed=$CR" "SOLPS-ITER, forward=$SF" "SOLPS-ITER, reversed=$SR"
ok $TF && $F profiles $FIG/fig_tcv_turb_forward "coefficients from turbulence=$TF" "uniform coefficients=$CF" "SOLPS-ITER=$SF" --field forward
ok $TR && $F profiles $FIG/fig_tcv_turb_reversed "coefficients from turbulence=$TR" "uniform coefficients=$CR" "SOLPS-ITER=$SR" --field reversed
ok $TF && ok $TR && $F drifts $FIG/fig_tcv_turb_observables "Hermes-3, forward=$TF" "Hermes-3, reversed=$TR"
$PY -I tcvx21/turb_coefficients_fig.py $FIG/fig_tcv_turb_coefficients
ND=$D/nodrift; ok $D/nodriftw && ND=$D/nodriftw       # with the viscous flux through the target faces, as the structured code
if ok $ND && tuned $D/struct; then
  $F profiles $FIG/fig_tcv_meshes "wall-conforming grid=$ND" "orthogonal grid=$D/struct::$SG" --field forward
  $F fields $FIG/fig_tcv_mesh_fields "wall-conforming=$ND" "orthogonal=$D/struct::$SG"
  $F fields $FIG/fig_tcv_mesh_fields_divertor "wall-conforming=$ND" "orthogonal=$D/struct::$SG" --divertor
fi
if ok $D/nodriftwL && tuned $D/structL; then
  $F profiles $FIG/fig_tcv_meshes_lim "wall-conforming grid=$D/nodriftwL" "orthogonal grid=$D/structL::$SG" --field forward
  $F fields $FIG/fig_tcv_mesh_fields_divertor_lim "wall-conforming=$D/nodriftwL" "orthogonal=$D/structL::$SG" --divertor
fi
[ -e numerics/par_convergence.json ] && $PY -I $D/par_fig.py numerics/par_convergence.json $FIG/fig_par_convergence
ok $D/flat_same_old && $PY -I numerics/fig_same_cells.py t55_carli/struct_100_long $D/flat_same_old $D/same128_old.grd.nc $FIG/fig_same_cells_old > $O/same_cells_old.txt 2>&1
ok $D/flat_same_new && tuned $D/struct && $PY -I numerics/fig_same_cells.py $D/struct $D/flat_same_new $D/same128_new.grd.nc $FIG/fig_same_cells_new > $O/same_cells_new.txt 2>&1
} 2>&1 | clean > $O/figures.log
echo "$(date '+%F %T') analysis done" >> $O/analysis.log
