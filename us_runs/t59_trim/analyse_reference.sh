#!/bin/bash
# 15 Dec 2026. Tables and figures for the reference with TRIM wall reflection (t59_trim/trim_fwd, trim_rev) and
# for the runs repeated with it: Carli's Model 2 and Model 3 coefficients, coefficients from the turbulence
# simulations. ONE core; run only when no run of mine is active.   usage: bash t59_trim/analyse_reference.sh
cd /home/shanahan/hermes-3-unstructured/us_runs
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg HDF5_USE_FILE_LOCKING=FALSE
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python
A=t57_audit; T=t59_trim; O=$A/results; R=$T/results; FIG=figs_audit
S=tcvx21/solps_carli2026; M=tcvx21/solps_carli2026_more
G=$S/baserun/b2fgmtry; GR=$S/baserun/b2fgmtry_rev
SF="solps:$S/calibration/Model_1::$G"; SR="solps:$S/reversed_field/Model_1::$GR"; SK="solps:$S/calibration/Model_1_kinetic::$G"
CF=$T/trim_fwd; CR=$T/trim_rev
clean() { /usr/bin/grep -v "Warning\|warn\|nx = \|^[0-9]*$"; }
DT="$PY -I tcvx21/dtable.py"; F="$PY -I tcvx21/paperfigs.py"
# ---- distances
for m in 2 3; do
  $DT json=$O/d_carli$m.json "SOLPS-ITER, Model $m=solps:$M/calibration/Model_$m::$G:forward" "Hermes-3, Model $m coefficients=$T/carli${m}_trim_fwd:forward" \
      "the same, reflection constants=$A/carli${m}_fwd:forward" "SOLPS-ITER, Model 1=$SF:forward" "Hermes-3, reference=$CF:forward" 2>&1 | clean > $O/d_carli$m.txt
  $DT json=$O/d_carli${m}_rev.json "SOLPS-ITER, Model $m=solps:$M/reversed_field/Model_$m::$GR:reversed" "Hermes-3, Model $m coefficients=$T/carli${m}_trim_rev:reversed" \
      "the same, reflection constants=$A/carli${m}_rev:reversed" "SOLPS-ITER, Model 1=$SR:reversed" "Hermes-3, reference=$CR:reversed" 2>&1 | clean > $O/d_carli${m}_rev.txt
done
$DT json=$O/d_carli_kinetic.json "SOLPS-ITER, fluid neutrals=$SF:forward" "SOLPS-ITER, kinetic neutrals and carbon=$SK:forward" "Hermes-3, reference=$CF:forward" 2>&1 | clean > $O/d_carli_kinetic.txt
$DT json=$O/d_turb_trim.json "coefficients from turbulence=$T/turb_trim_fwd:forward" "the same, reflection constants=$A/pumpT_fwd:forward" "uniform coefficients (reference)=$CF:forward" "SOLPS-ITER, Model 1=$SF:forward" 2>&1 | clean > $O/d_turb_trim.txt
$DT json=$O/d_turb_trim_rev.json "coefficients from turbulence=$T/turb_trim_rev:reversed" "the same, reflection constants=$A/pumpT_rev:reversed" "uniform coefficients (reference)=$CR:reversed" "SOLPS-ITER, Model 1=$SR:reversed" 2>&1 | clean > $O/d_turb_trim_rev.txt
# ---- steadiness, power, target peaks
$PY -I $A/steady.py $CF $CR $T/carli2_trim_fwd $T/carli2_trim_rev $T/carli3_trim_fwd $T/carli3_trim_rev $T/turb_trim_fwd $T/turb_trim_rev 2>&1 | clean > $R/steady_reference_set.txt
$PY -I $A/peaks.py "reference, forward=$CF" "reference, reversed=$CR" "Model 2 coefficients, forward=$T/carli2_trim_fwd" "Model 2 coefficients, reversed=$T/carli2_trim_rev" \
    "Model 3 coefficients, forward=$T/carli3_trim_fwd" "Model 3 coefficients, reversed=$T/carli3_trim_rev" "turbulence coefficients, forward=$T/turb_trim_fwd" "turbulence coefficients, reversed=$T/turb_trim_rev" \
    "SOLPS-ITER Model 2, forward=solps:$M/calibration/Model_2::$G" "SOLPS-ITER Model 2, reversed=solps:$M/reversed_field/Model_2::$GR" 2>&1 | clean > $R/peaks_reference_set.txt
# ---- figures
{
$F profiles $FIG/fig_tcv_carli_forward "Hermes-3, reference=$CF" "Hermes-3, draft=t55_carli/ref" "SOLPS-ITER, fluid neutrals=$SF" "SOLPS-ITER, kinetic neutrals and carbon=$SK" --field forward
$F profiles $FIG/fig_tcv_carli_reversed "Hermes-3, reference=$CR" "Hermes-3, draft=t53_lim2/carli_rev" "SOLPS-ITER=$SR" --field reversed
$F drifts $FIG/fig_tcv_carli_observables "Hermes-3, forward=$CF" "Hermes-3, reversed=$CR" "SOLPS-ITER, forward=$SF" "SOLPS-ITER, reversed=$SR" "SOLPS-ITER, forward, kinetic=$SK"
$F profiles $FIG/fig_tcv_turb_forward "coefficients from turbulence=$T/turb_trim_fwd" "uniform coefficients=$CF" "SOLPS-ITER, fluid neutrals=$SF" "SOLPS-ITER, kinetic neutrals and carbon=$SK" --field forward
$F profiles $FIG/fig_tcv_turb_reversed "coefficients from turbulence=$T/turb_trim_rev" "uniform coefficients=$CR" "SOLPS-ITER=$SR" --field reversed
$F profiles $FIG/fig_tcv_carli2_forward "Hermes-3, Model 2 coefficients=$T/carli2_trim_fwd" "Hermes-3, uniform coefficients=$CF" "SOLPS-ITER, Model 2=solps:$M/calibration/Model_2::$G" "SOLPS-ITER, kinetic neutrals and carbon (Model 1)=$SK" --field forward
$F profiles $FIG/fig_tcv_carli2_reversed "Hermes-3, Model 2 coefficients=$T/carli2_trim_rev" "Hermes-3, uniform coefficients=$CR" "SOLPS-ITER, Model 2=solps:$M/reversed_field/Model_2::$GR" --field reversed
} 2>&1 | clean > $R/figures_reference_set.log
# ---- separatrix values, power terms, where the runs still move
$PY -I $T/separatrix_reference.py "Model 2 coefficients, forward=$T/carli2_trim_fwd" "Model 2 coefficients, reversed=$T/carli2_trim_rev" \
    "Model 3 coefficients, forward=$T/carli3_trim_fwd" "Model 3 coefficients, reversed=$T/carli3_trim_rev" \
    "turbulence coefficients, forward=$T/turb_trim_fwd" "turbulence coefficients, reversed=$T/turb_trim_rev" 2>&1 | clean > $R/separatrix_reference.txt
$PY -I $T/power_terms.py $CF $CR 2>&1 | clean > $R/power_terms_reference.txt
$PY -I $A/unsteady.py $T/carli3_trim_fwd $T/carli3_trim_rev $T/turb_trim_fwd $T/turb_trim_rev 2>&1 | clean > $R/unsteady_reruns.txt
echo "$(date '+%F %T') analyse_reference done" >> $T/queue.log
