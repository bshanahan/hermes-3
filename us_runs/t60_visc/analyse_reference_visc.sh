#!/bin/bash
# 17 Dec 2026. The reference becomes the pair with the viscosity limit in SOLPS-ITER's convention
# (braginskii_ion_viscosity:eta_limit_alpha = 2/3, equal to B2.5 cflmv 0.5): t60_visc/vref_fwd, vref_rev.
# Tables with Carli's Model 2 / Model 3 coefficients keep their like-for-like uniform-coefficient run of 15 Dec
# (same viscosity limit as those runs, 0.5 in Hermes-3's convention) and gain a column with the new reference.
# Redraws the three figures of the reference (15 Dec versions kept as figs_audit/*_dec15.png).
# ONE core; start with `bash analysis.sh bash t60_visc/analyse_reference_visc.sh`.
cd /home/shanahan/hermes-3-unstructured/us_runs
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg HDF5_USE_FILE_LOCKING=FALSE
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python
A=t57_audit; T=t59_trim; D=t60_visc; O=$A/results; R=$D/results; FIG=figs_audit
S=tcvx21/solps_carli2026; M=tcvx21/solps_carli2026_more
G=$S/baserun/b2fgmtry; GR=$S/baserun/b2fgmtry_rev
SF="solps:$S/calibration/Model_1::$G"; SR="solps:$S/reversed_field/Model_1::$GR"; SK="solps:$S/calibration/Model_1_kinetic::$G"
CF=$D/vref_fwd; CR=$D/vref_rev          # the reference
UF=$T/trim_fwd; UR=$T/trim_rev          # uniform coefficients with the settings of the Model 2/3 and turbulence runs
clean() { /usr/bin/grep -v "Warning\|warn\|nx = \|^[0-9]*$"; }
DT="$PY -I tcvx21/dtable.py"; F="$PY -I tcvx21/paperfigs.py"
U="Hermes-3, uniform coefficients, same settings"
# ---- distances (d_carli3.json, forward, is left as it is: that run exists only with the reflection constants)
$DT json=$O/d_carli2.json "SOLPS-ITER, Model 2=solps:$M/calibration/Model_2::$G:forward" "Hermes-3, Model 2 coefficients=$T/carli2_trim_fwd:forward" \
    "the same, reflection constants=$A/carli2_fwd:forward" "SOLPS-ITER, Model 1=$SF:forward" "$U=$UF:forward" "Hermes-3, reference=$CF:forward" 2>&1 | clean > $O/d_carli2.txt
$DT json=$O/d_carli2_rev.json "SOLPS-ITER, Model 2=solps:$M/reversed_field/Model_2::$GR:reversed" "Hermes-3, Model 2 coefficients=$T/carli2_trim_rev:reversed" \
    "the same, reflection constants=$A/carli2_rev:reversed" "SOLPS-ITER, Model 1=$SR:reversed" "$U=$UR:reversed" "Hermes-3, reference=$CR:reversed" 2>&1 | clean > $O/d_carli2_rev.txt
$DT json=$O/d_carli3_rev.json "SOLPS-ITER, Model 3=solps:$M/reversed_field/Model_3::$GR:reversed" "Hermes-3, Model 3 coefficients=$T/carli3_trim_rev:reversed" \
    "the same, reflection constants=$A/carli3_rev:reversed" "SOLPS-ITER, Model 1=$SR:reversed" "$U=$UR:reversed" "Hermes-3, reference=$CR:reversed" 2>&1 | clean > $O/d_carli3_rev.txt
$DT json=$R/d_turb_ref.json "coefficients from turbulence=$T/turb_trim_fwd:forward" "$U=$UF:forward" "Hermes-3, reference=$CF:forward" "SOLPS-ITER, Model 1=$SF:forward" 2>&1 | clean > $R/d_turb_ref.txt
$DT json=$R/d_turb_ref_rev.json "coefficients from turbulence=$T/turb_trim_rev:reversed" "$U=$UR:reversed" "Hermes-3, reference=$CR:reversed" "SOLPS-ITER, Model 1=$SR:reversed" 2>&1 | clean > $R/d_turb_ref_rev.txt
# ---- separatrix values, power terms
$PY -I $T/separatrix_reference.py "Hermes-3 reference (viscosity limit 2/3), forward=$CF" "Hermes-3 reference (viscosity limit 2/3), reversed=$CR" 2>&1 | clean > $R/separatrix_reference.txt
$PY -I $T/power_terms.py $CF $CR 2>&1 | clean > $R/power_terms_reference.txt
# ---- figures of the reference
for f in fig_tcv_carli_forward fig_tcv_carli_reversed fig_tcv_carli_observables; do
  for e in png pdf json; do [ -f $FIG/$f.$e ] && [ ! -f $FIG/${f}_dec15.$e ] && cp -p $FIG/$f.$e $FIG/${f}_dec15.$e; done
done
{
$F profiles $FIG/fig_tcv_carli_forward "Hermes-3, reference=$CF" "Hermes-3, draft=t55_carli/ref" "SOLPS-ITER, fluid neutrals=$SF" "SOLPS-ITER, kinetic neutrals and carbon=$SK" --field forward
$F profiles $FIG/fig_tcv_carli_reversed "Hermes-3, reference=$CR" "Hermes-3, draft=t53_lim2/carli_rev" "SOLPS-ITER=$SR" --field reversed
$F drifts $FIG/fig_tcv_carli_observables "Hermes-3, forward=$CF" "Hermes-3, reversed=$CR" "SOLPS-ITER, forward=$SF" "SOLPS-ITER, reversed=$SR" "SOLPS-ITER, forward, kinetic=$SK"
} 2>&1 | clean > $R/figures_reference.log
echo "$(date '+%F %T') analyse_reference_visc done" >> $D/queue.log
