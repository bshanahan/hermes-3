#!/bin/bash
# 15 Dec 2026, evening. Last pieces for the runs repeated with the TRIM table: Carli's Model 3 coefficients in
# reversed field (the forward-field run has no steady state with the table, see results/cell_history_c3out_fwd.txt),
# and the tables over the whole set. ONE core; start it with `bash analysis.sh bash t59_trim/analyse_final_dec15.sh`.
cd /home/shanahan/hermes-3-unstructured/us_runs
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg HDF5_USE_FILE_LOCKING=FALSE
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python
A=t57_audit; T=t59_trim; O=$A/results; R=$T/results
S=tcvx21/solps_carli2026; M=tcvx21/solps_carli2026_more
G=$S/baserun/b2fgmtry; GR=$S/baserun/b2fgmtry_rev
SR="solps:$S/reversed_field/Model_1::$GR"
CF=$T/trim_fwd; CR=$T/trim_rev
clean() { /usr/bin/grep -v "Warning\|warn\|nx = \|^[0-9]*$"; }
DT="$PY -I tcvx21/dtable.py"
$DT json=$O/d_carli3_rev.json "SOLPS-ITER, Model 3=solps:$M/reversed_field/Model_3::$GR:reversed" "Hermes-3, Model 3 coefficients=$T/carli3_trim_rev:reversed" \
    "the same, reflection constants=$A/carli3_rev:reversed" "SOLPS-ITER, Model 1=$SR:reversed" "Hermes-3, reference=$CR:reversed" 2>&1 | clean > $O/d_carli3_rev.txt
RUNS="$CF $CR $T/carli2_trim_fwd $T/carli2_trim_rev $T/carli3_trim_rev $T/turb_trim_fwd $T/turb_trim_rev"
$PY -I $A/steady.py $RUNS 2>&1 | clean > $R/steady_reference_set.txt
$PY -I $A/peaks.py "reference, forward=$CF" "reference, reversed=$CR" "Model 2 coefficients, forward=$T/carli2_trim_fwd" "Model 2 coefficients, reversed=$T/carli2_trim_rev" \
    "Model 3 coefficients, reversed=$T/carli3_trim_rev" "the same, reflection constants=$A/carli3_rev" "turbulence coefficients, forward=$T/turb_trim_fwd" "turbulence coefficients, reversed=$T/turb_trim_rev" \
    "SOLPS-ITER Model 2, forward=solps:$M/calibration/Model_2::$G" "SOLPS-ITER Model 2, reversed=solps:$M/reversed_field/Model_2::$GR" \
    "SOLPS-ITER Model 3, reversed=solps:$M/reversed_field/Model_3::$GR" 2>&1 | clean > $R/peaks_reference_set.txt
$PY -I $T/separatrix_reference.py "Model 2 coefficients, forward=$T/carli2_trim_fwd" "Model 2 coefficients, reversed=$T/carli2_trim_rev" \
    "Model 3 coefficients, reversed=$T/carli3_trim_rev" \
    "turbulence coefficients, forward=$T/turb_trim_fwd" "turbulence coefficients, reversed=$T/turb_trim_rev" 2>&1 | clean > $R/separatrix_reference.txt
$PY -I $A/unsteady.py $T/carli3_trim_rev $T/turb_trim_fwd $T/turb_trim_rev 2>&1 | clean > $R/unsteady_reruns.txt
echo "$(date '+%F %T') analyse_final_dec15 done" >> $T/queue.log
