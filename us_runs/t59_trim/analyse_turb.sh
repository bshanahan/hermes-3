#!/bin/bash
# 15 Dec 2026. Tables and figure for the turbulence-coefficient runs with the TRIM table, one field direction
# at a time (the full set is in analyse_reference.sh). ONE core; start it with `bash analysis.sh ...`.
#   usage (from us_runs/): bash t59_trim/analyse_turb.sh forward|reversed
cd /home/shanahan/hermes-3-unstructured/us_runs
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg HDF5_USE_FILE_LOCKING=FALSE
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python
A=t57_audit; T=t59_trim; O=$A/results; R=$T/results; FIG=figs_audit
S=tcvx21/solps_carli2026
G=$S/baserun/b2fgmtry; GR=$S/baserun/b2fgmtry_rev
SF="solps:$S/calibration/Model_1::$G"; SR="solps:$S/reversed_field/Model_1::$GR"; SK="solps:$S/calibration/Model_1_kinetic::$G"
clean() { /usr/bin/grep -v "Warning\|warn\|nx = \|^[0-9]*$"; }
DT="$PY -I tcvx21/dtable.py"; F="$PY -I tcvx21/paperfigs.py"
if [ "$1" = forward ]; then
  s=fwd; sfx=""; CU=$T/trim_fwd; SO=$SF
  $F profiles $FIG/fig_tcv_turb_forward "coefficients from turbulence=$T/turb_trim_fwd" "uniform coefficients=$CU" "SOLPS-ITER, fluid neutrals=$SF" "SOLPS-ITER, kinetic neutrals and carbon=$SK" --field forward 2>&1 | clean > $R/figures_turb_$s.log
else
  s=rev; sfx="_rev"; CU=$T/trim_rev; SO=$SR
  $F profiles $FIG/fig_tcv_turb_reversed "coefficients from turbulence=$T/turb_trim_rev" "uniform coefficients=$CU" "SOLPS-ITER=$SR" --field reversed 2>&1 | clean > $R/figures_turb_$s.log
fi
$DT json=$O/d_turb_trim$sfx.json "coefficients from turbulence=$T/turb_trim_$s:$1" "the same, reflection constants=$A/pumpT_$s:$1" "uniform coefficients (reference)=$CU:$1" "SOLPS-ITER, Model 1=$SO:$1" 2>&1 | clean > $O/d_turb_trim$sfx.txt
$PY -I $A/steady.py $T/turb_trim_$s 2>&1 | clean > $R/steady_turb_$s.txt
$PY -I $A/peaks.py "turbulence coefficients, $1=$T/turb_trim_$s" "the same, reflection constants, $1=$A/pumpT_$s" "uniform coefficients (reference), $1=$CU" 2>&1 | clean > $R/peaks_turb_$s.txt
$PY -I $A/unsteady.py $T/turb_trim_$s 2>&1 | clean > $R/unsteady_turb_$s.txt
$PY -I $T/separatrix_reference.py "turbulence coefficients, $1=$T/turb_trim_$s" 2>&1 | clean > $R/separatrix_turb_$s.txt
echo "$(date '+%F %T') analyse_turb $1 done" >> $T/queue.log
