#!/bin/bash
# 16 Dec 2026. Tables for t60_visc (chain_visc.sh). ONE core; called by the chain when no run of mine is active.
# usage (from us_runs/): bash t60_visc/analyse_visc.sh pair|scan
cd /home/shanahan/hermes-3-unstructured/us_runs
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg HDF5_USE_FILE_LOCKING=FALSE
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python
A=t57_audit; T=t59_trim; D=t60_visc; R=$D/results; mkdir -p $R
S=tcvx21/solps_carli2026
G=$S/baserun/b2fgmtry; GR=$S/baserun/b2fgmtry_rev
SF="solps:$S/calibration/Model_1::$G"; SR="solps:$S/reversed_field/Model_1::$GR"
clean() { /usr/bin/grep -v "Warning\|warn\|nx = \|^[0-9]*$"; }
DT="$PY -I tcvx21/dtable.py"
case "$1" in
pair)
  $DT json=$R/d_visc_fwd.json "viscosity limit 2/3 (SOLPS 0.5)=$D/vref_fwd:forward" "reference of 15 Dec (0.5)=$T/trim_fwd:forward" \
      "SOLPS-ITER, Model 1=$SF:forward" 2>&1 | clean > $R/d_visc_fwd.txt
  $DT json=$R/d_visc_rev.json "viscosity limit 2/3 (SOLPS 0.5)=$D/vref_rev:reversed" "reference of 15 Dec (0.5)=$T/trim_rev:reversed" \
      "SOLPS-ITER, Model 1=$SR:reversed" 2>&1 | clean > $R/d_visc_rev.txt
  $PY -I $A/steady.py $D/vref_fwd $D/vref_rev $T/trim_fwd $T/trim_rev 2>&1 | clean > $R/steady_pair.txt
  $PY -I $A/peaks.py "2/3, forward=$D/vref_fwd" "0.5, forward=$T/trim_fwd" "2/3, reversed=$D/vref_rev" "0.5, reversed=$T/trim_rev" \
      "SOLPS-ITER Model 1, forward=$SF" "SOLPS-ITER Model 1, reversed=$SR" 2>&1 | clean > $R/peaks_pair.txt
  ;;
scan)
  $DT json=$R/d_alpha_e.json "alpha_e 0.1=$D/ae01_fwd:forward" "alpha_e 0.2 (reference)=$D/vref_fwd:forward" \
      "alpha_e 0.3=$D/ae03_fwd:forward" "alpha_e 1.0=$D/ae10_fwd:forward" "SOLPS-ITER, Model 1=$SF:forward" 2>&1 | clean > $R/d_alpha_e.txt
  $PY -I $A/steady.py $D/ae01_fwd $D/vref_fwd $D/ae03_fwd $D/ae10_fwd 2>&1 | clean > $R/steady_scan.txt
  $PY -I $A/peaks.py "alpha_e 0.1=$D/ae01_fwd" "alpha_e 0.2=$D/vref_fwd" "alpha_e 0.3=$D/ae03_fwd" "alpha_e 1.0=$D/ae10_fwd" \
      "SOLPS-ITER Model 1, forward=$SF" 2>&1 | clean > $R/peaks_scan.txt
  ;;
*) echo "usage: $0 pair|scan"; exit 2 ;;
esac
echo "$(date '+%F %T') analyse_visc $1 done" >> $D/queue.log
