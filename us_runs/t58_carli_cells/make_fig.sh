#!/bin/bash
# Figure of the same-cells comparison (forward field): Hermes-3 on Carli's cells against his SOLPS-ITER runs
# and the measurements. usage (from us_runs/): bash t58_carli_cells/make_fig.sh
cd /home/shanahan/hermes-3-unstructured/us_runs
export MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 HDF5_USE_FILE_LOCKING=FALSE
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python
S=tcvx21/solps_carli2026; G=$S/baserun/b2fgmtry; C="@@t58_carli_cells/carli_cells_sep0.grd.nc@@grid"
$PY -I tcvx21/paperfigs.py profiles figs_audit/fig_tcv_samecells_forward \
  "Hermes-3 on his cells, his settings, neutrals at T\$_i\$=t58_carli_cells/ccTCt_fwd$C" \
  "Hermes-3 on his cells, reference physics=t58_carli_cells/ccT_fwd$C" \
  "As the solid line, limit on the neutral flux doubled=t58_carli_cells/ccTCtL3_fwd$C" \
  "SOLPS-ITER, fluid neutrals=solps:$S/calibration/Model_1::$G" \
  "SOLPS-ITER, kinetic neutrals and carbon=solps:$S/calibration/Model_1_kinetic::$G" --field forward 2>&1 \
  | /usr/bin/grep -v "Warning\|warn\|nx = \|^[0-9]*$" | tail -4
