#!/bin/bash
# Key numbers of every run on Carli's cells (from results/cells_<run>.txt): totals, target peaks, balances.
cd /home/shanahan/hermes-3-unstructured/us_runs/t58_carli_cells
for f in results/cells_*.txt; do
  echo "== $(basename $f .txt | sed 's/cells_//')"
  grep "ions in the grid\|neutrals in the grid\|thermal energy\|peak T_e\|kW\|/s$" "$f" | grep -v "^   [ 0-9]"
done > results/summary.txt
