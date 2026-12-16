#!/usr/bin/env bash
# Reproduce every table, figure and statistic of the CoCoSu manuscript from data/.
# Usage:  bash run_all.sh            (5,000 permutations, as in the manuscript)
#         COCOSU_NPERM=100000 bash run_all.sh   (high-precision permutation check)
set -euo pipefail
cd "$(dirname "$0")"
PY=$(command -v python3 || command -v python)

if [ ! -f data/cocosu_analysis_dataset.csv ]; then
  echo "data/cocosu_analysis_dataset.csv not found. Build it from the raw export with:" >&2
  echo "  $PY scripts/00_deidentify_raw_data.py <raw_export.xlsx>" >&2
  exit 1
fi
mkdir -p outputs/tables outputs/figures outputs/stats
cd scripts
for s in 01_tables1_2_fig1_fig2 02_seasonality 03_age_patterns 04_symptom_associations 05_codetection 06_vaccination_hiv 08_age_spline_knots 07_source_data_workbook; do
  echo "==> $s"
  "$PY" "$s.py" > "../outputs/stats/log_$s.txt" 2>&1 || { echo "FAILED: $s (full log: outputs/stats/log_$s.txt)" >&2; tail -n 15 "../outputs/stats/log_$s.txt" >&2; exit 1; }
done
echo "Done. Tables: outputs/tables  Figures: outputs/figures  Statistics: outputs/stats"
