#!/usr/bin/env bash
# Run the whole pipeline (steps 0-3). Usage:
#   bash run_all.sh                         # input Excel expected next to this folder (../VT_Barley_proteomics_summary_20260522.xlsx)
#   bash run_all.sh /path/to/input.xlsx     # or give its path
#   PYTHON=/path/to/python bash run_all.sh  # choose the Python interpreter (default: python3)
set -euo pipefail
cd "$(dirname "$0")"
PY=${PYTHON:-python3}
export PYTHONWARNINGS=ignore
mkdir -p results figures/enrichment
bash scripts/00_download_annotation.sh                          # annotation/ (skips files already present)
$PY scripts/01_prepare_and_stats.py "$@" | tee results/01_log.txt # filter, impute, statistics
$PY scripts/02_annotate_MorexV3.py       | tee results/02_log.txt # MorexV3 GO / Arabidopsis / KEGG annotation
$PY scripts/03_figures_and_GO.py         | tee results/03_log.txt # figures, Venn, GO + KEGG enrichment, Excel
