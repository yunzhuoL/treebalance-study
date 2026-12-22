#!/bin/bash
set -e
mkdir -p svg

# 1. Species tree assessment figure
# compute_s_tree_metrics.r needs the simulated trees; its CSVs are in csvs/supplement/
# Rscript compute_s_tree_metrics.r
Rscript s_tree_assessment.r

# 2. ILS and GTEE figure
Rscript ils_gtee_supplement.r

# 3. result box plot figure
Rscript plot_RF_supplement.r
Rscript plot_colless_supplement.r