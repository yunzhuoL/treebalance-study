#!/bin/bash
set -e
mkdir -p svg

# change path in the script from base -> nomod/reverse/all-reverse for other 3 cases.
Rscript 1_plot_ils_x-bins.r
Rscript 2_plot_gtee_x-bins.r
Rscript 3_plot_rf_distance_x-bins_v2.r
Rscript 4_plot_colless_diff-x-bins_v2.r

# plot two caster scores panel
Rscript plot_caster_pair_scores_x-bins.r
Rscript plot_caster_site_scores_x-bins.r

# plot gene tree balance figure
Rscript plot_gene_tree_balance_dropfailed_3cases.r
