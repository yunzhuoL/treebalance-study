This directory contains scripts for creating CSVs for the baseline experiment.
Note my paths are hard-coded, so these need to be modified.

**Step 1:** Calculate ILS level from true gene trees and true species trees. Also calculate GTEE level from true and estimated gene trees.
```
cd analysis
bash 01_ILS_GTEE_calculation.sh
```

**Step 2:** Calculate the RF distance between true and estimated species trees, and calculate the shape (CCI) of true and estimated species trees. Prior to CCI calculation, all trees are re-rooted at the outgroup taxon (labeled either `t0` or `0`) and then the outgroup taxon is removed.
```
bash 02_RF_shape_calculation.sh
```

**Step 3:** Calculate the shape (CCI) of true gene trees versus true species trees etc. Prior to CCI calculation, all trees are re-rooted at the outgroup taxon (either `t0/t0_0_0` or `0/0_0_0`) and then the outgroup taxon is removed.
```
Rscript 03_calculate_gene_tree_balance_dropfailed.r
```

**Step 4:** Extract CASTER scores from log file.
```
bash 04_gather_scores.sh
cd ..
```
