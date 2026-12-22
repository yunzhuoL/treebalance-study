This folder contains scripts for reproducing simulations for the baseline experiments.
The other experiments can be reproduced by changing model parameters as described in the paper.
Also note that my paths are hard-coded (except for figures), so these need to be modified.

**Step 1:** Simulate true species trees
```
cd true_species_tree
bash generate_species_tree.sh
cd ..
```

**Step 2:** Simulate true gene trees under the MSC with SimPhy
```
cd true_gene_tree
bash generate_gene_trees.sh
cd ..
```

**Step 3:** Simulate sequences from true gene trees
```
cd sequences
bash simulate_sequences.sh
cd ..
```

**Step 4:** Estimate gene trees with IQ-TREE2
```
cd estimated_gene_tree
bash estimate_gene_trees.sh
cd ..
``` 

**Step 5:** Estimate species trees
```
cd estimated_species_tree
bash estimate_species_trees.sh
cd ..
```

**Step 6:** Score estimated species trees with CASTER-pair and CASTER-site
```
cd score_estimated_species_trees_with_caster
bash run_rescoring.sh
cd ..
``` 

**Step 7:** Make CSVs for plotting; See [here](analysis/README.md)

**Step 8:** Plot data for figures; See [here](figures/README.md)

**Data folders**
* [`csvs`](./csvs/) contains the data for plotting and making tables.
* [`main_figures`](./figures/main_figures/svg) and [`supplement_figures`](./figures/supplement_figures/svg/) contains plots for figures in the main maunscript and supplement respectively.