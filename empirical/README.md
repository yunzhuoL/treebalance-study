This folder contains scripts for reproducing empirical results in the study.

**Step 1:** Subsample to 100 taxa; See [here](subsample/README.md)

**Step 2:** Prepare and pruning datasets; See [here](prepare_datasets/README.md)

**Step 3:** Estimate species trees; See [here](estimate_species_tree/README.md)

**Step 4:** Estimate branch support using CASTER-pair, CASTER-site, IQ-TREE2 and ASTRAL-III; See [here](estimate_branch_support/README.md)

**Step 5:** Make CSVs for plotting; See [here](analysis/README.md)

**Step 6:** Put data into tables:
```
cd tables
bash generate_tables.sh
cd ..
```

**Step 7:** Plot data for figures:
```
cd figures/main_figures
bash generate_main_figures.sh

cd ../supplement_figures
bash generate_supplement_figures.sh
```

**Data folders**
* [`treefiles`](./treefiles) contains all the tree files in newick format.
* [`csvs`](./csvs/) contains the data for plotting and making tables.
* [`tex`](./tables/tex/) contains select tables in latex format.
* [`main_figures`](./figures/main_figures/svg) and [`supplement_figures`](./figures/supplement_figures/svg/) contains plots for figures in the main maunscript and supplement respectively.
