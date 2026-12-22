This folder contains `fit_branch_length.py`, which fits branch lengths (in generations) to a fixed tree topology under a birth-death model. 

**Requirements:** Python 3 with [TreeSwift](https://github.com/niemasd/TreeSwift) (`pip install treeswift`), and [RevBayes](https://revbayes.github.io) with `rb` on `PATH`.

**Example Usage:**
```
cd fit_branch_length
python3 fit_branch_length.py -i demo_trees/0.30-0.45.trees \
                             -h 2000000 \
                             -r 1e-6 \
                             -g 0.25 \
                             --outgroup-name t0 \
                             -o demo_trees/0.30-0.45_fitted_branch_lengths.tree
```
This example takes as input a rooted topology, see [here](./demo_trees/0.30-0.45.tree), and writes an output file with ultrametric branches fitted under a birth-death model. The speciation rate is set to `1e-6` and death rate is set to `0` (default) so it's actually the Yule (birth only) model. The species tree height is set to `2000000` generations. Lastly, an outgroup taxon with label `t0` is added to the input tree with stem equal to 0.25 × the in-group root age (i.e., the species tree height).

**Options** (`python3 fit_branch_length.py --help`):

| Option | Meaning |
|---|---|
| `-i`, `--input <file>` | newick string or file containing newick string (required). |
| `-h`, `--height <integer>` | root age of the input tree, below any outgroup (required) |
| `-r`, `--speciation <float>` | speciation rate (events per linage per generation; required) |
| `-e`, `--extinction <float>` | extinction rate (events per lineage per generation; required; default 0) |
| `-g`, `--outgroup-ratio <float>` | add an outgroup taxon whose stem is the given fraction of the root age, like SimPhy's `-so` (default: no outgroup) |
| `--outgroup-name <string>` | label for the addition of outgroup tax (default `OUT`) |
| `-o`, `--output <file>` | output file (default: print the tree to stdout) |


This script is a re-implementation of the scripts used in our study, see: [create_mcmc_starting_trees.py](../simulation/true_species_tree/create_mcmc_starting_trees.py), [run_mcmc.py](../simulation/true_species_tree/run_mcmc.py) and [addOutgroup.R](../simulation/true_species_tree/addOutgroup.R) in `simulation/true_species_tree/`.
