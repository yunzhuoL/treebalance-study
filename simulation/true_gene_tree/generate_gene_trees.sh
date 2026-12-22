#!/bin/bash
set -e

# 0. before running this, we assemble the folder contains all trees.
cp -r /Users/benny/Documents/Lab/TreeBalance/Final/5.22/selected_trees/SimPhy /Users/benny/Documents/Lab/TreeBalance/Final/5.22/trees_with_outgroup/

# 1. simulate true gene trees
python3 gene_tree_gen.py

# 2. calculate gene tree diameter data
Rscript treeDiameter.r

# 3. filter trees based on tree diameter
Rscript filter_trees_random.r
