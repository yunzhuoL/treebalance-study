#!/bin/bash
set -e

# 1. generate simphy trees
simphy -i pool_simphy_2M.conf -O /Users/benny/Documents/Lab/TreeBalance/Final/5.22/pool_simphy_200reps

# 2. generate Ford's alpha trees and pick initial trees
Rscript gen_s_trees.R

# 3. initialize the branch lengths
python3 create_mcmc_starting_trees.py

# 4. run RevBayes MCMC
python3 run_mcmc.py

# 5. add outgroups to the trees
Rscript addOutgroup.R
