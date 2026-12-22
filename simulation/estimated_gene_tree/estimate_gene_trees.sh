#!/bin/bash
set -e

# 1. estimate gene trees
sbatch run_iqtree.sbatch

# after this step, we re-organize the data folder structure using the below command and script
# sequences 
cd /fs/cbcb-lab/ekmolloy/yliu1276/125bp/
python3 backup-raw_seq.py

# true gene trees, true species trees
cd /fs/nexus-scratch/yliu1276/trees_with_outgroup_filtered_random/
python3 backup.py

# estimated gene trees tar file were first downloaded to local, then upload the re-organized file to cluster
cd /Users/benny/Documents/Lab/TreeBalance/7.11/Simulation/estimated_gene_trees/125bp
python3 backup-est-gene-trees.py

# 2. add support to iqtree output files
Rscript add_support.R

# 3. contract branches with low support for ASTRAL-III
python3 contract_low_support.py
