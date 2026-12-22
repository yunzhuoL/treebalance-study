#!/bin/bash
set -e
cd "$(dirname "$0")"

python3 subsample.py
python3 restrict_to_subsample.py plants_100taxa_astral.tre 1kp_concatenation.tre -o plants_100taxa_concatenation.tre
Rscript root_tree.R
