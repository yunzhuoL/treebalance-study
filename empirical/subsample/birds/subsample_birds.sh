#!/bin/bash
set -e
cd "$(dirname "$0")"

python3 subsample.py
python3 restrict_to_subsample.py birds_100taxa_dated.tre 63K_concatenation.tre -o birds_100taxa_concatenation.tre
Rscript root_tree.R
