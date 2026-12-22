#!/bin/bash
set -e

#exit

cd ../treefiles/birds/estimated-species-trees/

mkdir -p clade-labeled
python3 ../../../analysis/extract_branch_information/extract_unique_clades_no_abayes.py

mv clade_information.csv ../../../csvs/birds_clade_information.csv

cd ../../../analysis/

for data in "fish" "plants" "frogs"; do

cd ../treefiles/${data}/estimated-species-trees/

mkdir -p clade-labeled
python3 ../../../analysis/extract_branch_information/extract_unique_clades.py

mv clade_information.csv ../../../csvs/${data}_clade_information.csv

cd ../../../analysis/

done
