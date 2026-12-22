#!/bin/bash
set -e
cd "$(dirname "$0")"

python3 01_prune_and_prepare.py
# --wait: wait for the IQ-TREE job to finish before using its gene trees
sbatch --wait 02_run_iqtree.sbatch

#Before running the species tree methods, we concatenated all gene trees in pipeline_output/iqtree_output/ into one file, concatenate_gene_tree.trees,
#and then ran 03_add_support.R on it to get cleaned_gene_trees.trees.

cd /fs/cbcb-lab/ekmolloy/yliu1276/final_bio/plants/pipeline_output/

mkdir -p /fs/cbcb-lab/ekmolloy/yliu1276/final_bio/full_data/plants/

find ./iqtree_output/ -name "*.treefile" | xargs cat > /fs/cbcb-lab/ekmolloy/yliu1276/final_bio/full_data/plants/concatenate_gene_tree.trees

# We also listed the paths of all alignments in pipeline_output/pruned_seqs/ in input_fasta_list.txt using command:
find "$PWD/pruned_seqs" -name "*.fasta" > /fs/cbcb-lab/ekmolloy/yliu1276/final_bio/full_data/plants/input_fasta_list.txt

cd -
Rscript 03_add_support.R
