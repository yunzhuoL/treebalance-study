This folder contains scripts for scoring estimated species trees.
Note that my paths are hard-coded, so these need to be modified.

**1)** Copy reference trees to estimated species trees folder so reference trees can also be scored
```
cp ../subsample/birds/birds_100taxa_concatenation_rooted.tre /fs/cbcb-lab/ekmolloy/yliu1276/final_bio/full_data/birds/estimated-species-trees/reference.tree

cp ../subsample/fish/fish_100taxa.tre /fs/cbcb-lab/ekmolloy/yliu1276/final_bio/full_data/fish/estimated-species-trees/reference.tree

# frog tip labels end in the family (Genus_species_Family); remove it to match the gene trees
sed -E 's/_[A-Z][a-z]+:/:/g' ../subsampling/frogs/frogs_100taxa.tre > /fs/cbcb-lab/ekmolloy/yliu1276/final_bio/full_data/frogs/estimated-species-trees/reference.tree

cp ../subsample/plants/plants_100taxa_concatenation_rooted.tre /fs/cbcb-lab/ekmolloy/yliu1276/final_bio/full_data/plants/estimated-species-trees/reference.tree
```

**2)** Submit jobs
```
bash estimate_branch_support.sh
```
