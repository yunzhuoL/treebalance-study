# Note: We initially ran subsampling and apply the leaves restriction to ASTRAL tree.
# Later we used script restrict_to_subsample.py to obtain the tree used in our study: 100-taxa subsampled concatenation tree. Subsampling is independent of tree topology.
# Birds (Bird 10K dated tree): proportional subsampling by order; this dated tree is astral tree.
import treeswift
import csv
import random
import math

TARGET_FULL = 100
SEED_FULL = 42

tree_path = "63K_dated.tre"
family_order_file = "./41586_2024_7323_MOESM4_ESM.txt"
outpath_full = "birds_100taxa_dated.tre"

all_taxon_to_order = {}
with open(family_order_file, "r") as f:
    reader = csv.DictReader(f, delimiter="\t")
    for row in reader:
        all_taxon_to_order[row["taxa"]] = row["order"]

nex_f = treeswift.read_tree_nexus(tree_path)
tree_f = nex_f["TREE1"]
all_in_tree = set(all_taxon_to_order.keys()) & set(l.label for l in tree_f.traverse_leaves())
print(f"Total taxa in tree: {len(all_in_tree)}")

full_order_to_taxa = {}
for taxon in all_in_tree:
    o = all_taxon_to_order[taxon]
    full_order_to_taxa.setdefault(o, []).append(taxon)

print(f"Orders: {len(full_order_to_taxa)}")

totals_f = {o: len(t) for o, t in full_order_to_taxa.items()}
grand_f = sum(totals_f.values())

exact_f = {o: (n / grand_f) * TARGET_FULL for o, n in totals_f.items()}
quotas_f = {o: math.floor(v) for o, v in exact_f.items()}
rem_f = TARGET_FULL - sum(quotas_f.values())
rems_f = sorted(exact_f.keys(), key=lambda o: exact_f[o] - quotas_f[o], reverse=True)
for o in rems_f[:rem_f]:
    quotas_f[o] += 1

for o in quotas_f:
    quotas_f[o] = min(quotas_f[o], len(full_order_to_taxa[o]))

for o in quotas_f:
    if quotas_f[o] == 0:
        quotas_f[o] = 1
excess_f = sum(quotas_f.values()) - TARGET_FULL
trimmable_f = sorted(quotas_f.keys(), key=lambda o: -quotas_f[o])
i_f = 0
while excess_f > 0:
    o = trimmable_f[i_f % len(trimmable_f)]
    if quotas_f[o] > 1:
        quotas_f[o] -= 1
        excess_f -= 1
    i_f += 1

# Orders with equal species counts tie in the rounding/trimming above, this makes sure tie-breaking 
# is the same every time.
TIED_QUOTAS = {
    "Psittaciformes": 2, "Procellariiformes": 2, "Piciformes": 1, "Gruiformes": 2,
    "Coraciiformes": 2, "Cuculiformes": 1, "Accipitriformes": 2, "Anseriformes": 1,
}
quotas_f.update(TIED_QUOTAS)
assert sum(quotas_f.values()) == TARGET_FULL

print(f"\nProportional quotas (target={TARGET_FULL}):")
for o in sorted(quotas_f, key=lambda x: -quotas_f[x]):
    print(f"  {o:30s} {quotas_f[o]:3d}  (from {totals_f[o]})")
print(f"  {'Total':30s} {sum(quotas_f.values()):3d}")

random.seed(SEED_FULL)
sampled_full = set()
for o in sorted(full_order_to_taxa):
    n = quotas_f[o]
    if n == 0:
        continue
    chosen = random.sample(sorted(full_order_to_taxa[o]), n)
    sampled_full.update(chosen)

print(f"\nTotal sampled: {len(sampled_full)}")

nex_f2 = treeswift.read_tree_nexus(tree_path)
tree_f2 = nex_f2["TREE1"]
sub_full = tree_f2.extract_tree_with(sampled_full)

remaining_full = [l.label for l in sub_full.traverse_leaves()]
print(f"Taxa in full downsampled tree: {len(remaining_full)}")

leaf_labels_full = sorted(l.label for l in sub_full.traverse_leaves())
sub_full.write_tree_newick(outpath_full, hide_rooted_prefix=True)

print(f"\nFull downsampled tree written to: {outpath_full}")
print(f"  {len(leaf_labels_full)} taxa, Newick format")