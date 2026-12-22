# Note: We initially ran subsampling and apply the leaves restriction to ASTRAl tree. 
# Later we used script restrict_to_subsample.py to obtain the tree used in our study: 100-taxa subsampled concatenation tree. Subsampling is independent of tree topology.
# Plants (1KP ASTRAL tree): proportional subsampling by clade

import treeswift
import csv
import random
import math

SEED = 42
TARGET = 100

TREE_PATH = "1kp_astral_rooted.tre"
CLADE_TSV = "clade_dictionary_edit.tsv"
outpath = "plants_100taxa_astral.tre"

code_to_clade = {}
with open(CLADE_TSV, "r") as f:
    for line in f:
        parts = line.strip().split("\t")
        if len(parts) >= 3:
            code_to_clade[parts[0]] = parts[2]

print(f"Clade dictionary: {len(code_to_clade)} entries, "
      f"{len(set(code_to_clade.values()))} unique clades")

tree = treeswift.read_tree_newick(TREE_PATH)
all_labels = set(l.label for l in tree.traverse_leaves())
print(f"ASTRAL tree: {len(all_labels)} taxa")

clade_to_taxa = {}
unmapped = []
for label in all_labels:
    clade = code_to_clade.get(label)
    if clade is None:
        unmapped.append(label)
    else:
        clade_to_taxa.setdefault(clade, []).append(label)

if unmapped:
    print(f"WARNING: {len(unmapped)} taxa not in clade dictionary: {unmapped}")

print(f"\nOriginal counts per clade ({len(clade_to_taxa)} clades):")
for c in sorted(clade_to_taxa, key=lambda x: -len(clade_to_taxa[x])):
    print(f"  {c:45s} {len(clade_to_taxa[c]):4d}")
print(f"  {'TOTAL':45s} {sum(len(v) for v in clade_to_taxa.values()):4d}")

totals = {c: len(taxa) for c, taxa in clade_to_taxa.items()}
grand_total = sum(totals.values())

exact = {c: (n / grand_total) * TARGET for c, n in totals.items()}
quotas = {c: math.floor(v) for c, v in exact.items()}

remainder = TARGET - sum(quotas.values())
remainders = sorted(exact.keys(), key=lambda c: exact[c] - quotas[c], reverse=True)
for c in remainders[:remainder]:
    quotas[c] += 1

for c in quotas:
    quotas[c] = min(quotas[c], len(clade_to_taxa[c]))

for c in quotas:
    if quotas[c] == 0:
        quotas[c] = 1

excess = sum(quotas.values()) - TARGET
trimmable = sorted(quotas.keys(), key=lambda c: -quotas[c])
i = 0
while excess > 0:
    c = trimmable[i % len(trimmable)]
    if quotas[c] > 1:
        quotas[c] -= 1
        excess -= 1
    i += 1

print(f"\nProportional quotas (target={TARGET}):")
for c in sorted(quotas, key=lambda x: -quotas[x]):
    print(f"  {c:45s} {quotas[c]:3d}  (from {totals[c]})")
print(f"  {'TOTAL':45s} {sum(quotas.values()):3d}")

random.seed(SEED)
sampled_taxa = set()
# Fix the clade order so the same seed gives the same sample on every run.
CLADE_ORDER = [
    "Chlorophyta", "CRPT grade", "Chromista", "Monocots", "Gymnosperms", "Mosses",
    "Rhodophyta", "Streptophyte Algae", "Hornworts", "Asterids", "Caryophyllales",
    "Rosids", "Saxifragales", "Monilophytes", "Chloranthales", "Liverworts",
    "Lycophytes", "Glaucophyta", "ANA grade", "Magnoliids", "Santalales",
]
assert set(CLADE_ORDER) == set(clade_to_taxa)
for c in CLADE_ORDER:
    n = quotas[c]
    chosen = random.sample(sorted(clade_to_taxa[c]), n)
    sampled_taxa.update(chosen)

print(f"\nTotal sampled: {len(sampled_taxa)}")

sub = tree.extract_tree_with(sampled_taxa)
remaining = sorted(l.label for l in sub.traverse_leaves())
print(f"Taxa in subsampled tree: {len(remaining)}")

sub.write_tree_newick(outpath, hide_rooted_prefix=True)

print(f"\nSubsampled tree written to: {outpath}")
print(f"  {len(remaining)} taxa, Newick format")