# Fish (Characoidei, 75% matrix RAxML tree): proportional subsampling by family
# outgroup families are pooled into one 'Outgroup' group
import treeswift
import csv
import math
import random
import sys
from pathlib import Path

SEED = 42
TARGET = 100

tsv_path = "characoid_genus_to_family.tsv"
tree_path = "75-RAxML.tre"
outpath = "fish_100taxa.tre"

tmp_path = Path(outpath)
if tmp_path.is_file():
    sys.exit("Output file already exists. Exiting.")


genus_to_family = {}
genus_to_order = {}
with open(tsv_path) as f:
    reader = csv.DictReader(f, delimiter="\t")
    for row in reader:
        genus_to_family[row["genus"]] = row["family"]
        genus_to_order[row["genus"]] = row["order"]
print(f"Loaded {len(genus_to_family)} mappings")


nex = treeswift.read_tree_nexus(tree_path)
tree = nex["tree_1"]
leaves = sorted(l.label for l in tree.traverse_leaves())
print(f"Tree has {len(leaves)} taxa")

family_to_taxa = {}
unmapped = []

for label in leaves:
    genus = label.split("_")[0]
    family = genus_to_family.get(genus, None)
    if family is None:
        unmapped.append(label)
    else:
        family_to_taxa.setdefault(family, []).append(label)

if unmapped:
    print(f"WARNING: {len(unmapped)} taxa not in genus->family mapping: {unmapped}")

outgroup_families = {
    "Citharinidae", "Distichodontidae",
    "Astroblepidae", "Callichthyidae", "Heptapteridae", "Loricariidae",
    "Pimelodidae", "Pseudopimelodidae", "Scoloplacidae", "Trichomycteridae",
    "Rhamphichthyidae",
    "Cyprinidae",
}

outgroup_taxa = []
for fam in list(family_to_taxa.keys()):
    if fam in outgroup_families:
        outgroup_taxa.extend(family_to_taxa.pop(fam))

if outgroup_taxa:
    family_to_taxa["Outgroup"] = outgroup_taxa

total_label = "TOTAL"
print(f"\nOriginal counts per family ({len(family_to_taxa)} groups):")
for fam in sorted(family_to_taxa, key=lambda x: -len(family_to_taxa[x])):
    print(f"  {fam:30s} {len(family_to_taxa[fam]):4d}")
print(f"  {total_label:30s} {sum(len(v) for v in family_to_taxa.values()):4d}")

totals = {f: len(taxa) for f, taxa in family_to_taxa.items()}
grand_total = sum(totals.values())

exact = {f: (n / grand_total) * TARGET for f, n in totals.items()}
quotas = {f: math.floor(v) for f, v in exact.items()}

remainder = TARGET - sum(quotas.values())
remainders = sorted(exact.keys(), key=lambda f: exact[f] - quotas[f], reverse=True)
for f in remainders[:remainder]:
    quotas[f] += 1

for f in quotas:
    quotas[f] = min(quotas[f], len(family_to_taxa[f]))

for f in quotas:
    if quotas[f] == 0:
        quotas[f] = 1

excess = sum(quotas.values()) - TARGET
trimmable = sorted(quotas.keys(), key=lambda f: -quotas[f])
i = 0
while excess > 0:
    f = trimmable[i % len(trimmable)]
    if quotas[f] > 1:
        quotas[f] -= 1
        excess -= 1
    i += 1

print(f"\nQuotas (target {TARGET}):")
for fam in sorted(quotas, key=lambda x: -quotas[x]):
    print(f"  {fam:30s} {totals[fam]:4d} -> {quotas[fam]:3d}")
print(f"  {total_label:30s} {grand_total:4d} -> {sum(quotas.values()):3d}")

random.seed(SEED)
remaining = []
for fam, taxa in family_to_taxa.items():
    sampled = sorted(random.sample(taxa, quotas[fam]))
    remaining.extend(sampled)

remaining.sort()
print(f"\nSampled {len(remaining)} taxa")

keep = set(remaining)
sub = tree.extract_tree_with(keep)

sub.write_tree_newick(outpath, hide_rooted_prefix=True)

print(f"\nSubsampled tree written to: {outpath}")
print(f"  {len(remaining)} taxa, Newick format")
