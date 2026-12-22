# Butterflies & moths (Lepidoptera dated tree): proportional subsampling by superfamily
# outgroup orders are pooled into one 'Outgroup' group

import treeswift
import math
import random

SEED = 42
TARGET = 100

tree_path = "newick_org.tree"
outpath = "lepi_100taxa.tre"
tree = treeswift.read_tree_newick(tree_path)
leaves = sorted(l.label for l in tree.traverse_leaves())
print(f"Tree has {len(leaves)} taxa")

outgroup_orders = {"Coleoptera", "Diptera", "Trichoptera", "Mecoptera", "Siphonaptera"}

sf_to_taxa = {}
for label in leaves:
    first_field = label.split("_")[0]
    if first_field in outgroup_orders:
        group = "Outgroup"
    else:
        group = first_field
    sf_to_taxa.setdefault(group, []).append(label)

print(f"\nOriginal counts per superfamily ({len(sf_to_taxa)} groups):")
for sf in sorted(sf_to_taxa, key=lambda x: -len(sf_to_taxa[x])):
    print(f"  {sf:30s} {len(sf_to_taxa[sf]):4d}")
total_label = "TOTAL"
print(f"  {total_label:30s} {sum(len(v) for v in sf_to_taxa.values()):4d}")

totals = {sf: len(taxa) for sf, taxa in sf_to_taxa.items()}
grand_total = sum(totals.values())

exact = {sf: (n / grand_total) * TARGET for sf, n in totals.items()}
quotas = {sf: math.floor(v) for sf, v in exact.items()}

remainder = TARGET - sum(quotas.values())
remainders = sorted(exact.keys(), key=lambda sf: exact[sf] - quotas[sf], reverse=True)
for sf in remainders[:remainder]:
    quotas[sf] += 1

for sf in quotas:
    quotas[sf] = min(quotas[sf], len(sf_to_taxa[sf]))

for sf in quotas:
    if quotas[sf] == 0:
        quotas[sf] = 1

excess = sum(quotas.values()) - TARGET
trimmable = sorted(quotas.keys(), key=lambda sf: -quotas[sf])
i = 0
while excess > 0:
    sf = trimmable[i % len(trimmable)]
    if quotas[sf] > 1:
        quotas[sf] -= 1
        excess -= 1
    i += 1

print(f"\nQuotas (target {TARGET}):")
for sf in sorted(quotas, key=lambda x: -quotas[x]):
    print(f"  {sf:30s} {totals[sf]:4d} → {quotas[sf]:3d}")
print(f"  {total_label:30s} {grand_total:4d} → {sum(quotas.values()):3d}")

random.seed(SEED)
remaining = []
for sf, taxa in sf_to_taxa.items():
    sampled = sorted(random.sample(taxa, quotas[sf]))
    remaining.extend(sampled)

remaining.sort()
print(f"\nSampled {len(remaining)} taxa")

keep = set(remaining)
sub = tree.extract_tree_with(keep)

sub.write_tree_newick(outpath,hide_rooted_prefix=True)

print(f"\nSubsampled tree written to: {outpath}")
print(f"  {len(remaining)} taxa, Newick format")
print(f"  Classification: Superfamily (from tree labels, outgroups merged)")