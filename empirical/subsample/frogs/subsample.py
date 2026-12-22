# Frogs (164-species chronogram): proportional subsampling by family
# non-anuran outgroup families are pooled into one 'Outgroup' group

import treeswift
import math
import random

SEED = 42
TARGET = 100

tree_path = "Chronogram_164sp.tre"
outpath = "frogs_100taxa.tre"

tree = treeswift.read_tree_newick(tree_path)
leaves = sorted(l.label for l in tree.traverse_leaves())
print(f"Tree has {len(leaves)} taxa")


outgroup_families = {
    "Latimeriidae", "Protopteridae",   # fish
    "Hominidae", "Crocodylidae", "Phasianidae",  # amniotes
    "Ichthyophiidae",                  # caecilian
    "Hynobiidae", "Cryptobranchidae",  # salamanders
}

fam_to_taxa = {}
for label in leaves:
    family = label.split("_")[-1]
    if family in outgroup_families:
        group = "Outgroup"
    else:
        group = family
    fam_to_taxa.setdefault(group, []).append(label)

total_label = "TOTAL"
print(f"\nOriginal counts per family ({len(fam_to_taxa)} groups):")
for fam in sorted(fam_to_taxa, key=lambda x: -len(fam_to_taxa[x])):
    print(f"  {fam:30s} {len(fam_to_taxa[fam]):4d}")
print(f"  {total_label:30s} {sum(len(v) for v in fam_to_taxa.values()):4d}")


totals = {f: len(taxa) for f, taxa in fam_to_taxa.items()}
grand_total = sum(totals.values())

exact = {f: (n / grand_total) * TARGET for f, n in totals.items()}
quotas = {f: math.floor(v) for f, v in exact.items()}

remainder = TARGET - sum(quotas.values())
remainders = sorted(exact.keys(), key=lambda f: exact[f] - quotas[f], reverse=True)
for f in remainders[:remainder]:
    quotas[f] += 1

for f in quotas:
    quotas[f] = min(quotas[f], len(fam_to_taxa[f]))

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
    print(f"  {fam:30s} {totals[fam]:4d} → {quotas[fam]:3d}")
print(f"  {total_label:30s} {grand_total:4d} → {sum(quotas.values()):3d}")


random.seed(SEED)
remaining = []
for fam, taxa in fam_to_taxa.items():
    sampled = sorted(random.sample(taxa, quotas[fam]))
    remaining.extend(sampled)

remaining.sort()
print(f"\nSampled {len(remaining)} taxa")

keep = set(remaining)
sub = tree.extract_tree_with(keep)

sub.write_tree_newick(outpath, hide_rooted_prefix=True)

print(f"\nSubsampled tree written to: {outpath}")
print(f"  {len(remaining)} taxa, Newick format")
print(f"  Classification: Family (from tree labels, non-anuran outgroups merged)")