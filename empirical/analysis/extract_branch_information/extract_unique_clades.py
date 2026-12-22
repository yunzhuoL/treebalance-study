import treeswift
import sys
from pathlib import Path
from collections import defaultdict


def get_canonical_bipartition(node, all_leaves):
    """Returns the canonical split (smaller side of the bipartition) as a frozenset,
    or None if the split is trivial (a single leaf or the whole tree)."""
    side1 = frozenset(leaf.label for leaf in node.traverse_leaves())
    side2 = all_leaves - side1

    # Ignore trivial splits (root or terminal branches)
    if len(side1) <= 1 or len(side2) <= 1:
        return None

    # Canonicalize: pick the smaller set; break ties lexicographically
    if len(side1) < len(side2):
        return side1
    elif len(side2) < len(side1):
        return side2
    else:
        return side1 if sorted(side1) < sorted(side2) else side2


def build_bipartition_map(tree):
    """Maps every non-trivial canonical bipartition in `tree` to its node.label."""
    all_leaves = frozenset(leaf.label for leaf in tree.traverse_leaves())
    bipart_map = {}
    for node in tree.traverse_levelorder():
        if node.is_leaf() or node.is_root():
            continue
        bipart = get_canonical_bipartition(node, all_leaves)
        if bipart is not None:
            bipart_map[bipart] = node.label
    return bipart_map


def parse_iqtree_support(label):
    if not label:
        return "NA"
    support = float(label.split('/')[1])
    return f"{support:.2f}"


def parse_astral3_support(label):
    if not label:
        return "NA,NA,NA"
    data = dict(pair.split('=') for pair in label.strip('[]').split(';'))
    pp = float(data['pp1'])
    q1 = float(data['q1'])
    q2 = float(data['q2'])
    q3 = float(data['q3'])
    en = float(data['EN'])
    return f"{pp:.2f},{q1:.2f}/{q2:.2f}/{q3:.2f},{en:.0f}"


def parse_caster_support(label):
    if not label:
        return "NA"
    support = float(label)
    return f"{support:.0f}"


# SET UP
outfile = "clade_information.csv"
outf = Path(outfile)
if outf.exists():
    sys.exit(f"Error: {outfile} already exists.")

indir = "rooted_trees"
outdir = "clade-labeled"
Path(outdir).mkdir(parents=True, exist_ok=True)

iqdir = "rescored_iqtree_abayes"
a3dir = "rescored_astral-iii_t2"
csdir = "rescored_caster-site"
cpdir = "rescored_caster-pair"

methods = [
    "reference",
    "tree-qmc",
    "wtree-qmc",
    "astral-iv",
    "wastral",
    "caster-site",
    "caster-pair",
]

# Read all trees into dictionaries keyed by method name
trees = {}
iq_maps = {}
a3_maps = {}
cs_maps = {}
cp_maps = {}

for method in methods:
    trees[method] = treeswift.read_tree_newick(f"{indir}/{method}.topology.rooted.tree")
    iq_maps[method] = build_bipartition_map(
        treeswift.read_tree_newick(f"{iqdir}/{method}.treefile")
    )
    a3_maps[method] = build_bipartition_map(
        treeswift.read_tree_newick(f"{a3dir}/{method}.topology.scored.tree")
    )
    cs_maps[method] = build_bipartition_map(
        treeswift.read_tree_newick(f"{csdir}/{method}.topology.scored.tree")
    )
    cp_maps[method] = build_bipartition_map(
        treeswift.read_tree_newick(f"{cpdir}/{method}.topology.scored.tree")
    )

# Find unique non-trivial bipartitions and relabel trees with bipartition ID
bipart2index = {}
index2bipart = {}
index2methods = defaultdict(set)
index = 0

for method in methods:
    tree = trees[method]
    all_leaves = frozenset(leaf.label for leaf in tree.traverse_leaves())

    for node in tree.traverse_levelorder():
        if node.is_leaf() or node.is_root():
            continue

        bipart = get_canonical_bipartition(node, all_leaves)
        if bipart is None:
            continue

        if bipart not in bipart2index:
            bipart2index[bipart] = index
            index2bipart[index] = bipart
            index += 1

        ci = bipart2index[bipart]
        index2methods[ci].add(method)
        node.label = str(ci)

    tree.write_tree_newick(f"{outdir}/{method}.tree")

# Write results to CSV
with open(outfile, 'w') as f:
    f.write("clade_id,method,iqtree_abayes,astral3_pp,astral3_quartets,astral3_en,caster_site,caster_pair\n")

    for index in sorted(index2bipart):
        bipart = index2bipart[index]

        # Iterate in canonical method order, filtering to methods containing this bipartition
        for method in methods:
            if method not in index2methods[index]:
                continue

            iq = parse_iqtree_support(iq_maps[method].get(bipart))
            a3 = parse_astral3_support(a3_maps[method].get(bipart))
            cs = parse_caster_support(cs_maps[method].get(bipart))
            cp = parse_caster_support(cp_maps[method].get(bipart))

            f.write(f"{index},{method},{iq},{a3},{cs},{cp}\n")

