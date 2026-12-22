#!/usr/bin/env python3
# prune a large tree (here, a published concatenation tree) to the leaf set of a
# 100-taxon subsample; used for birds and plants
"""Restrict a larger tree to the leaf set of a smaller (e.g. proportional) tree.
Usage:
    python restrict_to_subsample.py REFERENCE_TREE TARGET_TREE [-o OUTPUT_TREE]
    For plants: python restrict_to_subsample.py plants_100taxa_astral.tre 1kp_concatenation.tre -o plants_100taxa_concatenation.tre
"""
import argparse
import os
import sys

import treeswift


def leaf_labels(tree):
    return set(leaf.label for leaf in tree.traverse_leaves())


def restrict_leafset(reference_path, target_path, output_path=None):
    reference = treeswift.read_tree_newick(reference_path)
    target = treeswift.read_tree_newick(target_path)

    ref_leaves = leaf_labels(reference)
    target_leaves = leaf_labels(target)

    print(f"Reference leaves: {len(ref_leaves)} ({reference_path})")
    print(f"Target leaves:    {len(target_leaves)} ({target_path})")

    missing = ref_leaves - target_leaves
    if missing:
        print(
            f"WARNING: {len(missing)} reference leaves are not present in the "
            f"target tree and cannot be kept:",
            file=sys.stderr,
        )
        for m in sorted(missing):
            print(f"  MISSING: {m}", file=sys.stderr)

    keep = ref_leaves & target_leaves
    pruned = target.extract_tree_with(keep)
    pruned_leaves = leaf_labels(pruned)

    if output_path is None:
        base, ext = os.path.splitext(target_path)
        output_path = f"{base}_restricted_{len(pruned_leaves)}{ext or '.tre'}"

    pruned.write_tree_newick(output_path, hide_rooted_prefix=True)

    print(f"Restricted tree leaves: {len(pruned_leaves)}")
    print(f"Identical to reference leaf set: {pruned_leaves == ref_leaves}")
    print(f"Written to: {output_path}")
    return output_path


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("reference_tree",
                        help="Smaller tree whose leaf set should be kept")
    parser.add_argument("target_tree",
                        help="Larger tree to prune down to the reference leaf set")
    parser.add_argument("-o", "--output", default=None,
                        help="Output path (default: <target>_restricted_<N>.<ext>)")
    args = parser.parse_args()
    restrict_leafset(args.reference_tree, args.target_tree, args.output)


if __name__ == "__main__":
    main()
