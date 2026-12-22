#!/usr/bin/env python3
import csv
import os
import sys
import dendropy


SPECIES_TREE = (
    "../../subsampling/birds/birds_100taxa_concatenation.tre" # points to the subsampled tree
)
NAMED_GENE_TREES = (
    "/fs/cbcb-lab/ekmolloy/yliu1276/final_bio/bird10k/63430.named.gene.trees" # point to 63K gene tree file
)
ALIGNMENTS_DIR = "/fs/cbcb-lab/ekmolloy/yliu1276/final_bio/bird10k/63k_alns" # point to the folder lists alignments
OUTPUT_DIR = "/fs/cbcb-lab/ekmolloy/yliu1276/final_bio/bird10k/pipeline_output" # output folder name

def get_species_leaves(species_tree_path):
    tree = dendropy.Tree.get(
        path=species_tree_path,
        schema="newick",
        preserve_underscores=True,
        rooting="default-rooted",
    )
    return set(leaf.taxon.label for leaf in tree.leaf_node_iter())


def treefile_to_fasta(treefile_name):
    base = treefile_name.replace(".treefile", "")
    return (
        base.replace("_1k_", ".1k.")
        .replace("_start", ".start")
        .replace("_fasta", ".fasta")
    )


def parse_fasta(filepath):
    records = []
    with open(filepath) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                records.append((line[1:], ""))
            else:
                records[-1] = (records[-1][0], records[-1][1] + line)
    return records


def tree_to_topology(tree):
    for node in tree:
        node.edge.length = None
        node.label = None
    return tree.as_string(
        schema="newick",
        suppress_rooting=True,
        suppress_edge_lengths=True,
        unquoted_underscores=True,
    ).strip()


def prune_tree(newick_str, keep_taxa):
    try:
        tree = dendropy.Tree.get(
            data=newick_str,
            schema="newick",
            rooting="default-rooted",
            preserve_underscores=True,
        )
    except Exception as e:
        return None, set(), 0, 0, 0

    original_leaves = set(leaf.taxon.label for leaf in tree.leaf_node_iter())
    n_original = len(original_leaves)

    retained = original_leaves & keep_taxa
    to_prune = original_leaves - keep_taxa
    n_retained = len(retained)
    n_pruned = len(to_prune)

    if n_retained < 3:
        return None, set(), n_original, n_retained, n_pruned

    taxa_to_remove = [t for t in tree.taxon_namespace if t.label in to_prune]
    tree.prune_taxa(taxa_to_remove)

    topology = tree_to_topology(tree)
    return topology, retained, n_original, n_retained, n_pruned


def main():
    trees_dir = os.path.join(OUTPUT_DIR, "pruned_trees")
    seqs_dir = os.path.join(OUTPUT_DIR, "pruned_seqs")
    os.makedirs(trees_dir, exist_ok=True)
    os.makedirs(seqs_dir, exist_ok=True)

    print(f"Reading species tree: {SPECIES_TREE}")
    species_leaves = get_species_leaves(SPECIES_TREE)
    print(f"  Species tree has {len(species_leaves)} taxa")

    out_combined_trees = os.path.join(OUTPUT_DIR, "all_pruned_topologies.trees")
    out_stats = os.path.join(OUTPUT_DIR, "prune_stats.csv")

    total = 0
    kept = 0
    skipped = 0
    repruned = []

    with open(NAMED_GENE_TREES) as fin, open(
        out_combined_trees, "w"
    ) as fcombined, open(out_stats, "w", newline="") as fcsv:

        writer = csv.writer(fcsv)
        writer.writerow(
            [
                "gene_name",
                "fasta_file",
                "original_taxa",
                "retained_taxa",
                "pruned_taxa",
                "status",
            ]
        )

        for i, line in enumerate(fin):
            line = line.strip()
            if not line:
                continue
            total += 1

            parts = line.split("\t", 1)
            treefile_name = parts[0]
            newick_str = parts[1]
            gene_name = treefile_name.replace(".treefile", "")
            fasta_name = treefile_to_fasta(treefile_name)

            topology, retained_leaves, n_orig, n_ret, n_pruned = prune_tree(
                newick_str, species_leaves
            )

            if topology is None:
                writer.writerow(
                    [gene_name, fasta_name, n_orig, n_ret, n_pruned, "skipped(<3 taxa)"]
                )
                skipped += 1
                if (i + 1) % 1000 == 0:
                    print(
                        f"  Processed {i + 1} gene trees... (kept {kept}, skipped {skipped})"
                    )
                continue

            fasta_path = os.path.join(ALIGNMENTS_DIR, fasta_name)
            if not os.path.exists(fasta_path):
                writer.writerow([gene_name, fasta_name, n_orig, n_ret, n_pruned, "skipped(no alignment)"])
                skipped += 1
                continue

            records = parse_fasta(fasta_path)
            aln_taxa = set(name for name, _ in records)
            pruned_records = [(n, s) for n, s in records if n in retained_leaves]

            missing_from_aln = retained_leaves - aln_taxa
            if missing_from_aln:
                retained_leaves = retained_leaves & aln_taxa
                pruned_records = [(n, s) for n, s in records if n in retained_leaves]
                if len(retained_leaves) < 3:
                    writer.writerow([gene_name, fasta_name, n_orig, len(retained_leaves), n_pruned, "skipped(aln mismatch)"])
                    skipped += 1
                    continue
                tree = dendropy.Tree.get(
                    data=newick_str, schema="newick",
                    rooting="default-rooted", preserve_underscores=True,
                )
                taxa_to_remove = [t for t in tree.taxon_namespace if t.label not in retained_leaves]
                tree.prune_taxa(taxa_to_remove)
                topology = tree_to_topology(tree)
                repruned.append((gene_name, missing_from_aln))

            fcombined.write(topology + "\n")

            tree_path = os.path.join(trees_dir, gene_name + ".topology.nwk")
            with open(tree_path, "w") as ft:
                ft.write(topology + "\n")

            out_fasta = os.path.join(seqs_dir, fasta_name)
            with open(out_fasta, "w") as ff:
                for name, seq in pruned_records:
                    ff.write(f">{name}\n{seq}\n")

            writer.writerow([gene_name, fasta_name, n_orig, len(retained_leaves), n_pruned, "kept"])
            kept += 1

            if (i + 1) % 1000 == 0:
                print(
                    f"  Processed {i + 1} gene trees... (kept {kept}, skipped {skipped})"
                )

    print(f"\nDone!")
    print(f"  Total: {total}, Kept: {kept}, Skipped: {skipped}")
    print(f"  Re-pruned (tree-alignment mismatch): {len(repruned)}")

    if repruned:
        reprune_log = os.path.join(OUTPUT_DIR, "repruned_genes.txt")
        with open(reprune_log, "w") as f:
            for gene_name, missing_taxa in repruned:
                f.write(f"{gene_name}\t{','.join(sorted(missing_taxa))}\n")
        print(f"  Re-prune log: {reprune_log}")
    print(f"\nOutput:")
    print(f"  Topology trees:   {trees_dir}/")
    print(f"  Combined trees:   {out_combined_trees}")
    print(f"  Pruned sequences: {seqs_dir}/")
    print(f"  Statistics:       {out_stats}")


if __name__ == "__main__":
    main()
