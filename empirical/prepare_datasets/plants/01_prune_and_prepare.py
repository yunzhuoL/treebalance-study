#!/usr/bin/env python3
import csv
import os
import sys
import dendropy

SPECIES_TREE = "../../subsampling/plants/plants_100taxa_concatenation_rooted.tre"
GENE_TREES_FILE = "/fs/cbcb-lab/ekmolloy/yliu1276/final_bio/plants/Best.FNA2AA-C12.tre" # point to gene tree file
ALIGNMENTS_DIR = "/fs/cbcb-lab/ekmolloy/yliu1276/final_bio/plants/genes" # alignment folder
OUTPUT_DIR = "/fs/cbcb-lab/ekmolloy/yliu1276/final_bio/plants/pipeline_output"


def get_species_leaves(species_tree_path):
    tree = dendropy.Tree.get(
        path=species_tree_path,
        schema="newick",
        preserve_underscores=True,
        rooting="default-rooted",
    )
    return set(leaf.taxon.label for leaf in tree.leaf_node_iter())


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


def prune_tree(tree_string, keep_taxa):
    try:
        tree = dendropy.Tree.get(
            data=tree_string,
            schema="newick",
            rooting="default-rooted",
            preserve_underscores=True,
        )
    except Exception:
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

    return tree, retained, n_original, n_retained, n_pruned


def parse_fasta(fasta_path):
    records = []
    name = None
    seq_parts = []
    with open(fasta_path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(seq_parts)))
                name = line[1:].strip()
                seq_parts = []
            else:
                seq_parts.append(line)
    if name is not None:
        records.append((name, "".join(seq_parts)))
    return records


def get_alignment_folders(alignments_dir):
    return sorted(
        d
        for d in os.listdir(alignments_dir)
        if os.path.isdir(os.path.join(alignments_dir, d)) and not d.startswith(".")
    )


def find_fasta_in_folder(folder_path):
    files = [f for f in os.listdir(folder_path) if not f.startswith(".")]
    if len(files) == 1:
        return os.path.join(folder_path, files[0])
    for f in files:
        if f.endswith((".fasta", ".fa", ".faa")):
            return os.path.join(folder_path, f)
    return os.path.join(folder_path, files[0]) if files else None


def main():
    trees_dir = os.path.join(OUTPUT_DIR, "pruned_trees")
    seqs_dir = os.path.join(OUTPUT_DIR, "pruned_seqs")
    os.makedirs(trees_dir, exist_ok=True)
    os.makedirs(seqs_dir, exist_ok=True)

    print(f"Reading species tree: {SPECIES_TREE}")
    species_leaves = get_species_leaves(SPECIES_TREE)
    print(f"  Species tree has {len(species_leaves)} taxa")

    print(f"Reading gene trees: {GENE_TREES_FILE}")
    with open(GENE_TREES_FILE) as f:
        gene_trees = [line.strip() for line in f if line.strip()]
    print(f"  Found {len(gene_trees)} gene trees")

    print(f"Scanning alignment folders: {ALIGNMENTS_DIR}")
    aln_folders = get_alignment_folders(ALIGNMENTS_DIR)
    print(f"  Found {len(aln_folders)} alignment folders")

    if len(gene_trees) != len(aln_folders):
        print(
            f"  WARNING: gene tree count ({len(gene_trees)}) != alignment folder count ({len(aln_folders)})"
        )

    n_genes = min(len(gene_trees), len(aln_folders))

    out_combined_trees = os.path.join(OUTPUT_DIR, "all_pruned_topologies.trees")
    out_stats = os.path.join(OUTPUT_DIR, "prune_stats.csv")

    total = 0
    kept = 0
    skipped = 0
    repruned = []

    with open(out_combined_trees, "w") as fcombined, open(
        out_stats, "w", newline=""
    ) as fcsv:

        writer = csv.writer(fcsv)
        writer.writerow(
            [
                "gene_index",
                "gene_name",
                "original_taxa",
                "retained_taxa",
                "pruned_taxa",
                "status",
            ]
        )

        for i in range(n_genes):
            gene_name = aln_folders[i]
            tree_string = gene_trees[i]
            total += 1

            tree, retained_leaves, n_orig, n_ret, n_pruned = prune_tree(
                tree_string, species_leaves
            )

            if tree is None:
                writer.writerow(
                    [i, gene_name, n_orig, n_ret, n_pruned, "skipped(<3 taxa)"]
                )
                skipped += 1
                continue

            folder_path = os.path.join(ALIGNMENTS_DIR, gene_name)
            fasta_path = find_fasta_in_folder(folder_path)
            if fasta_path is None or not os.path.exists(fasta_path):
                writer.writerow(
                    [i, gene_name, n_orig, n_ret, n_pruned, "skipped(no alignment)"]
                )
                skipped += 1
                continue

            records = parse_fasta(fasta_path)
            aln_taxa = set(name for name, _ in records)

            missing_from_aln = retained_leaves - aln_taxa
            if missing_from_aln:
                retained_leaves = retained_leaves & aln_taxa
                if len(retained_leaves) < 3:
                    writer.writerow(
                        [
                            i,
                            gene_name,
                            n_orig,
                            len(retained_leaves),
                            n_pruned,
                            "skipped(aln mismatch)",
                        ]
                    )
                    skipped += 1
                    continue
                taxa_to_remove = [
                    t for t in tree.taxon_namespace if t.label not in retained_leaves
                ]
                tree.prune_taxa(taxa_to_remove)
                repruned.append((gene_name, missing_from_aln))

            topology = tree_to_topology(tree)

            fcombined.write(topology + "\n")

            tree_path = os.path.join(trees_dir, gene_name + ".topology.nwk")
            with open(tree_path, "w") as ft:
                ft.write(topology + "\n")

            out_fasta = os.path.join(seqs_dir, gene_name + ".fasta")
            with open(out_fasta, "w") as ff:
                for name, seq in records:
                    if name in retained_leaves:
                        ff.write(f">{name}\n{seq}\n")

            writer.writerow(
                [i, gene_name, n_orig, len(retained_leaves), n_pruned, "kept"]
            )
            kept += 1

            if (total) % 50 == 0:
                print(
                    f"  Processed {total}/{n_genes} gene trees... (kept {kept}, skipped {skipped})"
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
