#!/usr/bin/env python3
import csv
import glob
import os
import re
import sys
import dendropy

SPECIES_TREE = "../../subsampling/frogs/frogs_100taxa.tre"
GENE_TREES_DIR = "/fs/cbcb-lab/ekmolloy/yliu1276/final_bio/frogs/gene_trees" # point to original gene tree folder
NEXUS_FILE = "/fs/cbcb-lab/ekmolloy/yliu1276/final_bio/frogs/164sp_95_genes_88302_2N_20170615.nexus" # point to alignment
OUTPUT_DIR = "/fs/cbcb-lab/ekmolloy/yliu1276/final_bio/frogs/pipeline_output"

# Gene trees use older taxonomic names (synonyms / a lowercase typo) for some
# species that the species tree and NEXUS alignment record under updated names.
# We keep track of this so we don't lose any taxa in this processing step.
GENE_TREE_SYNONYMS = {
    "Cryptobatrachus_sp._Hemiphractidae":     "Cryptobatrachus_boulengeri_Hemiphractidae",
    "limnonectes_fujianensis_Dicroglossidae": "Limnonectes_fujianensis_Dicroglossidae",
    "Ingerana_xizangensis_Ceratobatrachidae": "Liurana_xizangensis_Ceratobatrachidae",
    "Hylarana_latouchii_Ranidae":             "Papurana_latouchii_Ranidae",
    "Pedostibes_hosii_Bufonidae":             "Rentapia_hosii_Bufonidae",
    "Nesomantis_sp._Sooglossidae":            "Sooglossus_thomasseti_Sooglossidae",
    "Hylarana_guentheri_Ranidae":             "Sylvirana_guentheri_Ranidae",
    "Xenobatrachus_sp._Microhylidae":         "Xenorhina_sp._Microhylidae",
    "Xenopus_fraseri_Pipidae":                "Xenopus_kobeli_Pipidae",
}


def strip_family(taxon_name):
    return taxon_name.rsplit("_", 1)[0]


def get_species_leaves(species_tree_path):
    tree = dendropy.Tree.get(
        path=species_tree_path,
        schema="newick",
        preserve_underscores=True,
        rooting="default-rooted",
    )
    return set(leaf.taxon.label for leaf in tree.leaf_node_iter())


def parse_nexus_alignment(nexus_path):
    with open(nexus_path) as f:
        lines = f.readlines()

    sequences = {}
    in_matrix = False
    genes = {}

    for line in lines:
        stripped = line.strip()

        if stripped.lower() == "matrix":
            in_matrix = True
            continue
        if in_matrix:
            if stripped == ";":
                in_matrix = False
                continue
            if stripped:
                parts = stripped.split()
                taxon = parts[0]
                seq = parts[1]
                if taxon in sequences:
                    sequences[taxon] += seq
                else:
                    sequences[taxon] = seq

        m = re.match(r"charset\s+(\S+)-c\d+\s*=\s*(\d+)-(\d+)", stripped)
        if m:
            gene_name = m.group(1)
            start = int(m.group(2))
            end = int(m.group(3))
            if gene_name not in genes:
                genes[gene_name] = [start, end]
            else:
                genes[gene_name][0] = min(genes[gene_name][0], start)
                genes[gene_name][1] = max(genes[gene_name][1], end)

    genes = {name: (bounds[0] - 1, bounds[1]) for name, bounds in genes.items()}
    return sequences, genes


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


def prune_tree(tree_string, keep_taxa, synonyms=None):
    try:
        tree = dendropy.Tree.get(
            data=tree_string,
            schema="newick",
            rooting="default-rooted",
            preserve_underscores=True,
        )
    except Exception as e:
        return None, set(), 0, 0, 0, 0

    n_renamed = 0
    if synonyms:
        for leaf in tree.leaf_node_iter():
            new_label = synonyms.get(leaf.taxon.label)
            if new_label is not None:
                leaf.taxon.label = new_label
                n_renamed += 1

    original_leaves = set(leaf.taxon.label for leaf in tree.leaf_node_iter())
    n_original = len(original_leaves)

    retained = original_leaves & keep_taxa
    to_prune = original_leaves - keep_taxa
    n_retained = len(retained)
    n_pruned = len(to_prune)

    if n_retained < 3:
        return None, set(), n_original, n_retained, n_pruned, n_renamed

    taxa_to_remove = [t for t in tree.taxon_namespace if t.label in to_prune]
    tree.prune_taxa(taxa_to_remove)

    return tree, retained, n_original, n_retained, n_pruned, n_renamed


def rename_tree_leaves(tree, rename_fn):
    for leaf in tree.leaf_node_iter():
        leaf.taxon.label = rename_fn(leaf.taxon.label)


def main():
    trees_dir = os.path.join(OUTPUT_DIR, "pruned_trees")
    seqs_dir = os.path.join(OUTPUT_DIR, "pruned_seqs")
    os.makedirs(trees_dir, exist_ok=True)
    os.makedirs(seqs_dir, exist_ok=True)

    print(f"Reading species tree: {SPECIES_TREE}")
    species_leaves = get_species_leaves(SPECIES_TREE)
    print(f"  Species tree has {len(species_leaves)} taxa")

    print(f"Parsing NEXUS alignment: {NEXUS_FILE}")
    nexus_seqs, nexus_genes = parse_nexus_alignment(NEXUS_FILE)
    print(f"  NEXUS has {len(nexus_seqs)} taxa, {len(nexus_genes)} genes")

    gene_tree_files = sorted(glob.glob(os.path.join(GENE_TREES_DIR, "RAxML_bestTree.*")))
    print(f"  Found {len(gene_tree_files)} gene tree files")

    out_combined_trees = os.path.join(OUTPUT_DIR, "all_pruned_topologies.trees")
    out_stats = os.path.join(OUTPUT_DIR, "prune_stats.csv")

    total = 0
    kept = 0
    skipped = 0
    repruned = []
    total_renamed = 0

    with open(out_combined_trees, "w") as fcombined, \
         open(out_stats, "w", newline="") as fcsv:

        writer = csv.writer(fcsv)
        writer.writerow([
            "gene_name", "tree_file", "original_taxa",
            "retained_taxa", "pruned_taxa", "status",
        ])

        for filepath in gene_tree_files:
            filename = os.path.basename(filepath)
            gene_name = filename.replace("RAxML_bestTree.", "").replace("_best_tree_out", "")
            total += 1

            with open(filepath) as f:
                tree_string = f.readline().strip()

            tree, retained_leaves, n_orig, n_ret, n_pruned, n_renamed = prune_tree(
                tree_string, species_leaves, GENE_TREE_SYNONYMS
            )
            total_renamed += n_renamed

            if tree is None:
                writer.writerow([gene_name, filename, n_orig, n_ret, n_pruned, "skipped(<3 taxa)"])
                skipped += 1
                continue

            # Map retained leaves to NEXUS names (strip Family suffix)
            full_to_short = {t: strip_family(t) for t in retained_leaves}
            short_names = set(full_to_short.values())

            # Check alignment availability
            if gene_name not in nexus_genes:
                writer.writerow([gene_name, filename, n_orig, n_ret, n_pruned, "skipped(no charset)"])
                skipped += 1
                continue

            start, end = nexus_genes[gene_name]

            # Check for taxa in tree but missing from alignment
            missing_from_aln = short_names - set(nexus_seqs.keys())
            if missing_from_aln:
                # Remove missing taxa from tree
                keep_short = short_names & set(nexus_seqs.keys())
                keep_full = {full for full, short in full_to_short.items() if short in keep_short}
                if len(keep_full) < 3:
                    writer.writerow([gene_name, filename, n_orig, len(keep_full), n_pruned, "skipped(aln mismatch)"])
                    skipped += 1
                    continue
                # Re-prune tree
                taxa_to_remove = [t for t in tree.taxon_namespace if t.label not in keep_full]
                tree.prune_taxa(taxa_to_remove)
                retained_leaves = keep_full
                full_to_short = {t: strip_family(t) for t in retained_leaves}
                short_names = set(full_to_short.values())
                repruned.append((gene_name, missing_from_aln))

            # Rename tree leaves to Genus_species (matching alignment)
            rename_tree_leaves(tree, strip_family)
            topology = tree_to_topology(tree)

            fcombined.write(topology + "\n")

            tree_path = os.path.join(trees_dir, gene_name + ".topology.nwk")
            with open(tree_path, "w") as ft:
                ft.write(topology + "\n")

            # Extract and prune alignment for this gene
            out_fasta = os.path.join(seqs_dir, gene_name + ".fasta")
            with open(out_fasta, "w") as ff:
                for short_name in sorted(short_names):
                    if short_name in nexus_seqs:
                        seq = nexus_seqs[short_name][start:end]
                        ff.write(f">{short_name}\n{seq}\n")

            writer.writerow([gene_name, filename, n_orig, len(retained_leaves), n_pruned, "kept"])
            kept += 1

    print(f"\nDone!")
    print(f"  Total: {total}, Kept: {kept}, Skipped: {skipped}")
    print(f"  Synonym renames applied (gene-tree -> species-tree names): {total_renamed}")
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
