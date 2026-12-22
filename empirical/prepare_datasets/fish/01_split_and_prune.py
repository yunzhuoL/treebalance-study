#!/usr/bin/env python3
import csv
import os
import re
import dendropy

SPECIES_TREE = "../../subsampling/fish/fish_100taxa.tre"
RAXML_NEXUS = "../../subsampling/fish/75-RAxML.tre"
SUPERMATRIX = "matrix 75p/matrix 75p.phylip" # poing to the alignment
PARTITION_FILE = "matrix 75p/75p.charsets" # point to the partition file
OUTPUT_DIR = "/fs/cbcb-lab/ekmolloy/yliu1276/final_bio/fish/pipeline_output/"

MANUAL_OVERRIDES = {
    "delturus_carinotos1709": "delturus_carinotus_1794",
    "tucanoichthys_tucano18338": "tucanoichthys_tucano_18338",
}

def get_species_leaves(species_tree_path):
    tree = dendropy.Tree.get(
        path=species_tree_path,
        schema="newick",
        preserve_underscores=True,
        rooting="default-rooted",
    )
    return set(leaf.taxon.label for leaf in tree.leaf_node_iter())


def build_name_mapping(nexus_path, sm_taxa_set):
    #Build mapping from RAxML/species-tree names to supermatrix names.
    with open(nexus_path) as f:
        content = f.read()

    taxa_section = re.search(r"taxlabels\s*(.*?);\s*end", content, re.DOTALL)
    if not taxa_section:
        raise ValueError("Could not find taxlabels block in NEXUS file")

    block = taxa_section.group(1)
    annotations = re.findall(r'(\S+?)\[&!name="([^"]+)"\]', block)

    sm_by_id = {}
    for t in sm_taxa_set:
        m = re.search(r"(\d+)$", t)
        if m:
            sm_by_id.setdefault(m.group(1), []).append(t)

    mapping = {}
    unmapped = []

    for short, display in annotations:
        if short in MANUAL_OVERRIDES:
            mapping[short] = MANUAL_OVERRIDES[short]
            continue

        sm_name = display.lower().replace(" ", "_")
        if sm_name in sm_taxa_set:
            mapping[short] = sm_name
        else:
            m = re.search(r"(\d+)$", sm_name)
            if m:
                candidates = sm_by_id.get(m.group(1), [])
                if len(candidates) == 1:
                    mapping[short] = candidates[0]
                else:
                    unmapped.append((short, display, candidates))
            else:
                unmapped.append((short, display, []))

    return mapping, unmapped


def parse_supermatrix(supermatrix_path):
    sequences = {}
    with open(supermatrix_path) as f:
        header = f.readline().strip()
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split(None, 1)
            if len(parts) == 2:
                sequences[parts[0]] = parts[1].replace(" ", "")
    return sequences


def parse_partition_file(partition_path):
    genes = {}
    with open(partition_path) as f:
        for line in f:
            m = re.match(r"charset\s+'([^']+)'\s*=\s*(\d+)-(\d+)", line.strip())
            if m:
                name = m.group(1).replace(".nexus", "")
                genes[name] = (int(m.group(2)) - 1, int(m.group(3)))
    return genes


def main():
    seqs_dir = os.path.join(OUTPUT_DIR, "pruned_seqs")
    os.makedirs(seqs_dir, exist_ok=True)

    print(f"Reading species tree: {SPECIES_TREE}")
    species_leaves = get_species_leaves(SPECIES_TREE)
    print(f"  Species tree has {len(species_leaves)} taxa")

    print(f"Parsing supermatrix: {SUPERMATRIX}")
    sm_seqs = parse_supermatrix(SUPERMATRIX)
    sm_taxa_set = set(sm_seqs.keys())
    print(f"  Supermatrix has {len(sm_seqs)} taxa")

    print(f"Building name mapping from: {RAXML_NEXUS}")
    name_map, unmapped = build_name_mapping(RAXML_NEXUS, sm_taxa_set)
    print(f"  Mapped {len(name_map)}/356 RAxML names to supermatrix names")
    if unmapped:
        print(f"  Could not map {len(unmapped)} taxa:")
        for short, disp, cands in unmapped:
            print(f"    {short} -> \"{disp}\" -> {cands}")

    sp_to_sm = {}
    sp_unmapped = []
    for sp_name in sorted(species_leaves):
        if sp_name in name_map:
            sp_to_sm[sp_name] = name_map[sp_name]
        else:
            sp_unmapped.append(sp_name)

    print(f"\n  Species tree taxa mapped to SM: {len(sp_to_sm)}/{len(species_leaves)}")
    print(f"\n  Full mapping (species tree name -> supermatrix name):")
    for sp_name, sm_name in sorted(sp_to_sm.items()):
        same = " (identical)" if sp_name == sm_name else ""
        print(f"    {sp_name}  ->  {sm_name}{same}")
    if sp_unmapped:
        print(f"\n  Unmapped species tree taxa ({len(sp_unmapped)}):")
        for t in sp_unmapped:
            print(f"    {t}")

    sm_to_sp = {v: k for k, v in sp_to_sm.items()}

    print(f"\nParsing partition file: {PARTITION_FILE}")
    partitions = parse_partition_file(PARTITION_FILE)
    print(f"  Found {len(partitions)} gene partitions")

    out_stats = os.path.join(OUTPUT_DIR, "split_stats.csv")

    total = 0
    kept = 0
    skipped = 0

    with open(out_stats, "w", newline="") as fcsv:
        writer = csv.writer(fcsv)
        writer.writerow([
            "gene_name", "total_sm_taxa", "retained_taxa",
            "all_gap_removed", "status",
        ])

        for gene_name in sorted(partitions.keys()):
            start, end = partitions[gene_name]
            total += 1

            retained = []
            all_gap_dropped = 0
            for sm_name, sp_name in sm_to_sp.items():
                if sm_name not in sm_seqs:
                    continue
                seq = sm_seqs[sm_name][start:end]
                if set(seq) <= {"?", "-", "N", "n", "X", "x"}:
                    all_gap_dropped += 1
                    continue
                retained.append((sp_name, seq))

            if len(retained) < 3:
                writer.writerow([gene_name, len(sm_seqs), len(retained), all_gap_dropped, "skipped(<3 taxa)"])
                skipped += 1
                continue

            out_fasta = os.path.join(seqs_dir, gene_name + ".fasta")
            with open(out_fasta, "w") as ff:
                for sp_name, seq in sorted(retained):
                    ff.write(f">{sp_name}\n{seq}\n")

            writer.writerow([gene_name, len(sm_seqs), len(retained), all_gap_dropped, "kept"])
            kept += 1

            if total % 100 == 0:
                print(f"  Processed {total}/{len(partitions)} genes... (kept {kept}, skipped {skipped})")

    print(f"\nDone!")
    print(f"  Total genes: {total}, Kept: {kept}, Skipped: {skipped}")
    print(f"\nOutput:")
    print(f"  Pruned sequences: {seqs_dir}/")
    print(f"  Statistics:       {out_stats}")

    if sp_unmapped:
        unmapped_log = os.path.join(OUTPUT_DIR, "unmapped_species_taxa.txt")
        with open(unmapped_log, "w") as f:
            for t in sp_unmapped:
                f.write(t + "\n")
        print(f"  Unmapped taxa log: {unmapped_log}")


if __name__ == "__main__":
    main()
