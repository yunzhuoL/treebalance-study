#!/usr/bin/env python3

import argparse
import csv
import os
import re
import statistics
import sys

import numpy as np
import dendropy
from dendropy.calculate import treecompare

FULL_DATA = "/fs/cbcb-lab/ekmolloy/yliu1276/final_bio/full_data"

DATASETS = {
    "birds": {
        "base_dir": os.path.join(FULL_DATA, "birds"),
        "reference": "/fs/cbcb-lab/ekmolloy/yliu1276/final_bio/full_data/birds/estimated-species-trees/reference.tree",
        "molecule": "dna",
        "strip_family": False,
    },
    "fish": {
        "base_dir": os.path.join(FULL_DATA, "fish"),
        "reference": "/fs/cbcb-lab/ekmolloy/yliu1276/final_bio/full_data/fish/estimated-species-trees/reference.tree",
        "molecule": "dna",
        "strip_family": False,
    },
    "frogs": {
        "base_dir": os.path.join(FULL_DATA, "frogs"),
        "reference": "/fs/cbcb-lab/ekmolloy/yliu1276/final_bio/full_data/frogs/estimated-species-trees/reference.tree",
        "molecule": "dna",
        "strip_family": False,
    },
    # "lepi": {
    #     "base_dir": os.path.join(FULL_DATA, "lepi"),
    #     "reference": "/fs/cbcb-lab/ekmolloy/yliu1276/final_bio/full_data/lepi/estimated-species-trees/",
    #     "molecule": "protein",
    #     "strip_family": False,
    # },
    "plants": {
        "base_dir": os.path.join(FULL_DATA, "plants"),
        "reference": "/fs/cbcb-lab/ekmolloy/yliu1276/final_bio/full_data/plants/estimated-species-trees/reference.tree",
        "molecule": "dna",
        "strip_family": False,
    },
}

FASTA_LIST_NAME = "input_fasta_list.txt"
GENE_TREES_NAME = "cleaned_gene_trees.trees"

MISSING = {
    "dna": set(b"-.?N~X*"),
    "protein": set(b"-.?X~*"),
}

FAMILY_SUFFIX = re.compile(r"_[A-Z][a-z]+$")

# alignments
def read_fasta(path):
    names, seqs = [], []
    cur = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            if line[0] == ">":
                if cur:
                    seqs.append("".join(cur).upper())
                    cur = []
                names.append(line[1:].split()[0])
            else:
                cur.append(line)
    if cur:
        seqs.append("".join(cur).upper())
    return list(zip(names, seqs))


def alignment_site_stats(seqs, missing_bytes):
    n = len(seqs)
    length = len(seqs[0])
    if any(len(s) != length for s in seqs):
        raise ValueError("sequences are not all the same length (not aligned)")

    mat = np.frombuffer("".join(seqs).encode("ascii"), dtype=np.uint8).reshape(n, length)

    miss_arr = np.array(sorted(missing_bytes), dtype=np.uint8)
    missing_mask = np.isin(mat, miss_arr)
    missing_cells = int(missing_mask.sum())

    # per-column count of how many residues appear >= 2 times
    residues = [b for b in np.unique(mat) if b not in missing_bytes]
    ge2_per_col = np.zeros(length, dtype=np.int32)
    for b in residues:
        col_count = (mat == b).sum(axis=0)
        ge2_per_col += (col_count >= 2)
    n_informative = int((ge2_per_col >= 2).sum())

    return length, n_informative, missing_cells


def detect_molecule(sample_seqs):
    text = "".join(sample_seqs).upper()
    if not text:
        return "dna"
    dna_like = sum(text.count(c) for c in "ACGTUN-?.")
    return "dna" if dna_like / len(text) > 0.9 else "protein"


def collect_alignment_stats(fasta_paths, molecule, progress_every=2000):
    locus_len, locus_pis, locus_gap_frac, locus_ntaxa = [], [], [], []
    taxon_loci = {}
    all_taxa = set()
    detected = molecule
    skipped = []

    for i, path in enumerate(fasta_paths):
        try:
            records = read_fasta(path)
        except OSError:
            skipped.append((path, "unreadable"))
            continue
        if len(records) < 1:
            skipped.append((path, "empty"))
            continue

        names = [n for n, _ in records]
        seqs = [s for _, s in records]

        if detected is None:
            detected = detect_molecule(seqs[: min(len(seqs), 50)])

        try:
            length, pis, missing_cells = alignment_site_stats(seqs, MISSING[detected])
        except ValueError as e:
            skipped.append((path, str(e)))
            continue

        locus_len.append(length)
        locus_pis.append(pis)
        locus_gap_frac.append(missing_cells / (len(seqs) * length) if length else 0.0)
        locus_ntaxa.append(len(names))
        for nm in names:
            taxon_loci[nm] = taxon_loci.get(nm, 0) + 1
            all_taxa.add(nm)

        if progress_every and (i + 1) % progress_every == 0:
            print(f"    alignments: {i + 1}/{len(fasta_paths)}", file=sys.stderr)

    return {
        "molecule": detected,
        "locus_len": locus_len,
        "locus_pis": locus_pis,
        "locus_gap_frac": locus_gap_frac,
        "locus_ntaxa": locus_ntaxa,
        "taxon_loci": taxon_loci,
        "all_taxa": all_taxa,
        "skipped": skipped,
    }

def load_reference(path, tns, strip_family):
    ref = dendropy.Tree.get(
        path=path, schema="newick", taxon_namespace=tns, preserve_underscores=True
    )
    if strip_family:
        for taxon in tns:
            if taxon.label is not None:
                taxon.label = FAMILY_SUFFIX.sub("", taxon.label)
    ref_labels = set(lf.taxon.label for lf in ref.leaf_node_iter())
    return ref, ref_labels


def internal_support_values(tree):
    vals = []
    for nd in tree.preorder_internal_node_iter():
        if nd is tree.seed_node:
            continue
        lab = nd.label
        if lab is None or lab == "":
            continue
        try:
            vals.append(float(lab))
        except ValueError:
            pass
    return vals


ABAYES_MIN = 1.0 / 3.0


def rescale_support(x):
    return max(0.0, min(1.0, (x - ABAYES_MIN) / (1.0 - ABAYES_MIN)))


def _nontrivial_split_set(tree):
    splits = set()
    for nd in tree.preorder_internal_node_iter():
        if nd is tree.seed_node:
            continue
        bip = nd.edge.bipartition
        if not bip.is_trivial():
            splits.add(bip.split_bitmask)
    return splits


def adjusted_false_positive(ref_p, gt_p):
    ref_splits = _nontrivial_split_set(ref_p)
    num = den = 0.0
    for nd in gt_p.preorder_internal_node_iter():
        if nd is gt_p.seed_node:
            continue
        bip = nd.edge.bipartition
        if bip.is_trivial():
            continue
        lab = nd.label
        if lab is None or lab == "":
            continue
        try:
            w = rescale_support(float(lab))
        except ValueError:
            continue
        den += w
        if bip.split_bitmask not in ref_splits:
            num += w
    return num / den if den > 0 else float("nan")


def collect_tree_stats(gene_trees_path, ref, ref_labels, tns, max_trees=None,
                       progress_every=2000):
    per_gene_support = []
    per_gene_nrf = []
    per_gene_afp = []
    n_trees = 0

    with open(gene_trees_path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            n_trees += 1
            if max_trees is not None and n_trees > max_trees:
                n_trees -= 1
                break

            gt = dendropy.Tree.get(
                data=line, schema="newick", taxon_namespace=tns,
                preserve_underscores=True,
            )

            sup = internal_support_values(gt)
            if sup:
                per_gene_support.append(statistics.fmean(sup))

            gt_labels = set(lf.taxon.label for lf in gt.leaf_node_iter())
            common = gt_labels & ref_labels
            k = len(common)
            if k >= 4:
                ref_p = ref.extract_tree_with_taxa_labels(labels=common)
                gt_p = gt.extract_tree_with_taxa_labels(labels=common)
                ref_p.encode_bipartitions()
                gt_p.encode_bipartitions()
                rf = treecompare.symmetric_difference(ref_p, gt_p)
                per_gene_nrf.append(rf / (2.0 * (k - 3)))

                afp = adjusted_false_positive(ref_p, gt_p)
                if afp == afp:  # skip NaN
                    per_gene_afp.append(afp)

            if progress_every and n_trees % progress_every == 0:
                print(f"    gene trees: {n_trees}", file=sys.stderr)

    return {
        "n_trees": n_trees,
        "per_gene_support": per_gene_support,
        "per_gene_nrf": per_gene_nrf,
        "per_gene_afp": per_gene_afp,
    }

def mean_sd(values):
    if not values:
        return (float("nan"), float("nan"))
    if len(values) == 1:
        return (float(values[0]), 0.0)
    return (statistics.fmean(values), statistics.stdev(values))


def process_dataset(name, cfg, max_rf_trees):
    print(f"\n=== {name} ===", file=sys.stderr)
    base = cfg["base_dir"]
    fasta_list = os.path.join(base, FASTA_LIST_NAME)
    gene_trees = os.path.join(base, GENE_TREES_NAME)

    with open(fasta_list) as fh:
        fasta_paths = [ln.strip() for ln in fh if ln.strip()]
    print(f"  {len(fasta_paths)} alignments listed", file=sys.stderr)

    aln = collect_alignment_stats(fasta_paths, cfg.get("molecule"))

    n_taxa = len(aln["all_taxa"])
    n_loci_aln = len(aln["locus_len"])
    loci_per_taxon = list(aln["taxon_loci"].values())

    mean_len, sd_len = mean_sd(aln["locus_len"])
    mean_pis, sd_pis = mean_sd(aln["locus_pis"])
    mean_gap, sd_gap = mean_sd([g * 100 for g in aln["locus_gap_frac"]])
    mean_tpl, sd_tpl = mean_sd(aln["locus_ntaxa"])
    total_len = int(sum(aln["locus_len"]))
    present_cells = int(sum(aln["locus_ntaxa"]))
    matrix_occ = 100.0 * present_cells / (n_taxa * n_loci_aln) if n_taxa and n_loci_aln else float("nan")
    mean_lpt, _ = mean_sd(loci_per_taxon)
    min_lpt = min(loci_per_taxon) if loci_per_taxon else 0

    tns = dendropy.TaxonNamespace()
    ref, ref_labels = load_reference(cfg["reference"], tns, cfg["strip_family"])
    tree = collect_tree_stats(gene_trees, ref, ref_labels, tns, max_trees=max_rf_trees)

    sup_scaled = [rescale_support(v) for v in tree["per_gene_support"]]
    mean_sup, sd_sup = mean_sd(sup_scaled)
    mean_nrf, sd_nrf = mean_sd(tree["per_gene_nrf"])
    mean_afp, sd_afp = mean_sd(tree["per_gene_afp"])

    if aln["skipped"]:
        print(f"  WARNING: skipped {len(aln['skipped'])} alignments "
              f"(e.g. {aln['skipped'][0]})", file=sys.stderr)

    return {
        "dataset": name,
        "molecule": aln["molecule"],
        "n_taxa": n_taxa,
        "n_loci_alignments": n_loci_aln,
        "n_loci_genetrees": tree["n_trees"],
        "mean_locus_length": mean_len,
        "sd_locus_length": sd_len,
        "total_concat_length": total_len,
        "mean_informative_sites": mean_pis,
        "sd_informative_sites": sd_pis,
        "mean_taxa_per_locus": mean_tpl,
        "pct_taxa_per_locus": 100.0 * mean_tpl / n_taxa if n_taxa else float("nan"),
        "mean_loci_per_taxon": mean_lpt,
        "min_loci_per_taxon": min_lpt,
        "matrix_occupancy_pct": matrix_occ,
        "mean_gap_pct": mean_gap,
        "sd_gap_pct": sd_gap,
        "mean_abayes_support": mean_sup,
        "sd_abayes_support": sd_sup,
        "mean_genetree_nrf": mean_nrf,
        "sd_genetree_nrf": sd_nrf,
        "mean_genetree_afp": mean_afp,
        "sd_genetree_afp": sd_afp,
    }


CSV_FIELDS = [
    "dataset", "molecule", "n_taxa", "n_loci_alignments", "n_loci_genetrees",
    "mean_locus_length", "sd_locus_length", "total_concat_length",
    "mean_informative_sites", "sd_informative_sites",
    "mean_taxa_per_locus", "pct_taxa_per_locus",
    "mean_loci_per_taxon", "min_loci_per_taxon", "matrix_occupancy_pct",
    "mean_gap_pct", "sd_gap_pct",
    "mean_abayes_support", "sd_abayes_support",
    "mean_genetree_nrf", "sd_genetree_nrf",
    "mean_genetree_afp", "sd_genetree_afp",
]


def write_csv(rows, path):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=CSV_FIELDS)
        w.writeheader()
        for r in rows:
            w.writerow({k: r[k] for k in CSV_FIELDS})


def pm(mean, sd, dec):
    if mean != mean:  # NaN
        return "NA"
    return f"{mean:.{dec}f} \u00b1 {sd:.{dec}f}"


def write_markdown(rows, path):
    header = [
        "Data set", "Marker type", "# taxa", "# loci",
        "Locus length", "Informative sites", "Taxa / locus",
        "Loci / taxon (min)", "Matrix occ. %", "Gap %",
        "Mean aBayes (0-1)", "Gene-tree nRF", "Gene-tree AFP",
    ]
    lines = ["| " + " | ".join(header) + " |",
             "|" + "|".join(["---"] * len(header)) + "|"]
    for r in rows:
        loci = (str(r["n_loci_genetrees"]) if r["n_loci_genetrees"] == r["n_loci_alignments"]
                else f"{r['n_loci_genetrees']} (aln {r['n_loci_alignments']})")
        lines.append("| " + " | ".join([
            r["dataset"],
            "(fill)",
            str(r["n_taxa"]),
            loci,
            pm(r["mean_locus_length"], r["sd_locus_length"], 0),
            pm(r["mean_informative_sites"], r["sd_informative_sites"], 0),
            f"{r['mean_taxa_per_locus']:.1f} ({r['pct_taxa_per_locus']:.0f}%)",
            f"{r['mean_loci_per_taxon']:.0f} ({r['min_loci_per_taxon']})",
            f"{r['matrix_occupancy_pct']:.1f}",
            pm(r["mean_gap_pct"], r["sd_gap_pct"], 1),
            pm(r["mean_abayes_support"], r["sd_abayes_support"], 2),
            pm(r["mean_genetree_nrf"], r["sd_genetree_nrf"], 3),
            pm(r["mean_genetree_afp"], r["sd_genetree_afp"], 3),
        ]) + " |")
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--datasets", nargs="+", default=list(DATASETS),
                    help="subset of data sets to process")
    ap.add_argument("--out-dir", default=os.path.dirname(os.path.abspath(__file__)),
                    help="where to write the CSV/markdown outputs")
    ap.add_argument("--max-rf-trees", type=int, default=None,
                    help="cap gene trees used for support/nRF (debug/speed)")
    args = ap.parse_args()

    rows = []
    for name in args.datasets:
        if name not in DATASETS:
            print(f"unknown dataset '{name}', skipping", file=sys.stderr)
            continue
        try:
            rows.append(process_dataset(name, DATASETS[name], args.max_rf_trees))
        except FileNotFoundError as e:
            print(f"  {name}: missing input ({e}); skipping", file=sys.stderr)

    if not rows:
        print("no datasets processed", file=sys.stderr)
        return

    csv_path = os.path.join(args.out_dir, "dataset_properties.csv")
    # md_path = os.path.join(args.out_dir, "dataset_properties.md")
    write_csv(rows, csv_path)
    # write_markdown(rows, md_path)
    # print(f"\nWrote:\n  {csv_path}\n  {md_path}")
    print(f"\nWrote:\n  {csv_path}")


if __name__ == "__main__":
    main()
