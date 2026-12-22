#!/usr/bin/env python3
import glob
import os
import subprocess
import sys
from multiprocessing import Pool, cpu_count

PIPELINE_DIR = "/fs/cbcb-lab/ekmolloy/yliu1276/final_bio/bird10k/pipeline_output" # point to the output folder in 01_prune_and_prepare.py
TREES_DIR = os.path.join(PIPELINE_DIR, "pruned_trees")
SEQS_DIR = os.path.join(PIPELINE_DIR, "pruned_seqs")
IQTREE_OUTPUT_DIR = os.path.join(PIPELINE_DIR, "iqtree_output")

IQTREE_BIN = "/nfshomes/yliu1276/iqtree_gen/iqtree2"
MODEL = "MFP"
THREADS_PER_JOB = 1


def get_gene_pairs():
    tree_files = sorted(glob.glob(os.path.join(TREES_DIR, "*.topology.nwk")))
    pairs = []
    for tree_path in tree_files:
        gene_name = os.path.basename(tree_path).replace(".topology.nwk", "")
        fasta_name = gene_name.replace('_1k_', '.1k.').replace('_start', '.start').replace('_fasta', '.fasta')
        fasta_path = os.path.join(SEQS_DIR, fasta_name)
        if os.path.exists(fasta_path):
            pairs.append((gene_name, tree_path, fasta_path))
    return pairs


def run_iqtree(args):
    gene_name, tree_path, fasta_path = args
    prefix = os.path.join(IQTREE_OUTPUT_DIR, gene_name)

    if os.path.exists(prefix + ".treefile"):
        return gene_name, True, "already done"

    cmd = [
        IQTREE_BIN,
        "-s", fasta_path,
        "-te", tree_path,
        "-abayes",
        "-keep-ident",
        "-m", MODEL,
        "-T", str(THREADS_PER_JOB),
        "--prefix", prefix,
    ]

    try:
        result = subprocess.run(
            cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
        if result.returncode == 0:
            return gene_name, True, "success"
        else:
            return gene_name, False, result.stderr.decode()[-200:]
    except Exception as e:
        return gene_name, False, str(e)


def main():
    os.makedirs(IQTREE_OUTPUT_DIR, exist_ok=True)

    pairs = get_gene_pairs()
    print(f"Found {len(pairs)} gene tree + alignment pairs")

    if len(pairs) == 0:
        print("No pairs found. Run 01_prune_and_prepare.py first.")
        return

    slurm_cpus = os.environ.get("SLURM_CPUS_PER_TASK")
    n_parallel = int(slurm_cpus) if slurm_cpus else max(1, cpu_count() - 1)
    n_parallel = max(1, n_parallel // THREADS_PER_JOB)
    print(f"Running IQ-TREE with {n_parallel} parallel workers")

    succeeded = 0
    failed = 0
    failed_genes = []

    with Pool(n_parallel) as pool:
        for i, (gene_name, success, message) in enumerate(pool.imap_unordered(run_iqtree, pairs)):
            if success:
                succeeded += 1
            else:
                failed += 1
                failed_genes.append((gene_name, message))
                print(f"  FAILED: {gene_name} — {message}", file=sys.stderr)

            if (i + 1) % 500 == 0:
                print(f"  Progress: {i + 1}/{len(pairs)} (succeeded: {succeeded}, failed: {failed})")

    print(f"\nIQ-TREE finished:")
    print(f"  Succeeded: {succeeded}")
    print(f"  Failed:    {failed}")

    if failed_genes:
        fail_log = os.path.join(PIPELINE_DIR, "iqtree_failed.txt")
        with open(fail_log, "w") as f:
            for gene_name, message in failed_genes:
                f.write(f"{gene_name}\t{message}\n")
        print(f"  Failed genes log: {fail_log}")

    print(f"\nAll output files in: {IQTREE_OUTPUT_DIR}")


if __name__ == "__main__":
    main()
