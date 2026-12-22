#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import logging
import multiprocessing as mp
import subprocess
from dataclasses import dataclass
from pathlib import Path

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s - %(levelname)s - %(message)s",
)

METHOD_FILE_MAP = {
    "astral-iii": "astral-iii.tree",
    "astral-iv": "astral-iv.tree",
    "astrid": "astrid.tree",
    "caster-pair": "caster-pair.tree",
    "caster-site": "caster-site.tree",
    "tree-qmc": "tree-qmc.tree",
    "wastral": "wastral.tree",
    "wastrid": "wastrid.tree",
    "wtree-qmc": "wtree-qmc.tree",
    "iqtree": "full_seq.treefile",  # iqtree_concat.tree in the Dryad data
}


@dataclass
class ScoringTask:
    model: str
    replicate: str
    method: str
    species_tree: Path
    alignment: Path
    out_tree: Path
    out_log: Path


def find_alignment(sequences_dir: Path) -> Path | None:
    if not sequences_dir.is_dir():
        return None
    phy_files = sorted(sequences_dir.glob("*.phy"))
    if not phy_files:
        return None
    if len(phy_files) > 1:
        logging.warning(
            "Multiple .phy files in %s, using first: %s",
            sequences_dir,
            phy_files[0].name,
        )
    return phy_files[0]


def discover_tasks(base_dir: Path, output_subdir: str, overwrite: bool):
    tasks: list[ScoringTask] = []
    problems: list[str] = []

    model_dirs = sorted(
        d for d in base_dir.iterdir() if d.is_dir() and d.name.startswith("model.")
    )
    if not model_dirs:
        logging.warning("No 'model.*' folders found under %s", base_dir)

    for model_dir in model_dirs:
        replicate_dirs = sorted(
            d for d in model_dir.iterdir() if d.is_dir() and d.name.isdigit()
        )
        for rep_dir in replicate_dirs:
            alignment = find_alignment(rep_dir / "sequences")
            if alignment is None:
                problems.append(
                    f"[{model_dir.name}/{rep_dir.name}] no .phy alignment in sequences/"
                )
                continue

            est_dir = rep_dir / "estimated-species-trees"
            if not est_dir.is_dir():
                problems.append(
                    f"[{model_dir.name}/{rep_dir.name}] no estimated-species-trees/"
                )
                continue

            out_dir = rep_dir / output_subdir
            for method, filename in METHOD_FILE_MAP.items():
                species_tree = est_dir / filename
                if not species_tree.exists():
                    problems.append(
                        f"[{model_dir.name}/{rep_dir.name}] missing {filename} "
                        f"({method})"
                    )
                    continue

                out_tree = out_dir / f"{method}.scored.nwk"
                out_log = out_dir / f"{method}.log"
                if out_tree.exists() and not overwrite:
                    continue

                tasks.append(
                    ScoringTask(
                        model=model_dir.name,
                        replicate=rep_dir.name,
                        method=method,
                        species_tree=species_tree,
                        alignment=alignment,
                        out_tree=out_tree,
                        out_log=out_log,
                    )
                )

    return tasks, problems


def run_task(args):
    task, caster_bin, threads, rounds, subsample = args

    task.out_tree.parent.mkdir(parents=True, exist_ok=True)

    cmd = [
        caster_bin,
        "-t", str(threads),
        "-r", str(rounds),
        "-s", str(subsample),
        "-o", str(task.out_tree),
        "-c", str(task.species_tree),
        str(task.alignment),
    ]

    with open(task.out_log, "w") as log_file:
        log_file.write(f"# command: {' '.join(cmd)}\n")
        log_file.flush()
        try:
            subprocess.run(cmd, check=True, stdout=log_file, stderr=log_file)
            status = "success"
            message = ""
        except subprocess.CalledProcessError as e:
            status = "error"
            message = f"exit {e.returncode}"
        except FileNotFoundError:
            status = "error"
            message = f"binary not found: {caster_bin}"

    return {
        "model": task.model,
        "replicate": task.replicate,
        "method": task.method,
        "species_tree": str(task.species_tree),
        "alignment": str(task.alignment),
        "out_tree": str(task.out_tree),
        "out_log": str(task.out_log),
        "status": status,
        "message": message,
    }


def main():
    parser = argparse.ArgumentParser(
        description="Run CASTER-site scoring on all estimated species trees."
    )
    parser.add_argument(
        "--base-dir",
        required=True,
    )
    parser.add_argument(
        "--caster-bin",
        default="/fs/cbcb-lab/ekmolloy/yliu1276/ASTER/bin/caster-site",
    )
    parser.add_argument(
        "--output-subdir",
        default="caster_site_scoring",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=8,
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=4,
    )
    parser.add_argument(
        "--rounds",
        type=int,
        default=1,
    )
    parser.add_argument(
        "--subsample",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--manifest",
        default=None,
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
    )
    args = parser.parse_args()

    base_dir = Path(args.base_dir).resolve()
    if not base_dir.is_dir():
        parser.error(f"base-dir does not exist: {base_dir}")

    manifest_path = (
        Path(args.manifest)
        if args.manifest
        else base_dir / "caster_site_scoring_manifest.csv"
    )

    tasks, problems = discover_tasks(base_dir, args.output_subdir, args.overwrite)

    for p in problems:
        logging.warning(p)

    logging.info("Discovered %d scoring tasks.", len(tasks))
    if not tasks:
        logging.info("Nothing to do. Exiting.")
        return

    if args.dry_run:
        for t in tasks:
            logging.info(
                "[DRY] %s/%s %-12s <- %s",
                t.model,
                t.replicate,
                t.method,
                t.alignment.name,
            )
        return

    worker_args = [
        (t, args.caster_bin, args.threads, args.rounds, args.subsample)
        for t in tasks
    ]

    logging.info(
        "Running %d tasks with %d workers, %d threads each.",
        len(tasks),
        args.workers,
        args.threads,
    )

    results = []
    with mp.Pool(processes=args.workers) as pool:
        for i, res in enumerate(pool.imap_unordered(run_task, worker_args), start=1):
            marker = "OK " if res["status"] == "success" else "ERR"
            logging.info(
                "[%d/%d] %s %s/%s %s %s",
                i,
                len(tasks),
                marker,
                res["model"],
                res["replicate"],
                res["method"],
                res["message"],
            )
            results.append(res)

    fieldnames = [
        "model",
        "replicate",
        "method",
        "species_tree",
        "alignment",
        "out_tree",
        "out_log",
        "status",
        "message",
    ]
    with open(manifest_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(results)

    n_ok = sum(1 for r in results if r["status"] == "success")
    n_err = len(results) - n_ok
    logging.info("Done. success=%d error=%d", n_ok, n_err)
    logging.info("Manifest written to %s", manifest_path)


if __name__ == "__main__":
    main()
