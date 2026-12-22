#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path

COLLESS_RANGE_MAP = {
    "model.yule": "SimPhy",
    "model.fordalpha-colless-bin-0.15": "0.0-0.15",
    "model.fordalpha-colless-bin-0.30": "0.15-0.30",
    "model.fordalpha-colless-bin-0.45": "0.30-0.45",
    "model.fordalpha-colless-bin-0.60": "0.45-0.60",
}

METHOD_DISPLAY_MAP = {
    "astral-iii": "ASTRAL-III",
    "astral-iv": "ASTRAL-IV",
    "astrid": "ASTRID",
    "caster-pair": "CASTER-pair",
    "caster-site": "CASTER-site",
    "tree-qmc": "Tree-QMC",
    "wastral": "Weighted ASTRAL-IV",
    "wastrid": "Weighted ASTRID",
    "wtree-qmc": "Weighted Tree-QMC",
    "iqtree": "IQ-TREE",
}

INITIAL_SCORE_RE = re.compile(r"^Initial score:\s*([-+0-9.eE]+)")
NORMALIZED_SCORE_RE = re.compile(r"^Normalized score:\s*([-+0-9.eE]+)")
META_RE = re.compile(r"^#(\w+):\s*([-+0-9.eE]+)")
INITIAL_TREE_RE = re.compile(r"^Initial tree:\s*(.+)$")
FINAL_TREE_RE = re.compile(r"^Final Tree:\s*(.+)$")


def parse_log(log_path: Path) -> dict:
    initial_score = None
    normalized_score = None
    meta = {}
    initial_tree = None
    final_tree = None

    with open(log_path, "r", errors="replace") as f:
        for line in f:
            # Skip the flood of "Reading alignment ..." lines cheaply.
            if line.startswith("Reading alignment"):
                continue

            m = INITIAL_SCORE_RE.match(line)
            if m:
                initial_score = float(m.group(1))
                continue
            m = NORMALIZED_SCORE_RE.match(line)
            if m:
                normalized_score = float(m.group(1))
                continue
            m = INITIAL_TREE_RE.match(line)
            if m:
                initial_tree = m.group(1).strip()
                continue
            m = FINAL_TREE_RE.match(line)
            if m:
                final_tree = m.group(1).strip()
                continue
            m = META_RE.match(line)
            if m:
                meta[m.group(1).lower()] = m.group(2)

    parsed_ok = initial_score is not None and normalized_score is not None
    final_equals_initial = (
        initial_tree is not None
        and final_tree is not None
        and initial_tree == final_tree
    )

    return {
        "initial_score": initial_score,
        "normalized_score": normalized_score,
        "n_species": meta.get("species"),
        "base": meta.get("base"),
        "rounds": meta.get("rounds"),
        "samples": meta.get("samples"),
        "threads": meta.get("threads"),
        "final_equals_initial": final_equals_initial,
        "parsed_ok": parsed_ok,
    }


def discover_logs(base_dir: Path, output_subdir: str):
    model_dirs = sorted(
        d for d in base_dir.iterdir() if d.is_dir() and d.name.startswith("model.")
    )
    for model_dir in model_dirs:
        replicate_dirs = sorted(
            d for d in model_dir.iterdir() if d.is_dir() and d.name.isdigit()
        )
        for rep_dir in replicate_dirs:
            score_dir = rep_dir / output_subdir
            if not score_dir.is_dir():
                continue
            for log_path in sorted(score_dir.glob("*.log")):
                method_key = log_path.stem
                yield model_dir.name, rep_dir.name, method_key, log_path


def build_rows(base_dir: Path, output_subdir: str, primary: str):
    rows = []
    for model_folder, replicate, method_key, log_path in discover_logs(
        base_dir, output_subdir
    ):
        parsed = parse_log(log_path)
        rows.append(
            {
                "model_folder": model_folder,
                "colless_range": COLLESS_RANGE_MAP.get(model_folder, model_folder),
                "replicate": replicate,
                "method": METHOD_DISPLAY_MAP.get(method_key, method_key),
                "method_key": method_key,
                "initial_score": parsed["initial_score"],
                "normalized_score": parsed["normalized_score"],
                "n_species": parsed["n_species"],
                "base": parsed["base"],
                "rounds": parsed["rounds"],
                "samples": parsed["samples"],
                "threads": parsed["threads"],
                "final_equals_initial": parsed["final_equals_initial"],
                "parsed_ok": parsed["parsed_ok"],
                "log_path": str(log_path),
            }
        )

    add_within_replicate_stats(rows, primary)
    return rows


def add_within_replicate_stats(rows, primary: str):
    score_key = f"{primary}_score"
    groups = defaultdict(list)
    for row in rows:
        groups[(row["model_folder"], row["replicate"])].append(row)

    for group in groups.values():
        valid = [r for r in group if r[score_key] is not None]
        scores = [r[score_key] for r in valid]
        best = max(scores) if scores else None
        for row in group:
            s = row[score_key]
            if s is None or best is None:
                row["is_best"] = ""
                row["score_rank"] = ""
                row["delta_from_best"] = ""
            else:
                # CASTER maximizes: rank 1 = highest score.
                row["score_rank"] = 1 + sum(1 for o in scores if o > s)
                row["is_best"] = s == best
                row["delta_from_best"] = s - best


def main():
    parser = argparse.ArgumentParser(
        description="Summarize CASTER-site scoring logs into a tidy CSV."
    )
    parser.add_argument(
        "--base-dir",
        required=True,
    )
    parser.add_argument(
        "--output-subdir",
        default="caster_site_scoring",
    )
    parser.add_argument(
        "--output",
        default=None,
    )
    parser.add_argument(
        "--primary-score",
        choices=["normalized", "initial"],
        default="initial",
    )
    args = parser.parse_args()

    base_dir = Path(args.base_dir).resolve()
    if not base_dir.is_dir():
        parser.error(f"base-dir does not exist: {base_dir}")

    output_path = (
        Path(args.output)
        if args.output
        else base_dir / "caster_site_scores_raw.csv"
    )

    rows = build_rows(base_dir, args.output_subdir, args.primary_score)
    if not rows:
        print("No scoring logs found. Did the scoring script run?")
        return

    fieldnames = [
        "model_folder",
        "colless_range",
        "replicate",
        "method",
        "method_key",
        "initial_score",
        "normalized_score",
        "n_species",
        "base",
        "rounds",
        "samples",
        "threads",
        "final_equals_initial",
        "parsed_ok",
        "score_rank",
        "is_best",
        "delta_from_best",
        "log_path",
    ]
    with open(output_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    n_total = len(rows)
    n_ok = sum(1 for r in rows if r["parsed_ok"])
    n_bad = n_total - n_ok
    print(f"Wrote {n_total} rows ({n_ok} parsed, {n_bad} missing scores) -> {output_path}")

    best_counts = defaultdict(int)
    method_total = defaultdict(int)
    for r in rows:
        if r["parsed_ok"]:
            method_total[r["method"]] += 1
            if r["is_best"] is True:
                best_counts[r["method"]] += 1

    print("\nTop-scoring frequency by method (times ranked #1 / replicates scored):")
    for method in sorted(method_total, key=lambda m: -best_counts[m]):
        total = method_total[method]
        best = best_counts[method]
        pct = 100.0 * best / total if total else 0.0
        print(f"  {method:20s} {best:4d}/{total:<4d} ({pct:5.1f}%)")


if __name__ == "__main__":
    main()
