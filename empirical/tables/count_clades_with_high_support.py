from collections import defaultdict
import csv
import sys
from pathlib import Path

infile = Path(sys.argv[1])
outfile = Path(sys.argv[2])

NUM_TAXA = 100
EXPECTED_BIPARTITIONS = NUM_TAXA - 3  # 97 internal branches for an unrooted binary tree
STRICT_COUNT_CHECK = True  # Set to False to warn instead of raising on count mismatches

METHOD_ORDER = [
    "reference",
    "tree-qmc",
    "wtree-qmc",
    "astral-iv",
    "wastral",
    "caster-site",
    "caster-pair",
]

METHOD_NAMES = {
    "reference": "Reference",
    "tree-qmc": "TREE-QMC",
    "wtree-qmc": "wTREE-QMC",
    "astral-iv": "ASTRAL-IV",
    "wastral": "wASTRAL",
    "caster-site": "CASTER-site",
    "caster-pair": "CASTER-pair",
}

METHOD_CLASS = {
    "reference": "reference",
    "tree-qmc": "summary",
    "wtree-qmc": "summary",
    "astral-iv": "summary",
    "wastral": "summary",
    "caster-site": "caster",
    "caster-pair": "caster",
}

REQUIRED_CLASSES = {"reference", "summary", "caster"}


def is_greater_or_equal(val_str, cutoff):
    """Returns True if val_str parses as a float greater than or equal to cutoff."""
    if not val_str:
        return False
    cleaned = val_str.strip()
    if cleaned in {"NA", "NaN", "nan"}:
        return False
    try:
        return float(cleaned) >= cutoff
    except ValueError:
        return False


rows = []
method_row_counts = defaultdict(int)
clade_methods = defaultdict(set)
clade_classes = defaultdict(set)

with infile.open("r", newline="", encoding="utf-8") as f:
    reader = csv.DictReader(f)
    for row in reader:
        clade_id = row["clade_id"].strip()
        method = row["method"].strip()
        if not clade_id or not method:
            continue
        rows.append((clade_id, method, row))
        method_row_counts[method] += 1
        clade_methods[clade_id].add(method)
        clade_classes[clade_id].add(METHOD_CLASS.get(method, f"other:{method}"))

# Verify each expected method appears exactly n - 3 times
mismatches = []
for method in METHOD_ORDER:
    observed = method_row_counts[method]
    if observed != EXPECTED_BIPARTITIONS:
        mismatches.append(f"{method}: expected {EXPECTED_BIPARTITIONS}, got {observed}")

unexpected_methods = sorted(set(method_row_counts.keys()) - set(METHOD_ORDER))
if unexpected_methods:
    print(f"Warning: unexpected methods in CSV: {', '.join(unexpected_methods)}")

if mismatches:
    msg = (
        f"Bipartition count mismatch (n={NUM_TAXA}, expected n-3={EXPECTED_BIPARTITIONS}): "
        + "; ".join(mismatches)
    )
    if STRICT_COUNT_CHECK:
        raise ValueError(msg)
    print(f"Warning: {msg}")

# Unique clades: present in only one of the 7 trees (including reference)
unique_clade_counts = defaultdict(int)
# All-classes clades: contains this method AND at least one reference, one summary, and one CASTER
all_classes_counts = defaultdict(int)

for clade_id, methods in clade_methods.items():
    if len(methods) == 1:
        only_method = next(iter(methods))
        unique_clade_counts[only_method] += 1

    if REQUIRED_CLASSES.issubset(clade_classes[clade_id]):
        for method in methods:
            all_classes_counts[method] += 1

# Aggregate high-support branch counts per method
high_support = {
    m: {"abayes": 0, "pp": 0, "caster_site": 0, "caster_pair": 0}
    for m in METHOD_ORDER
}

for clade_id, method, row in rows:
    if method not in high_support:
        high_support[method] = {"abayes": 0, "pp": 0, "caster_site": 0, "caster_pair": 0}

    counts = high_support[method]
    if is_greater_or_equal(row["iqtree_abayes"], 0.9):
        counts["abayes"] += 1
    if is_greater_or_equal(row["astral3_pp"], 0.9):
        counts["pp"] += 1
    if is_greater_or_equal(row["caster_site"], 90):
        counts["caster_site"] += 1
    if is_greater_or_equal(row["caster_pair"], 90):
        counts["caster_pair"] += 1

ordered_methods = METHOD_ORDER + unexpected_methods

with outfile.open("w", encoding="utf-8") as out:
    out.write("% Requires \\usepackage{booktabs} in preamble\n")
    out.write("\\begin{table}[htbp]\n")
    out.write("\\centering\n")
    out.write(
        f"\\caption[Support comparison for empirical datasets]{{ "
        f"\\textbf{{Support comparison for empirical datasets.}} "
        f"Proportions of high-support bipartitions in trees estimated by each method. "
        f"Proportion of bipartitions unique to a single tree (including reference). "
        f"Proportion of bipartitions found by the reference, at least one summary method, and at least one CASTER method. "
        f"Normalized is by $n - 3 = {EXPECTED_BIPARTITIONS}$ internal bipartitions for $n = {NUM_TAXA}$ taxa. "
        f"Raw bipartition count in parentheses.}}\n"
    )
    out.write("\\label{tab:method_summary}\n")
    out.write("\\begin{tabular}{l l l l l l l}\n")
    out.write("\\toprule\n")
    out.write(
        "Method & aBayes ($\\ge0.9$) & local PP ($\\ge0.9$) & "
        "CASTER-site ($\\ge90$) & CASTER-pair ($\\ge90$) & Unique Bipartitions & All Classes \\\\\n"
    )
    out.write("\\midrule\n")

    for method in ordered_methods:
        label = METHOD_NAMES.get(method, method)
        counts = high_support[method]
        denom = EXPECTED_BIPARTITIONS

        n_ab = counts["abayes"]
        n_pp = counts["pp"]
        n_cs = counts["caster_site"]
        n_cp = counts["caster_pair"]
        n_uq = unique_clade_counts[method]
        n_al = all_classes_counts[method]

        p_ab = counts["abayes"] / denom
        p_pp = counts["pp"] / denom
        p_cs = counts["caster_site"] / denom
        p_cp = counts["caster_pair"] / denom
        p_uq = unique_clade_counts[method] / denom
        p_al = all_classes_counts[method] / denom

        out.write(
            f"{label} & "
            f"{p_ab:.3f} ({n_ab:d}) & "
            f"{p_pp:.3f} ({n_pp:d}) & "
            f"{p_cs:.3f} ({n_cs:d}) & "
            f"{p_cp:.3f} ({n_cp:d}) & "
            f"{p_uq:.3f} ({n_uq:d}) & "
            f"{p_al:.3f} ({n_al:d}) \\\\\n"
        )

    out.write("\\bottomrule\n")
    out.write("\\end{tabular}\n")
    out.write("\\end{table}\n")

print(f"Wrote {outfile} with {len(ordered_methods)} method rows (denominator = {EXPECTED_BIPARTITIONS}).")
