from collections import defaultdict
import csv
import sys
from pathlib import Path

infile = Path(sys.argv[1])
outfile = Path(sys.argv[2])

METHOD_NAMES = {
    "reference": "Reference",
    "tree-qmc": "TREE-QMC",
    "wtree-qmc": "wTREE-QMC",
    "astral-iv": "ASTRAL-IV",
    "wastral": "wASTRAL",
    "caster-site": "CASTER-site",
    "caster-pair": "CASTER-pair",
}
EXPECTED_METHODS = set(METHOD_NAMES.keys())


def is_greater_or_equal(val_str, target):
    """Safely checks if a numeric cell string is >= target."""
    if not val_str:
        return False
    cleaned = val_str.strip()
    if cleaned in {"NA", "NaN", "nan"}:
        return False
    try:
        return float(cleaned) >= target
    except ValueError:
        return False


def is_unanimously_supported(row):
    """Returns True if aBayes >= 0.9, ASTRAL PP >= 0.9, and both CASTER supports >= 90."""
    return (
        is_greater_or_equal(row["iqtree_abayes"], 0.9)
        and is_greater_or_equal(row["astral3_pp"], 0.9)
        and is_greater_or_equal(row["caster_site"], 90)
        and is_greater_or_equal(row["caster_pair"], 90)
    )


def clade_is_unanimously_supported(clade_rows):
    """True only if all 7 methods appear for the clade and every row meets thresholds."""
    present_methods = {r["method"].strip() for r in clade_rows}
    if not EXPECTED_METHODS.issubset(present_methods):
        return False
    return all(is_unanimously_supported(r) for r in clade_rows)


def format_cell(val):
    """Formats missing/NA values cleanly for LaTeX."""
    if val is None:
        return "--"
    cleaned = val.strip()
    return "--" if cleaned in {"", "NA", "NaN", "nan"} else cleaned


rows_by_clade = defaultdict(list)
with infile.open("r", newline="", encoding="utf-8") as f:
    reader = csv.DictReader(f)
    for row in reader:
        clade_id = row["clade_id"].strip()
        rows_by_clade[clade_id].append(row)

rows = []
skipped_count = 0
skipped_clades = 0

for clade_id, clade_rows in rows_by_clade.items():
    if clade_is_unanimously_supported(clade_rows):
        skipped_count += len(clade_rows)
        skipped_clades += 1
        continue
    rows.extend(clade_rows)

header_line = (
    "Clade & Method & aBayes & PP & Quartets ($q_1/q_2/q_3$) & "
    "EN & CASTER-site & CASTER-pair \\\\\n"
)

with outfile.open("w", encoding="utf-8") as out:
    out.write("% Requires \\usepackage{longtable} and \\usepackage{booktabs} in preamble\n")
    out.write("\\begin{longtable}{r l c c c c c c}\n")

    # Caption and main header (appears on first page)
    out.write(
        "\\caption[XXXX branch support]{\\textbf{XXXX branch support.}\n"
        "Branch support values across species tree estimation methods, excluding clades that appear\n"
        "in all 7 trees with unanimous support (aBayes $\\ge$ 0.9, PP $\\ge$ 0.9, CASTER-site $\\ge$ 90, CASTER-pair $\\ge$ 90).\n"
        "aBayes support was computed with IQ-TREE-2 (range is 0.333 to 1 but can be 0 on fixed trees.\n"
        "PP is the local posterior probability computed with with ASTRAL-III given binary gene trees (range: 0 to 1).\n"
        "$q1$ is the quartet support corresponding to the branch resolution in the species tree, and $q2$ and $q3$ are the alternative resolutions (range: 0 to 1)."
        "EN is the effective number of gene trees.\n"
        "CASTER-pair and CASTER-site are the branch support given by these respective methods (range: 0 to 100).}\n"
    )
    out.write("\\label{tab:clade_support} \\\\\n")
    out.write("\\toprule\n")
    out.write(header_line)
    out.write("\\midrule\n")
    out.write("\\endfirsthead\n\n")

    # Repeated header (appears at top of subsequent pages)
    out.write("\\multicolumn{8}{c}{{\\tablename\\ \\thetable{} -- continued from previous page}} \\\\\n")
    out.write("\\toprule\n")
    out.write(header_line)
    out.write("\\midrule\n")
    out.write("\\endhead\n\n")

    # Footer at bottom of pages before the final page
    out.write("\\midrule\n")
    out.write("\\multicolumn{8}{r}{{Continued on next page}} \\\\\n")
    out.write("\\endfoot\n\n")

    # Final footer at the very end of the table
    out.write("\\bottomrule\n")
    out.write("\\endlastfoot\n\n")

    prev_clade = None
    for row in rows:
        clade_id = row["clade_id"].strip()
        method = METHOD_NAMES.get(row["method"].strip(), row["method"].strip())

        if prev_clade is not None and clade_id != prev_clade:
            out.write("\\addlinespace[6pt]\n")

        display_clade = clade_id if clade_id != prev_clade else ""
        prev_clade = clade_id

        cells = [
            display_clade,
            method,
            format_cell(row["iqtree_abayes"]),
            format_cell(row["astral3_pp"]),
            format_cell(row["astral3_quartets"]),
            format_cell(row["astral3_en"]),
            format_cell(row["caster_site"]),
            format_cell(row["caster_pair"]),
        ]

        out.write(" & ".join(cells) + " \\\\\n")

    out.write("\\end{longtable}\n")

print(
    f"Wrote {outfile} with {len(rows)} rows "
    f"(skipped {skipped_count} rows across {skipped_clades} unanimously supported clades)."
)
