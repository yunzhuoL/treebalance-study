#!/usr/bin/env python3
"""
Genus -> family table for the fish tree figure.
"""
import csv
import sys

DEFAULT_IN = "../../../subsampling/fish/characoid_genus_to_family.tsv"
DEFAULT_OUT = "fish_family.tsv"

OUTGROUP_FAMILIES = {
    "Citharinidae", "Distichodontidae",
    "Astroblepidae", "Callichthyidae", "Heptapteridae", "Loricariidae",
    "Pimelodidae", "Pseudopimelodidae", "Scoloplacidae", "Trichomycteridae",
    "Rhamphichthyidae",
    "Cyprinidae",
}


def main():
    in_path = sys.argv[1] if len(sys.argv) > 1 else DEFAULT_IN
    out_path = sys.argv[2] if len(sys.argv) > 2 else DEFAULT_OUT

    rows = []
    with open(in_path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            genus = r["genus"].strip()
            family = r["family"].strip()
            group = "Outgroup" if family in OUTGROUP_FAMILIES else family
            rows.append((genus, family, group))

    rows.sort()
    with open(out_path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["genus", "family", "group"])
        w.writerows(rows)

    groups = sorted({g for _, _, g in rows})
    print(f"wrote {len(rows)} genera to {out_path}")
    print(f"{len(groups)} family groups (outgroups merged)")


if __name__ == "__main__":
    main()
