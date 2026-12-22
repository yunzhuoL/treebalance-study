# look up the family and order of every genus in the fish tree via NCBI E-utilities
"""
NCBI Taxonomy lookup for Characoid fish genera.
"""

import urllib.request
import urllib.parse
import json
import xml.etree.ElementTree as ET
import time
import treeswift

import sys
from pathlib import Path

tree_path = "75-RAxML.tre"
outfile = "characoid_genus_to_family-base.tsv"

tmp_path = Path(outfile)
if tmp_path.is_file():
    sys.exit("Output file already exists. Exiting.")



nex = treeswift.read_tree_nexus(tree_path)
tree = nex["tree_1"]
leaves = sorted(l.label for l in tree.traverse_leaves())
genera = sorted(set(l.split("_")[0] for l in leaves))
print(f"Tree has {len(leaves)} taxa, {len(genera)} unique genera")

all_taxids = []
batch_size = 5

for start in range(0, len(genera), batch_size):
    batch = genera[start:start + batch_size]
    query = " OR ".join(f'"{g}"[Scientific Name]' for g in batch)
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
        f"?db=taxonomy&term={urllib.parse.quote(query)}&retmax=100&retmode=json"
    )
    resp = urllib.request.urlopen(url)
    data = json.loads(resp.read())
    ids = data["esearchresult"]["idlist"]
    all_taxids.extend(ids)

    done = min(start + batch_size, len(genera))
    if done % 25 == 0 or done == len(genera):
        print(f"  esearch: {done}/{len(genera)}")
    time.sleep(1.0)

print(f"\nTotal taxonomy IDs found: {len(all_taxids)}")

genus_to_family = {}
fetch_batch = 50

for start in range(0, len(all_taxids), fetch_batch):
    batch_ids = all_taxids[start:start + fetch_batch]
    id_str = ",".join(batch_ids)
    fetch_url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
        f"?db=taxonomy&id={id_str}&retmode=xml"
    )
    resp = urllib.request.urlopen(fetch_url)
    xml_data = resp.read()
    root = ET.fromstring(xml_data)

    for taxon in root.findall("Taxon"):
        sci_name = taxon.find("ScientificName").text
        rank = taxon.find("Rank").text
        lineage_ex = taxon.find("LineageEx")
        family = None
        order = None
        if lineage_ex is not None:
            for anc in lineage_ex.findall("Taxon"):
                anc_rank = anc.find("Rank").text
                anc_name = anc.find("ScientificName").text
                if anc_rank == "family":
                    family = anc_name
                if anc_rank == "order":
                    order = anc_name

        sci_lower = sci_name.lower()
        if sci_lower in genera:
            genus_to_family[sci_lower] = {
                "ncbi_name": sci_name,
                "rank": rank,
                "family": family,
                "order": order,
            }

    print(f"  efetch: IDs {start+1}-{min(start+fetch_batch, len(all_taxids))}")
    time.sleep(1.0)

print(f"\nMapped: {len(genus_to_family)}/{len(genera)}")

missing = [g for g in genera if g not in genus_to_family]
if missing:
    print(f"Missing ({len(missing)}): {missing}")

no_family = [g for g, info in genus_to_family.items() if info["family"] is None]
if no_family:
    print(f"No family resolved ({len(no_family)}): {no_family}")


with open(outfile, "w") as f:
    f.write("genus\tncbi_name\trank\tfamily\torder\n")
    for g in sorted(genus_to_family.keys()):
        info = genus_to_family[g]
        f.write(f"{g}\t{info['ncbi_name']}\t{info['rank']}\t{info['family']}\t{info['order']}\n")

print(f"\nSaved to: {outfile}")

from collections import Counter
fam_counts = Counter(info["family"] for info in genus_to_family.values())
print(f"\n{len(fam_counts)} unique families:")
for fam, cnt in sorted(fam_counts.items(), key=lambda x: -x[1]):
    print(f"  {str(fam):30s} {cnt:3d} genera")
