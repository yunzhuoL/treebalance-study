# re-query NCBI for genera that ncbi_lookup_characoid.py could not resolve (homonyms,
# spelling variants) and print their family and order
import urllib.request
import urllib.parse
import json
import xml.etree.ElementTree as ET
import time

queries = {
    "cynodon_fish": '"Cynodon"[Scientific Name] AND Characiformes[Organism]',
    "hemiodus": '"Hemiodus"[Scientific Name] AND genus[Rank]',
    "hypostomus": '"Hypostomus"[Scientific Name] AND genus[Rank]',
    "hydrolycus": '"Hydrolycus"[Scientific Name] AND genus[Rank]',
    "markiana": '"Markiana"[Scientific Name] AND genus[Rank]',
    "orthospinus": '"Orthospinus"[Scientific Name] AND genus[Rank]',
    "rhaphiodon_fish": '"Rhaphiodon"[Scientific Name] AND Characiformes[Organism]',
    "aphyodite": '"Aphyodite"[Scientific Name]',
    "cheirodontopsis": '"Cheirodontopsis"[Scientific Name]',
    "eretmopterus": '"Eretmopterus"[Scientific Name]',
    "pselogrammus": '"Pselogrammus"[Scientific Name]',
    "macropsobrycon": '"Macropsobrycon"[Scientific Name] AND genus[Rank]',
    "lonchogenys": '"Lonchogenys"[Scientific Name] AND genus[Rank]',
}

for label, query in queries.items():
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
        f"?db=taxonomy&term={urllib.parse.quote(query)}&retmax=5&retmode=json"
    )
    resp = urllib.request.urlopen(url)
    data = json.loads(resp.read())
    ids = data["esearchresult"]["idlist"]

    if ids:
        time.sleep(1.5)
        furl = (
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
            f"?db=taxonomy&id={ids[0]}&retmode=xml"
        )
        resp2 = urllib.request.urlopen(furl)
        root = ET.fromstring(resp2.read())
        taxon = root.find("Taxon")
        sci = taxon.find("ScientificName").text
        rank = taxon.find("Rank").text
        lineage_ex = taxon.find("LineageEx")
        family = order = None
        if lineage_ex:
            for anc in lineage_ex.findall("Taxon"):
                if anc.find("Rank").text == "family":
                    family = anc.find("ScientificName").text
                if anc.find("Rank").text == "order":
                    order = anc.find("ScientificName").text
        print(f"{label:25s} -> {sci} ({rank}), family={family}, order={order}")
    else:
        print(f"{label:25s} -> NOT FOUND in NCBI")

    time.sleep(1.5)
