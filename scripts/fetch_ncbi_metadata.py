#!/usr/bin/env python3
import requests
import xml.etree.ElementTree as ET
import pandas as pd
import time
import sys
from pathlib import Path
import re

NCBI = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

# CHANGE THESE:
API_KEY = "025d08c033560e04840847cfd87a0d991108"   
EMAIL   = "bingli8899@gmail.com"    
TOOL    = "PlastomeFetcher"

# With API key you can go up to 10 rps safely
SLEEP = 0.10


def parse_xml(x):
    try:
        return ET.fromstring(x)
    except:
        return None


def esearch_nuccore(acc):
    """Search nuccore for an accession (with [ACCN]) and return UID."""
    params = {
        "db": "nuccore",
        "term": f"{acc}[ACCN]",
        "retmode": "xml",
        "api_key": API_KEY,
        "email": EMAIL,
        "tool": TOOL
    }

    r = requests.get(f"{NCBI}/esearch.fcgi", params=params)
    root = parse_xml(r.text)
    if root is None:
        return None

    node = root.find(".//IdList/Id")
    return node.text if node is not None else None


def fetch_genbank_pub(uid):
    """
    Use GenBank FLATFILE (rettype=gb&retmode=text) because XML is unreliable on clusters.
    Extract publication info from REFERENCE blocks.
    """
    params = {
        "db": "nuccore",
        "id": uid,
        "rettype": "gb",
        "retmode": "text",
        "api_key": API_KEY,
        "email": EMAIL,
        "tool": TOOL
    }

    r = requests.get(f"{NCBI}/efetch.fcgi", params=params)
    text = r.text

    if not text or "REFERENCE" not in text:
        return None

    # Split references
    refs = text.split("REFERENCE")
    if len(refs) < 2:
        return None

    # First real publication block (skip direct submissions)
    for block in refs[1:]:
        # Extract title
        m = re.search(r"TITLE\s+(.+)", block)
        if not m:
            continue
        title = m.group(1).strip()

        # Skip Direct Submission
        if title.lower().startswith("direct submission"):
            continue

        # Extract journal
        m = re.search(r"JOURNAL\s+(.+)", block)
        journal = m.group(1).strip() if m else None

        # Extract PMID
        m = re.search(r"PUBMED\s+(\d+)", block)
        pmid = m.group(1) if m else None

        # Extract year
        year = None
        if journal:
            m = re.search(r"(19|20)\d{2}", journal)
            if m:
                year = m.group(1)

        # Extract DOI
        doi = None
        if journal:
            m = re.search(r"(10\.\d{4,9}/[-._;()/:A-Za-z0-9]+)", journal)
            if m:
                doi = m.group(1)

        return title, journal, year, doi, pmid

    return None


def main():
    infile = sys.argv[1]
    outfile = sys.argv[2]

    ids = [x.strip() for x in open(infile) if x.strip()]

    rows = []

    for acc in ids:
        print(f"[*] {acc:20}", end=" ")

        uid = esearch_nuccore(acc)
        if not uid:
            print("UID=None")
            rows.append({"Accession": acc})
            continue

        print(f"UID={uid}", end=" ")

        pub = fetch_genbank_pub(uid)
        if pub:
            title, journal, year, doi, pmid = pub
            print("PUB=OK")
        else:
            print("PUB=None")
            title = journal = year = doi = pmid = None

        rows.append({
            "Accession": acc,
            "UID": uid,
            "PMID": pmid,
            "Title": title,
            "Journal": journal,
            "Year": year,
            "DOI": doi
        })

        time.sleep(SLEEP)

    df = pd.DataFrame(rows)
    df.to_csv(outfile, index=False)

    print(f"\nSaved to {outfile}")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        print("Usage: python fetch_ncbi_metadata.py accession_list.txt output.csv")
        sys.exit()
    main()
