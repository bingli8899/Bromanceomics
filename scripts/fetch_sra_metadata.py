#!/usr/bin/env python3
"""
Fetch SRA metadata from NCBI.

For SRA accessions (SRR, ERR, DRR), fetches:
  - BioProject ID (PRJNA...)
  - BioProject Name/Title
  - BioSample ID (SRS...)
  - Experiment ID (SRX...)

GenBank/RefSeq accessions (NC_, BK_, etc.) are skipped.

Output: CSV file with SRA metadata
"""

import requests
import xml.etree.ElementTree as ET
import pandas as pd
import time
import sys
from pathlib import Path


# NCBI rate limiting: 3 requests per second without API key
DELAY_BETWEEN_REQUESTS = 0.34  # seconds


def parse_xml(text):
    """Safely parse XML, return None if parse fails."""
    try:
        return ET.fromstring(text)
    except ET.ParseError:
        return None
    except Exception:
        return None


def search_sra_id(acc, retries=3):
    """
    Search for internal SRA ID using the accession.
    
    Args:
        acc: SRA accession (e.g., SRR10023782)
        retries: Number of retries on failure
        
    Returns:
        Internal SRA ID or None
    """
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
    params = {
        "db": "sra",
        "term": acc,
        "retmode": "xml"
    }
    
    for attempt in range(retries):
        try:
            r = requests.get(url, params=params, timeout=10)
            r.raise_for_status()
            
            root = parse_xml(r.text)
            if root is None:
                return None
            
            ids = [i.text for i in root.findall(".//Id")]
            return ids[0] if ids else None
            
        except requests.exceptions.RequestException:
            if attempt < retries - 1:
                time.sleep(2 ** attempt)
            else:
                return None


def fetch_sra_details(sra_uid, retries=3):
    """
    Fetch SRA run details: SRX, SRP, BioProject, BioProject title, BioSample.
    
    Args:
        sra_uid: Internal SRA UID
        retries: Number of retries on failure
        
    Returns:
        Dict with keys: srx, srp, bioproject, bioproject_title, biosample
    """
    result = {
        "srx": None,
        "srp": None,
        "bioproject": None,
        "bioproject_title": None,
        "biosample": None
    }
    
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    params = {
        "db": "sra",
        "id": sra_uid,
        "retmode": "xml"
    }
    
    for attempt in range(retries):
        try:
            r = requests.get(url, params=params, timeout=10)
            r.raise_for_status()
            
            root = parse_xml(r.text)
            if root is None:
                return result
            
            # Extract SRX (Experiment accession)
            for elem in root.findall(".//EXPERIMENT"):
                srx = elem.attrib.get("accession")
                if srx:
                    result["srx"] = srx
                    break
            
            # Extract SRP (Study accession) and BioProject from STUDY element
            for elem in root.findall(".//STUDY"):
                srp = elem.attrib.get("accession")
                if srp:
                    result["srp"] = srp
                
                # BioProject is in the alias attribute (format: PRJNA... or ERP...)
                bp_alias = elem.attrib.get("alias")
                if bp_alias and (bp_alias.startswith("PRJNA") or bp_alias.startswith("ERP")):
                    result["bioproject"] = bp_alias
                break
            
            # Extract BioSample/SRS (Sample accession)
            for elem in root.findall(".//SAMPLE"):
                srs = elem.attrib.get("accession")
                if srs:
                    result["biosample"] = srs
                    break
            
            return result
            
        except requests.exceptions.RequestException:
            if attempt < retries - 1:
                time.sleep(2 ** attempt)
            else:
                return result


def fetch_bioproject_title(bioproject_id, retries=3):
    """
    Fetch the title/name of a BioProject (PRJNA or ERP).
    
    Args:
        bioproject_id: BioProject ID (e.g., PRJNA562459 or ERP166455)
        retries: Number of retries on failure
        
    Returns:
        BioProject title/name or None
    """
    if not bioproject_id:
        return None
    
    # Determine which database to use
    if bioproject_id.startswith("ERP"):
        # ERP projects are in the ENA database
        db = "bioproject"  # Still use bioproject, ENA handles ERP
    else:
        # PRJNA projects are standard NCBI BioProjects
        db = "bioproject"
    
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
    params = {
        "db": db,
        "term": bioproject_id,
        "retmode": "xml"
    }
    
    for attempt in range(retries):
        try:
            r = requests.get(url, params=params, timeout=10)
            r.raise_for_status()
            
            root = parse_xml(r.text)
            if root is None:
                return None
            
            # Get the first matched BioProject ID
            bp_uid = root.findtext(".//Id")
            if not bp_uid:
                return None
            
            # Now fetch the details
            fetch_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
            fetch_params = {
                "db": db,
                "id": bp_uid,
                "retmode": "xml"
            }
            
            r2 = requests.get(fetch_url, params=fetch_params, timeout=10)
            r2.raise_for_status()
            
            root2 = parse_xml(r2.text)
            if root2 is None:
                return None
            
            # Extract project title (works for both PRJNA and ERP)
            title = root2.findtext(".//ProjectDescr/Title")
            if not title:
                title = root2.findtext(".//Description")
            return title
            
        except requests.exceptions.RequestException:
            if attempt < retries - 1:
                time.sleep(2 ** attempt)
            else:
                return None


def is_sra_accession(accession):
    """Check if accession is from SRA database."""
    return any(accession.startswith(prefix) for prefix in ["SRR", "ERR", "DRR"])


def fetch_metadata(accession):
    """
    Fetch metadata for a single SRA accession.
    
    Args:
        accession: NCBI accession ID
        
    Returns:
        Dictionary with metadata fields, or None if not SRA accession
    """
    # Skip non-SRA accessions
    if not is_sra_accession(accession):
        print(f"[SKIP] {accession:20} (not SRA)")
        return None
    
    print(f"[*] {accession:20}", end=" ", flush=True)
    
    # Initialize fields
    bioproject = None
    bioproject_title = None
    biosample = None
    srx = None
    srp = None
    
    # Step 1: Get internal SRA UID
    sra_uid = search_sra_id(accession)
    if not sra_uid:
        print("✗ Failed to find SRA ID")
        return None
    
    print(f"UID={sra_uid}", end=" ", flush=True)
    time.sleep(DELAY_BETWEEN_REQUESTS)
    
    # Step 2: Fetch SRA record details
    sra_details = fetch_sra_details(sra_uid)
    srx = sra_details["srx"]
    srp = sra_details["srp"]
    bioproject = sra_details["bioproject"]
    biosample = sra_details["biosample"]
    
    if srx:
        print(f"SRX={srx}", end=" ", flush=True)
    if srp:
        print(f"SRP={srp}", end=" ", flush=True)
    if bioproject:
        print(f"BP={bioproject}", end=" ", flush=True)
    if biosample:
        print(f"BS={biosample}", end=" ", flush=True)
    
    time.sleep(DELAY_BETWEEN_REQUESTS)
    
    # Step 3: Fetch BioProject title
    if bioproject:
        bioproject_title = fetch_bioproject_title(bioproject)
        if bioproject_title:
            print(f"Title='{bioproject_title[:40]}...'", end=" ", flush=True)
        time.sleep(DELAY_BETWEEN_REQUESTS)
    
    print()  # newline
    
    return {
        "Accession": accession,
        "BioProject": bioproject,
        "BioProject_Title": bioproject_title,
        "Experiment": srx,
        "Study": srp,
        "BioSample": biosample
    }


def main():
    """Main entry point."""
    # Parse arguments
    input_file = "accession_list.txt"
    output_file = "sra_metadata.csv"
    
    if len(sys.argv) > 1:
        input_file = sys.argv[1]
    if len(sys.argv) > 2:
        output_file = sys.argv[2]
    
    # Check if input file exists
    if not Path(input_file).exists():
        print(f"✗ Error: Input file '{input_file}' not found")
        sys.exit(1)
    
    # Read accessions
    with open(input_file) as f:
        accessions = [line.strip() for line in f if line.strip()]
    
    if not accessions:
        print(f"✗ Error: No accessions found in '{input_file}'")
        sys.exit(1)
    
    print(f"Processing {len(accessions)} accessions from '{input_file}'")
    print(f"Output will be saved to '{output_file}'\n")
    
    results = []
    for accession in accessions:
        try:
            result = fetch_metadata(accession)
            if result is not None:
                results.append(result)
        except Exception as e:
            print(f"  ✗ Error: {e}")
            continue
    
    # Save results
    if results:
        df = pd.DataFrame(results)
        df.to_csv(output_file, index=False)
        
        print(f"\n✓ Successfully saved results to '{output_file}'")
        print(f"  Total SRA accessions processed: {len(results)}")
        print(f"  With BioProject: {df['BioProject'].notna().sum()}")
        print(f"  With BioProject Title: {df['BioProject_Title'].notna().sum()}")
    else:
        print(f"\n✗ No SRA accessions found to process")
        sys.exit(1)


if __name__ == "__main__":
    main()
