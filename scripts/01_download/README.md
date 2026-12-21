# 1. Download

Needs EDirect, SRA Toolkit and fastp in `PATH`. Run from the repository root.

```bash
# search GenBank and SRA, then compare which species are in which dataset
python scripts/01_download/GetData.py --metadata_download --process_metadata \
    --organism_group Bromeliaceae --overwrite_log

# one run per species for the species without a GenBank plastome
python scripts/01_download/select_runs.py

# download the GenBank plastomes
python scripts/01_download/GetData.py --organism_group Bromeliaceae \
    --plastome_assemblies_download --output_dir /path/to/output
```

| File | Purpose |
|---|---|
| `metadata_download.sh` | EDirect queries for plastomes, WGS runs and target-capture runs |
| `GetData.py`, `utilities.py` | runs the search, filters the metadata, lists species unique to each data type, downloads plastomes. Everything is logged to `data/ncbi_metadata/out.log` |
| `select_runs.py` | keeps the largest run per species |
| `download_srr.sh` | `fasterq-dump` for one run |
| `clean_reads.sh` | fastp: adapters, poly-G tails, reads shorter than 100 bp |

Reads are downloaded and cleaned one run at a time by `02_plastome_assembly/run_assembly.py`.
Search results change over time; ours are from 5 Feb 2025.
