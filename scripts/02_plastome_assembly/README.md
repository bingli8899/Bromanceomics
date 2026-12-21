# 2. Plastome assembly

Needs BWA, SAMtools and BCFtools (>= 1.15), plann 1.1.2 and table2asn.

```bash
# download -> clean -> assemble, one run at a time
python scripts/02_plastome_assembly/run_assembly.py --list data/ncbi_metadata/wgs_download_list.csv --type wgs \
    --ref data/reference/NC_062148.1.fasta --workdir /path/to/scratch
python scripts/02_plastome_assembly/run_assembly.py --list data/ncbi_metadata/target_capture_download_list.csv --type tc \
    --ref data/reference/NC_062148.1.fasta --workdir /path/to/scratch

# annotate all plastomes (assembled and from GenBank)
PLANN_DIR=/path/to/plann-1.1.2 bash scripts/02_plastome_assembly/annotate_plann.sh --input_folder plastomes \
    --output_folder plann_output --reference data/reference/NC_062148.gb

# remove one copy of the inverted repeat
python scripts/02_plastome_assembly/remove_IR2.py --input_folder plastomes --txt_file IR2_coordinates.txt --output_folder plastomes_noIR2

# coding sequences per gene (used for dating)
bash scripts/02_plastome_assembly/tbl_to_gbf.sh plann_output plann_output
python scripts/02_plastome_assembly/extract_cds.py -i plann_output -o plastid_cds
```

| File | Purpose |
|---|---|
| `assemble_plastome.sh` | maps reads to *Puya raimondii* NC_062148 with BWA-MEM, removes duplicates, masks low-coverage sites, calls haploid variants and writes the consensus |
| `run_assembly.py` | loops over a download list |
| `annotate_plann.sh` | plann annotation |
| `remove_IR2.py` | cuts IR2 using a table of coordinates |
| `tbl_to_gbf.sh`, `extract_cds.py` | GenBank files from the plann tables, then one fasta per CDS |
| `reference_identity.py` | identity of every aligned sequence to the reference, to spot assemblies that just copy the reference. SRR31371535, SRR31371543 and SRR31371554 were removed on this basis |

Coverage mask: sites with depth below 20 after duplicate removal are masked. The original
runner passed 20 to the assembly script for both WGS and target-capture runs in every
version of it, and `run_assembly.py` keeps that default. The manuscript says 10x; the
per-sample assembly logs (kept only on the cluster) would settle which value the final
assemblies used, and no local record supports 10x.

The original runner did not download target-capture reads itself (they were fetched
separately) and carried on after a failed sample; `run_assembly.py` downloads, cleans and
assembles both kinds of data and stops at the first failure.
The IR2 coordinate table (tab-separated: file name without `.fasta`, 1-based start, end) is
not kept, and how its coordinates were obtained was not recorded. plann does not report IR
boundaries; an earlier version of the IR-removal script read the `IR-2` line of Chloe `.sff`
annotations instead. Files missing from the table are copied unchanged.
