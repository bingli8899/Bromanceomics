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

The assembly runner retains the original 20x coverage mask; the manuscript says
10x. This discrepancy needs to be resolved before reproducing the assemblies.
The IR2 coordinate table must also be supplied; its format is described in
`remove_IR2.py`.
