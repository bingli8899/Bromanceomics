# 3. Nuclear loci

Needs HybPiper 2.3.2 (with BWA and SPAdes).

```bash
THREADS=16 bash scripts/03_nuclear_assembly/download_clean_reads.sh accessions.txt raw_reads cleaned_reads
bash scripts/03_nuclear_assembly/run_hybpiper.sh --namelist samples.txt --bait Bromeliad1815_targets.fasta \
    --input_folder cleaned_reads/wgs_cleaned_rawreads --threads 16
python scripts/03_nuclear_assembly/merge_loci.py --hybpiper hybpiper_sequences --published li2026_loci --out final_fasta
```

| File | Purpose |
|---|---|
| `download_clean_reads.sh` | downloads and cleans a supplied list of SRA runs |
| `run_hybpiper.sh` | `hybpiper assemble`, `stats` and `retrieve_sequences` against the Bromeliad1815 targets |
| `merge_loci.py` | adds the new sequences to the per-locus files of Li et al. (2026) |

Prepare `accessions.txt` and `samples.txt` with the ten SRA run IDs from
`data/accessions/nuclear_samples.csv`, one per line. Use the same IDs in both files.
