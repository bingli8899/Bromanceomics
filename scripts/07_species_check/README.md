# 7. Identity of the "Pitcairnia punicea" sample

SRR5963860 is labelled *Pitcairnia punicea* but falls inside *Puya* in the plastome tree.
We checked its raw reads against our nuclear loci and against NCBI core_nt, next to a control
from the same BioProject (SRR5963859, *Pitcairnia gracilis*).

Needs BLAST+, seqkit and GNU parallel.

```bash
# nuclear loci that have both a Puya and a Pitcairnia sequence
python scripts/07_species_check/build_nuclear_db.py --loci_dir final_fasta --names data/accessions/nuclear_samples.csv --outdir db
makeblastdb -in db/own_nuclear_db.fasta -dbtype nucl -out db/own_nuclear_db

# all reads of each run against those loci
bash scripts/07_species_check/blast_nuclear_loci.sh SRR5963860 reads db results
bash scripts/07_species_check/blast_nuclear_loci.sh SRR5963859 reads db results

# random sample of reads against core_nt
SPECIES_DETECTOR=/path/to/species_detector bash scripts/07_species_check/blast_core_nt.sh reads core_nt_results
```

| File | Purpose |
|---|---|
| `build_nuclear_db.py` | BLAST database from our nuclear loci |
| `blast_nuclear_loci.sh` | megablast of every read, run in parallel blocks |
| `assign_reads.py` | assigns each read to the genus of its best hits and counts *Puya* vs *Pitcairnia* per locus |
| `blast_core_nt.sh` | remote BLAST of sampled reads against core_nt and species summary |
