#!/bin/bash
# BLAST every read of a run against our nuclear loci and count, locus by locus, which
# genus the reads match best (see assign_reads.py).
# Reads are streamed from the gzipped fastq files, so no uncompressed copy is written.
# The read stream is cut into blocks that are BLASTed side by side: on a database this
# small blastn uses only one or two cores whatever -num_threads says, so splitting the
# reads is what makes a full run fast (about 7 min for 73 million reads with 40 jobs).
# The hits are identical to those from a single blastn run over the same reads.
#
#   bash blast_nuclear_loci.sh <SRR> <dir with SRR_1.fastq.gz and SRR_2.fastq.gz> <db_dir> <out_dir> [jobs]
# <db_dir> holds own_nuclear_db (makeblastdb on the output of build_nuclear_db.py).
set -euo pipefail

SRR=$1
IN=$2
DB=$3
OUT=$4/$SRR
JOBS=${5:-40}
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TMP=$IN/parallel_tmp
mkdir -p "$OUT" "$TMP"
FMT="6 qseqid sseqid pident length bitscore qlen"

{
    seqkit fq2fa "$IN/${SRR}_1.fastq.gz" | seqkit replace -p '^(\S+).*' -r '${1}/1'
    seqkit fq2fa "$IN/${SRR}_2.fastq.gz" | seqkit replace -p '^(\S+).*' -r '${1}/2'
} |
    parallel --pipe --recstart '>' --block 40M -j "$JOBS" --tmpdir "$TMP" \
        "blastn -task megablast -db $DB/own_nuclear_db -evalue 1e-20 -max_target_seqs 5000 -max_hsps 1 -num_threads 1 -outfmt '$FMT'" \
        2> "$OUT/blast_own_nuclear_allreads.warnings.log" |
    python3 "$HERE/assign_reads.py" --taxmap "$DB/own_nuclear_db.taxmap.tsv" \
        --out_prefix "$OUT/own_nuclear_allreads" --min_len 100 --min_pident 85 --locus_sep __
rmdir "$TMP" 2>/dev/null || true
