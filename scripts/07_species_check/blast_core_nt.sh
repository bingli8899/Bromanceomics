#!/bin/bash
# BLAST a random sample of reads against NCBI core_nt and summarise the hits by species,
# following SpeciesDetector (Cornell BioHPC). core_nt is too large to keep locally, so
# the search is sent to NCBI through the BLAST URL API in small batches; the summary is
# made with SpeciesDetector's species_distribution_v6.py.
#
#   bash blast_core_nt.sh <fastq_dir> <out_dir> [n_reads] [batch_size] [parallel_batches]
#
# <fastq_dir> holds <sample>_1.fastq.gz and <sample>_2.fastq.gz; each file is one row
# in the report. Re-running resumes: finished batches are not searched again.
# Set SPECIES_DETECTOR to the SpeciesDetector folder and BLASTDB to a folder with NCBI taxdb.
set -euo pipefail

IN=$1
OUT=$2
N=${3:-1000}
BATCH=${4:-50}
JOBS=${5:-3}
SD=${SPECIES_DETECTOR:-species_detector}
FMT="6 std staxids sscinames scomnames sblastnames sskingdoms"

mkdir -p "$OUT/blast_out_dir" "$OUT/batches"

for fq in "$IN"/*_1.fastq.gz "$IN"/*_2.fastq.gz; do
    [ -e "$fq" ] || continue
    prefix=$(basename "$fq" .fastq.gz)_${N}
    fa=$OUT/$prefix.fasta
    if [ ! -s "$fa" ]; then
        # uniform random sample over the whole file, seed as upstream. (seqkit sample -n
        # stops as soon as it has N reads and so never reaches the end of the file;
        # over-sample by proportion instead, then shuffle and keep N.)
        total=$(seqkit stats -T "$fq" | awk 'NR==2 {print $4}')
        seqkit sample -p "$(awk -v n="$N" -v t="$total" 'BEGIN {p = 1.5 * n / t; print (p > 1 ? 1 : p)}')" \
            -s 100 "$fq" 2> "$OUT/$prefix.sample.log" | seqkit shuffle -s 100 2> /dev/null |
            seqkit head -n "$N" | seqkit fq2fa > "$fa"
    fi
    echo "$prefix: $(grep -c '>' "$fa") reads sampled"
    if [ ! -d "$OUT/batches/$prefix" ]; then
        seqkit split2 -s "$BATCH" -O "$OUT/batches/$prefix" "$fa" 2> /dev/null
    fi
done

# One remote search per batch through NCBI's BLAST URL API (blastn -remote kept
# hanging). A batch is done once its .blast.done
# marker exists. megablast + low-complexity filter = the blastn defaults upstream uses;
# the single best hit per read is kept when the result is formatted.
API=https://blast.ncbi.nlm.nih.gov/Blast.cgi
run_batch() {
    q=$1
    out=${q%.fasta}.blast
    [ -e "$out.done" ] && return 0
    for attempt in 1 2 3 4 5 6; do
        sleep $(( (RANDOM % 20) + 10 ))          # keep submissions spaced out
        RID=$(curl -s --max-time 180 -X POST "$API" --data-urlencode "CMD=Put" \
            --data-urlencode "PROGRAM=blastn" --data-urlencode "MEGABLAST=on" \
            --data-urlencode "DATABASE=core_nt" --data-urlencode "FILTER=L" \
            --data-urlencode "HITLIST_SIZE=5" --data-urlencode "QUERY@$q" |
            grep -oP 'RID = \K\S+' | head -1)
        if [ -z "$RID" ]; then sleep 180; continue; fi
        echo "$RID" > "$out.rid"
        status=WAITING
        for poll in $(seq 1 15); do               # poll once a minute; a normal batch takes
                                                  # 1-3 min, and a request that is still
                                                  # waiting after 15 min is stuck: resubmit
            sleep 60
            status=$(curl -s --max-time 60 "$API?CMD=Get&FORMAT_OBJECT=SearchInfo&RID=$RID" |
                grep -oP 'Status=\K\w+' | head -1)
            [ "$status" == "WAITING" ] || [ -z "$status" ] || break
        done
        if [ "$status" == "READY" ] && blast_formatter -rid "$RID" -max_target_seqs 1 \
            -outfmt "$FMT" -out "$out.tmp" 2> "$out.err"; then
            mv -f "$out.tmp" "$out" && touch "$out.done"
            return 0
        fi
        echo "attempt $attempt failed for $q (status=$status)" >&2
    done
    echo "FAILED after 6 attempts: $q" >&2
    return 0
}
export -f run_batch
export FMT API

find "$OUT/batches" -name "*.fasta" | sort | parallel -j "$JOBS" run_batch {}

n_total=$(find "$OUT/batches" -name "*.fasta" | wc -l)
n_done=$(find "$OUT/batches" -name "*.blast.done" | wc -l)
echo "batches finished: $n_done of $n_total"

for d in "$OUT"/batches/*/; do
    prefix=$(basename "$d")
    find "$d" -name "*.blast" | sort | xargs -r cat > "$OUT/blast_out_dir/$prefix.blast.new"
    mv -f "$OUT/blast_out_dir/$prefix.blast.new" "$OUT/blast_out_dir/$prefix.blast"
done

# upstream summary step, unchanged. Its fig.show() calls wait forever for a browser on
# a headless server, so they are switched off from outside rather than editing upstream.
(cd "$OUT" && python3 -c "
import sys, runpy
import plotly.graph_objects as go
go.Figure.show = lambda *a, **k: None
sys.argv = ['species_distribution_v6.py', '--base_directory', '.', '--blast_directory', 'blast_out_dir', '--ecut', '1e-5', '--sort_by', 'name']
runpy.run_path('$SD/species_distribution_v6.py', run_name='__main__')
" > species_distribution.log 2>&1) || true
grep -h "Overall Top" "$OUT/species_distribution.log" || tail -5 "$OUT/species_distribution.log"
