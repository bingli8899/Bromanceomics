#!/bin/bash
# Convert plann feature tables (.tbl + .fsa) to GenBank flat files with table2asn.
# Usage: tbl_to_gbf.sh <input_dir> <output_dir> [table2asn_path]

INPUT_DIR="$1"
OUTPUT_DIR="$2"
TABLE2ASN="${3:-table2asn}"

mkdir -p "$OUTPUT_DIR"

for tbl_file in "$INPUT_DIR"/*.tbl; do
    [ -e "$tbl_file" ] || continue
    name=$(basename "$tbl_file" .tbl)
    fsa_file="$INPUT_DIR/${name}.fsa"
    [ -f "$fsa_file" ] || { echo "no .fsa for $name"; continue; }

    # table2asn can return non-zero even when the output is fine, so check the file instead
    "$TABLE2ASN" -i "$fsa_file" -f "$tbl_file" -o "$OUTPUT_DIR/${name}.gbf" -V vb -a s > /dev/null 2>&1 || true
    [ -f "$OUTPUT_DIR/${name}.gbf" ] || echo "failed: $name"
done
