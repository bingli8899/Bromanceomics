#!/bin/bash

# Script to convert .tbl annotation files to GenBank format (.gbf) using table2asn
# Usage: ./convert_tbl_to_gbf.sh <input_dir> <output_dir> [table2asn_path]

# Note: Don't use set -e because table2asn may return non-zero even on success

# Check arguments
if [ $# -lt 2 ]; then
    echo "Usage: $0 <input_dir> <output_dir> [table2asn_path]"
    echo ""
    echo "Arguments:"
    echo "  input_dir       Directory containing .tbl and .fsa files"
    echo "  output_dir      Directory to save .gbf output files"
    echo "  table2asn_path  Optional: Path to table2asn executable"
    echo "                  Default: ./software/table2asn"
    echo ""
    echo "Example:"
    echo "  $0 annotated_removedIR2_plastome gbf_output"
    echo "  $0 test test/gbf_output /usr/local/bin/table2asn"
    exit 1
fi

INPUT_DIR="$1"
OUTPUT_DIR="$2"
TABLE2ASN="${3:-./software/table2asn}"

# Check if input directory exists
if [ ! -d "$INPUT_DIR" ]; then
    echo "ERROR: Input directory does not exist: $INPUT_DIR"
    exit 1
fi

# Check if table2asn exists
if [ ! -f "$TABLE2ASN" ]; then
    # Try to find in PATH
    if command -v table2asn &> /dev/null; then
        TABLE2ASN="table2asn"
    else
        echo "ERROR: table2asn not found at: $TABLE2ASN"
        echo "Please specify the correct path as the third argument"
        exit 1
    fi
fi

echo "Using table2asn: $TABLE2ASN"
echo "Input directory: $INPUT_DIR"
echo "Output directory: $OUTPUT_DIR"
echo ""

# Create output directory
mkdir -p "$OUTPUT_DIR"

# Count files
tbl_count=$(find "$INPUT_DIR" -maxdepth 1 -name "*.tbl" | wc -l)
echo "Found $tbl_count .tbl files"
echo ""

# Process each .tbl file
success=0
failed=0

for tbl_file in "$INPUT_DIR"/*.tbl; do
    # Check if any .tbl files exist
    [ -e "$tbl_file" ] || continue
    
    basename=$(basename "$tbl_file" .tbl)
    fsa_file="$INPUT_DIR/${basename}.fsa"
    
    # Check if corresponding .fsa file exists
    if [ ! -f "$fsa_file" ]; then
        echo "WARNING: No corresponding .fsa file for ${basename}.tbl"
        ((failed++))
        continue
    fi
    
    echo "Processing ${basename}..."
    
    # Run table2asn
    # -i: input fasta file
    # -f: input table file
    # -o: output file
    # -V vb: verification level
    # -a s: file type GenBank
    # Note: table2asn may return non-zero even on success, so check for output file
    "$TABLE2ASN" -i "$fsa_file" -f "$tbl_file" -o "$OUTPUT_DIR/${basename}.gbf" -V vb -a s > /dev/null 2>&1 || true
    
    if [ -f "$OUTPUT_DIR/${basename}.gbf" ]; then
        echo "  ✓ Successfully created ${basename}.gbf"
        ((success++))
    else
        echo "  ✗ Failed to create ${basename}.gbf"
        ((failed++))
    fi
    echo ""
done

echo "================================================================================"
echo "Summary:"
echo "  Successful: $success"
echo "  Failed: $failed"
echo "  Total: $tbl_count"
echo "================================================================================"
echo "Done!"
