#!/bin/bash

###############################################################################
# Script: extract_taxa_from_fasta.sh
#
# Description:
#   Extracts sequences from FASTA files based on a list of taxa/sequence names.
#   Uses seqtk (https://github.com/lh3/seqtk) to efficiently extract subsequences.
#
# Usage:
#   ./extract_taxa_from_fasta.sh --input_folder <dir> --namelist <file> --output_folder <dir>
#   ./extract_taxa_from_fasta.sh -i <dir> -n <file> -o <dir>
#
# Arguments:
#   --input_folder, -i    Directory containing input FASTA files
#   --namelist, -n        Text file containing taxa/sequence names to extract (one per line)
#   --output_folder, -o   Output directory for extracted sequences
#
# Requirements:
#   - seqtk: Must be in PATH or specify with export PATH=/path/to/seqtk:$PATH
#
# Example:
#   ./extract_taxa_from_fasta.sh -i ./fasta_input -n selected_taxa.txt -o ./extracted_output
#
###############################################################################

# Set seqtk path
export PATH=/u/b/i/bingl/private/software/seqtk:$PATH

# Initialize variables
input_folder=""
namelist=""
output_folder=""

# Parse command line arguments
while [[ $# -gt 0 ]]; do
    case $1 in
        --input_folder|-i)
            input_folder="$2"
            shift 2
            ;;
        --namelist|-n)
            namelist="$2"
            shift 2
            ;;
        --output_folder|-o)
            output_folder="$2"
            shift 2
            ;;
        -h|--help)
            sed -n '/^# Usage:/,/^# Example:/p' "$0" | grep -v '^#$' | sed 's/# //'
            exit 0
            ;;
        *)
            echo "Unknown option: $1"
            echo "Use -h or --help for usage information"
            exit 1
            ;;
    esac
done

# Validate arguments
if [[ -z "$input_folder" ]] || [[ -z "$namelist" ]] || [[ -z "$output_folder" ]]; then
    echo "Error: Missing required arguments"
    echo "Usage: $0 --input_folder <dir> --namelist <file> --output_folder <dir>"
    exit 1
fi

# Validate input directory
if [[ ! -d "$input_folder" ]]; then
    echo "Error: Input folder does not exist: $input_folder"
    exit 1
fi

# Validate namelist file
if [[ ! -f "$namelist" ]]; then
    echo "Error: Namelist file does not exist: $namelist"
    exit 1
fi

# Check if seqtk is available
if ! command -v seqtk &> /dev/null; then
    echo "Error: seqtk not found in PATH"
    echo "Please install seqtk or set the correct PATH"
    exit 1
fi

# Create output directory
mkdir -p "$output_folder"
if [[ ! -d "$output_folder" ]]; then
    echo "Error: Failed to create output directory: $output_folder"
    exit 1
fi

# Count total FASTA files and sequences to extract
fasta_count=$(find "$input_folder" -maxdepth 1 -type f \( -name "*.fasta" -o -name "*.fa" \) | wc -l)
taxa_count=$(wc -l < "$namelist")

echo "============================================================"
echo "EXTRACT TAXA FROM FASTA"
echo "============================================================"
echo "Input folder:    $input_folder"
echo "Namelist file:   $namelist"
echo "Output folder:   $output_folder"
echo "FASTA files:     $fasta_count"
echo "Taxa to extract: $taxa_count"
echo "============================================================"
echo ""

# Process each FASTA file
processed_count=0
success_count=0
error_count=0

for fasta_file in "$input_folder"/*.fasta "$input_folder"/*.fa; do
    # Skip if no files match
    [[ -e "$fasta_file" ]] || continue
    
    filename=$(basename "$fasta_file")
    output_file="$output_folder/$filename"
    
    # Extract sequences matching the namelist
    if seqtk subseq "$fasta_file" "$namelist" > "$output_file" 2>/dev/null; then
        # Check if output file has content
        if [[ -s "$output_file" ]]; then
            seq_count=$(grep -c "^>" "$output_file")
            echo "✓ $filename: extracted $seq_count sequences"
            ((success_count++))
        else
            # No sequences matched, remove empty file
            rm -f "$output_file"
            echo "⊘ $filename: no matching sequences found"
        fi
    else
        echo "✗ $filename: error during extraction"
        rm -f "$output_file"
        ((error_count++))
    fi
    
    ((processed_count++))
done

echo ""
echo "============================================================"
echo "EXTRACTION COMPLETE"
echo "============================================================"
echo "Processed:         $processed_count files"
echo "Successful:        $success_count files"
echo "Errors:            $error_count files"
echo "Output directory:  $output_folder"
echo "============================================================"

# Exit with success if at least some files were processed successfully
if [[ $success_count -gt 0 ]]; then
    exit 0
else
    exit 1
fi
