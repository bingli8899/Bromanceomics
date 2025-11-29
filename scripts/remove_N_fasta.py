#!/usr/bin/env python3

import os
import sys

def clean_fasta_file(input_path, output_path):
    cleaned_lines = []
    with open(input_path, "r") as f:
        seq_buffer = ""

        for line in f:
            if line.startswith(">"):
                # Write previous sequence if exists
                if seq_buffer:
                    cleaned_lines.append(seq_buffer + "\n")
                    seq_buffer = ""
                cleaned_lines.append(line)  # header remains
            else:
                # Remove Ns and accumulate the rest
                seq_buffer += line.strip().replace("N", "").replace("n", "")

        # Write last sequence
        if seq_buffer:
            cleaned_lines.append(seq_buffer + "\n")

    # Write to new file
    with open(output_path, "w") as out:
        out.writelines(cleaned_lines)


def main():
    if len(sys.argv) != 2:
        print("Usage: python clean_and_concat_fasta_outfile.py <input_folder>")
        sys.exit(1)

    input_folder = sys.argv[1]

    if not os.path.isdir(input_folder):
        print(f"Error: {input_folder} is not a directory")
        sys.exit(1)

    fasta_extensions = (".fasta", ".fa", ".fna")

    files_found = 0
    for filename in os.listdir(input_folder):
        if filename.lower().endswith(fasta_extensions):
            input_path = os.path.join(input_folder, filename)

            # Create output filename
            base = os.path.splitext(filename)[0]
            output_filename = f"{base}_removedN.fasta"
            output_path = os.path.join(input_folder, output_filename)

            print(f"Processing: {input_path} → {output_path}")

            clean_fasta_file(input_path, output_path)
            files_found += 1

    if files_found == 0:
        print("No FASTA files found.")
    else:
        print(f"Done. Created {files_found} output FASTA file(s).")


if __name__ == "__main__":
    main()

