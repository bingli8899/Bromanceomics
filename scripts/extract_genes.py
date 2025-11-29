#!/usr/bin/env python3
import os
import re
import subprocess
from collections import defaultdict
from Bio import SeqIO

def parse_gff_gene_coordinates(gff_file):
    """
    Parse GFF and return a list of (gene_name, start, end) for feature type 'gene'
    """
    genes = []
    with open(gff_file, "r") as g:
        for line in g:
            if line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            if len(parts) < 9:
                continue
            seqid, source, feature, start, end, score, strand, phase, attributes = parts
            if feature != "gene":
                continue

            # extract gene name from attributes
            # attributes format: key=value;key=value;...
            gene_name_match = re.search(r"gene=([^;]+)", attributes)
            if gene_name_match:
                gene_name = gene_name_match.group(1)
            else:
                # fallback if gene= missing
                id_match = re.search(r"ID=([^;]+)", attributes)
                gene_name = id_match.group(1) if id_match else "unknown_gene"

            start = int(start)
            end = int(end)

            genes.append((gene_name, start, end))

    return genes


def extract_region_with_seqkit(fasta, start, end, out_fasta):
    """
    Extract genomic region using seqkit subseq (required by user)
    seqkit subseq --region start:end input.fa > output.fa
    """
    cmd = ["seqkit", "subseq", "--region", f"{start}:{end}", fasta]
    with open(out_fasta, "w") as out:
        subprocess.run(cmd, stdout=out, check=True)


def process_plastomes(input_folder, output_folder):
    """
    Main function
    """
    os.makedirs(output_folder, exist_ok=True)

    # dictionary of dictionaries:
    # all_genes_dict[GENE][BASENAME] = SEQUENCE
    all_genes_dict = defaultdict(dict)

    # find all gff files
    gff_files = [f for f in os.listdir(input_folder) if f.endswith(".gff")]

    for gff in gff_files:
        basename = gff.replace(".gff", "")
        fasta = os.path.join(input_folder, basename + ".fa")

        if not os.path.exists(fasta):
            print(f"[WARNING] No matching FASTA for {gff}, skipping.")
            continue

        gff_path = os.path.join(input_folder, gff)
        genes = parse_gff_gene_coordinates(gff_path)

        # create subdirectory
        sub_out = os.path.join(output_folder, basename)
        os.makedirs(sub_out, exist_ok=True)

        # loop through each gene
        for gene_name, start, end in genes:
            out_fa = os.path.join(sub_out, f"{gene_name}.fasta")
            extract_region_with_seqkit(fasta, start, end, out_fa)

            # read extracted sequence
            try:
                seq_record = next(SeqIO.parse(out_fa, "fasta"))
                seq_str = str(seq_record.seq)
            except StopIteration:
                seq_str = ""

            # save into dictionary
            all_genes_dict[gene_name][basename] = seq_str

    # now create concatenated FASTA files for each gene across all basenames
    for gene_name, seqs in all_genes_dict.items():
        out_gene_file = os.path.join(output_folder, f"{gene_name}.fasta")
        with open(out_gene_file, "w") as out:
            for basename, seq in seqs.items():
                out.write(f">{basename}\n{seq}\n")

    print("Processing complete.")


###############################
# RUN SCRIPT
###############################
if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Extract plastome gene regions from GFF + FASTA")
    parser.add_argument("--input_folder", required=True, help="Path containing *.gff and *.fa files")
    parser.add_argument("--output_folder", required=True, help="Where to store extracted regions")
    args = parser.parse_args()

    process_plastomes(args.input_folder, args.output_folder)
