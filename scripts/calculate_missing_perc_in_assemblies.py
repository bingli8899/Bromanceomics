#!/usr/bin/env python3
"""
Script to calculate %N/n and %? in FASTA files in a folder.

Usage:
  python cleaning_assemblies.py --input_folder <folder_path> --output_csv <output_csv_path>
"""

import os
import glob
import argparse
import csv
from pathlib import Path

def parse_args():
	parser = argparse.ArgumentParser(description="Calculate %N/n and %? in FASTA files.")
	parser.add_argument('--input_folder', required=True, help='Folder containing .fasta files')
	parser.add_argument('--output_csv', required=True, help='Path to output CSV file')
	return parser.parse_args()

def process_fasta_file(fasta_path):
	"""
	Returns: (filename, total_length, percent_N, percent_q)
	"""
	filename = Path(fasta_path).stem
	sequence = ''
	with open(fasta_path, 'r') as f:
		for line in f:
			if not line.startswith('>'):
				sequence += line.strip()
	total_length = len(sequence)
	if total_length == 0:
		percent_N = 0.0
		percent_q = 0.0
	else:
		count_N = sequence.count('N') + sequence.count('n')
		count_q = sequence.count('?')
		percent_N = (count_N / total_length) * 100
		percent_q = (count_q / total_length) * 100
	return filename, percent_N, percent_q

def main():
	args = parse_args()
	input_folder = args.input_folder
	output_csv = args.output_csv

	fasta_files = glob.glob(os.path.join(input_folder, '*.fasta'))
	if not fasta_files:
		print(f"No FASTA files found in {input_folder}")
		return

	results = []
	for fasta_path in fasta_files:
		filename, percent_N, percent_q = process_fasta_file(fasta_path)
		results.append([filename, f"{percent_N:.2f}", f"{percent_q:.2f}"])

	# Write to CSV
	with open(output_csv, 'w', newline='') as csvfile:
		writer = csv.writer(csvfile)
		writer.writerow(['header', '%N', '%?'])
		writer.writerows(results)
	print(f"Results written to {output_csv}")

if __name__ == "__main__":
	main()
