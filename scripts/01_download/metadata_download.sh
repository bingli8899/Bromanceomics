#!/bin/bash
# Search GenBank and SRA for a taxon and save the metadata tables.
# Usage: metadata_download.sh <plastome_dir> <wgs_dir> <target_capture_dir> <taxon>
FullPlasData="$1"
wgsData="$2"
TargetCapDate="$3"
group="$4"

#--------------------- Download Metadata ------------------------# 

echo "Downloading metadata..."
#-------------- Download full plastome metadata from GenBank -----------------# 
# Use EDirect to find plastome records first:
esearch -db nucleotide -query "$group[Organism] AND (plastome[Title] OR plastid genome[Title] OR chloroplast[Title])" | efetch -format acc > $FullPlasData/${group}_assembled_plastome_GenBank_lst.txt

# Get metadata for the plastome records
(
echo -e "AccessionVersion\tTitle\tCreateDate\tLength\tSourceDb\tOrganism"
cat "$FullPlasData/${group}_assembled_plastome_GenBank_lst.txt" | \
epost -db nucleotide | \
esummary | \
xtract -pattern DocumentSummary -element AccessionVersion,Title,CreateDate,Slen,SourceDb,Organism
) > "$FullPlasData/${group}_plastome_metadata.tsv"

#--------------------- Download WGS dataset from SRA --------------------# 
esearch -db sra -query "$group[Organism] AND (\"Whole Genome\" OR WGS OR \"Genome Skimming\")" | \
efetch -format runinfo > "$wgsData/${group}_wgs_metadata.csv"

#--------------------- Download Target Capture dataset from SRA --------------------# 
esearch -db sra -query "$group[Organism] AND (\"Target Enrichment\" OR \"Hybrid Selection\" OR \"Capture\")" | \
efetch -format runinfo > "$TargetCapDate/${group}_target_capture_metadata.csv"
