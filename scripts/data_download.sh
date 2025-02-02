#!/bin/bash
# Scripts to document data download from SRA and GenBank 
FullPlasData="$1"
SRAwgsReads="$2"

### Download full plastome data from GenBank  
# Using Edirect to extract complete plastome and plastid genome first: 
esearch -db nucleotide -query "Bromeliaceae[Organism] AND (plastome[Title] OR plastid genome[Title] OR chloroplast[Title])" | efetch -format acc > $FullPlasData/bromeliaceae_assembled_plastome_GenBank_lst.txt

# Get Metda-date
(
echo -e "AccessionVersion\tTitle\tLength\tCreateDate\tTaxId\tSourceDb\tOrganism\tSRA"
cat "$FullPlasData/bromeliaceae_assembled_plastome_GenBank_lst.txt" | \
  epost -db nucleotide | \
  esummary | \
  xtract -pattern DocumentSummary -element AccessionVersion,Title,Length,CreateDate,TaxId,SourceDb,Organism,SRA
) > "$FullPlasData/bromeliaceae_plastome_metadata.tsv"


### Download raw reads of WGS and Genome Skimming from SRA 


