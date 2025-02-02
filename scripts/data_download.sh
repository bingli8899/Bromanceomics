#!/bin/bash
# Scripts to document data download from SRA and GenBank 
FullPlasData="$1"
wgsData="$2"
TargetCapDate="$3"
DownloadMetaData="$4"
DownloadRawData="$5" 

#--------------------- Download Metadata first ------------------------# 
#----------------------------------------------------------------------# 

if [[ "$DownloadMetadata" == "true" ]]; then
    echo "Downloading metadata..."
    #-------------- Download full plastome metadata from GenBank -----------------# 
    # # Using Edirect to extract complete plastome and plastid genome first: 
    esearch -db nucleotide -query "Bromeliaceae[Organism] AND (plastome[Title] OR plastid genome[Title] OR chloroplast[Title])" | efetch -format acc > $FullPlasData/bromeliaceae_assembled_plastome_GenBank_lst.txt

    # Get Metda-date for full plastome
    (
    echo -e "AccessionVersion\tTitle\tCreateDate\tLength\tSourceDb\tOrganism"
    cat "$FullPlasData/bromeliaceae_assembled_plastome_GenBank_lst.txt" | \
    epost -db nucleotide | \
    esummary | \
    xtract -pattern DocumentSummary -element AccessionVersion,Title,CreateDate,Slen,SourceDb,Organism
    ) > "$FullPlasData/bromeliaceae_plastome_metadata.tsv"

    #--------------------- Download WGS dataset from SRA --------------------# 
    esearch -db sra -query 'Bromeliaceae[Organism] AND ("Whole Genome" OR WGS OR "Genome Skimming")' | efetch -format runinfo > $wgsData/bromeliaceae_wgs_metadata.csv # note here .cvs 

    #--------------------- Download Target Capture dataset from SRA --------------------# 
    esearch -db sra -query 'Bromeliaceae[Organism] AND ("Target Enrichment" OR "Hybrid Selection" OR "Capture")' | efetch -format runinfo > $TargetCapDate/bromeliaceae_target_capture_metadata.csv
fi

if [[ "$DownloadRawdata" == "true" ]]; then
    echo "Downloading rawdata..."
    #-------------- Download full plastome raw data from GenBank -----------------# 
    esearch -db nucleotide -query "Bromeliaceae[Organism] AND (plastome[Title] OR plastid genome[Title] OR chloroplast[Title])" | efetch -format acc > $FullPlasData/bromeliaceae_assembled_plastome_GenBank_lst.txt

fi

