import os 
import pandas as pd
import sys
import numpy as np
import argparse
import matplotlib.pyplot as plt 
from pathlib import Path  

current_dir = Path.cwd()
data_dir = os.path.join(current_dir, "data") 

df_wgs = pd.read_csv(os.path.join(data_dir, "wgs_download_list.csv"))

threads = 16
wgs_raw_data = os.path.join(data_dir, "wgs_raw_data")
wgs_cleaned_data = os.path.join(data_dir, "wgs_cleaned_data")
output_dir = os.path.join(current_dir, "wgs_consensus_output")  
os.makedirs(wgs_raw_data, exist_ok=True)
os.makedirs(wgs_cleaned_data, exist_ok=True)
os.makedirs(output_dir, exist_ok=True) 

ref = "/nobackup/bingl/PlastomeGenomeAss/data/NC_062148.1.fasta" 
assemble_input_dir = os.path.join(wgs_cleaned_data, "wgs_cleaned_rawreads") # output from RawReads_cleaning.sh 

for i in range(len(df_wgs)):
    SRR = df_wgs.loc[i, "Run"]
    log_file = f"{output_dir}/{SRR}_process.log"

    print(f"Downloading {SRR} from SRA...")
    download_cmd = ("export PATH=~/private/software/sratoolkit.3.2.1-ubuntu64/bin:$PATH && "
        f"bash scripts/download_srr.sh {SRR} {wgs_raw_data} {threads} > {log_file} 2>&1")
    os.system(download_cmd)
    with open(log_file) as f:
        print(f.read())

    print(f"Cleaning {SRR} raw reads...")
    cleaned_cmd = f"bash scripts/RawReads_cleaning.sh {wgs_raw_data} {threads} {wgs_cleaned_data} WGS >> {log_file} 2>&1"
    os.system(cleaned_cmd)
    with open(log_file) as f:
        print(f.read())

    print(f"remove the cleaned raw read files for {SRR}...")
    remove_cmd = f"rm -f {assemble_input_dir}/{SRR}_wgs_cleaned_R1.fastq.gz {assemble_input_dir}/{SRR}_wgs_cleaned_R2.fastq.gz  >> {log_file} 2>&1" 
    os.system(remove_cmd) 
    with open(log_file) as f:
        print(f.read())

    print(f"Assembling plastome genome for {SRR}...")
    assemble_cmd = (
    "export PATH=/u/b/i/bingl/software/bcftools-install/bin:"
    "/u/b/i/bingl/software/htslib-install/bin:"
    "/u/b/i/bingl/software/samtools-1.21/bin:"
    "~/private/software/bwa:"
    "~/private/software/sratoolkit.3.2.1-ubuntu64/bin:$PATH && "
    f"bash scripts/plastome_assemble.sh {ref} {assemble_input_dir} {SRR}_wgs {output_dir} {threads} 20 >> {log_file} 2>&1"
    )
    os.system(assemble_cmd)
    with open(log_file) as f:
        print(f.read())



