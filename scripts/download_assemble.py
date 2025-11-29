import os 
import pandas as pd
import sys
import numpy as np
import argparse
import matplotlib.pyplot as plt 
from pathlib import Path  


# Configure argument parser
parser = argparse.ArgumentParser(description="Download and assemble plastome genomes from WGS or target enrichment")
parser.add_argument('--type', type=str, required=True, help='Type of data: WGS or target_enrichment')
type = parser.parse_args().type 

# Use /nobackup2/bingl/plastome as working directory for large file operations
current_dir = "/nobackup2/bingl/plastome"
os.makedirs(current_dir, exist_ok=True)
os.chdir(current_dir)

data_dir = os.path.join(current_dir, "data") 
threads = 16 

if type.lower() == "wgs": 

    df_wgs = pd.read_csv(os.path.join(data_dir, "wgs_download_list.csv"))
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

        # below is too remove intermediate files so that it can save some storage space  
        print(f"remove the cleaned raw read files for {SRR}...")
        remove_cmd = f"rm -f {assemble_input_dir}/{SRR}_wgs_cleaned_1.fastq.gz {assemble_input_dir}/{SRR}_wgs_cleaned_2.fastq.gz >> {log_file} 2>&1" 
        os.system(remove_cmd) 
        with open(log_file) as f:
            print(f.read()) 

elif type.lower() == "tc":  

    # Target Capture data
    df_target = pd.read_csv(os.path.join(data_dir, "target_capture_download_list.csv"))
    target_raw_data = os.path.join(data_dir, "target_raw_data")
    target_cleaned_data = os.path.join(data_dir, "target_cleaned_data")
    output_dir = os.path.join(current_dir, "target_consensus_output")  

    os.makedirs(target_raw_data, exist_ok=True)
    os.makedirs(target_cleaned_data, exist_ok=True)
    os.makedirs(output_dir, exist_ok=True) 

    ref = "/nobackup/bingl/PlastomeGenomeAss/data/NC_062148.1.fasta" 
    assemble_input_dir = os.path.join(target_cleaned_data, "tc_cleaned_rawreads") # output from RawReads_cleaning.sh

    for i in range(len(df_target)):
        SRR = df_target.loc[i, "Run"]
        log_file = f"{output_dir}/{SRR}_process.log"

        print(f"Assembling plastome genome for {SRR}...")
        assemble_cmd = (
        "export PATH=/u/b/i/bingl/software/bcftools-install/bin:"
        "/u/b/i/bingl/software/htslib-install/bin:"
        "/u/b/i/bingl/software/samtools-1.21/bin:"
        "~/private/software/bwa:"
        "~/private/software/sratoolkit.3.2.1-ubuntu64/bin:$PATH && "
        f"bash scripts/plastome_assemble.sh {ref} {assemble_input_dir} {SRR}_tc {output_dir} {threads} 20 >> {log_file} 2>&1"
        )
        os.system(assemble_cmd)
        with open(log_file) as f:
            print(f.read())

        # below is too remove intermediate files so that it can save some storage space  
        print(f"remove the cleaned raw read files for {SRR}...")
        # remove_cmd = f"rm -f {assemble_input_dir}/{SRR}_tc_cleaned_R1.fastq.gz {assemble_input_dir}/{SRR}_tc_cleaned_R2.fastq.gz  >> {log_file} 2>&1"
        # os.system(remove_cmd)
        # with open(log_file) as f:
        #     print(f.read()) 
        
elif type.lower() == "addition":   

    df_add = pd.read_csv(os.path.join(data_dir, "additional_download_list.csv"))
    add_raw_data = os.path.join(data_dir, "add_raw_data")
    add_cleaned_data = os.path.join(data_dir, "add_cleaned_data")
    output_dir = os.path.join(current_dir, "add_consensus_output")  

    os.makedirs(add_raw_data, exist_ok=True)
    os.makedirs(add_cleaned_data, exist_ok=True)
    os.makedirs(output_dir, exist_ok=True) 

    ref = "/nobackup/bingl/PlastomeGenomeAss/data/NC_062148.1.fasta" 
    
    for i in range(len(df_add)):
        SRR = df_add.loc[i, "Run"]
        
        if df_add.loc[i, "Assay Type"] == "WGS":
            data_type = "wgs"
            assemble_input_dir = os.path.join(add_cleaned_data, "wgs_cleaned_rawreads")
        elif df_add.loc[i, "Assay Type"] == "Targeted-Capture": 
            data_type = "tc"
            assemble_input_dir = os.path.join(add_cleaned_data, "tc_cleaned_rawreads")
        
        log_file = f"{output_dir}/{SRR}_process.log"

        print(f"Downloading {SRR} from SRA...")
        download_cmd = ("export PATH=~/private/software/sratoolkit.3.2.1-ubuntu64/bin:$PATH && "
            f"bash /nobackup/bingl/PlastomeGenomeAss/scripts/download_srr.sh {SRR} {add_raw_data} {threads} > {log_file} 2>&1")
        os.system(download_cmd)
        with open(log_file) as f:
            print(f.read())

        print(f"Cleaning {SRR} raw reads...")
        cleaned_cmd = f"bash /nobackup/bingl/PlastomeGenomeAss/scripts/RawReads_cleaning.sh {add_raw_data} {threads} {add_cleaned_data} {data_type} >> {log_file} 2>&1"
        os.system(cleaned_cmd)
        with open(log_file) as f:
            print(f.read())

        print(f"Assembling plastome genome for {SRR}...")
        assemble_cmd = (
        "export PATH=/u/b/i/bingl/software/bcftools-install/bin:"
        "/u/b/i/bingl/software/htslib-install/bin:"
        "/u/b/i/bingl/software/samtools-1.21/bin:"
        "~/private/software/bwa:"
        "~/private/software/sratoolkit.3.2.1-ubuntu64/bin:$PATH && "
        f"bash /nobackup/bingl/PlastomeGenomeAss/scripts/plastome_assemble.sh {ref} {assemble_input_dir} {SRR}_{data_type} {output_dir} {threads} 20 >> {log_file} 2>&1"
        )
        os.system(assemble_cmd)
        with open(log_file) as f:
            print(f.read())

        # below is too remove intermediate files so that it can save some storage space  
        print(f"remove the cleaned raw read files for {SRR}...")
        remove_cmd = f"rm -f {assemble_input_dir}/{SRR}_{data_type}_cleaned_1.fastq.gz {assemble_input_dir}/{SRR}_{data_type}_cleaned_2.fastq.gz >> {log_file} 2>&1" 
        os.system(remove_cmd) 
        with open(log_file) as f:
            print(f.read()) 
    
