# The script to download and process dataset from GenBank and SRA
# It writes all results in a log file

import os
import subprocess # run bash scripts
from pathlib import Path 
import utilities
import argparse
from datetime import datetime # Include data in the system if not specified 
import sys # save all printed out to a log file 
import shutil # trasport files between different system,m 

# Set up arguments 
parser = argparse.ArgumentParser(description="Script to download and process data.")
parser.add_argument("--metadata_download", action="store_true", help="Enable metadata dataset download.")
parser.add_argument("--plastome_assemblies_download", action="store_true", help="Enable downloading plastome assemblies from GenBank.")
parser.add_argument("--target_capture_download", action="store_true", help="Enable downloading target capture rawdata from SRA.")
parser.add_argument("--wgs_rawdata_download", action="store_true", help="Enable downloading wgs rawdata from SRA.")
parser.add_argument("--output_dir", type = str, default=str(Path.cwd()), help="Specify the output directory (default: current working directory).")
parser.add_argument("--date", type = str, default=None, help="Date to run the code. Important because online dataset are date-sensitive")
parser.add_argument("--overwrite_log", action="store_true", help="Overwrite existing log file instead of appending.")
parser.add_argument("--process_metadata", action="store_true", help="Enable processing downloaded metadata")
parser.add_argument("--organism_group", type = str, help="Target organism group")
args = parser.parse_args()

if not any([
    args.metadata_download,
    args.plastome_assemblies_download,
    args.target_capture_download,
    args.wgs_rawdata_download,
    args.process_metadata,
    args.overwrite_log, 
    args.organism_group
]):
    print("Seriously?! What are u doing? Set at least one argument!")
    parser.print_help()
    sys.exit(0)

date_info = args.date if args.date else datetime.now().strftime("%Y-%m-%d") # If date not specified, get the date from the system 

# Create paths 
current_dir = Path.cwd()
data_dir = os.path.join(current_dir,"data")
log_file = os.path.join(data_dir, "out.log") # output log file
full_plastome_dir = os.path.join(data_dir, "full_plastome")
wgs_dir = os.path.join(data_dir, "wgs")
targetCap_dir = os.path.join(data_dir, "Target_Capture")

output_path = Path(args.output_dir)
pl_output_path = os.path.join(output_path, "Plastome_Assemblies")
wgs_output_path = os.path.join(output_path, "WGS_RawReads")
tc_output_path = os.path.join(output_path, "TargetCap_RawRreads")

os.makedirs(data_dir, exist_ok=True) 
os.makedirs(full_plastome_dir, exist_ok=True) 
os.makedirs(wgs_dir, exist_ok=True) 
os.makedirs(targetCap_dir, exist_ok = True)
utilities.check_data_files(data_dir, args.organism_group, args) # Check if required data pre-existing  

# Start writing log file 
used_args = {
    "metadata_download": args.metadata_download,
    "plastome_assemblies_download": args.plastome_assemblies_download,
    "target_capture_download": args.target_capture_download,
    "wgs_rawdata_download": args.wgs_rawdata_download,
    "process_metadata": args.process_metadata,
    "output_dir": args.output_dir,
    "date": args.date,
    "overwrite_log": args.overwrite_log,
    "organism_group": args.organism_group
}

# If --overwrite_log, then overwrite log file, if not, appending log file to a currently existing log file 
log_mode = "w" if args.overwrite_log else "a" 
log_file = open(log_file, log_mode)
sys.stdout = log_file # save print out to a log file 

for arg, value in used_args.items(): # print arguments used
    print(f"  - {arg} is set to {value}")

print("#----------------------------------------------------------#")
print(f"GetData.py script is running on {date_info}") 

# Download meta dataset first if metadata_download is specified 
group = args.organism_group 
if args.metadata_download: 
    print(f"Enable downloading META data for full plastome, WGS, and Target Capture for {group}")
    subprocess.run(["./scripts/metadata_download.sh", full_plastome_dir, wgs_dir, targetCap_dir, group], capture_output=True, text=True)
else: 
    print("Skipped downloading meta data, since --metadata_download not specified")

# Process metadata if process_metadata is specified 
if args.process_metadata: 
    #--------------Get and extract data for full plastome from GenBank --------------------# 
    #--- Here, it will extract data from GenBank and find full plastome assembly only -----# 
    # The parts has: 
    #   1) a $group_assembled_plastome_GenBank_lst.txt, containing all GenBank Accession ID for full plastome assemblies
    #   2) a $group_plastome_metadata.tsv, containing metadata for the GenBank Accessions downloaded 
    #   3) a $group_complete_plastome.tsv, which only contains the accessions with "chloroplast, complete genome" 
    #   4) a $group_full_plastome_sp_counts.tsv, which contain the species name and the number of counts 

    current_dataset = "FullPlastome"
    print("#--------------------------------------#")
    print(f"Processing {current_dataset}:")

    patterns = ["chloroplast, complete genome"] # Only extract the accession with "chloroplast, complete genome" in its title
    column_name = "Title"
    fullplastome_lst = os.path.join(full_plastome_dir , f"{group}_complete_plastome.tsv")
    utilities.extract_accessions(os.path.join(full_plastome_dir,f"{group}_plastome_metadata.tsv"), fullplastome_lst, patterns, column_name) # Only extract complete chloroplast genome
    print(f"Assemblies of {current_dataset} accessions are extracted to {fullplastome_lst}, containing accessions named with {patterns}")

    # Find num of unique species and counts for each sp: 
    fullplastome_spCount = utilities.count_unique_species(fullplastome_lst, "Organism")
    fullplastome_sp_counts = os.path.join(full_plastome_dir, f"{group}_full_plastome_sp_counts.tsv")
    FPcount_dic = utilities.count_occurrence(fullplastome_lst, fullplastome_sp_counts, "Organism")
    fullplastome_genera_counts = os.path.join(full_plastome_dir, f"{group}_full_plastome_genera_counts.tsv")
    print(f"Species and counts are written to {fullplastome_sp_counts}")
    print("There are ", fullplastome_spCount, f" unique species in the {current_dataset} dataset")

    # Check how many genera and its corresponding counts 
    utilities.count_genera(FPcount_dic, current_dataset, fullplastome_genera_counts)

    #---------------- Get and extract data for raw data from SRA -----------------------# 
    #------------- Here, it will extract data from SRA and find WGS only -------------# 
    # This part has: 
    #   1) a Metadata file called $group_wgs_metadata.csv, containing all srr runs meeting the search criteria listed in data_download.sh 
    #   2) $group_wgs.tsv, which contains all accession sequenced by WGS 
    #   3) $group_wgs_sp_counts.tsv --> Unique species + number of counts
    #   4) Generate two comparison files in data_dir 
    current_dataset = "WGS"
    print("#--------------------------------------#")
    print(f"Processing {current_dataset}:")

    patterns = ["WGS"] # case_sensitive
    column_name = "LibraryStrategy" # Only select "wgs" from LibraryStrategy 
    wgs_lst = os.path.join(wgs_dir, f"{group}_wgs.tsv")
    utilities.extract_accessions(os.path.join(wgs_dir,f"{group}_wgs_metadata.csv"), wgs_lst, patterns, column_name)
    print(f"{current_dataset} accessions are extracted to {wgs_lst}, containing accessions named with {patterns}")

    # Count per sp and genera: 
    wgs_spCount = utilities.count_unique_species(wgs_lst, "ScientificName")
    wgs_sp_counts = os.path.join(wgs_dir, f"{group}_wgs_sp_counts.tsv")
    wgs_genera_counts = os.path.join(wgs_dir, f"{group}_wgs_genera_counts.tsv")
    WGScount_dic = utilities.count_occurrence(wgs_lst, wgs_sp_counts, "ScientificName") 
    print(f"Species and counts are written to {wgs_sp_counts}")
    print("There are ", wgs_spCount, f" unique species in the {current_dataset} dataset") 
    utilities.count_genera(WGScount_dic, current_dataset,  wgs_genera_counts)

    dataset_to_be_compared="FullPlastome"
    print(f"Comparing species present between {current_dataset} and {dataset_to_be_compared}")
    # Now, what are some species that have a overlap with the full plastome assembly dataset? 
    in_wgs_compared_to_pl, in_pl_compared_to_wgs = utilities.compare_unique_species_btw2dataset(wgs_lst, fullplastome_lst, "ScientificName", "Organism", current_dataset, dataset_to_be_compared, data_dir) # see utilities 

    #--------------Get and extract data for raw data from SRA --------------------# 
    #------------- Here, it will extract data from SRA and find Target Capture only -------------# 
    # This part has: 
    #   1) $group_target_capture_metadata.csv, metadata from SRA
    #   2) $group_target_capture.tsv, only accession with TargetCapture
    #   3) $group_TargetCapure_sp_counts.tsv, containing unique species + counts 
    #   4) Generates two comparison files in data_dir
    current_dataset = "TargetCapture"
    print("#--------------------------------------#")
    print(f"Processing {current_dataset}:")

    patterns = ["Targeted-Capture"] 
    column_name = "LibraryStrategy" # Only extract target capture 
    targetCap_lst = os.path.join(targetCap_dir, f"{group}_target_capture.tsv")
    utilities.extract_accessions(os.path.join(targetCap_dir,f"{group}_target_capture_metadata.csv"), targetCap_lst, patterns, column_name)
    print(f"{current_dataset} accessions are extracted to {targetCap_lst}, containing accessions named with {patterns}")

    targetCap_spCount = utilities.count_unique_species(targetCap_lst, "ScientificName")
    targetCap_sp_counts = os.path.join(targetCap_dir, f"{group}_TargetCapure_sp_counts.tsv")
    TargetCap_count_dic = utilities.count_occurrence(targetCap_lst, targetCap_sp_counts, "ScientificName")
    TargetCap_genera_counts = os.path.join(targetCap_dir, f"{group}_targetCap_genera_counts.tvs")
    print(f"Species and counts are written to {targetCap_sp_counts}")
    print("There are ", targetCap_spCount, f" unique species in the {current_dataset} dataset") 

    utilities.count_genera(TargetCap_count_dic, current_dataset, TargetCap_genera_counts) 

    print(f"Comparing species present between {current_dataset} and {dataset_to_be_compared}")
    in_tc_compared_to_pl, in_pl_compared_to_tc = utilities.compare_unique_species_btw2dataset(targetCap_lst, fullplastome_lst, "ScientificName", "Organism", current_dataset, dataset_to_be_compared, data_dir) 

    # How about between WGS and Target Capture? How many species are overlapping between WGS and TC while not in Full plastome? 
    in_tc_compared_to_wgs_pl = sorted(in_tc_compared_to_pl - in_wgs_compared_to_pl) # find species in tc but not in wgs and pl 
    in_wgs_compared_to_tc_pl = sorted(in_wgs_compared_to_pl - in_tc_compared_to_pl) # find species in wgs but not in tc and pl

    print(f"\nSpecies only in Target capture dataset compared to WGS and Full Plastome. In total: {len(in_tc_compared_to_wgs_pl)}")
    for species in in_tc_compared_to_wgs_pl:
        print(f"  - {species}") 
    print(f"\nSpecies only in WGS dataset compared to Full Plastome and Target Capture. In total: {len(in_wgs_compared_to_tc_pl)}")
    for species in in_wgs_compared_to_tc_pl:
        print(f"  - {species}") 
    
    print(f"Done with processing metadata. Check the out.log file in {data_dir}") 

#---------------- Download real data based on selectopn made above -----------------------# 
# For WGS and Target Capture, let's extract the accessions of species not present in Full Plastome dataset 
# Because full plastome dataset contains reference plastome genomes, which will be the primary dataset to be used 
# Species in WGS while not in Full Plastome

# Download plastome assemblies if --plastome_assemblies_download 
if args.plastome_assemblies_download: 

    os.makedirs(pl_output_path, exist_ok=True)
    print("Starting download plastome assemblies from GenBank...")
    fullplastome_lst = os.path.join(full_plastome_dir , f"{group}_complete_plastome.tsv") # Must-include. 
    accession_fullplastome = os.path.join(full_plastome_dir, "accession_fullplastome.txt")
    pl_acc_list = utilities.find_accessions(fullplastome_lst, "AccessionVersion")

    for pl_acc in pl_acc_list: 
        output_fasta = f"{pl_acc}.fasta"
        tmp_fasta = os.path.join(full_plastome_dir, output_fasta)
        end_fasta_path = os.path.join(pl_output_path, output_fasta) 

        download_command = f"esearch -db nucleotide -query {pl_acc} | efetch -format fasta > {tmp_fasta}"
        mv_command = f"mv {tmp_fasta} {end_fasta_path}"
        subprocess.run(download_command, shell=True, check=True) # download fasta files 
        subprocess.run(mv_command, shell=True, check=True)
        print(f"Downloaded and moved {output_fasta} into {pl_output_path}")
else: 
    print("Skipped downloading plastome assemblies from GenBank")


# To download from SRA, specify the executable path: 
executable_path = os.path.join(current_dir, "executables")
prefetch = os.path.join(executable_path, "prefetch")
fasterq_dump = os.path.join(executable_path, "fasterq-dump")

if args.wgs_rawdata_download: # download wgs rawreads from SRA
    print("Starting downloading WGS rawdata from SRA...")
    os.makedirs(wgs_output_path, exist_ok=True)
    fail_list = []

    # Select all accessions with sp in WGS not in Full Plastome
    In_wgs_NotIn_FullPlas = os.path.join(data_dir, "Sp_InWGS_NotInFullPlastome.csv")
    wgs_run_lst = utilities.find_accessions(In_wgs_NotIn_FullPlas, "Run") 

    for wgs_run in wgs_run_lst: 
        if wgs_run.startswith("SRR"):  # Only download runs starting with SRR
            subprocess.run([f"{prefetch} -O {wgs_dir} {wgs_run}"], shell=True, check=True) # download sra files 
            input_sra_file = os.path.join(wgs_dir, wgs_run, f"{wgs_run}.sra")

            if os.path.exists(input_sra_file): # If file size too big, download is skipped 
                subprocess.run([f"{fasterq_dump} {input_sra_file}"], shell=True, check=True) # extract sra files to fastq
            
                # Move the sra files to the wgs output dir: 
                srr_r1 = os.path.join(current_dir, f"{wgs_run}_1.fastq")
                srr_r2 = os.path.join(current_dir, f"{wgs_run}_2.fastq")
                if os.path.exists(srr_r1) and os.path.exists(srr_r2): 
                    mv_command = f"mv -f {srr_r1} {srr_r2} {wgs_output_path}"
                    subprocess.run(mv_command, shell=True, check=True)
                    print(f"finish downloading pair end data for {wgs_run} and saving to specified dir")
                else: # Some files might not be named as SRRID_1 and SRRID_2
                    srr_files = [entry for entry in os.scandir(current_dir) if entry.is_file() and entry.name.startswith(wgs_run)]  
                    id = 0 # assume unknown number of such files
                    if not srr_files: # check if srr_files exists 
                        print(f"No resulting files for {wgs_run}, skipped")
                    else: 
                        for f in srr_files: 
                            src_path = os.path.join(current_dir, f.name)
                            dest_path = os.path.join(wgs_dir, f"{wgs_run}_NonPairRuns_{id}.fastq")
                            mv_command = f"mv -f {src_path} {dest_path}"
                            subprocess.run(mv_command, shell=True, check=True)
                            id += 1  
                    
                # temp_dir = os.path.join()---> write the path to srr output
                temp_dir = os.path.join(wgs_dir, "SRR*")
                rm_command = f"rm -R {temp_dir}" # remove intermediate folders 
                subprocess.run(rm_command,shell=True, check=True)
            
            else: 
                print(f"Downloading {wgs_run} failed. Skipped")
                fail_list.append(f"failed: {wgs_run}")

    failed_srr_file = os.path.join(wgs_dir, "failed_srr.txt")
    with open(failed_srr_file, "w") as f:
        for entry in fail_list:
            f.write(entry + "\n")

else: 
    print("Skipped downloading WGS rawdata from SRA")

if args.target_capture_download:  # Download Target Capture raw reads 
    print("Starting downloading Target Capture rawdata from SRA...")
    os.makedirs(tc_output_path, exist_ok=True)
    # # Select all accessions with sp in TC but not in Full Plastome

    fail_list = []
    In_TC_NotIn_FullPlas = os.path.join(data_dir, "Sp_InTargetCapture_NotInFullPlastome.csv")
    tc_run_lst = utilities.find_accessions(In_TC_NotIn_FullPlas, "Run") 

    for tc_run in tc_run_lst: 
        if tc_run.startswith("SRR"):  # Only download runs starting with SRR
            subprocess.run([f"{prefetch} -O {targetCap_dir} {tc_run}"], shell=True, check=True) # download sra files 
            input_sra_file = os.path.join(targetCap_dir, tc_run, f"{tc_run}.sra")

            if os.path.exists(input_sra_file): 
                subprocess.run([f"{fasterq_dump} {input_sra_file}"], shell=True, check=True) # extract sra files to fastq

                srr_r1 = os.path.join(current_dir, f"{tc_run}_1.fastq")
                srr_r2 = os.path.join(current_dir, f"{tc_run}_2.fastq")
                if os.path.exists(srr_r1) and os.path.exists(srr_r2):  # Move the sra files to the tc output dir 
                    mv_command = f"mv -f {srr_r1} {srr_r2} {tc_output_path}"
                    subprocess.run(mv_command, shell=True, check=True)
                    print(f"finish downloading pair end data for {tc_run} and saving to specified dir")
                else: # Some files might not be named as SRRID_1 and SRRID_2
                    srr_files = [entry for entry in os.scandir(current_dir) if entry.is_file() and entry.name.startswith(tc_run)] 
                    id = 0
                    if not srr_files: 
                        print(f"No resulting files for {tc_run}, skipped") 
                    else: 
                        for f in srr_files: 
                            src_path = os.path.join(current_dir, f.name)
                            dest_path = os.path.join(targetCap_dir, f"{tc_run}_NonPairRuns_{id}.fastq")
                            mv_command = f"mv -f {src_path} {dest_path}"
                            subprocess.run(mv_command, shell=True, check=True)
                            id += 1 
            
                # temp_dir = os.path.join()---> write the path to srr output
                temp_dir = os.path.join(targetCap_dir, "SRR*")
                rm_command = f"rm -R {temp_dir}" # remove intermediate folders 
                subprocess.run(rm_command,shell=True, check=True)

            else: 
                print(f"Downloading {tc_run} failed. Skipped")
                fail_list.append(f"failed: {tc_run}")
    
    failed_srr_file = os.path.join(targetCap_dir, "failed_srr.txt")
    with open(failed_srr_file, "w") as f:
        for entry in fail_list:
            f.write(entry + "\n")

else: 
    print("Skipped downloading target capture rawdata from SRA" )

# Output to a log file 
sys.stdout = sys.__stdout__
log_file.close() 













