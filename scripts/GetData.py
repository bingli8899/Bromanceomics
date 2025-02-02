# The script to download and process dataset from GenBank and SRA
# It writes all results in a log file

import os
import subprocess # run bash scripts
from pathlib import Path 
import utilities
import argparse
from datetime import datetime # Include data in the system if not specified 
import sys # save all printed out to a log file 

# Set up arguments 
parser = argparse.ArgumentParser(description="Script to download and process data.")
parser.add_argument("--metadata_download", action="store_true", help="Enable metadata dataset download.")
parser.add_argument("--rawdata_download", action="store_true", help="Enable rawdataset download.")
parser.add_argument("--output_dir", type = str, default=str(Path.cwd()), help="Specify the output directory (default: current working directory).")
parser.add_argument("--date", type = str, default=None, help="Date to run the code. Important because online dataset are date-sensitive")
args = parser.parse_args()

date_info = args.date if args.date else datetime.now().strftime("%Y-%m-%d") # If date not specified, get the date from the system 

# Create paths 
current_dir =  Path(args.output_dir).resolve()
data_dir = os.path.join(current_dir,"data")
log_file = os.path.join(data_dir, "out.log") # output log file
full_plastome_dir = os.path.join(data_dir, "full_plastome")
wgs_dir = os.path.join(data_dir, "wgs")
targetCap_dir = os.path.join(data_dir, "Target_Capture")

os.makedirs(data_dir, exist_ok=True) 
os.makedirs(full_plastome_dir, exist_ok=True) # This stores all data and analysis for full plastome 
os.makedirs(wgs_dir, exist_ok=True) 
os.makedirs(targetCap_dir, exist_ok = True)

log_file = open(log_file, "w")
sys.stdout = log_file # save print out to a log file 

print(f"GetData.py script is running on ${date_info}") 

# Download meta dataset first if metadata_download is specified 
if args.metadata_download: 
    print("Enable downloading META data for full plastome, WGS, and Target Capture")
    subprocess.run(["./scripts/data_download.sh", full_plastome_dir, wgs_dir, targetCap_dir, "true", "false"], capture_output=True, text=True)
else: 
    print("Skipped downloading meta data, since --metadata_download not specified")

#--------------Get and extract data for full plastome from GenBank --------------------# 
#--- Here, it will extract data from GenBank and find full plastome assembly only -----# 
# The parts has: 
#   1) a bromeliaceae_assembled_plastome_GenBank_lst.txt, containing all GenBank Accession ID for full plastome assemblies
#   2) a bromeliaceae_plastome_metadata.tsv, containing metadata for the GenBank Accessions downloaded 
#   3) a Brod_complete_plastome.tsv, which only contains the accessions with "chloroplast, complete genome" 
#   4) a full_plastome_sp_counts.tsv, which contain the species name and the number of counts 

current_dataset = "Full Plastome"
print("#--------------------------------------#")
print(f"Processing ${current_dataset}:")

patterns = ["chloroplast, complete genome"] # Only extract the accession with "chloroplast, complete genome" in its title
column_name = "Title"
fullplastome_lst = os.path.join(full_plastome_dir , "Brod_complete_plastome.tsv")
utilities.extract_accessions(os.path.join(full_plastome_dir,"bromeliaceae_plastome_metadata.tsv"), fullplastome_lst, patterns, column_name) # Only extract complete chloroplast genome
print(f"Assemblies of ${current_dataset} accessions are extracted to ${fullplastome_lst}, containing accessions named with ${patterns}")

# Find num of unique species and counts for each sp: 
fullplastome_spCount = utilities.count_unique_species(fullplastome_lst, "Organism")
fullplastome_sp_counts = os.path.join(full_plastome_dir, "full_plastome_sp_counts.tsv")
FPcount_dic = utilities.count_occurrence(fullplastome_lst, fullplastome_sp_counts, "Organism")
print(f"Species and counts are written to ${fullplastome_sp_counts}")
print("There are ", fullplastome_spCount, f" unique species in the ${current_dataset} dataset")

# Check how many genera and its corresponding counts 
utilities.count_genera(FPcount_dic, current_dataset)

#---------------- Get and extract data for raw data from SRA -----------------------# 
#------------- Here, it will extract data from SRA and find WGS only -------------# 
# This part has: 
#   1) a Metadata file called bromeliaceae_wgs_metadata.csv, containing all srr runs meeting the search criteria listed in data_download.sh 
#   2) Brod_wgs.tsv, which contains all accession sequenced by WGS 
#   3) wgs_sp_counts.tsv --> Unique species + number of counts
current_dataset = "WGS"
print("#--------------------------------------#")
print(f"Processing ${current_dataset}:")

patterns = ["WGS"] # case_sensitive
column_name = "LibraryStrategy" # Only select "wgs" from LibraryStrategy 
wgs_lst = os.path.join(wgs_dir, "Brod_wgs.tsv")
utilities.extract_accessions(os.path.join(wgs_dir,"bromeliaceae_wgs_metadata.csv"), wgs_lst, patterns, column_name)
print(f"${current_dataset} accessions are extracted to ${wgs_lst}, containing accessions named with ${patterns}")

# Count per sp: 
wgs_spCount = utilities.count_unique_species(wgs_lst, "ScientificName")
wgs_sp_counts = os.path.join(wgs_dir, "wgs_sp_counts.tsv")
WGScount_dic = utilities.count_occurrence(wgs_lst, wgs_sp_counts, "ScientificName") 
print(f"Species and counts are written to ${wgs_sp_counts}")
print("There are ", wgs_spCount, f" unique species in the ${current_dataset} dataset") 

utilities.count_genera(WGScount_dic, current_dataset)

dataset_to_be_compared="Full Plastome"
print(f"Comparing species present between ${current_dataset} and ${dataset_to_be_compared}")
# Now, what are some species that have a overlap with the full plastome assembly dataset? 
in_wgs_compared_to_pl, in_pl_compared_to_wgs, in_both_wgs_pl = utilities.compare_unique_species_btw2dataset(fullplastome_sp_counts, wgs_sp_counts, "Organism", "ScientificName", current_dataset, dataset_to_be_compared) # see utilities 

#--------------Get and extract data for raw data from SRA --------------------# 
#------------- Here, it will extract data from SRA and find Target Capture only -------------# 
# This part has: 
#   1) bromeliaceae_target_capture_metadata.csv, metadata from SRA
#   2) Brod_target_capture.tsv, only accession with TargetCapture
#   3) TargetCapure_sp_counts.tsv, containing unique species + counts 
current_dataset = "Target Capture"
print("#--------------------------------------#")
print(f"Processing ${current_dataset}:")

patterns = ["Targeted-Capture"] 
column_name = "LibraryStrategy" # Only extract target capture 
targetCap_lst = os.path.join(targetCap_dir, "Brod_target_capture.tsv")
utilities.extract_accessions(os.path.join(targetCap_dir,"bromeliaceae_target_capture_metadata.csv"), targetCap_lst, patterns, column_name)
print(f"${current_dataset} accessions are extracted to ${targetCap_lst}, containing accessions named with ${patterns}")

targetCap_spCount = utilities.count_unique_species(targetCap_lst, "ScientificName")
targetCap_sp_counts = os.path.join(targetCap_dir, "TargetCapure_sp_counts.tsv")
TargetCap_count_dic = utilities.count_occurrence(targetCap_lst, targetCap_sp_counts, "ScientificName")
print(f"Species and counts are written to ${targetCap_sp_counts}")
print("There are ", targetCap_spCount, f" unique species in the ${current_dataset} dataset") 

utilities.count_genera(TargetCap_count_dic, current_dataset) 

print(f"Comparing species present between ${current_dataset} and ${dataset_to_be_compared}")
in_tc_compared_to_pl, in_pl_compared_to_tc, in_both_tc_pl = utilities.compare_unique_species_btw2dataset(fullplastome_sp_counts, targetCap_sp_counts, "Organism", "ScientificName", current_dataset, dataset_to_be_compared) 

# How about between WGS and Target Capture? How many species are overlapping between WGS and TC while not in Full plastome? 
in_tc_compared_to_wgs_pl = sorted(in_tc_compared_to_pl - in_wgs_compared_to_pl) # find species in tc but not in wgs and pl 
in_wgs_compared_to_tc_pl = sorted(in_wgs_compared_to_pl - in_tc_compared_to_pl) # find species in wgs but not in tc and pl

print(f"\nSpecies only in Target capture dataset compared to WGS and Full Plastome. In total: {len(in_tc_compared_to_wgs_pl)}")
for species in in_tc_compared_to_wgs_pl:
    print(f"  - {species}") 
print(f"\nSpecies only in WGS dataset compared to Full Plastome and Target Capture. In total: {len(in_wgs_compared_to_tc_pl)}")
for species in in_wgs_compared_to_tc_pl:
    print(f"  - {species}") 

# Output to a log file 
sys.stdout = sys.__stdout__
log_file.close()
print(f"Done. Check the out.log file in ${data_dir}")

# Download raw data if downloading raw data is specified 
if args.rawdata_download: 

    # Get accessions for Full Plastome: 
    

    print("Enable downloading RAW data for full plastome, WGS, and Target Capture")
    subprocess.run(["./scripts/data_download.sh", full_plastome_dir, wgs_dir, targetCap_dir, "false", "true"], capture_output=True, text=True)
else: 
    print("Skipped downloading raw data, since --rawdata_download not specified")
















