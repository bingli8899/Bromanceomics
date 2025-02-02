import os
import subprocess # run bash scripts
from pathlib import Path 
import utilities

# Create paths 
current_dir = Path.cwd() # Current directory is the $ROOT dir 
data_dir = os.path.join(current_dir,"data")
full_plastome_dir = os.path.join(data_dir, "full_plastome")
wgs_dir = os.path.join(data_dir, "wgs")

os.makedirs(data_dir, exist_ok=True) 
os.makedirs(full_plastome_dir, exist_ok=True) # This stores all data and analysis for full plastome 
os.makedirs(wgs_dir, exist_ok=True) 

# Download dataset: 
# subprocess.run(["./scripts/data_download.sh", full_plastome_dir, wgs_dir], capture_output=True, text=True)

#--------------Get and extract data for full plastome from GenBank --------------------# 
#--- Here, it will extract data from GenBank and find full plastome assembly only -----# 
# The parts has: 
#   1) a bromeliaceae_assembled_plastome_GenBank_lst.txt, containing all GenBank Accession ID for full plastome assemblies
#   2) a bromeliaceae_plastome_metadata.tsv, containing metadata for the GenBank Accessions downloaded 
#   3) a Brod_complete_plastome.tsv, which only contains the accessions with "chloroplast, complete genome" 
#   4) a full_plastome_sp_counts.tsv, which contain the species name and the number of counts 

patterns = ["chloroplast, complete genome"] # Only extract the accession with "chloroplast, complete genome" in its title
column_name = "Title"
fullplastome_lst = os.path.join(full_plastome_dir , "Brod_complete_plastome.tsv")
utilities.extract_accessions(os.path.join(full_plastome_dir,"bromeliaceae_plastome_metadata.tsv"), fullplastome_lst, patterns, column_name) # Only extract complete chloroplast genome

# Count per sp: 
fullplastome_spCount = utilities.count_unique_species(fullplastome_lst, "Organism")
print("There are ", fullplastome_spCount, " unique species in the full plastome dataset") # 248 on Feb 1st, 2025
fullplastome_sp_counts = os.path.join(full_plastome_dir, "full_plastome_sp_counts.tsv")
FPcount_dic = utilities.count_occurrence(fullplastome_lst, fullplastome_sp_counts, "Organism") # all 248 species don't have too many redundant accessions

# Check how many genera and its corresponding counts 
utilities.count_genera(FPcount_dic)

#--------------Get and extract data for raw data from GenBank --------------------# 
#------------- Here, it will extract data from SRA and find WGS only -------------# 
