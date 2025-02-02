import os
import subprocess # run bash scripts
from pathlib import Path 
import utilities

#--------------Get and extract data for full plastome from GenBank --------------------# 
#--- Here, it will extract data from GenBank and find full plastome assembly only -----# 
current_dir = Path.cwd() # Current directory is the $ROOT dir 
data_dir = os.path.join(current_dir,"data")
full_plastome_dir = os.path.join(data_dir, "full_plastome")

# Create paths 
os.makedirs(data_dir, exist_ok=True) 
os.makedirs(full_plastome_dir, exist_ok=True) # This stores all data and analysis for full plastome 

# Run the script to download data from GenBank 
subprocess.run(["./scripts/data_download.sh", full_plastome_dir], capture_output=True, text=True)
# The above downloads:
#  1) a bromeliaceae_assembled_plastome_GenBank_lst.txt, containing all GenBank Accession ID for full plastome assemblies
#  2) a bromeliaceae_plastome_metadata.tsv, containing metadata for the GenBank Accessions downloaded 

# Only extract the accession with "chloroplast, complete genome" in its title 
patterns = ["chloroplast, complete genome"] # after examing, this is
column_name = "Title"
fullplastome_output = os.path.join(full_plastome_dir , "Brod_complete_plastome.tsv")
utilities.extract_accessions(os.path.join(full_plastome_dir,"bromeliaceae_plastome_metadata.tsv"), fullplastome_output, patterns, column_name)
fullplastome_spCount = utilities.count_unique_species(fullplastome_output, "Organism")
print("There are ", fullplastome_spCount, " unique species in the full plastome dataset")

#--------------Get and extract data for raw data from GenBank --------------------# 
#------------- Here, it will extract data from SRA and find WGS only -------------#  