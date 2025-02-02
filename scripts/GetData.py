import os
import subprocess # run bash scripts
from pathlib import Path 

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