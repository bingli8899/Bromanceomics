import os 
from pathlib import Path 
import utilities
import pandas as pd 

current_dir = Path.cwd()
data_dir = os.path.join(current_dir, "data")


# Find unique species with the longest bases in WGS dataset 
sp_InWGS_NotIn_FP = os.path.join(data_dir, "Sp_InWGS_NotInFullPlastome.csv") 
df1 = pd.read_csv(sp_InWGS_NotIn_FP) 
# Only download unique species with the longest bases 
idx_wgs = df1.groupby('ScientificName')['bases'].idxmax()
# Select those rows, including all columns
df_wgs = df1.loc[idx_wgs].reset_index(drop=True) 
# Save the result
df_wgs.to_csv(os.path.join(data_dir, "wgs_download_list.csv"), index=False) 

# Find unique species with the longest bases in Target Capture dataset
sp_InTC_NotIn_FP = os.path.join(data_dir, "Sp_InTargetCapture_NotInFullPlastome.csv") 
df2 = pd.read_csv(sp_InTC_NotIn_FP)
# Only download unique species with the longest bases
idx_tc = df2.groupby('ScientificName')['bases'].idxmax()
# Select those rows, including all columns
df_tc = df2.loc[idx_tc].reset_index(drop=True)
# Save the result
df_tc.to_csv(os.path.join(data_dir, "target_capture_download_list.csv"), index=False) 


