"""
The script assigns a reference genome to a SRR run 
"""
import os 
from pathlib import Path 
import utilities

current_dir = Path.cwd()
data_dir = os.path.join(current_dir, "data")
wgs_dir = os.path.join(data_dir, "wgs")
targetCapture_dir = os.path.join(data_dir, "Target_Capture")

#---------------------- WGS dataset -----------------------# 
sp_InWGS_NotIn_FP = os.path.join(data_dir, "Sp_InWGS_NotInFullPlastome.csv")
wgs_sp_dir = utilities.count_occurrence(sp_InWGS_NotIn_FP, os.path.join(wgs_dir,"used_WGS_SPandCounts.tsv"), "ScientificName")
utilities.count_genera(wgs_sp_dir, "WGS")


