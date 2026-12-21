# Keep one SRA run per species (the run with the most bases) for the species
# that have no complete plastome in GenBank. Run after GetData.py --process_metadata.

import os
import pandas as pd

data_dir = os.path.join("data", "ncbi_metadata")

for infile, outfile in [("Sp_InWGS_NotInFullPlastome.csv", "wgs_download_list.csv"),
                        ("Sp_InTargetCapture_NotInFullPlastome.csv", "target_capture_download_list.csv")]:
    df = pd.read_csv(os.path.join(data_dir, infile))
    idx = df.groupby("ScientificName")["bases"].idxmax()
    df.loc[idx].reset_index(drop=True).to_csv(os.path.join(data_dir, outfile), index=False)
