# **PlastomeGenomeAss**
**Assembling plastome genomes for Bromeliaceae from GenBank and SRA.**  

## **Overview**
This project automates the **retrieval, processing, and assembly** of plastome genomes for **Bromeliaceae** from **GenBank** and **SRA**. The workflow includes downloading full plastome assemblies, whole-genome sequencing (WGS) raw reads, and target capture sequencing data.

## **Features**
✔️ Automated **metadata retrieval** and processing  
✔️ **Selective downloading** of plastome genomes, WGS, and target capture data  
✔️ Handles **log files** for tracking dataset versions  
✔️ **Modular script execution** for flexible data acquisition  

---

## **1. Data Sources**

This project includes **three datasets**:
## 1.1 What kind of data did we use
1. **Full Plastome Assemblies** – Downloaded from **GenBank**.
2. **WGS Raw Reads** – Downloaded from **SRA** (only for species not covered by full plastome assemblies).
3. **Target Capture Raw Reads** – Downloaded from **SRA** (only for species not covered by full plastome assemblies).

## 1.2 Data downloading + Processing workflow
The data retrieval process is split into **three steps**:
1. **Download metadata** of accessions meeting criteria (**[`scripts/metadata_download.sh`](scripts/metadata_download.sh)**).
2. **Process metadata** to filter accessions for downloading.
3. **Download plastome assemblies, WGS, and target capture data** from GenBank and SRA.

The core Python script for this workflow is **[`scripts/GetData.py`](scripts/GetData.py)**. It allows running **all steps together** or **individual steps separately**. The script downloads the data based on arguments specified and a out.log files in the data dir generated in $ROOT of running the data. The out.log file listed all processing and downloading process. 

Example Usage: 
To run a specific step, use the corresponding argument. Example:
```bash
python scripts/GetData.py --metadata_download --organism_group Bromeliaceae --process_metadata --overwrite_log 
```
Note that, to enable "-plastome_assemblies_download", "--wgs_rawdata_download", "--target_capture_download". The code should be run before to download and process metadata and "--organism_group" is necessary. 

To download metadata, process it, and retrieve all selected accessions, run:
```bash
python scripts/GetData.py --metadata_download --organism_group TAXA --process_metadata --plastome_assemblies_download --wgs_rawdata_download --target_capture_download --output_dir PATH/TO/OUTPUT --overwrite_log 
```
The above code will generates out.log file in the directory running the code, and download data from GenBank and SRA to the PATH/TO/OUTPUT. 

The code could be run with individual step. For example, if the user only wants to download WGS data for the organism group, assuming metadata have been downloaded and processed before: 
```bash 
python scripts/GetData.py --organism_group TAXA --wgs_rawdata_download --output_dir PATH/TO/OUTPUT
```
For the Bromeliaceae project, metadata was downloaded on Feb 5 2025 with "--organism_group Bromeliaceae". 






