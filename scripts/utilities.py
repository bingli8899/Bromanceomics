
# A group pf utility functions used 
"""
extract_accessions: extract rows from a df given column name and a list of patterns
count_unique_species: count the number of species in a given column in a given df

"""
import pandas as pd
from collections import defaultdict # make a mutable dic
import os
import sys

def get_delimiter(input_file):
    """
    Allows all below functions to handle both tsv and csv
    Parameters:
        input_file (str): The path to the input file
    Returns:
        str: The delimiter ("," for CSV, "\t" for TSV).
    Raises:
        ValueError: If the file format is not supported.
    """
    _, file_extension = os.path.splitext(input_file)
    file_extension = file_extension.lower()
    
    if file_extension == ".tsv":
        return "\t"
    elif file_extension == ".csv":
        return ","
    else:
        raise ValueError("Oh no. This format is not supported. Use a .csv or .tsv file.")


def extract_accessions(input_file, output_file, patterns, column_name):
    """
    Extracts rows from a given column if they match a list of defined patterns.
    
    Args:
    - input_file (str): Path to the metadata file (TSV format).
    - output_file (str): Path where the output file will be saved.
    - patterns (list): List of substrings to filter the column.
    - column_name (str): Column name to search in.
    
    Output:
    - Saves a file with the filtered rows.
    """
    delimiter = get_delimiter(input_file)
    df = pd.read_csv(input_file, sep=delimiter, header=0)
    mask = df[column_name].astype(str).apply(lambda x: any(p in x for p in patterns))
    filtered_df = df[mask]
    filtered_df.to_csv(output_file, sep="\t", index=False)

def count_unique_species(input_file,column_name): 
    """
    Counts unique occurrance in certain column given an input file
    Arg: 
    - input_file (str): Path to the input tsv file
    - column_name (str): Column name to occut 
    """
    delimiter = get_delimiter(input_file)
    df = pd.read_csv(input_file, sep=delimiter, header=0)
    sp_count = df[column_name].nunique()
    return sp_count

def count_occurrence(input_file, output_file, column_name):
    """
    Counts and writes the number of occurrences of each unique element in a column.
    Args:
    - input_file (str): Path to the input TSV file.
    - column_name (str): Column name to count occurrences.
    Return: 
    - dic{species:count}
    """
    delimiter = get_delimiter(input_file)
    df = pd.read_csv(input_file, sep=delimiter, header=0)
    lst = df[column_name].astype(str).tolist()
    dic = defaultdict(int)
    for string in lst:
        dic[string] += 1
    output_df = pd.DataFrame(list(dic.items()), columns=[column_name, "Count"])
    output_df.to_csv(output_file, sep="\t", index=False)
    return dic 


def count_genera(dic, current_dataset):
    """
    Counts occurrences of genera from a dictionary where keys are species names.
    Args:
    - dic (dict): Dictionary where keys are species names, and values are counts.
    - current_data(str): A string specifying which dataset is running, only used for printing
    Output:
    - Prints a formatted table of genus counts.
    """
    genera = defaultdict(int)

    for key, count in dic.items():  
        genus = key.split(" ")[0]  
        genera[genus] += count 
    sorted_genera = sorted(genera.items(), key=lambda x: x[0])
    print(f"\n Genera Counts in ${current_dataset}\n" + "=" * 25)
    print(f"{'Genus':<20} {'Count':<10}")  
    print("-" * 30)
    for genus, count in sorted_genera:
        print(f"{genus:<20} {count:<10}")  
    print("=" * 30)

def compare_unique_species_btw2dataset(input1, input2, column_name_1, column_name_2, current_dataset, dataset_to_be_compared, output_path):
    """
    Compare unique species between two datasets and print the differences.
    Args: 
        input1: Path to current dataset 
        input2: Path to the dataset to be compared 
        column_name_1: Column name for species in input1
        column_name_2: Column name for species in input2 
        output_path: Outputs for the csv 

        Args only used for printing results: 
        current_dataset (str): A string to specifying the name for the current dataset
        dataset_to_be_compared (str): A string to specidying the name for the dataset to be compared 
    Return: 
        Output results in terminal 
        set(only_in_set1): Set for species only in current_dataset 
        set(only_in_set2): Set for species only in the dataset to be compared 
        Wirte results into two files 
    """
    delimiter1 = get_delimiter(input1) 
    delimiter2 = get_delimiter(input2)
    df1 = pd.read_csv(input1, sep=delimiter1, header=0)
    df2 = pd.read_csv(input2, sep=delimiter2, header=0)
    set1 = set(df1[column_name_1].dropna())
    set2 = set(df2[column_name_2].dropna())

    only_in_set1 = sorted(set1 - set2)
    only_in_set2 = sorted(set2 - set1)

    print(f"\nSpecies only in {current_dataset} dataset. In total: {len(only_in_set1)}")
    print("-" * 30)
    for species in only_in_set1:
        print(f"  - {species}")
    print("=" * 30)

    print(f"\nSpecies only in {dataset_to_be_compared} datasets. In total: {len(only_in_set2)}")
    print("-" * 30)
    for species in only_in_set2:
        print(f"  - {species}")
    print("=" * 30)

    # Write the results into .csv files 
    df_only_in_set1 = df1[df1[column_name_1].isin(only_in_set1)]
    d_set1_output = os.path.join(output_path, F"Sp_In{current_dataset}_NotIn{dataset_to_be_compared}.csv")
    df_only_in_set1.to_csv(d_set1_output)

    df_only_in_set2 = df2[df2[column_name_2].isin(only_in_set2)]
    d_set2_output = os.path.join(output_path, F"Sp_In{dataset_to_be_compared}_NotIn{current_dataset}.csv") 
    df_only_in_set2.to_csv(d_set2_output)

    return set(only_in_set1), set(only_in_set2)

def find_accessions(input_file, column_name):
    delimiter = get_delimiter(input_file)
    df = pd.read_csv(input_file, sep=delimiter, header=0)
    return df[column_name].tolist()


def check_metadata_files(data_dir, group, args):
    """
    Check if metadata and species selection files exist before processing or downloading data.
    Args: 
    data_dir[str]: Dir where metadata and species selection files are stored.
    group[str]: Organism group name.
    args[argparse.Namespace]: Parsed command-line arguments.
    Return: 
    Exits the script if required metadata files or species selection files are missing.
    """

    metadata_files = [ # metadata files to check 
        os.path.join(data_dir, "full_plastome", f"{group}_plastome_metadata.tsv"),
        os.path.join(data_dir, "wgs", f"{group}_wgs_metadata.csv"),
        os.path.join(data_dir, "Target_Capture", f"{group}_target_capture_metadata.csv")
    ]
    species_selection_files = [ # processed metadata files to check 
        os.path.join(data_dir, "Sp_InTargetCapture_NotInFullPlastome.csv"),
        os.path.join(data_dir, "Sp_InWGS_NotInFullPlastome.csv")
    ]

    if args.process_metadata and not args.metadata_download: # If metadata is downloaded 
        missing_metadata = [f for f in metadata_files if not os.path.exists(f)]
        if missing_metadata:
            print("OHHH NO! Metadata processing is enabled, but required metadata files are missing!")
            print("Run the script with `--metadata_download` first to retrieve the required metadata.")
            for file in missing_metadata:
                print(f"Missing --> {file}")
            sys.exit(0) 

    if (args.target_capture_download or args.wgs_rawdata_download): # If the species selection files are missing 
        missing_species_files = [f for f in species_selection_files if not os.path.exists(f)]
        if missing_species_files:
            print("OHHH NOOO! Metadata download failed. The following files were not created:")
            print("Run the script with `--metadata_download` or `--process_metadata` first to retrieve the required metadata.")
            for file in missing_species_files:
                print(f"Missing --> {file}")
            sys.exit(0) 

    print("All required files are available. Proceeding with processing...")






    




    







    

