
# A group pf utility functions used 

import pandas as pd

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
    df = pd.read_csv(input_file, sep="\t", header=0)
    mask = df[column_name].astype(str).apply(lambda x: any(p in x for p in patterns))
    filtered_df = df[mask]
    filtered_df.to_csv(output_file, sep="\t", index=False)

def count_unique_species(input_file,column_name): 
    df = pf.read_csv(input_file, sep="\t", header=0)
    sp_count = df[olumn_name].nunique()
    return sp_count
    







    

