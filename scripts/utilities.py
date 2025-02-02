
# A group pf utility functions used 
"""
extract_accessions: extract rows from a df given column name and a list of patterns
count_unique_species: count the number of species in a given column in a given df

"""
import pandas as pd
from collections import defaultdict # make a mutable dic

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
    """
    Counts unique occurrance in certain column given an input file
    Arg: 
    - input_file (str): Path to the input tsv file
    - column_name (str): Column name to occut 
    """
    df = pd.read_csv(input_file, sep="\t", header=0)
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
    df = pd.read_csv(input_file, sep="\t", header=0)
    lst = df[column_name].astype(str).tolist()
    dic = defaultdict(int)
    for string in lst:
        dic[string] += 1
    output_df = pd.DataFrame(list(dic.items()), columns=[column_name, "Count"])
    output_df.to_csv(output_file, sep="\t", index=False)
    return dic 


def count_genera(dic):
    """
    Counts occurrences of genera from a dictionary where keys are species names.
    
    Args:
    - dic (dict): Dictionary where keys are species names, and values are counts.
    Output:
    - Prints a formatted table of genus counts.
    """
    genera = defaultdict(int)

    for key, count in dic.items():  
        genus = key.split(" ")[0]  
        genera[genus] += count 
    sorted_genera = sorted(genera.items(), key=lambda x: x[0])
    print("\n Genera Counts\n" + "=" * 25)
    print(f"{'Genus':<20} {'Count':<10}")  
    print("-" * 30)
    for genus, count in sorted_genera:
        print(f"{genus:<20} {count:<10}")  
    print("=" * 30)




    







    

