import pandas as pd
import re # For parsing attributes
import os # For checking file existence

# --- Helper function: Parses GTF attributes ---
def parse_gtf_attributes(attributes_str):
    """
    Parses the attribute string from a GTF file line into a dictionary.
    """
    attributes = {}
    # Use re.findall to find all key "value" pairs
    # This pattern handles keys without quotes and values with or without quotes
    # It also handles keys that might not have a value (e.g., "key";)
    matches = re.findall(r'(\w+)\s+"?([^;"]*)"?;?', attributes_str)
    for key, value in matches:
        attributes[key.strip()] = value.strip()
    return attributes

# --- Function: Get NM_/NR_ to AT_ mapping ---
def get_nm_to_at_mapping_from_gtf(gtf_file_path):
    """
    Parses a GTF file to create a dictionary mapping NM_ and NR_ IDs (including versions) to AT_ IDs.

    Args:
        gtf_file_path (str): Path to the GTF annotation file.

    Returns:
        dict: A dictionary where keys are NM_ or NR_ accessions (e.g., 'NM_099983.2', 'NR_138613.1')
              and values are AT_ locus IDs (e.g., 'AT1G01010').
    """
    nm_to_at_map = {}
    gtf_columns = ["seqid", "source", "type", "start", "end", "score", "strand", "phase", "attributes"]

    try:
        # Check if file exists before trying to read
        if not os.path.exists(gtf_file_path):
            print(f"Error: GTF file '{gtf_file_path}' not found. Please check the path.")
            return {}

        df_gtf = pd.read_csv(gtf_file_path, sep='\t', comment='#', names=gtf_columns, header=None)
        
        # Filter for 'transcript' features
        transcript_df = df_gtf[df_gtf['type'] == 'transcript'].copy()

        if transcript_df.empty:
            print("No 'transcript' features found in the GTF file. Cannot build mapping for NM/NR to AT.")
            return {}

        # Apply the attribute parsing function
        transcript_df['parsed_attributes'] = transcript_df['attributes'].apply(parse_gtf_attributes)

        for index, row in transcript_df.iterrows():
            attrs = row['parsed_attributes']
            gene_id = attrs.get('gene_id')
            transcript_id = attrs.get('transcript_id')

            # Include both NM_ and NR_ accessions
            if gene_id and transcript_id and \
               (transcript_id.startswith('NM_') or transcript_id.startswith('NR_')):
                nm_to_at_map[transcript_id] = gene_id

    except Exception as e:
        print(f"An error occurred while reading or processing the GTF file: {e}")
        print("Please check the GTF file format, column parsing, or if the file is corrupted.")
    
    return nm_to_at_map

# --- Function: Get AT_ to Gene Name mapping ---
def get_at_to_gene_name_mapping_from_gtf(gtf_file_path):
    """
    Parses a GTF file to create a dictionary mapping AT_ IDs to Gene Names.

    Args:
        gtf_file_path (str): Path to the GTF annotation file.

    Returns:
        dict: A dictionary where keys are AT_ locus IDs (e.g., 'AT1G01010')
              and values are Gene Names (e.g., 'NAC001').
    """
    at_to_gene_name_map = {}
    gtf_columns = ["seqid", "source", "type", "start", "end", "score", "strand", "phase", "attributes"]

    try:
        if not os.path.exists(gtf_file_path):
            print(f"Error: GTF file '{gtf_file_path}' not found. Please check the path.")
            return {}

        df_gtf = pd.read_csv(gtf_file_path, sep='\t', comment='#', names=gtf_columns, header=None)
        
        gene_df = df_gtf[df_gtf['type'] == 'gene'].copy()

        if gene_df.empty:
            print("No 'gene' features found in the GTF file. Cannot build AT ID to gene name mapping.")
            return {}

        gene_df['parsed_attributes'] = gene_df['attributes'].apply(parse_gtf_attributes)

        for index, row in gene_df.iterrows():
            attrs = row['parsed_attributes']
            at_id = attrs.get('gene_id')     # This is the AT_ ID, now our KEY
            gene_name = attrs.get('gene')    # This is the gene name, now our VALUE

            if at_id and gene_name:
                at_to_gene_name_map[at_id.strip()] = gene_name.strip()

    except Exception as e:
        print(f"An error occurred while reading or processing the GTF file: {e}")
        print("Please check the GTF file format, column parsing, or if the file is corrupted.")
    
    return at_to_gene_name_map


# --- Helper function: Converts list using map ---
def convert_list_using_map(input_list, mapping_dict):
    """
    Converts a list of items using a provided mapping dictionary.
    
    Args:
        input_list (list): The list of items to convert.
        mapping_dict (dict): The dictionary to use for mapping (key -> value).

    Returns:
        list: A list of mapped values. If an item is not found, 'Not Found' is returned for it.
    """
    output_list = []
    for item in input_list:
        clean_item = str(item).strip() 
        mapped_value = mapping_dict.get(clean_item, "Not Found")
        output_list.append(mapped_value)
    return output_list

# --- Helper function: Saves dictionary to CSV ---
def save_dict_to_csv_pandas(data_dict, filename="output_mapping.csv", key_header="Key", value_header="Value"):
    """
    Saves a dictionary to a CSV file using pandas, where keys become one column and values another.

    Args:
        data_dict (dict): The dictionary to save.
        filename (str): The name of the CSV file to create.
        key_header (str): The header for the column containing dictionary keys.
        value_header (str): The header for the column containing dictionary values.
    """
    try:
        df = pd.DataFrame.from_dict(data_dict, orient='index')
        df = df.reset_index()
        df.columns = [key_header, value_header]
        df.to_csv(filename, index=False, encoding='utf-8')
        print(f"Dictionary successfully saved to {filename} using pandas.")
    except Exception as e:
        print(f"Error saving file {filename}: {e}")

# --- Main execution block ---
if __name__ == "__main__":
    # --- Configuration ---
    # REPLACE THIS WITH THE ACTUAL PATH TO YOUR GTF FILE!
    gtf_file_path = "E:/RNA-Seqabf3abf4fer/GCF_000001735.4/genomic.gtf" 

    # --- Scenario 1: NM_/NR_ to AT_ Mapping ---
    print(f"\n--- Loading NM_/NR_ to AT_ mapping from: {gtf_file_path} ---")
    nm_nr_at_mapping = get_nm_to_at_mapping_from_gtf(gtf_file_path)

    if not nm_nr_at_mapping:
        print("NM_/NR_ to AT_ mapping dictionary is empty or failed to load.")
    else:
        print(f"Loaded {len(nm_nr_at_mapping)} unique NM_/NR_ to AT_ mappings.")
        save_dict_to_csv_pandas(nm_nr_at_mapping, "nm_nr_to_at_mapping_with_versions.csv", 
                                "NM_NR_Accession_with_Version", "AT_Locus_ID")

        my_accession_list = [
            "NM_099983.2",
            "NR_138613.1", # Test with the NR_ ID
            "NM_001035536.3",
            "NM_1234567.1", # Likely not found
            "NR_000001.1"  # Likely not found
        ]
        print(f"\nConverting {len(my_accession_list)} NM_/NR_ IDs to AT_ IDs:")
        at_results = convert_list_using_map(my_accession_list, nm_nr_at_mapping)
        for acc, at in zip(my_accession_list, at_results):
            print(f"Accession: '{acc}' -> AT_: {at}")


    # --- Scenario 2: AT_ to Gene Name Mapping ---
    print(f"\n--- Loading AT_ to Gene Name mapping from: {gtf_file_path} ---")
    at_to_gene_name_mapping = get_at_to_gene_name_mapping_from_gtf(gtf_file_path)

    if not at_to_gene_name_mapping:
        print("AT_ to Gene Name mapping dictionary is empty or failed to load.")
    else:
        print(f"Loaded {len(at_to_gene_name_mapping)} unique AT_ to Gene Name mappings.")
        save_dict_to_csv_pandas(at_to_gene_name_mapping, "at_to_gene_name_mapping.csv", 
                                "AT_Locus_ID", "Gene_Name")

        my_at_id_list = [
            "AT1G01010",
            "AT2G01020", 
            "AT5G01030", 
            "AT3G99999", # Likely not found
            "AT1G01010 " # Test with whitespace
        ]
        print(f"\nConverting {len(my_at_id_list)} AT_ IDs to Gene Names:")
        gene_name_results = convert_list_using_map(my_at_id_list, at_to_gene_name_mapping)
        for at_id, gene_name in zip(my_at_id_list, gene_name_results):
            print(f"AT_ID: '{at_id}' -> Gene Name: {gene_name}")