import pandas as pd
import numpy as np
import sys

annotations = pd.read_parquet(sys.argv[1], engine="pyarrow")
variants = pd.read_parquet(sys.argv[2], engine="pyarrow")
genes = pd.read_parquet(sys.argv[3], engine="pyarrow")
genes_or_rna_extended = pd.read_csv(sys.argv[4],sep='\t',header=None, names=['chr','start','end','gene'])

# Drop plof columns from annotations, since in deeprvat those are aggregated into one is_plof column, which remains in the df
PLOF_COLS = [        "Consequence_stop_gained",        "Consequence_frameshift_variant",        "Consequence_stop_lost",        "Consequence_start_lost",        "Consequence_splice_acceptor_variant",        "Consequence_splice_donor_variant",    ]
cols_to_drop = set(PLOF_COLS) & set(annotations.columns)
annotations.drop(columns=cols_to_drop, inplace=True)

# Drop additional not needed columns
other_columns = ['MAF_MB', 'CADD_raw','combined_UKB_NFE_AF']
cols_to_drop = set(other_columns) & set(annotations.columns)
annotations.drop(columns=cols_to_drop, inplace=True)

# Merge position id into annotations to substitute the id column
variants['ID'] = variants['chrom'].astype(str) + ":" + variants['pos'].astype(str) + ":" + variants['ref'] + ":" + variants['alt']
merged = pd.merge(annotations, variants[['id','ID']], on='id', how='inner')
merged.drop(columns=['id'], inplace=True)
del variants



# Drop duplicate columns, where gene_id is NaN and which are only different in gene_id --> one gene got assigned, another copy of the variant is empty for gene_id
# This goes back to an error later on, when I select variants which have no gene assigned and assign one to it. This leads to duplicate rows, which leads to an error in regenie.
# Normalize 'gene_id' column to account for various NaN representations
merged['gene_id'] = merged['gene_id'].replace(['NaN', 'nan', ''], np.nan)
# Column to ignore for duplicate check
ignore_column = 'gene_id'
# Select all columns except the one to ignore
columns_to_check = [col for col in merged.columns if col != ignore_column]
# Identify duplicate rows based on all columns except gene_id
duplicates_mask = merged.duplicated(subset=columns_to_check, keep=False)
# Identify rows where gene_id is NaN
nan_gene_id_rows = merged['gene_id'].isna()
# Combine the conditions to identify rows to drop: rows that are duplicates and have NaN in gene_id
rows_to_drop = duplicates_mask & nan_gene_id_rows
# Drop the identified rows
merged = merged[~rows_to_drop]




# Identify groups with more than one row
grouped = merged.groupby('ID').filter(lambda x: len(x) > 1)
merged = merged[~merged['ID'].isin(grouped['ID'])]

# If there are duplicate entries, the following columns have turned out to contain them. In order to run regenie, only one entry is allowed. This is why all values have to be harmonized to the most deleterious value.
aggregation_rules = {
    'Consequence_inframe_insertion': 'max',  # Example: taking the lexicographically smallest value
    'Consequence_splice_region_variant': 'max',
    'Consequence_inframe_deletion': 'max',
    'AbSplice_DNA': 'max',
    'sift_score': 'min',
    'SpliceAI_delta_score': 'max',  # Example: taking the lexicographically largest value
    'condel_score': 'max',      # Taking the maximum value
    'is_plof': 'max',  # Taking the minimum value
    'Consequence_missense_variant': 'max',
    'alphamissense': 'max',
    'Consequence_protein_altering_variant': 'max',
    'polyphen_score': 'max',
}
# Generate the aggregation functions based on the rules
agg_funcs = {col: (pd.Series.min if func == 'min' else pd.Series.max) for col, func in aggregation_rules.items()}

# Aggregate the data
agg_df = grouped.groupby('ID').agg(agg_funcs).reset_index()

# Merge the aggregated values back into the original DataFrame
grouped_merged = grouped.drop(columns=aggregation_rules.keys()).merge(agg_df, on='ID', how='left')

merged = pd.concat([merged, grouped_merged], ignore_index=True)

# Convert 'nan' strings to actual NaN values
merged['gene_id'] = merged['gene_id'].replace('nan', np.nan)
merged['gene_id'] = merged['gene_id'].astype('Int64')
genes['id'] = genes['id'].astype(int)
# Merge gene id into annotations to substitute the gene_id column
merged_genes = pd.merge(merged, genes[['id','gene_name','gene_type']], left_on='gene_id', right_on='id',how='left')
merged_genes.drop(columns=['gene_id', 'id'], inplace=True)
del genes

# Drop duplicated rows
merged_genes.drop_duplicates(inplace=True)

# Precompute 'chr' and 'pos' columns
merged_genes['chr'] = merged_genes['ID'].str.split(':').str[0].astype(str)
merged_genes['pos'] = merged_genes['ID'].str.split(':').str[1].astype(int)

# Filter rows with missing gene_name in merged_genes
missing_gene_name_rows = merged_genes['gene_name'].isnull()

# List to hold new rows
new_rows = []

# Create an index for genes_or_rna_extended for faster lookups
genes_or_rna_extended.set_index(['chr', 'start', 'end'], inplace=True)

# Iterate over rows with missing gene_name
for idx, row in merged_genes[missing_gene_name_rows].iterrows():
    chr_val = row['chr']
    pos_val = row['pos']
    
    # Find matches in the second DataFrame using the index
    matches = genes_or_rna_extended.loc[(chr_val, slice(None), slice(None)), :].reset_index()
    matches = matches[(pos_val >= matches['start']) & (pos_val <= matches['end'])]
    
    if matches.empty:
        # No match: do nothing
        continue
    elif len(matches) == 1:
        # Single match: update gene_name and gene_type
        merged_genes.at[idx, 'gene_name'] = matches['gene'].values[0]
        merged_genes.at[idx, 'gene_type'] = 'other'
    else:
        # Multiple matches: update the first match in the existing row
        merged_genes.at[idx, 'gene_name'] = matches.iloc[0]['gene']
        merged_genes.at[idx, 'gene_type'] = 'other'
        
        # Create new rows for the remaining matches
        for _, match in matches.iloc[1:].iterrows():
            new_row = row.copy()
            new_row['gene_name'] = match['gene']
            new_row['gene_type'] = 'other'
            new_rows.append(new_row)

# Append new rows to the DataFrame
if new_rows:
    new_rows_df = pd.DataFrame(new_rows)
    merged_genes = pd.concat([merged_genes, new_rows_df], ignore_index=True)

merged_genes.drop(columns=['chr','pos'], inplace=True)
del genes_or_rna_extended


merged_genes['gene_name'].fillna('non_coding', inplace=True)
merged_genes['gene_type'].fillna('non_coding', inplace=True)


# Desired column order
desired_order = ['ID', 'gene_name', 'gene_type', 'CADD_PHRED', 'is_plof', 'alphamissense', 'SpliceAI_delta_score', 'PrimateAI_score', 'gnomADg_NFE_AF' ,'gnomADg_AF',
                 'MAF', 'condel_score', 'AbSplice_DNA', 'sift_score', 'polyphen_score', 'Consequence_splice_region_variant',
                 'Consequence_inframe_deletion', 'Consequence_missense_variant', 'Consequence_inframe_insertion',
                 'Consequence_protein_altering_variant', 'DeepRipe_plus_MBNL1_parclip', 'DeepRipe_plus_QKI_parclip',
                 'DeepRipe_plus_TARDBP_parclip', 'DeepRipe_plus_HNRNPD_parclip', 'DeepRipe_plus_ELAVL1_parclip',
                 'DeepRipe_plus_QKI_clip_k5', 'DeepRipe_plus_KHDRBS1_clip_k5', 'DeepRipe_plus_QKI_lip_hg2',
                 'DeepSEA_PC_1', 'DeepSEA_PC_2', 'DeepSEA_PC_3', 'DeepSEA_PC_4', 'DeepSEA_PC_5', 'DeepSEA_PC_6']

# Filter the desired order to only include columns that exist in the DataFrame
existing_columns = [col for col in desired_order if col in merged_genes.columns]

# Reorder the DataFrame based on the filtered list of existing columns
merged_genes = merged_genes[existing_columns]

# Write AAF file
aaf_file = merged_genes[['ID','gnomADg_NFE_AF']]#'MAF', 
#aaf_file['singleton'] = np.where(aaf_file['MAF'] == 0, 1, 0)
aaf_file.to_csv(sys.argv[5], sep=' ', index=False, header=False)

# Drop MAF column
merged_genes.drop(columns=['MAF'], inplace=True)
# Drop duplicates, just to be on the safe side
merged_genes.drop_duplicates(inplace=True)
# Drop duplicates which only differ in the third column
columns_to_check = [col for col in merged_genes.columns if col != 'gene_type'] # Define the columns to consider for finding duplicates, excluding the third column
merged_genes = merged_genes.sort_values(by=columns_to_check + ['gene_type'], ascending=[True] * len(columns_to_check) + [False]) # Sort the DataFrame so that 'protein_coding' rows come first within each group
merged_genes = merged_genes.drop_duplicates(subset=columns_to_check, keep='first').reset_index(drop=True) # Drop duplicates, keeping the first occurrence

# Write anno file
merged_genes.to_csv(sys.argv[7], sep=' ', index=False, header=False)

# Get all genes/sets which are available
genes_or_rna_extended = pd.read_csv(sys.argv[4],sep='\t',header=None, names=['chr','start','end','gene'])
genes_or_rna_extended = genes_or_rna_extended[['gene','chr','start']]

# get from the anno file only variant IDs and gene names
set_file_anno = merged_genes[['ID','gene_name']]

# Merge the 2 dfs into one, drop duplicate gene column
set_file = pd.merge(genes_or_rna_extended, set_file_anno, left_on='gene', right_on = 'gene_name', how='right')
set_file.drop(columns=['gene_name'], inplace = True)

# Fill variants which do not intersect with a gene / RNA / ... with default values, which groups them into one hugh set --> maybe i have to delete this
set_file['gene'].fillna('non_coding', inplace=True)
set_file['chr'].fillna('chrY', inplace=True)
set_file['start'].fillna(0, inplace=True)
set_file['start'] = set_file['start'].astype(int)

set_file = set_file.groupby(['gene','chr','start'])['ID'].apply(lambda x: ','.join(sorted(set(x)))).reset_index()

# Some RNAs do have duplicates scattered across the genome. This is why i get the same gene name but with diff chr and start values, but variants are always listed from all sites. One entry is sufficient
set_file = set_file.drop_duplicates(subset=['ID'], keep='first')

# Write set file
set_file.to_csv(sys.argv[6], sep=' ', index=False, header=False)