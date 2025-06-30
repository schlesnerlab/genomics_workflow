# Analysis of CNVs

#This is only the analysis of CNVs, which do intersect between cases AND controls.
#Statistical analysis can only be one step here. Through the intersection, CNV's do not have to completly match --> an other annotation / filtering approach might be appropriate.
#A separate bed file is created for CNVs, which are ONLY present in cases (those might be reversed to a vcf file and annotated).

import gzip
import pandas as pd
import numpy as np
import statsmodels.stats.multitest as smm
from scipy.stats import mannwhitneyu
from pathlib import Path
import pyranges as pr
import argparse
import csv



parser = argparse.ArgumentParser(description='Preprocess CNV file for further analysis')
parser.add_argument('--folder', type=str, help='Folder where the CNV file is located')
parser.add_argument('--case_calls', type=str, help='Case ploidy calls')
parser.add_argument('--control_calls', type=str, help='Control ploidy calls')
parser.add_argument('--samples_to_exclude', type=str, help='File with samples to exclude')
parser.add_argument('--coverage', type=str, help='File path to the coverage file')
parser.add_argument('--constraint', type=str, help='File path to the constraint file')
parser.add_argument('--family_file_cases', type=str, help='File path to the family file for cases')

args = parser.parse_args()
folder = args.folder

cnv_file = f"{folder}/cnv_intersected_genes.bed.gz"
root_dirs = [Path(args.case_calls),Path(args.control_calls)]  

header_names = []
samples_cases = []
samples_control = []



# Function to process each row of df to add gnomAD_CN
def process_row_z_score(row):
    # Create a DataFrame for the current row
    row_df = pd.DataFrame({
        'Chromosome': [row['#CHROM']],
        'Start': [row['POS']],
        'End': [row['END']]
    })

    # Create a PyRanges object for the current row
    row_pyrange = pr.PyRanges(row_df)
    
    # Perform the overlap with zscore_pyrange
    overlaps = row_pyrange.join(zscore_pyrange)
    
    # Convert the overlaps to a DataFrame
    overlaps_df = overlaps.df
    
    # Check if there are overlapping intervals
    if overlaps_df.empty:
        avg_mean_filtered = 0
    else:
        # Calculate the average 'mean' value from overlapping intervals
        avg_mean_filtered = overlaps_df['z'].mean()

    return avg_mean_filtered


# Function to process each row of df to add gnomAD_CN
def process_row_gnomadCN(row):
    # Create a DataFrame for the current row
    row_df = pd.DataFrame({
        'Chromosome': [row['#CHROM']],
        'Start': [row['POS']],
        'End': [row['END']]
    })

    # Create a PyRanges object for the current row
    row_pyrange = pr.PyRanges(row_df)
    
    # Perform the overlap with coverage_pyranges
    overlaps = row_pyrange.join(coverage_pyranges)
    
    # Convert the overlaps to a DataFrame
    overlaps_df = overlaps.df
    
    # Check if there are overlapping intervals
    if overlaps_df.empty:
        avg_mean_filtered = 0
    else:
        # Calculate the average 'mean' value from overlapping intervals
        avg_mean_filtered = overlaps_df['mean'].mean()
    
    # Calculate the ratio, handling division by zero
    ratio = avg_mean_filtered / avg_mean if avg_mean != 0 else 0

    return ratio



# Define a function to adjust the entries according to the specified rules
def adjust_entry(entry):
    # Extract the part before the first ':'
    if entry != '.':
        return(entry.split(':')[1])
    else:
        return('.')
    

#If multiple or no lof values are present, those entries have to be preprocessed.
# Convert lof columns to np.arrays with floats
def convert_lofoe(val):
    if val == '.':
        return np.array([1]) # 1, because it means that the variant is not dangerous --> exactly as many plof variants oberserved as expected
    elif val.startswith('[') and val.endswith(']'):
        val = val.replace('[', '').replace(']', '')
        # Convert the generator expression into a list explicitly
        array_vals = [float(item) for item in val.split(', ')]
        return np.array(array_vals)
    else:
        return np.array(float(val))
    
def convert_lofpliz(val):
    if val == '.':
        return np.array([0]) # 0, because it means that the variant is not dangerous (Probability of loss-of-function intolerance; probability that transcript falls into distribution of haploinsufficient genes (~21% o/e pLoF ratio;  computed from high confidence pLoF gnomAD data); Z-score for pLoF variants in transcript. Higher (more positive) Z scores indicate that the transcript is more intolerant of variation (more constrained))
    elif val.startswith('[') and val.endswith(']'):
        val = val.replace('[', '').replace(']', '')
        # Convert the generator expression into a list explicitly
        array_vals = [float(item) for item in val.split(', ')]
        return np.array(array_vals)
    else:
        return np.array([float(val)])
    

# Define a custom aggregation function
def custom_agg_gene(series):
    # Convert series to list
    result = list(series)
    # If the list contains only '.', replace with an empty list
    if set(result) == {'.'}:
        return []
    return result

# Function to extract the highest or lowest value from arrays in a series
def custom_agg_lof(series, high=True):
    all_values = []
    
    # Iterate through each item in the series
    for item in series:
        if isinstance(item, np.ndarray) and item.size > 0:
            # Append non-NaN values to all_values list
            non_nan_values = item[~np.isnan(item)]
            if non_nan_values.size > 0:
                all_values.extend(non_nan_values)

    # If all_values is still empty after processing, return np.nan
    if not all_values:
        return np.nan

    # Since all_values is a list of floats, we can directly use max() or min()
    return max(all_values) if high else min(all_values)



def perform_statistical_testing(df, case_cols, control_cols, fam_lookup):
    # 1) load sample→family map for cases
    
    # any case sample not in the file stays its own family
    def get_family(s): return fam_lookup.get(s, s)

    def choose_value(vals):
        """Priority: 0 > (1 or >2) > 2 > NaN."""
        # convert to numeric, forcing NaN for non-numeric
        v = pd.to_numeric(vals, errors='coerce')
        # 1) any zero?
        if (v == 0).any():
            return 0
        # 2) any 1 or >2?
        if ((v == 1) | (v > 2)).any():
            # pick the first such
            return v[(v == 1) | (v > 2)].iloc[0]
        # 3) any 2?
        if (v == 2).any():
            return 2
        # 4) otherwise missing
        return np.nan

    p_values = []

    # pre‐compute for speed
    case_fams = [get_family(s) for s in case_cols]

    for _, row in df.iterrows():
        # 2) collapse case values per family
        case_vals = row[case_cols]
        # map sample→family→list of vals
        fam_to_vals = {}
        for samp, fam in zip(case_cols, case_fams):
            fam_to_vals.setdefault(fam, []).append(case_vals[samp])
        # pick one per family
        collapsed = [choose_value(vals) for vals in fam_to_vals.values()]
        # drop NaNs
        series_case = pd.Series(collapsed).dropna().astype(float)

        # 3) controls as before
        series_control = pd.to_numeric(row[control_cols], errors='coerce').dropna().astype(float)

        # 4) test (if both sides have at least one value)
        if len(series_case) > 0 and len(series_control) > 0:
            p = mannwhitneyu(series_case, series_control, alternative='two-sided').pvalue
        else:
            p = np.nan

        p_values.append(p)

    # 5) BH adjustment
    p_adj = smm.multipletests(p_values, alpha=0.05, method='fdr_bh')[1]

    return p_values, p_adj




# Open the file and read line by line
with gzip.open(cnv_file, 'rt') as file:
    for line in file:
        # Check if the line starts with exactly one '#'
        if line.startswith('#') and not line.startswith('##'):
            # Add the line to the list, stripping the newline character
            header_names = line.strip().split('\t')

# Process list to keep only the first part before an underscore
header_names = [item.split('_')[0] for item in header_names]

# Find the second instance of items starting with '#' and modify
hash_count = 0  # To count occurrences of items starting with '#'
item_count = 0

# Find indices of items starting with '#'
indices = [index for index, item in enumerate(header_names) if item.startswith('#')]
# Get the index of the second item that starts with '#', if it exists
second_hash_index = indices[1] if len(indices) >= 2 else None

# Populate sample lists and make header names unique so read in is not problematic
for i, item in enumerate(header_names):
    if i > 8 and i < second_hash_index:
        samples_cases.append(header_names[i])
    elif i >=second_hash_index and i <= second_hash_index +9:
            header_names[i] += '_2'  # Append '_2'
    elif i > second_hash_index +9 and i < (len(header_names)-7):
        samples_control.append(header_names[i])

# Read df
df = pd.read_csv(cnv_file, comment='#', sep='\t', header=None, names=header_names)


# 
df[samples_cases] = df[samples_cases].applymap(adjust_entry)
# Non-numeric entries are replaced by NaN
for col in samples_cases:
    df[col] = pd.to_numeric(df[col], errors='coerce').astype('Int64')
    
df[samples_control] = df[samples_control].applymap(adjust_entry)
# Non-numeric entries are replaced by NaN
for col in samples_control:
    df[col] = pd.to_numeric(df[col], errors='coerce').astype('Int64')




# Drop GC biased samples
with open(args.samples_to_exclude, 'r') as file:
    critical_samples = [line.strip() for line in file]

columns_to_drop = [col for col in critical_samples if col in df.columns]

# Drop these columns from df_case
df.drop(columns=columns_to_drop, inplace=True)

# Reduce samples_cases by the dropped columns
samples_cases = [item for item in samples_cases if item not in columns_to_drop]




# Drop variants with at least 10% missing GTs (now considering NaN)

# Step 1: Count the number of NaN values per row
nan_counts = df[samples_cases + samples_control].isna().sum(axis=1)

# Step 2: Count the total number of values per row (ignoring NaN)
total_counts = df[samples_cases + samples_control].shape[1]  # Total number of columns in cases + controls

# Step 3: Calculate the percentage of NaN values per row
nan_percentage = nan_counts / total_counts

# Step 4: Identify rows where the percentage of NaN values is greater than 10%
rows_to_drop = nan_percentage > 0.10

# Step 5: Drop these rows from 'df'
df_cleaned = df[~rows_to_drop].reset_index(drop=True)

# Optionally, update 'df' to 'df_cleaned'
df = df_cleaned






df['lof.oe'] = df['lof.oe'].apply(convert_lofoe)
for col in ['lof.pLI', 'lof.z']:
    df[col] = df[col].apply(convert_lofpliz)





#Drop unneeded columns. Groupby all columns except the additional gene information (the original CNV entry is the same, but intersected with multiple genes) and aggregate the gene and lof values. 
# For the lof values, only get the highest / lowest
# Drop coordinates of genes.bed, since they are not longer necessary
df.drop(columns=['chr','start','end'], inplace=True)

# Aggregate different gene and corresponding lof entries with only one corresponding sample entry into one
grouping_columns = df.columns.difference(['gene', 'lof.oe', 'lof.pLI', 'lof.z']).tolist()



# Set up aggregation dictionary with specific instructions for each column
agg_dict = {
    'gene': custom_agg_gene,  # Assuming custom_agg_gene is defined elsewhere to handle 'gene' column
    'lof.oe': lambda x: custom_agg_lof(x, high=False),  # Looking for the lowest value
    'lof.pLI': lambda x: custom_agg_lof(x, high=True),  # Looking for the highest value
    'lof.z': lambda x: custom_agg_lof(x, high=True)  # Looking for the highest value
}

# Aggregate rows, extracting the specified extreme value for each column
df = df.groupby(grouping_columns).agg(agg_dict).reset_index()




# Drop rows without variability (all same GT or missing GT)
indices_to_drop = []

# Iterate over each row in the DataFrame by index and row
for index, row in df.iterrows():
    # Extract values from the subset of columns for the current row
    subset_values = row[samples_cases]
    
    # Check for unique values in the subset
    unique_values = subset_values.dropna().unique()
    
    # Check if there's missing values and one unique GT
    if len(unique_values) == 2 and -1 in unique_values:
        indices_to_drop.append(index)
    elif len(unique_values) == 1:
        indices_to_drop.append(index)


# Drop the selected rows and rows with no variability and a CN of 1.0 for all samples
indices_to_remove = list(set(indices_to_drop))
df = df.drop(indices_to_remove)




# Dictionary to store your results
genders = {}
for root_dir in root_dirs:
    # Iterate through all subdirectories in the root directory
    for sub_dir in [d for d in root_dir.iterdir() if d.is_dir()]:
        # Define paths to your specific files within each subdirectory
        file1_path = sub_dir / 'sample_name.txt'  # Adjust the filename as necessary
        file2_path = sub_dir / 'contig_ploidy.tsv'  # Adjust the filename as necessary

        # Read the entire content of the first file
        if file1_path.exists():
            with open(file1_path, 'r') as file1:
                file1_content = file1.read().strip().split('_')[0]
        
        # Initialize a variable to store the gender value
        gender = None

        # Process the second file (TSV) to find the row with 'chrX' and determine the gender
        if file2_path.exists():
            with open(file2_path, 'r') as file2:
                tsv_reader = csv.reader(file2, delimiter='\t')
                for row in tsv_reader:
                    if row[0] == 'chrX':
                        if row[1] == '2':
                            gender = 'female'
                        elif row[1] == '1':
                            gender = 'male'
                        break  # Stop processing once the relevant row is found

        # If both the content and gender were successfully determined, add them to the results dictionary
        if file1_content and gender:
            genders[file1_content] = gender


#Normalize all CNVs (divide by reference copy number --> ratio of observed/expected)
# Select columns
cols_to_transform = samples_cases + samples_control
# For rows not containing 'chrX' or 'chrY' in the first column, divide by 2
mask_not_chrXY = ~df['#CHROM'].isin(['chrX', 'chrY'])
df[cols_to_transform] = df[cols_to_transform].astype(float)
df.loc[mask_not_chrXY, cols_to_transform] /= 2



df_y = df[df['#CHROM']=='chrY']
df = df[df['#CHROM']!='chrY']


# For rows with 'chrX' or 'chrY', apply gender-based rules
for col in cols_to_transform:
    # Identify rows with 'chrX' or 'chrY'
    mask_chrX = df['#CHROM'].isin(['chrX'])
    #mask_chrY = df_y.iloc[:, 0] == 'chrY'
    
    # Apply gender-based division for 'chrX'; delete cols from chry df if female
    if genders.get(col) == 'female':
        df.loc[mask_chrX, col] /= 2
        df_y.drop(columns=col, inplace=True)
    #NO NEED to execute this, because it doesn't change anything
    #elif genders.get(col) == 'male':
    #    df.loc[mask_chrX, col] /= 1  # This line is optional as dividing by 1 leaves the value unchanged
    #elif genders.get(col) == 'male':
    #    df_y.loc[mask_chrY, col] /= 1  # This line is optional as dividing by 1 leaves the value unchanged





fam_df = pd.read_csv(family_file_cases, sep='\t', names=['SampleID','FamilyID'], header=None)
fam_lookup = dict(zip(fam_df['SampleID'], fam_df['FamilyID']))




# Calculate p_values for min, max and sum of STRs
if len(df) > 0:
    p_values, p_values_adjusted = perform_statistical_testing(df, samples_cases, samples_control, fam_lookup)
    df['p_values'] = p_values
    df['p_values_adjusted'] = p_values_adjusted
    # Filter for significant positions
    df = df[df['p_values_adjusted']<0.05]
else:
    df['p_values'] = np.nan
    df['p_values_adjusted'] = np.nan
if len(df_y) > 0:
    p_values_y, p_values_adjusted_y = perform_statistical_testing(df_y, [col for col in samples_cases if col in df_y.columns], [col for col in samples_control if col in df_y.columns], fam_lookup)
    df_y['p_values'] = p_values_y
    df_y['p_values_adjusted'] = p_values_adjusted_y
    df_y = df_y[df_y['p_values_adjusted']<0.05]
else:
    df_y['p_values'] = np.nan
    df_y['p_values_adjusted'] = np.nan








#Additionally, calculate some further values for later on comparisons
df['max_cases'] = df[samples_cases].max(axis=1)
df['mean_control'] = df[samples_control].mean(axis=1)
df['max_control'] = df[samples_control].max(axis=1)
df['mean_cases'] = df[samples_cases].mean(axis=1)
df['min_cases'] = df[samples_cases].min(axis=1)
df['min_control'] = df[samples_control].min(axis=1)
df['n_non_reference'] = df[samples_cases].apply(lambda x: (x != 1.0).sum(), axis=1)

valid_cols_cases = [col for col in samples_cases if col in df_y.columns]
valid_cols_controls = [col for col in samples_control if col in df_y.columns]

df_y['max_cases'] = df_y[valid_cols_cases].max(axis=1)
df_y['mean_control'] = df_y[valid_cols_controls].mean(axis=1)
df_y['max_control'] = df_y[valid_cols_controls].max(axis=1)
df_y['mean_cases'] = df_y[valid_cols_cases].mean(axis=1)
df_y['min_control'] = df_y[valid_cols_controls].min(axis=1)
df_y['min_cases'] = df_y[valid_cols_cases].min(axis=1)
df_y['n_non_reference'] = df_y[valid_cols_cases].apply(lambda x: (x != 1.0).sum(), axis=1)

df['cPOS'] = df['#CHROM'] + '-' +  df['POS'].astype(str) + '-' + df['END'].astype(str)
#df.drop(columns=['#CHROM','POS','END'], inplace=True)

df_y['cPOS'] = df_y['#CHROM'] + '-' +  df_y['POS'].astype(str) + '-' + df_y['END'].astype(str)
#df_y.drop(columns=['#CHROM','POS','END'], inplace=True)




df = df.astype({'POS': int, 'END': 'int'})


# Annotate every row with the normalized mean COVERAGE (this are not CN calls!!!!!) --> If there are major deviations between this and the case samples, this presents further evidence for a potentially harmful variant
coverage_df = pd.read_csv(args.coverage, sep='\t', header=None, names=['chr','start','end','mean'], compression='gzip', skiprows=1)

coverage_df = coverage_df.astype({'chr': str, 'start': int, 'end': int, 'mean': int})
autosomes = [f'chr{i}' for i in range(1, 23)]
coverage_df = coverage_df[coverage_df['chr'].isin(autosomes)]
# Calculate the average coverage for normalization
avg_mean = coverage_df['mean'].mean() # this was calculated once and then not executed again




coverage_df = coverage_df.rename(columns={'chr': 'Chromosome', 'start': 'Start', 'end': 'End'})
coverage_pyranges = pr.PyRanges(coverage_df)

# Apply the function to each row of df1 and assign the result to a new column
df['gnomAD_CN'] = df.apply(process_row_gnomadCN, axis=1)

del coverage_df
del coverage_pyranges




df = df.astype({'POS': int, 'END': 'int'})

# Annotate every row with the normalized mean COVERAGE (this are not CN calls!!!!!) --> If there are major deviations between this and the case samples, this presents further evidence for a potentially harmful variant
zscore_df = pd.read_csv(args.constraint, sep='\t', compression='gzip')
zscore_df = zscore_df[['chrom','start','end','z']]

zscore_df = zscore_df.astype({'chrom': str, 'start': int, 'end': int, 'z': float})




zscore_df = zscore_df.rename(columns={'chrom': 'Chromosome', 'start': 'Start', 'end': 'End'})
zscore_pyrange = pr.PyRanges(zscore_df)
# Apply the function to each row of df1 and assign the result to a new column
df['z_score_constraint'] = df.apply(process_row_z_score, axis=1)

del zscore_df



# Sort
df = df.sort_values(by=['p_values_adjusted'], ascending=True)
df_y = df_y.sort_values(by=['p_values_adjusted'], ascending=True)

# Write chrX and chrY out. Processing done for those here (not further developed!)
df[df['#CHROM']=='chrX'][['cPOS','max_cases','max_control','min_cases','min_control','mean_cases','mean_control','p_values','p_values_adjusted']].to_csv(f'{folder}/cnvs_significant_chrX_gc.txt', sep='\t', index=False)
df_y[['cPOS','max_cases','max_control','min_cases','min_control','mean_cases','mean_control','p_values','p_values_adjusted']].to_csv(f'{folder}/cnvs_significant_chrY_gc.txt', sep='\t', index=False)
df[['cPOS','gene','gnomAD_CN','n_non_reference','ID','p_values','p_values_adjusted','max_cases','max_control','min_cases','min_control','mean_cases','mean_control','z_score_constraint','lof.oe','lof.pLI','lof.z']+ samples_cases].to_csv(f'{folder}/cnvs_significant_gc.txt', sep='\t', index=False)
