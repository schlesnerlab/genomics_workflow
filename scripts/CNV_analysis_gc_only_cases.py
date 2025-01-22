import gzip
import pandas as pd
import numpy as np
from pathlib import Path
import argparse
import pyranges as pr
from scipy.stats import fisher_exact
import subprocess
import glob
import os
import csv


parser = argparse.ArgumentParser(description='Preprocess CNV file for further analysis')
parser.add_argument('--folder', type=str, help='Folder where the CNV file is located')
parser.add_argument('--disease', type=str, help='Disease to be analyzed')

args = parser.parse_args()
folder = args.folder
disease = args.disease

pLI_treshold = 0.9
lof_z_score_threshold = 3
constraint_z_score_threshold = 3 #(top 10%)
n_non_reference_min = 5 if 'fALS' in folder else 3


cnv_file = f"{folder}/cnv_only_cases_PAR_genes.bed.gz"
root_dirs = [Path("/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/results_sALS_hg38/variant_calling/CNV/GATK/ploidy-calls"),Path("/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/results_fALS_hg38/variant_calling/CNV/GATK/ploidy-calls"),Path("/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/results_caucasian_reference_hg38/variant_calling/CNV/GATK/ploidy-calls"),Path("/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/results_FTD_hg38/variant_calling/CNV/GATK/ploidy-calls" )]  
# Path to the shell script
script_path = '/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/SV_analysis/get_coverage_for_position.sh'
coverage_directory = '/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/GC_bias/mosdepth_coverage/mean_coverage'
cram_directories = ['/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/results_fALS_hg38/preprocessing/recalibrated', '/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/results_FTD_hg38/preprocessing/recalibrated', '/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/results_sALS_hg38/preprocessing/recalibrated', '/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/results_caucasian_reference_hg38/preprocessing/recalibrated']


def run_script_and_get_integers(script_path, *args):
    result = subprocess.run([script_path] + list(args), stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    if result.stdout:
        mean_cov_value = np.mean(list(map(int, result.stdout.strip().split())))
        return mean_cov_value
    else:
        return None  # handle cases where the script returns no output
    
def fisher_exact_test(cases_alt_allele, cases_all_allele, gnomAD_alt_allele, gnomAD_total_allele):
    table = [
        [cases_alt_allele, cases_all_allele],
        [gnomAD_alt_allele, gnomAD_total_allele ]
    ]
    print(table)
    # Perform Fisher's Exact Test
    odds_ratio, p_value = fisher_exact(table, alternative='two-sided')

    return p_value
    

def calculate_coverage_deviations(row):
    # CASES
    samples_cases_script_fALS = []
    cov_position_cases_fALS = []
    cov_position2_cases_fALS = []


    chr = row['cPOS'].split('-')[0]
    start = row['cPOS'].split('-')[1]
    end = row['cPOS'].split('-')[2]
    second_end = int(end) + 1000
    # Give position which should really be analyzed (so the region, where a deletion / duplication / .. should be)
    position_script = str(chr+':'+str(start)+'-'+str(end))
    position_script_2 = str(chr+':'+str(end)+'-'+str(second_end))

    if disease == 'fALS':
        directory_path = "/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/results_fALS_hg38/preprocessing/recalibrated"
        dir_names = [name for name in os.listdir(directory_path) if os.path.isdir(os.path.join(directory_path, name))]
        n_fALS = 0

        for sample in dir_names:
            if sample in critical_samples:
                continue
            else:
                n_fALS += 1
                cram_path = os.path.join(directory_path, sample, sample + '.recal.cram')
                if os.path.exists(cram_path):
                    args = (position_script, cram_path)
                    future = run_script_and_get_integers(script_path, *args)
                    # Append result. If there is no cov (None), append 0.01 to avoid type error
                    if future is None:
                        future = 0.01
                        cov_position_cases_fALS.append(future)
                        # Set default value; first result already shows 0 coverage --> hom DEL
                        future_2 = 10
                        cov_position2_cases_fALS.append(future_2)
                    else:
                        cov_position_cases_fALS.append(future)
                        args = (position_script_2, cram_path)
                        future_2 = run_script_and_get_integers(script_path, *args)
                    # Append result. If there is no cov (None), append 0.1 to avoid division by zero
                        cov_position2_cases_fALS.append(future_2 if future_2 is not None else 0.1)
                    samples_cases_script_fALS.append(sample)
                

        counter_fALS = 0
        results_fALS = []
        deviating_samples_fALS = []
        for a, b, c in zip(cov_position_cases_fALS, cov_position2_cases_fALS, samples_cases_script_fALS):
            try:  # Ensure we don't divide by zero OR another error occurs
                result = a / b


                if result > 1.4 or result < 0.6:
                    counter_fALS += 1
                    results_fALS.append(result)
                    deviating_samples_fALS.append(c)
            except ZeroDivisionError:
                print(f"Skipping division by zero for index: {c}")
            except Exception as e:
                print(f"An unexpected error occurred at index {c}: {e}")

    if disease == 'sALS':
        # CASES
        samples_cases_script_sALS = []
        cov_position_cases_sALS = []
        cov_position2_cases_sALS = []

        directory_path = "/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/results_sALS_hg38/preprocessing/recalibrated"
        dir_names = [name for name in os.listdir(directory_path) if os.path.isdir(os.path.join(directory_path, name))]
        n_sALS = 0

        for sample in dir_names:
            if sample in critical_samples:
                continue
            else:
                n_sALS += 1
                cram_path = os.path.join(directory_path, sample, sample + '.recal.cram')
                if os.path.exists(cram_path):
                    args = (position_script, cram_path)
                    future = run_script_and_get_integers(script_path, *args)
                    # Append result. If there is no cov (None), append 0.01 to avoid type error
                    if future is None:
                        future = 0.01
                        cov_position_cases_sALS.append(future)
                        # Set default value; first result already shows 0 coverage --> hom DEL
                        future_2 = 10
                        cov_position2_cases_sALS.append(future_2)
                    else:
                        cov_position_cases_sALS.append(future)
                        args = (position_script_2, cram_path)
                        future_2 = run_script_and_get_integers(script_path, *args)
                    # Append result. If there is no cov (None), append 0.1 to avoid division by zero
                        cov_position2_cases_sALS.append(future_2 if future_2 is not None else 0.1)
                    samples_cases_script_sALS.append(sample)
                

        counter_sALS = 0
        results_sALS = []
        deviating_samples_sALS = []
        for a, b, c in zip(cov_position_cases_sALS, cov_position2_cases_sALS, samples_cases_script_sALS):
            try:  # Ensure we don't divide by zero OR another error occurs
                result = a / b


                if result > 1.4 or result < 0.6:
                    counter_sALS += 1
                    results_sALS.append(result)
                    deviating_samples_sALS.append(c)
            except ZeroDivisionError:
                print(f"Skipping division by zero for index: {c}")
            except Exception as e:
                print(f"An unexpected error occurred at index {c}: {e}")

    if disease == 'FTD':
        # CASES
        samples_cases_script_FTD = []
        cov_position_cases_FTD = []
        cov_position2_cases_FTD = []

        directory_path = "/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/results_FTD_hg38/preprocessing/recalibrated"
        dir_names = [name for name in os.listdir(directory_path) if os.path.isdir(os.path.join(directory_path, name))]
        n_FTD = 0

        for sample in dir_names:
            if sample in critical_samples:
                continue
            else:
                n_FTD += 1
                cram_path = os.path.join(directory_path, sample, sample + '.recal.cram')
                if os.path.exists(cram_path):
                    args = (position_script, cram_path)
                    future = run_script_and_get_integers(script_path, *args)
                    # Append result. If there is no cov (None), append 0.01 to avoid type error
                    if future is None:
                        future = 0.01
                        cov_position_cases_FTD.append(future)
                        # Set default value; first result already shows 0 coverage --> hom DEL
                        future_2 = 10
                        cov_position2_cases_FTD.append(future_2)
                    else:
                        cov_position_cases_FTD.append(future)
                        args = (position_script_2, cram_path)
                        future_2 = run_script_and_get_integers(script_path, *args)
                    # Append result. If there is no cov (None), append 0.1 to avoid division by zero
                        cov_position2_cases_FTD.append(future_2 if future_2 is not None else 0.1)
                    samples_cases_script_FTD.append(sample)
                

        counter_FTD = 0
        results_FTD = []
        deviating_samples_FTD = []
        for a, b, c in zip(cov_position_cases_FTD, cov_position2_cases_FTD, samples_cases_script_FTD):
            try:  # Ensure we don't divide by zero OR another error occurs
                result = a / b


                if result > 1.4 or result < 0.6:
                    counter_FTD += 1
                    results_FTD.append(result)
                    deviating_samples_FTD.append(c)
            except ZeroDivisionError:
                print(f"Skipping division by zero for index: {c}")
            except Exception as e:
                print(f"An unexpected error occurred at index {c}: {e}")

        
    # CONTROLS
    file_pattern = os.path.join("/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/GC_bias/mosdepth_coverage/samples/", '*.bed.gz')
    files = glob.glob(file_pattern)

    samples_controls_script = []
    cov_position_controls = []
    cov_position2_controls = []

    for path in files:
        sample = os.path.basename(path).split('.')[0]
        for dir in cram_directories:
            if sample in critical_samples:
                continue
            else:
                cram_path = os.path.join(dir, sample, sample + '.recal.cram')
                if os.path.exists(cram_path):
                    args = (position_script, cram_path)
                    future = run_script_and_get_integers(script_path, *args)
                    # Append result. If there is no cov (None), append 0.01 to avoid type error
                    if future is None:
                        future = 0.01
                        cov_position_controls.append(future)
                        # Set default value; first result already shows 0 coverage --> hom DEL
                        future_2 = 10
                        cov_position2_controls.append(future_2)
                    else:
                        cov_position_controls.append(future)
                        args = (position_script_2, cram_path)
                        future_2 = run_script_and_get_integers(script_path, *args)
                    # Append result. If there is no cov (None), append 0.1 to avoid division by zero
                        cov_position2_controls.append(future_2 if future_2 is not None else 0.1)
                    samples_controls_script.append(sample)
                
    n_control = len(samples_controls_script)
    counter1 = 0
    results1 = []
    deviating_samples_control = []
    for a, b, c in zip(cov_position_controls, cov_position2_controls, samples_controls_script):
        try:  # Ensure we don't divide by zero OR another error occurs
            result = a / b


            if result > 1.4 or result < 0.6:
                counter1 += 1
                results1.append(result)
                deviating_samples_control.append(c)
        except ZeroDivisionError:
                print(f"Skipping division by zero for index: {c}")
        except Exception as e:
            print(f"An unexpected error occurred at index {c}: {e}")

    total_allele_control = n_control * 2
    alt_allele_control_more = len([item for item in results1 if item > 1.4 and item < 2]) + 2 * len([item for item in results1 if item >= 2])
    alt_allele_control_less = len([item for item in results1 if item < 0.6 and item > 0.2]) + 2 * len([item for item in results1 if item <= 0.2])

    if disease == 'fALS':
        alt_allele_cases_more = len([item for item in results_fALS if item > 1.4 and item < 2]) + 2 * len([item for item in results_fALS if item >= 2])
        alt_allele_cases_less = len([item for item in results_fALS if item < 0.6 and item > 0.2]) + 2 * len([item for item in results_fALS if item <= 0.2])
        total_allele_cases = n_fALS * 2

        p_value_cov_increased = fisher_exact_test(alt_allele_cases_more, total_allele_cases, alt_allele_control_more, total_allele_control)
        p_value_cov_decreased = fisher_exact_test(alt_allele_cases_less, total_allele_cases, alt_allele_control_less, total_allele_control)
        list_to_return = results_fALS
        deviating_cases = deviating_samples_fALS
    elif disease == 'sALS':
        alt_allele_cases_more = len([item for item in results_sALS if item > 1.4 and item < 2]) + 2 * len([item for item in results_sALS if item >= 2])
        alt_allele_cases_less = len([item for item in results_sALS if item < 0.6 and item > 0.2]) + 2 * len([item for item in results_sALS if item <= 0.2])
        total_allele_cases = n_sALS * 2

        p_value_cov_increased = fisher_exact_test(alt_allele_cases_more, total_allele_cases, alt_allele_control_more, total_allele_control)
        p_value_cov_decreased = fisher_exact_test(alt_allele_cases_less, total_allele_cases, alt_allele_control_less, total_allele_control)
        list_to_return = results_sALS
        deviating_cases = deviating_samples_sALS
    elif disease == 'FTD':
        alt_allele_cases_more = len([item for item in results_FTD if item > 1.4 and item < 2]) + 2 * len([item for item in results_FTD if item >= 2])
        alt_allele_cases_less = len([item for item in results_FTD if item < 0.6 and item > 0.2]) + 2 * len([item for item in results_FTD if item <= 0.2])
        total_allele_cases = n_FTD * 2

        p_value_cov_increased = fisher_exact_test(alt_allele_cases_more, total_allele_cases, alt_allele_control_more, total_allele_control)
        p_value_cov_decreased = fisher_exact_test(alt_allele_cases_less, total_allele_cases, alt_allele_control_less, total_allele_control)
        list_to_return = results_FTD
        deviating_cases = deviating_samples_FTD

    return p_value_cov_increased, p_value_cov_decreased, list_to_return, results1, deviating_cases, deviating_samples_control


# %% [markdown]
# ### Starting analysis here
# Read in the with gene information enriched only cases CNV file
# 
# Shown before, that all GTs are ./. for all samples. No information to be extracted here (see appendix)

# %%


header_names = []
samples_cases = []

# Open the file and read line by line
with gzip.open(cnv_file, 'rt') as file:
    for line in file:
        # Check if the line starts with exactly one '#'
        if line.startswith('#') and not line.startswith('##'):
            # Add the line to the list, stripping the newline character
            header_names = line.strip().split('\t')

# Process list to keep only the first part before an underscore
header_names = [item.split('_')[0] for item in header_names]

for i, item in enumerate(header_names):
    if i > 9 and i < (len(header_names)-7):
        samples_cases.append(header_names[i])

# Read df
df = pd.read_csv(cnv_file, comment='#', sep='\t', header=None, names=header_names, compression='gzip')

# Define a function to adjust the entries according to the specified rules
def adjust_entry(entry):
    # Extract the part before the first ':'
    if entry != '.':
        return(entry.split(':')[1])
    else:
        return('.')
# 
df[samples_cases] = df[samples_cases].applymap(adjust_entry)
# Non-numeric entries are replaced by NaN
for col in samples_cases:
    df[col] = pd.to_numeric(df[col], errors='coerce').astype('Int64')





# Drop GC biased samples
with open('/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/gc_critical_samples.txt', 'r') as file:
    critical_samples = [line.strip() for line in file]

columns_to_drop = [col for col in critical_samples if col in df.columns]

# Drop these columns from df_case
df.drop(columns=columns_to_drop, inplace=True)

# Reduce samples_cases by the dropped columns
samples_cases = [item for item in samples_cases if item not in columns_to_drop]




# Drop variants with at least 10% missing GTs (now considering NaN)

# Step 1: Count the number of NaN values per row
nan_counts = df[samples_cases].isna().sum(axis=1)

# Step 2: Count the total number of values per row (ignoring NaN)
total_counts = df[samples_cases].shape[1]  # Total number of columns in cases + controls

# Step 3: Calculate the percentage of NaN values per row
nan_percentage = nan_counts / total_counts

# Step 4: Identify rows where the percentage of NaN values is greater than 10%
rows_to_drop = nan_percentage > 0.10

# Step 5: Drop these rows from 'df'
df_cleaned = df[~rows_to_drop].reset_index(drop=True)

# Optionally, update 'df' to 'df_cleaned'
df = df_cleaned






# %% [markdown]
# If multiple or no lof values are present, those entries have to be preprocessed.

# %%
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


df['lof.oe'] = df['lof.oe'].apply(convert_lofoe)
for col in ['lof.pLI', 'lof.z']:
    df[col] = df[col].apply(convert_lofpliz)

# %% [markdown]
# Drop unneeded columns. Groupby all columns except the additional gene information (the original CNV entry is the same, but intersected with multiple genes) and aggregate the gene and lof values. For the lof values, only get the highest / lowest

# %%
# Drop coordinates of genes.bed, since they are not longer necessary
df.drop(columns=['chr','start','end'], inplace=True)

# Aggregate different gene and corresponding lof entries with only one corresponding sample entry into one
grouping_columns = df.columns.difference(['gene', 'lof.oe', 'lof.pLI', 'lof.z']).tolist()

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

# Set up aggregation dictionary with specific instructions for each column
agg_dict = {
    'gene': custom_agg_gene,  # Assuming custom_agg_gene is defined elsewhere to handle 'gene' column
    'lof.oe': lambda x: custom_agg_lof(x, high=False),  # Looking for the lowest value
    'lof.pLI': lambda x: custom_agg_lof(x, high=True),  # Looking for the highest value
    'lof.z': lambda x: custom_agg_lof(x, high=True)  # Looking for the highest value
}

# Aggregate rows, extracting the specified extreme value for each column
df = df.groupby(grouping_columns).agg(agg_dict).reset_index()

# %% [markdown]
# Drop gc biased samples

# %%
# Substitute all [.] with [] in gene column
df['gene'] = df['gene'].apply(lambda x: [] if x == ['.'] else x)

# %%
# Extract chrY as special column. Drop from original df
df_y = df[df['#CHROM']=='chrY']
df = df[df['#CHROM']!='chrY']

# %% [markdown]
# Drop rows without variability

# %%
# Drop all rows without variability (all samples have the same GT or missing GT)
# Initialize list to collect indices of rows meeting the criteria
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

##### Results of closer evaluation of selected_df of fALS cases:
#Looks like all postitions, which are affected by a heterozygous / homozygous deletion in all cases, aren't covered by all samples in gnomAD (~max 50% of samples with coverage of 20 or higher). 
# This is why those positions will be disregarded.

# %%
# Drop all rows without variability (all samples have the same GT or missing GT)
# Initialize list to collect indices of rows meeting the criteria
indices_to_drop = []
valid_cols_cases = [col for col in samples_cases if col in df_y.columns]

# Iterate over each row in the DataFrame by index and row
for index, row in df_y.iterrows():
    # Extract values from the subset of columns for the current row
    subset_values = row[valid_cols_cases]
    
    # Check for unique values in the subset
    unique_values = subset_values.dropna().unique()
    
    # Check if there's missing values and one unique GT
    if len(unique_values) == 2 and -1 in unique_values:
        indices_to_drop.append(index)
    elif len(unique_values) == 1:
        indices_to_drop.append(index)

# Drop the selected rows and rows with no variability and a CN of 1.0 for all samples
indices_to_remove = list(set(indices_to_drop))
df_y = df_y.drop(indices_to_remove)



# %% [markdown]
# ##### Results of closer evaluation of selected_df of fALS cases:
# Looks like all postitions, which are affected by a heterozygous / homozygous deletion in all cases, aren't covered by all samples in gnomAD (~max 50% of samples with coverage of 20 or higher). This is why those positions will be disregarded.

# %% [markdown]
# Sort columns back to the original order

# %%
# Separate columns into those that are in the order_list and those that are not
columns_in_list = [col for col in header_names if col in df.columns]
columns_not_in_list = [col for col in df.columns if col not in header_names]

# Combine the lists, with columns not in order_list at the end
sorted_columns = columns_in_list + columns_not_in_list

# Reorder the DataFrame columns
df = df[sorted_columns]

# Separate columns into those that are in the order_list and those that are not
columns_in_list = [col for col in header_names if col in df_y.columns]
columns_not_in_list = [col for col in df_y.columns if col not in header_names]

# Combine the lists, with columns not in order_list at the end
sorted_columns = columns_in_list + columns_not_in_list

# Reorder the DataFrame columns
df_y = df_y[sorted_columns]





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
genders['NA20821'] = 'female' #somehow this wasn't processed to output a sex file


#Normalize all CNVs (divide by reference copy number --> ratio of observed/expected)
# Select columns
cols_to_transform = samples_cases
# For rows not containing 'chrX' or 'chrY' in the first column, divide by 2
mask_not_chrXY = ~df['#CHROM'].isin(['chrX', 'chrY'])
df[cols_to_transform] = df[cols_to_transform].astype(int)
df.loc[mask_not_chrXY, cols_to_transform] /= 2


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




df_y = df[df['#CHROM']=='chrY']
df = df[df['#CHROM']!='chrY']














# %% [markdown]
# Get some stats

# %%
#Additionally, calculate some further values for later on comparisons
df['max_cases'] = df[samples_cases].max(axis=1)
df['mean_cases'] = df[samples_cases].mean(axis=1)
df['min_cases'] = df[samples_cases].min(axis=1)
df['n_non_reference'] = df[samples_cases].apply(lambda x: (x != 1.0).sum(), axis=1)


valid_cols_cases = [col for col in samples_cases if col in df_y.columns]

df_y['max_cases'] = df_y[valid_cols_cases].max(axis=1)
df_y['mean_cases'] = df_y[valid_cols_cases].mean(axis=1)
df_y['min_cases'] = df_y[valid_cols_cases].min(axis=1)
df_y['n_non_reference'] = df_y[valid_cols_cases].apply(lambda x: (x != 1.0).sum(), axis=1)


df['cPOS'] = df['#CHROM'] + '-' +  df['POS'].astype(str) + '-' + df['END'].astype(str)
#df.drop(columns=['#CHROM','POS','END'], inplace=True)

df_y['cPOS'] = df_y['#CHROM'] + '-' +  df_y['POS'].astype(str) + '-' + df_y['END'].astype(str)
#df_y.drop(columns=['#CHROM','POS','END'], inplace=True)

# Bring df back in right order
df = df.sort_values(by=['#CHROM','POS','END'])

# %% [markdown]
# ### Get gnomAD_coverage --> approximation, if regions are well covered or not
# 
# not available for chrX and chrY!!

# %%
# Alter dtypes of columns POS and END
df = df.astype({'POS': int, 'END': 'int'})

# Annotate every row with the normalized mean COVERAGE (this are not CN calls!!!!!) --> If there are major deviations between this and the case samples, this presents further evidence for a potentially harmful variant
coverage_df = pd.read_csv("/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/CNV_analysis/coverage_genome_adapted_100bp.bed.gz", sep='\t', header=None, names=['chr','start','end','mean'], compression='gzip', skiprows=1)

coverage_df = coverage_df.astype({'chr': str, 'start': int, 'end': int, 'mean': int})
autosomes = [f'chr{i}' for i in range(1, 23)]
coverage_df = coverage_df[coverage_df['chr'].isin(autosomes)]
# Calculate the average coverage for normalization
avg_mean = coverage_df['mean'].mean() # this was calculated once and then not executed again

# Function to process each row of df to add gnomAD_CN
def process_row(row):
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


coverage_df = coverage_df.rename(columns={'chr': 'Chromosome', 'start': 'Start', 'end': 'End'})
coverage_pyranges = pr.PyRanges(coverage_df)

# Apply the function to each row of df1 and assign the result to a new column
df['gnomAD_CN'] = df.apply(process_row, axis=1)

del coverage_df
del coverage_pyranges


# %% [markdown]
# ### Get gnomAD_constraint z-score --> measure for how conserved regions are
# 
# not available for genes on chrX and chrY!!

# %%
# Alter dtypes of columns POS and END
df = df.astype({'POS': int, 'END': 'int'})

# Annotate every row with the normalized mean COVERAGE (this are not CN calls!!!!!) --> If there are major deviations between this and the case samples, this presents further evidence for a potentially harmful variant
zscore_df = pd.read_csv("/hpc/gpfs2/home/u/frajonas/references_hg38/constraint_z_genome_1kb.qc.download.txt.gz", sep='\t', compression='gzip')
zscore_df = zscore_df[['chrom','start','end','z']]

zscore_df = zscore_df.astype({'chrom': str, 'start': int, 'end': int, 'z': float})

# Function to process each row of df to add gnomAD_CN
def process_row(row):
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


zscore_df = zscore_df.rename(columns={'chrom': 'Chromosome', 'start': 'Start', 'end': 'End'})
zscore_pyrange = pr.PyRanges(zscore_df)
# Apply the function to each row of df1 and assign the result to a new column
df['z_score_constraint'] = df.apply(process_row, axis=1)

del zscore_df

# %%
df_y.to_csv(f'{folder}/save_intermediate_results_df_y.tsv', sep='\t', index=False, header=True)
df.to_csv(f'{folder}/save_intermediate_results_df.tsv', sep='\t', index=False, header=True)

# %% [markdown]
# ## Preprocessing part done. df written to file. For further analysis, read in here





# READ IN
df = pd.read_csv(f'{folder}/save_intermediate_results_df.tsv', sep='\t')
df_y = pd.read_csv(f'{folder}/save_intermediate_results_df_y.tsv', sep='\t')


cnv_file = f"{folder}/cnv_only_cases_PAR_genes.bed.gz"
root_dirs = [Path("/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/results_sALS_hg38/variant_calling/CNV/GATK/ploidy-calls"),Path("/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/results_fALS_hg38/variant_calling/CNV/GATK/ploidy-calls"),Path("/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/results_caucasian_reference_hg38/variant_calling/CNV/GATK/ploidy-calls"),Path("/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/results_FTD_hg38/variant_calling/CNV/GATK/ploidy-calls" )]  

header_names = []
samples_cases = []

# Open the file and read line by line
with gzip.open(cnv_file, 'rt') as file:
    for line in file:
        # Check if the line starts with exactly one '#'
        if line.startswith('#') and not line.startswith('##'):
            # Add the line to the list, stripping the newline character
            header_names = line.strip().split('\t')

# Process list to keep only the first part before an underscore
header_names = [item.split('_')[0] for item in header_names]

for i, item in enumerate(header_names):
    if i > 9 and i < (len(header_names)-7):
        samples_cases.append(header_names[i])

with open('/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/gc_critical_samples.txt', 'r') as file:
    critical_samples = [line.strip() for line in file]

columns_to_drop = [col for col in critical_samples if col in df.columns]
columns_to_drop_y = [col for col in critical_samples if col in df_y.columns]

# get genes to list of strings
df['gene'] = df['gene'].apply(lambda x: x.replace('[','').replace(']','').replace(' ','').replace('\'','').split(','))
df_y['gene'] = df_y['gene'].apply(lambda x: x.replace('[','').replace(']','').replace(' ','').replace('\'','').split(','))

# Drop these columns from df_case
df.drop(columns=columns_to_drop, inplace=True)
df_y.drop(columns=columns_to_drop_y, inplace=True)

# Reduce samples_cases by the dropped columns
samples_cases = [item for item in samples_cases if item not in columns_to_drop]


X = df[df['#CHROM']=='chrX']
Y = df_y[df_y['#CHROM']=='chrY']
try:
    # Drop gnomAD_CN column from X and Y; mean coverage was calculated for autosomes
    X.drop(columns=['gnomAD_CN'], inplace=True)
    Y.drop(columns=['gnomAD_CN'], inplace=True)
except:
    pass


# Prefilter for variants with coverage deviation between 90 and 110% in comparison to gnomAD cohort. Not for chrX / chrY

# Filter for gnomAD_CN values between 0.9 and 1.1 --> we want a normal coverage in CNV region in gnomAD dataset! Otherwise this indicates instable regions / regions with poor mappability
df = df[((df['gnomAD_CN']>0.9)&(df['gnomAD_CN']<1.1))&(df['#CHROM']!='chrX')]

# Get True values, if gene list is empty!
def is_list_only_empty_strings(lst):
    if not lst:
        return True  # Consider empty list as containing only empty strings
    for element in lst:
        # Skip None values or other types if necessary
        if element is None or not isinstance(element, str):
            continue
        if element != '':
            return False
    return True

# Split into df with and without gene intersection
df_gene = df[~df['gene'].apply(is_list_only_empty_strings)]
df_no_gene = df[df['gene'].apply(is_list_only_empty_strings)]

# On X and Y, only variants with gene intersection are looked at
X = X[~X['gene'].apply(is_list_only_empty_strings)]
Y = Y[~Y['gene'].apply(is_list_only_empty_strings)]



'''
### Analysis 1: Analysis of positions intersecting a gene 

#One very important variable to be considered beforehand is in execute_CNV_analysis.sh, bp_around_genes. This is the amount of bp, which are additionally used for the intersection from the start and the end of genes. VERY important, since this has a direct impact on which lof values are listed in the single entries.

df_gene['p_value_cov_increased'], df_gene['p_value_cov_decreased'], df_gene['cov_results_cases'], df_gene['cov_results_control'], df_gene['deviating_cases'], df_gene['deviating_controls'] = zip(*df_gene.apply(calculate_coverage_deviations, axis=1))
# Subselection of the df"

## Before, filtering was also done for z_score_constraint>3 and gnomAD threshold with 1.05 instead of 1.07 and 0.05 instead of 0.03
samples_cases = [item for item in samples_cases if item in df_gene.columns]

condition1 = (df_gene['FILTER'] == 'PASS') & (df_gene['n_non_reference'] >= n_non_reference_min)

condition2 = (
    ((df_gene['lof.pLI'] >= pLI_treshold) | (df_gene['lof.z'] >= lof_z_score_threshold)) &
    (df_gene['z_score_constraint'] >= constraint_z_score_threshold)
)

condition3 = (df_gene['p_value_cov_increased'] < 0.1) | (df_gene['p_value_cov_decreased'] < 0.1)

df_filtered = df_gene[condition1 & (condition2 | condition3)]


def get_affected_samples(row, columns_to_select):
    selected_columns = row.loc[columns_to_select][(row[columns_to_select] != 0) & (row[columns_to_select] != -1)]
    return selected_columns.index.to_list()

df_filtered['affected_samples'] = df_filtered.apply(lambda row: get_affected_samples(row, samples_cases), axis=1)

df_filtered.to_csv(f'{folder}/results_only_cases_A1_gene.tsv', sep='\t', index=False)
'''




### Analysis 2: Analysis of positions on chrX intersecting a gene 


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
genders['NA20821'] = 'female' #somehow this wasn't processed to output a sex file


#Normalize all CNVs (divide by reference copy number --> ratio of observed/expected)

# Select columns
cols_to_transform = [item for item in samples_cases if item in X.columns]
# For rows not containing 'chrX' or 'chrY' in the first column, divide by 2
X = X.drop(columns=['lof.oe','lof.pLI','lof.z','z_score_constraint'])

# For rows with 'chrX' or 'chrY', apply gender-based rules
for col in cols_to_transform:
    # Identify rows with 'chrX' or 'chrY'
    mask_chrX = X['#CHROM'].isin(['chrX'])
    #mask_chrY = df_y.iloc[:, 0] == 'chrY'
    
    # Apply gender-based division for 'chrX'; delete cols from chry df if female
    if genders.get(col) == 'female':
        try:
            Y.drop(columns=col, inplace=True)
        except:
            pass


X['p_value_cov_increased'], X['p_value_cov_decreased'], X['cov_results_cases'], X['cov_results_control'], X['deviating_cases'], X['deviating_controls'] = zip(*X.apply(calculate_coverage_deviations, axis=1))

samples_cases_1 = [item for item in samples_cases if item in X.columns]

df_filtered = X[(((X['FILTER'] == 'PASS')) & (X['n_non_reference']>=n_non_reference_min)) &
                ((X['p_value_cov_increased']<0.05)|(X['p_value_cov_decreased']<0.05))]


df_filtered['affected_samples'] = df_filtered.apply(lambda row: get_affected_samples(row, samples_cases_1), axis=1)

df_filtered.to_csv(f'{folder}/results_only_cases_A2_chrX_gene.tsv', sep='\t', index=False)





### Analysis 3: chrY
# Filter for minimum number of affected samples and a gene intersection
df_filtered = Y[(X['FILTER'] == 'PASS') & (X['n_non_reference']>=n_non_reference_min)]
Y.to_csv(f'{folder}/results_only_cases_A3_chrY_gene.tsv', sep='\t', index=False)




### Analysis 4: Analysis of positions not intersecting a gene


# Subselection of the df"
## Before, filtering was also done for z_score_constraint>3 and gnomAD threshold with 1.05 instead of 1.07 and 0.05 instead of 0.03
samples_cases = [item for item in samples_cases if item in df_no_gene.columns]

df_filtered = df_no_gene[(((df_no_gene['FILTER'] == 'PASS')) & (df_no_gene['n_non_reference']>=n_non_reference_min)) &
                      ((df_gene['p_value_cov_increased']<0.05)|(df_gene['p_value_cov_decreased']<0.05))]

df_filtered['affected_samples'] = df_filtered.apply(lambda row: get_affected_samples(row, samples_cases), axis=1)

df_filtered.to_csv(f'{folder}/results_only_cases_A4_no_gene.tsv', sep='\t', index=False)
