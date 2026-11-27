import gzip
import pandas as pd
import numpy as np
from pathlib import Path
import argparse
from scipy.stats import fisher_exact
import subprocess
import glob
import os
from statsmodels.stats.multitest import multipletests
from collections import defaultdict




parser = argparse.ArgumentParser(description='Preprocess CNV file for further analysis')
parser.add_argument('--folder', type=str, help='Folder where the CNV file is located')
parser.add_argument('--pLI_treshold', type=float, help='Threshold for pLI values')
parser.add_argument('--lof_z_score_threshold', type=float, help='Threshold for lof_z_score values')
parser.add_argument('--constraint_z_score_threshold', type=float, help='Threshold for constraint_z_score values')
parser.add_argument('--n_non_reference_min', type=int, help='Minimum number of non-reference samples')
parser.add_argument('--case_calls', type=str, help='Case ploidy calls')
parser.add_argument('--control_calls', type=str, help='Control ploidy calls')
parser.add_argument('--case_crams', type=str, help='Case cram directories')
parser.add_argument('--control_crams', type=str, help='Control cram directories')
parser.add_argument('--cov_hom_del', type=int, help='Coverage ratio threshold for homozygous deletions')
parser.add_argument('--cov_het_del', type=int, help='Coverage ratio threshold for heterozygous deletions')
parser.add_argument('--cov_het_dup', type=int, help='Coverage ratio threshold for heterozygous duplications')
parser.add_argument('--cov_hom_dup', type=int, help='Coverage ratio threshold for homozygous duplications')
parser.add_argument('--samples_to_exclude', type=str, help='Critical samples to be excluded from the analysis')
parser.add_argument('--coverage_file', type=str, help='Coverage file for the genome')
parser.add_argument('--constraint_file', type=str, help='Constraint file for the genome')
parser.add_argument('--gnomad_lower_cov_threshold', type=float, help='Lower threshold for gnomAD coverage')
parser.add_argument('--gnomad_upper_cov_threshold', type=float, help='Upper threshold for gnomAD coverage')
parser.add_argument('--p_threshold', type=str, help='Threshold for accepting p-values')
parser.add_argument('--family_file_cases', type=str, help='Family file for cases')


args = parser.parse_args()
folder = args.folder

pLI_treshold = args.pLI_treshold
lof_z_score_threshold = args.lof_z_score_threshold
constraint_z_score_threshold = args.constraint_z_score_threshold
n_non_reference_min = args.n_non_reference_min
cov_hom_del = args.cov_hom_del
cov_het_del = args.cov_het_del
cov_het_dup = args.cov_het_dup
cov_hom_dup = args.cov_hom_dup


cnv_file = f"{folder}/sv_only_cases_PAR_genes.bed.gz"
root_dirs = [Path(args.case_calls),Path(args.control_calls)]  

# Path to the shell script
script_path = './scripts/get_coverage_for_position.sh'
cram_directories = [args.case_crams, args.control_crams]






def run_script_and_get_integers(script_path, *args):
    result = subprocess.run([script_path] + list(args), stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    if result.stdout:
        mean_cov_value = np.mean(list(map(int, result.stdout.strip().split())))
        return mean_cov_value
    else:
        return None  # handle cases where the script returns no output
    
def fisher_exact_test(cases_alt_allele, cases_all_allele,
                      controls_alt_allele, controls_all_allele):
    """
    Fisher’s exact test comparing the number of alleles flagged as coverage
    gain (or loss) in cases versus controls.

    Parameters
    ----------
    cases_alt_allele : int
        Number of flagged alleles in cases.
    cases_all_allele : int
        Total allele count in cases.
    controls_alt_allele : int
        Number of flagged alleles in controls.
    controls_all_allele : int
        Total allele count in controls.

    Returns
    -------
    float
        Two‑sided p‑value from Fisher’s exact test.
    """

    # derive counts of non-flagged alleles
    cases_ref_allele    = cases_all_allele    - cases_alt_allele
    controls_ref_allele = controls_all_allele - controls_alt_allele

    # 2×2 contingency table:          flagged             not flagged
    table = [[cases_alt_allele,    cases_ref_allele],
             [controls_alt_allele, controls_ref_allele]]

    _, p_value = fisher_exact(table, alternative="two-sided")
    return p_value
    

def calculate_coverage_deviations(row):

    # CASES
    samples_cases_script = []
    cov_position_cases = []
    cov_position2_cases = []


    chr = row['cPOS'].split('-')[0]
    start = row['cPOS'].split('-')[1]
    end = row['cPOS'].split('-')[2]
    second_end = int(end) + 1000
    # Give position which should really be analyzed (so the region, where a deletion / duplication / .. should be)
    position_script = str(chr+':'+str(start)+'-'+str(end))
    position_script_2 = str(chr+':'+str(end)+'-'+str(second_end))

    directory_path = args.case_crams
    dir_names = [name for name in os.listdir(directory_path) if os.path.isdir(os.path.join(directory_path, name))]
    n_cases = 0

    for sample in dir_names:
        if sample in critical_samples:
            continue
        else:
            n_cases += 1
            cram_path = os.path.join(directory_path, sample, sample + '.recal.cram')
            if os.path.exists(cram_path):
                args = (position_script, cram_path)
                future = run_script_and_get_integers(script_path, *args)
                # Append result. If there is no cov (None), append 0.01 to avoid type error
                if future is None:
                    future = 0.01
                    cov_position_cases.append(future)
                    # Set default value; first result already shows 0 coverage --> hom DEL
                    future_2 = 10
                    cov_position2_cases.append(future_2)
                else:
                    cov_position_cases.append(future)
                    args = (position_script_2, cram_path)
                    future_2 = run_script_and_get_integers(script_path, *args)
                # Append result. If there is no cov (None), append 0.1 to avoid division by zero
                    cov_position2_cases.append(future_2 if future_2 is not None else 0.1)
                samples_cases_script.append(sample)
            

    counter_cases = 0
    results_cases = []
    deviating_samples_cases = []
    for a, b, c in zip(cov_position_cases, cov_position2_cases, samples_cases_script):
        try:  # Ensure we don't divide by zero OR another error occurs
            result = a / b


            if result > cov_het_dup or result < cov_het_del:
                counter_cases += 1
                results_cases.append(result)
                deviating_samples_cases.append(c)
        except ZeroDivisionError:
            print(f"Skipping division by zero for index: {c}")
        except Exception as e:
            print(f"An unexpected error occurred at index {c}: {e}")

    
    # CONTROLS
    file_pattern = os.path.join(args.control_crams, '*/*.recal.cram')
    files = glob.glob(file_pattern)

    samples_controls_script = []
    cov_position_controls = []
    cov_position2_controls = []

    for path in files:
        sample = os.path.basename(path).split('.')[0]

        if sample in critical_samples:
            continue
        else:
            cram_path = path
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


            if result > cov_het_dup or result < cov_het_del:
                counter1 += 1
                results1.append(result)
                deviating_samples_control.append(c)
        except ZeroDivisionError:
                print(f"Skipping division by zero for index: {c}")
        except Exception as e:
            print(f"An unexpected error occurred at index {c}: {e}")

    total_allele_control = n_control * 2
    alt_allele_control_more = len([item for item in results1 if item > cov_het_dup and item < cov_hom_dup]) + 2 * len([item for item in results1 if item >= cov_hom_dup])
    alt_allele_control_less = len([item for item in results1 if item < cov_het_del and item > cov_hom_del]) + 2 * len([item for item in results1 if item <= cov_hom_del])





    # 2) group deviating ratios by family
    fam_to_ratios = defaultdict(list)
    fam_to_samples = defaultdict(list)


    
    def get_family(sample_id):
        """
        Map a sample to its family. 
        If missing, returns the sample_id itself (unrelated).
        """
        return fam_lookup.get(sample_id, sample_id)


    for samp, ratio in zip(deviating_samples_cases, results_cases):
        fam = get_family(samp)
        fam_to_ratios[fam].append(ratio)
        fam_to_samples[fam].append(samp)

    # 3) pick one ratio per family by priority
    def choose_ratio(vs):
        # A) extreme: <0.2 or >2
        for r in vs:
            if r < 0.2 or r > 2:
                return r
        # B) moderate: 0.2–0.6 or 1.4–2.0
        for r in vs:
            if (0.2 <= r < 0.6) or (1.4 < r <= 2):
                return r
        # C) mid: 0.6–1.4
        for r in vs:
            if 0.6 <= r <= 1.4:
                return r
        return vs[0]

    # 4) build collapsed lists (one ratio & one sample per family)
    collapsed_cases_ratios = []
    collapsed_cases_samples = []
    for fam, ratios in fam_to_ratios.items():
        chosen = choose_ratio(ratios)
        collapsed_cases_ratios.append(chosen)
        # pick a sample that had that chosen ratio
        samp = fam_to_samples[fam][ratios.index(chosen)]
        collapsed_cases_samples.append(samp)

    # --- DO NOT overwrite n_cases! use the original for allele totals ---

    # 5) recompute case allele counts using the *collapsed* ratios
    alt_allele_cases_more = (
        sum(1 for r in collapsed_cases_ratios if cov_het_dup < r < cov_hom_dup)
    + 2*sum(1 for r in collapsed_cases_ratios if r >= cov_hom_dup)
    )
    alt_allele_cases_less = (
        sum(1 for r in collapsed_cases_ratios if cov_het_del < r < cov_hom_del)
    + 2*sum(1 for r in collapsed_cases_ratios if r <= cov_hom_del)
    )
    total_allele_cases = (n_cases - (len(deviating_samples_cases) - len(collapsed_cases_samples))) * 2

    # 6) run your Fisher‐tests
    p_value_cov_increased = fisher_exact_test(
        alt_allele_cases_more, total_allele_cases,
        alt_allele_control_more, total_allele_control
    )
    p_value_cov_decreased = fisher_exact_test(
        alt_allele_cases_less, total_allele_cases,
        alt_allele_control_less, total_allele_control
    )

    # 7) return: keep original n_cases-derived logic but with collapsed lists
    return (
        p_value_cov_increased,
        p_value_cov_decreased,
        collapsed_cases_ratios,   # one ratio per family
        results1,                 # original per-control ratios
        collapsed_cases_samples,  # one sample per family
        deviating_samples_control # original list of deviating controls
    )




def adjust_bh_two_cols(
    df: pd.DataFrame,
    col_inc: str = "p_value_cov_increased",
    col_dec: str = "p_value_cov_decreased",
    suffix: str = "_bh_adj"
) -> pd.DataFrame:
    """
    Apply Benjamini–Hochberg to two p-value columns together
    and add the adjusted columns to the dataframe.
    NaNs are left untouched.
    """
    # 1. Stack the two columns into one Series
    combined = pd.concat([df[col_inc], df[col_dec]], ignore_index=True)

    # 2. Identify valid p-values (non-NaN)
    valid_mask = combined.notna()
    valid_pvals = combined[valid_mask].to_numpy()

    # 3. Run BH correction on the valid values
    _, adj_pvals, _, _ = multipletests(valid_pvals, method="fdr_bh")

    # 4. Put the adjusted numbers back, keeping NaNs where they were
    adjusted_all = np.full(len(combined), np.nan, dtype=float)
    adjusted_all[valid_mask] = adj_pvals

    # 5. Split back into the two original shapes
    n_rows = len(df)
    df[col_inc + suffix] = adjusted_all[:n_rows]
    df[col_dec + suffix] = adjusted_all[n_rows:]

    return df














# READ IN
df = pd.read_csv(f'{folder}/save_intermediate_results_df.tsv', sep='\t')
df_y = pd.read_csv(f'{folder}/save_intermediate_results_df_y.tsv', sep='\t')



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
    if i > 8 and i < (len(header_names)-7):
        samples_cases.append(header_names[i])

with open(args.samples_to_exclude, 'r') as file:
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

# On X and Y, only variants with gene intersection are looked at
X = X[~X['gene'].apply(is_list_only_empty_strings)]
Y = Y[~Y['gene'].apply(is_list_only_empty_strings)]


def get_affected_samples(row, columns_to_select):
    selected_columns = row.loc[columns_to_select][(row[columns_to_select] != 0) & (row[columns_to_select] != -1)]
    return selected_columns.index.to_list()



fam_df = pd.read_csv(args.family_file_cases, sep='\t',
                     names=['SampleID','FamilyID'], header=None)
fam_lookup = dict(zip(fam_df['SampleID'], fam_df['FamilyID']))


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


#Normalize all CNVs (divide by reference copy number --> ratio of observed/expected)

# Select columns
cols_to_transform = [item for item in samples_cases if item in X.columns]
# For rows not containing 'chrX' or 'chrY' in the first column, divide by 2
X = X.drop(columns=['lof.oe','lof.pLI','lof.z','z_score_constraint'])

# For rows with 'chrX' or 'chrY', apply gender-based rules
for col in cols_to_transform:
    # delete cols from chry df if female
    if genders.get(col) == 'female':
        try:
            Y.drop(columns=col, inplace=True)
        except:
            pass

X = X[(X['FILTER'] == 'PASS') & (X['n_non_reference']>=args.n_non_reference_min)]

X['p_value_cov_increased'], X['p_value_cov_decreased'], X['cov_results_cases'], X['cov_results_control'], X['deviating_cases'], X['deviating_controls'] = zip(*X.apply(calculate_coverage_deviations, axis=1))
X = adjust_bh_two_cols(X)

samples_cases_1 = [item for item in samples_cases if item in X.columns]

df_filtered = X[(((X['FILTER'] == 'PASS')) & (X['n_non_reference']>=args.n_non_reference_min)) &
                ((X['p_value_cov_increased_bh_adj']<args.p_threshold)|(X['p_value_cov_decreased_bh_adj']<args.p_threshold))]


df_filtered['affected_samples'] = df_filtered.apply(lambda row: get_affected_samples(row, samples_cases_1), axis=1)

df_filtered.to_csv(f'{folder}/results_only_cases_A2_chrX_gene.tsv', sep='\t', index=False)




### Analysis 3: chrY
# Filter for minimum number of affected samples and a gene intersection
df_filtered = Y[(X['FILTER'] == 'PASS') & (X['n_non_reference']>=args.n_non_reference_min)]
Y.to_csv(f'{folder}/results_only_cases_A3_chrY_gene.tsv', sep='\t', index=False)