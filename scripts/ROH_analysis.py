import pandas as pd
import argparse
import numpy as np
from fisher import pvalue_npy
from statsmodels.stats.multitest import multipletests
from collections import Counter

# /hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/git_schlesnerlab/complete_workflow_publish/scripts/ROH_analysis.py --input /hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/ROH/fALS/roh.hom.summary --family /hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/family_ids_fALS.txt --len_cases 150 --len_controls 192 --roh_hom /hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/ROH/fALS.roh.hom --output /hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/ROH/fALS/ROH_analysis_results.txt

parser = argparse.ArgumentParser(description='ROH analysis script')
parser.add_argument('--input', type=str, help='Fitlered roh.hom.summary file from Plink with at least one of AFF or UNAFF > 0')
parser.add_argument('--roh_hom', type=str, help='Individual ROH data')
parser.add_argument('--family', type=str, help='Family IDs for affected individuals')
parser.add_argument('--len_cases', type=int, help='Number of affected individuals')
parser.add_argument('--len_controls', type=int, help='Number of unaffected individuals')
parser.add_argument('--output', type=str, help='Output file for results')

args = parser.parse_args()




df = pd.read_csv(args.input, delim_whitespace=True, header=0)#, compression="gzip")
n_aff = args.len_cases
n_unaff = args.len_controls


# Fishers exact test
##########################################
a = df["AFF"].to_numpy(np.uintp)
b = (n_aff - df["AFF"]).astype(np.uintp).to_numpy()
c = df["UNAFF"].to_numpy(np.uintp)
d = (n_unaff - df["UNAFF"]).astype(np.uintp).to_numpy()

df["p_two_sided"] = pvalue_npy(a, b, c, d)[2]
# Benjamini-Hochberg adjustment
df["p_adjusted"] = multipletests(df["p_two_sided"], method="fdr_bh")[1]
##########################################



# Get affected regions
##########################################
# ── parameters ──────────────────────────────────────────────────────────
GAP = 100000        # open a new interval if the next SNP is >100 kb away
# ─────────────────────────────────────────────────────────────────────────
# If power is so low and you want to see anything
hits = df[(df['p_adjusted'] < 0.05)&((df["AFF"]/n_aff)>(df["UNAFF"]/n_unaff))].sort_values(by="p_adjusted")
# hits = df[(df['p_two_sided'] < 0.05)&((df["AFF"]/n_aff)>(df["UNAFF"]/n_unaff))].sort_values(by="p_two_sided")
print(f"Found {len(hits)} significant SNPs")
# 2. sort by chromosome + position
hits.sort_values(["CHR", "BP"], inplace=True)

# 3. assign interval IDs
def label_intervals(sub):
    sub = sub.sort_values("BP")
    # gap >GAP → 1, else 0, then cumulative sum gives interval id
    cuts = (sub["BP"].diff().fillna(0) > GAP).cumsum()
    sub["int_id"] = cuts
    return sub

hits = hits.groupby("CHR", group_keys=False).apply(label_intervals)
print(hits.head())
# 4. summarise each interval
intervals = (
    hits.groupby(["CHR", "int_id"])
        .agg(start=("BP", "min"),
             end=("BP", "max"),
             n_snps=("BP", "size"),
             p_value=("p_adjusted", "mean"),
             n_aff=("AFF", "mean"),
             n_unaff=("UNAFF", "mean"))
        .reset_index()                 # keep CHR + int_id
        .sort_values(["CHR", "start"])
)

##########################################

roh_hom = pd.read_csv(args.roh_hom, delim_whitespace=True, header=0)
roh_hom[['CHR','POS1']] = roh_hom['SNP1'].str.split(':', expand=True)[[0,1]]
roh_hom['POS1'] = roh_hom['POS1'].astype(int)

# 2) load family mapping
fam_df = pd.read_csv(args.family, sep='\t', names=['SampleID','FamilyID'], header=None)
fam_lookup = dict(zip(fam_df['SampleID'], fam_df['FamilyID']))

# helper to map a sample to its family (unrelated → itself)
def get_family(s):
    return fam_lookup.get(s, s)

# 3) prepare new columns
intervals['affected_samples'] = None
intervals['affected_family_members'] = None

# 4) for each interval, collect samples + multi-member families
for idx, row in intervals.iterrows():
    chrom, start, end = row['CHR'], row['start'], row['end']
    # find ROH entries in this interval
    mask = (
        (roh_hom['CHR'] == str(chrom)) &
        (roh_hom['POS1'] >= start) &
        (roh_hom['POS1'] <= end)
    )
    samples = roh_hom.loc[mask, 'IID'].unique().tolist()
    intervals.at[idx, 'affected_samples'] = samples

    # map to families and count
    families = [get_family(s) for s in samples]
    fam_counts = Counter(families)
    # pick families with >1 affected member
    multi = {fam: [s for s in samples if get_family(s)==fam]
             for fam, cnt in fam_counts.items() if cnt > 1}
    intervals.at[idx, 'affected_family_members'] = multi


# Fisher adjusting for family members. Readjustment is not possible - it just is supposed to show a difference in the calculation which should be reflected in the interpretation
a = intervals["n_aff"].to_numpy(np.uintp)
b = (n_aff - intervals["n_aff"]).astype(np.uintp).to_numpy()
c = intervals["n_unaff"].to_numpy(np.uintp)
d = (n_unaff - intervals["n_unaff"]).astype(np.uintp).to_numpy()

intervals["p_value_fam_adjusted_wo_multiple_testing_correction"] = pvalue_npy(a, b, c, d)[2]

# In this analysis, affected family members are listed, but not adjusted for in the p-value calculation!!!!
intervals.to_csv(args.output, sep="\t", index=False)