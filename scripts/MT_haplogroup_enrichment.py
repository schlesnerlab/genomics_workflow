import pandas as pd
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests
import argparse


parser = argparse.ArgumentParser(description='MT Haplogroup Enrichment Analysis')
parser.add_argument('--cases', type=str, help='Haplogrep3 results for cases')
parser.add_argument('--controls', type=str, help='Haplogrep3 results for controls')
parser.add_argument('--family_file', type=str, help='Family file with SampleID and FamilyID')
parser.add_argument('--output', type=str, help='Output file for results')
parser.add_argument('--samples_to_exclude', type=str, default=None,
                    help='Optional text file with one sample ID per line; these samples are removed '
                         'from cases and controls before testing')

args = parser.parse_args()

# --- load haplogrep3 classify output (tab-separated, quoted fields: SampleID, Haplogroup, ...) ---
cases    = pd.read_csv(args.cases, sep='\t')
controls = pd.read_csv(args.controls, sep='\t')

# Sample names in haplogrep3 output are VCF sample names ("<id>_<id>"); compare on the part before "_"
if args.samples_to_exclude:
    with open(args.samples_to_exclude) as fh:
        excluded = {line.strip().split('_')[0] for line in fh if line.strip()}
    cases    = cases[~cases['SampleID'].astype(str).str.split('_').str[0].isin(excluded)]
    controls = controls[~controls['SampleID'].astype(str).str.split('_').str[0].isin(excluded)]
family   = pd.read_csv(args.family_file, sep='\t',
                       names=['SampleID','FamilyID'], header=None)

# 1) build sample→family lookup
fam_lookup = {}
for _, row in family.iterrows():
    sid, fam = row['SampleID'], row['FamilyID']
    fam_lookup[sid] = fam
    fam_lookup[f"{sid}_{sid}"] = fam

def annotate_families(df):
    df = df.copy()
    df['FamilyID'] = df['SampleID'].map(fam_lookup).astype(object).fillna(df['SampleID'])
    return df

cases_df = annotate_families(cases)
ctrl_df  = annotate_families(controls)

# 2) collapse to one per family×haplogroup
cases_coll = cases_df.drop_duplicates(subset=['FamilyID','Haplogroup'])[['FamilyID','Haplogroup']]
ctrl_coll  = ctrl_df .drop_duplicates(subset=['FamilyID','Haplogroup'])[['FamilyID','Haplogroup']]

# 3) counts
case_counts = cases_coll['Haplogroup'].value_counts()
ctrl_counts = ctrl_coll ['Haplogroup'].value_counts()
all_groups = sorted(set(case_counts.index) | set(ctrl_counts.index))

n_case_fams = cases_coll['FamilyID'].nunique()
n_ctrl_fams = ctrl_coll ['FamilyID'].nunique()

# 4) for listing all affected *samples* in cases
fam_to_members = cases_df.groupby('FamilyID')['SampleID'].unique().to_dict()

results = []
for g in all_groups:
    a = int(case_counts.get(g, 0))
    b = n_case_fams - a
    c = int(ctrl_counts.get(g, 0))
    d = n_ctrl_fams - c

    # list out all case SampleIDs in those families
    fams = cases_coll.loc[cases_coll['Haplogroup']==g, 'FamilyID'].unique()
    samples = sorted([s for f in fams for s in fam_to_members.get(f, [])])


    # only test if ≥3 in cases or controls
    if (a >= 3) or (c >= 3):
        odds, p = fisher_exact([[a, b], [c, d]])
    else:
        odds, p = None, None

    results.append({
        'Haplogroup':   g,
        'case_fams':    a,
        'ctrl_fams':    c,
        'oddsratio':    odds,
        'p_value':      p,
        'case_samples': samples
    })

res_df = pd.DataFrame(results)

# 5) adjust p‐values (only non‐null ones)
mask = res_df['p_value'].notnull()
if mask.any():
    p_adj = multipletests(res_df.loc[mask, 'p_value'], method='fdr_bh')[1]
    res_df.loc[mask, 'p_adj'] = p_adj
else:
    res_df['p_adj'] = None

# 6) final sort & (optionally) save
res_df = res_df.sort_values(['p_value'], na_position='last')
res_df.to_csv(args.output, sep='\t', index=False)
