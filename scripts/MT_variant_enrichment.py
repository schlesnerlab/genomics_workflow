#!/usr/bin/env python3
"""
Per-variant enrichment based on family-collapsed non-reference counts.
"""

import argparse
import gzip
import re
import pandas as pd
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

# ----- constants ------------------------------------------------------------
THRESH_AF = 0.3        # alt-allele fraction ≥ THRESH_AF counts as non-reference
MISS_CODE = -1.0       # placeholder for missing entries
MISS_DROP = 0.90       # drop SNPs with >90 % missing values

# ----- helper functions -----------------------------------------------------
def adjust_entry(entry: str) -> float:
    """Convert FORMAT field to alt-allele fraction; MISS_CODE if missing."""
    fields = entry.split(':')
    if len(fields) < 2:
        return MISS_CODE
    ad = fields[1].split(',')          # ‘allelic depth’ list
    if ad[0] == '.':                   # totally missing
        return float(0) # this is important, than it does not mean missing GT, but just missing variant
    ref = float(ad[0])
    alt = sum(float(x) for x in ad[1:])
    denom = ref + alt
    return MISS_CODE if denom == 0 else alt / denom

def read_header(vcf_path: str):
    """Return full header list and sample columns (stripped of suffixes)."""
    with gzip.open(vcf_path, 'rt') as fh:
        for line in fh:
            if line.startswith('#') and not line.startswith('##'):
                cols = [c.split('_')[0] for c in line.rstrip('\n').split('\t')]
                return cols, cols[9:]
    raise RuntimeError("Header line not found in VCF")

def read_matrix(vcf_path: str, header: list) -> pd.DataFrame:
    """Load VCF body into DataFrame."""
    return pd.read_csv(
        vcf_path,
        comment='#',
        sep='\t',
        compression='gzip',
        header=None,
        names=header,
        low_memory=False
    )

def carrier_lists(df: pd.DataFrame,
                  samples: list,
                  fam_map: dict):
    """
    For each variant row return:

      carriers        list of SampleIDs with alt-fraction ≥ THRESH
      uniq_families   len(set(..)) after mapping SampleID→FamilyID
      duplicates      number of relatives removed
      total_adj       len(samples) − duplicates
    """
    lists, uniqs, dups, totals = [], [], [], []

    for _, row in df.iterrows():
        carr = [s for s in samples if row[s] >= THRESH_AF]
        fams = {fam_map.get(s, s) for s in carr}
        lists.append(carr)
        uniqs.append(len(fams))
        dups.append(len(carr) - len(fams))
        totals.append(len(samples) - dups[-1])

    return (
        pd.Series(lists),
        pd.Series(uniqs, dtype='int'),
        pd.Series(dups, dtype='int'),
        pd.Series(totals, dtype='int')
    )

# ----- main -----------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(
        description="Family-collapsed Fisher test on mitochondrial SNPs"
    )
    ap.add_argument('--cases',      required=True, help='Gzipped multi-sample VCF (cases)')
    ap.add_argument('--controls',   required=True, help='Gzipped multi-sample VCF (controls)')
    ap.add_argument('--family_file', required=True,
                    help='Two-column TSV: SampleID<TAB>FamilyID')
    ap.add_argument('--output',     required=True, help='CSV result file')
    ap.add_argument('--samples_to_exclude', default=None,
                    help='Optional text file with one sample ID per line; these samples are '
                         'removed from cases and controls before testing')
    args = ap.parse_args()

    excluded_samples = set()
    if args.samples_to_exclude:
        with open(args.samples_to_exclude) as fh:
            # sample names are compared without the "_<suffix>" of VCF sample names (see read_header)
            excluded_samples = {line.strip().split('_')[0] for line in fh if line.strip()}

    # --- family map ---------------------------------------------------------
    fam_df = pd.read_csv(args.family_file, sep='\t',
                         names=['SampleID', 'FamilyID'], header=None)
    fam_map = fam_df.set_index('SampleID')['FamilyID'].to_dict()

    # --- load cases ---------------------------------------------------------
    hdr_cases, samp_cases = read_header(args.cases)
    cases = read_matrix(args.cases, hdr_cases)
    for col in samp_cases:
        cases[col] = cases[col].map(adjust_entry)

    # Drop excluded samples from the cases
    samp_cases = [s for s in samp_cases if s not in excluded_samples]
    cases = cases.drop(columns=[s for s in cases.columns if s not in samp_cases and s not in hdr_cases[:9]])

    # --- load controls ------------------------------------------------------
    hdr_ctrls, samp_ctrls = read_header(args.controls)
    controls = read_matrix(args.controls, hdr_ctrls)

    for col in samp_ctrls:
        controls[col] = controls[col].map(adjust_entry)

    # Drop excluded samples from the controls
    samp_ctrls = [s for s in samp_ctrls if s not in excluded_samples]
    controls = controls.drop(columns=[s for s in controls.columns if s not in samp_ctrls and s not in hdr_ctrls[:9]])

    
    # --- drop highly missing variants --------------------------------------
    keep_cases   = (cases[samp_cases] != MISS_CODE).mean(axis=1) >= (1 - MISS_DROP)
    keep_ctrls   = (controls[samp_ctrls] != MISS_CODE).mean(axis=1) >= (1 - MISS_DROP)
    cases        = cases[keep_cases].reset_index(drop=True)
    controls     = controls[keep_ctrls].reset_index(drop=True)
    
     # per-variant carrier info ----------------------------------------------
    (case_list,
     case_aff,
     case_dup,
     case_tot) = carrier_lists(cases,   samp_cases, fam_map)

    (ctrl_list,
     ctrl_aff,
     ctrl_dup,
     ctrl_tot) = carrier_lists(controls, samp_ctrls, fam_map)

    var_case = pd.DataFrame({
        'ID'               : cases['ID'],
        'case_samples'     : case_list.apply(';'.join),
        'n_aff_case'       : case_aff,
        'total_case'       : case_tot
    })

    var_ctrl = pd.DataFrame({
        'ID'               : controls['ID'],
        'ctrl_samples'     : ctrl_list.apply(';'.join),
        'n_aff_ctrl'       : ctrl_aff,
        'total_ctrl'       : ctrl_tot
    })


    # merge cohorts ----------------------------------------------------------
    merged = pd.merge(var_case, var_ctrl, on='ID', how='outer')

    # fill missing with zeros / base totals
    merged[['n_aff_case', 'n_aff_ctrl']] = merged[['n_aff_case',
                                                   'n_aff_ctrl']].fillna(0).astype(int)
    merged['case_samples'] = merged['case_samples'].fillna('')
    merged['ctrl_samples'] = merged['ctrl_samples'].fillna('')
    merged['total_case']   = merged['total_case'].fillna(len(samp_cases)).astype(int)
    merged['total_ctrl']   = merged['total_ctrl'].fillna(len(samp_ctrls)).astype(int)

    # Fisher exact per variant ----------------------------------------------
    p_vals = []
    for _, r in merged.iterrows():
        a = r['n_aff_case']
        c = r['n_aff_ctrl']
        b = r['total_case']  - a
        d = r['total_ctrl']  - c
        _, p = fisher_exact([[a, b], [c, d]])
        p_vals.append(p)
    merged['p_value'] = p_vals
    merged['p_adj']   = multipletests(merged['p_value'], method='fdr_bh')[1]

    # tidy output -----------------------------------------------------------
    # --- tidy & save --------------------------------------------------------
    merged = merged.sort_values('p_value', ascending=True)

    merged.to_csv(args.output, sep='\t', index=False)

if __name__ == '__main__':
    main()
