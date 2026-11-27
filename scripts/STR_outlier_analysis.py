#!/usr/bin/env python3
import argparse
import os
import glob
import pandas as pd
import numpy as np
import ast
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

def get_base_name(path):
    b = os.path.basename(path)
    while '.' in b:
        b = os.path.splitext(b)[0]
    return b

def drop_pairs(cell, keep_samples):
    if not isinstance(cell, str) or not cell.strip():
        return ""
    kept = []
    for pair in cell.split(','):
        if ':' not in pair:
            continue
        k,v = pair.split(':',1)
        if k in keep_samples:
            kept.append(f"{k}:{v}")
    return ",".join(kept)

def extract_greatest_value(kv_string):
    best = None
    for kv in kv_string.split(','):
        try:
            _, val = kv.split(':')
            v = float(val)
        except:
            continue
        if best is None or v > best:
            best = v
    return best

def filter_df(df, z_score, min_aff, max_ctrl):
    c1 = df['top_case_zscore'] > z_score
    c2 = df['high_case_counts'].apply(lambda x: len(x.split(',')) > min_aff)
    c3 = df.apply(lambda r: len(r['counts'].split(',')) <= (len(r['high_case_counts'].split(',')) + max_ctrl), axis=1)
    c4 = df.apply(lambda r: extract_greatest_value(r['high_case_counts']) >= 
                 max(float(i) for i in r['counts'].split(',')), axis=1)
    return df[c1 & c2 & c3 & c4]

def related_samples_list(cell, related_set):
    out = []
    for kv in cell.split(','):
        if ':' not in kv:
            continue
        k,_ = kv.split(':',1)
        if k in related_set:
            out.append(k)
    return out

def adjust_row(row, fam_map):
    rel = row['related_samples']
    if not rel:
        return row
    # family concordance
    fam_sizes = {}
    for s in rel:
        fid = fam_map.get(s, s)
        fam_sizes[fid] = fam_sizes.get(fid, 0) + 1

    # parse counts
    sample_counts = {}
    for kv in row['high_case_counts'].split(','):
        if ':' not in kv:
            continue
        sid,val = kv.split(':',1)
        try:
            sample_counts[sid] = float(val)
        except:
            pass

    # group by family
    fam_entries = {}
    for sid,c in sample_counts.items():
        fid = fam_map.get(sid, sid)
        fam_entries.setdefault(fid, []).append((sid,c))

    new_counts = {}
    for fid, entries in fam_entries.items():
        if fam_sizes.get(fid,0) >= 2:
            sid,c = max(entries, key=lambda t: t[1])
            new_counts[sid] = c
        else:
            for sid,c in entries:
                new_counts[sid] = c

    # update metrics
    for fid,n in fam_sizes.items():
        if n >= 2:
            row['concordant_fam']     += 1
            row['affected_cases_adj'] -= (n - 1)
            row['total_samples_adj']  -= (n - 1)
        else:
            row['discordant_fam']     += 1

    row['high_case_counts'] = ",".join(f"{s}:{c}" for s,c in new_counts.items())
    return row

def extract_highest_control(row):
    all_vals = [float(x) for x in row['counts'].split(',') if x]
    high_vals = [float(x.split(':')[1]) for x in row['high_case_counts'].split(',') if ':' in x]
    others = [v for v in all_vals if v not in high_vals]
    return max(others) if others else None

def split_kv(s):
    if not isinstance(s,str) or not s.strip():
        return []
    return [float(p.split(':')[1]) for p in s.split(',') if ':' in p]

def split_list(s):
    if not isinstance(s,str) or not s.strip():
        return []
    return [float(x) for x in s.split(',') if x]

def process_means(row):
    high = split_kv(row['high_case_counts'])
    allc = split_list(row['counts'])
    mean_high = np.mean(high) if high else np.nan
    rem = allc.copy()
    for v in high:
        if v in rem:
            rem.remove(v)
    mean_rem = np.mean(rem) if rem else np.nan
    return pd.Series({
        'mean_case': mean_high,
        'mean_control': mean_rem,
        'high_case_values': high,
        'high_control_values': rem
    })

def fisher_row(row, total_cases, total_ctrls):
    a = int(row['affected_cases_adj'])
    c = int(row['affected_controls'])
    b = int(row['total_samples_adj']) - a
    d = total_ctrls - c
    return fisher_exact([[a,b],[c,d]], alternative='two-sided')[1]

def main():
    p = argparse.ArgumentParser(
        description="Filter and annotate STR outlier results."
    )
    p.add_argument("--locus",      action="store_true")
    p.add_argument("--input_tsv",  required=True, help=".outlier.tsv")
    p.add_argument("--case_dir",   required=True)
    p.add_argument("--control_dir",required=True)
    p.add_argument("--exclude_samples",    required=True)
    p.add_argument("--plof_file",  required=True)
    p.add_argument("--genes_bed",  required=True)
    p.add_argument("--fam_file",   required=True)
    p.add_argument("--z_score",    type=float, default=5)
    p.add_argument("--min_aff",    type=int,   default=3)
    p.add_argument("--max_ctrl",   type=int,   default=3)
    p.add_argument("--total_cases",type=int,   default=0)
    p.add_argument("--total_ctrls",type=int,   default=0)
    p.add_argument("--output_tsv", required=True)
    args = p.parse_args()

    # load
    df    = pd.read_csv(args.input_tsv, sep='\t')
    plof  = pd.read_csv(args.plof_file, sep='\t',
                        usecols=['gene','lof.z_score','lof.pLI','lof.oe'])
    genes = pd.read_csv(args.genes_bed, sep='\t',
                        names=['chr','start','end','gene'])
    fam_df = pd.read_csv(args.fam_file, sep='\t', header=None,
                         names=['SampleID','FamilyID'])
    fam_map = fam_df.set_index('SampleID')['FamilyID'].to_dict()

    # samples to drop
    gc    = {l.strip() for l in open(args.exclude_samples)}
    related = {s for s in fam_df["SampleID"].to_list()}

    case_samples = [get_base_name(f) for f in glob.glob(os.path.join(args.case_dir,"*.json"))]
    ctrl_samples = [get_base_name(f) for f in glob.glob(os.path.join(args.control_dir,"*.json"))]
    ctrl_samples = [s for s in ctrl_samples if s not in gc]

    # prune and filter
    df['high_case_counts'] = df['high_case_counts'].apply(lambda c: drop_pairs(c, case_samples))
    df = df[df['high_case_counts'] != ""]
    df_filtered = filter_df(df, args.z_score, args.min_aff, args.max_ctrl)

    # counts
    df_filtered['affected_cases'] = df_filtered['high_case_counts'].apply(lambda x: len(x.split(',')))
    df_filtered['affected_controls'] = df_filtered['counts'].apply(lambda x: len(x.split(','))) - df_filtered['affected_cases']

    df_filtered['related_samples'] = df_filtered['high_case_counts'].apply(lambda c: related_samples_list(c, related))

    # init adjustment cols
    df_filtered['concordant_fam']     = 0
    df_filtered['discordant_fam']     = 0
    df_filtered['affected_cases_adj'] = df_filtered['affected_cases']
    df_filtered['total_samples_adj']  = args.total_cases
    df_filtered['high_case_counts']   = df_filtered['high_case_counts'].fillna("")

    # adjust per row
    df_filtered = df_filtered.apply(lambda r: adjust_row(r, fam_map), axis=1)

    # highest count among the samples that are not high-count cases
    df_filtered['max_count_other_samples'] = df_filtered.apply(extract_highest_control, axis=1)

    # locus→gene overlap + constraint
    if args.locus:
        genes_list = []
        def overlap(r):
            hits = genes[
                (genes['chr']==r['contig']) &
                (
                  ((genes['start']>=r['start'])&(genes['end']<=r['end']))|
                  ((genes['start']<=r['start'])&(genes['end']>=r['start']))|
                  ((genes['start']<=r['end'])  &(genes['end']  >=r['end']))
                )
            ]['gene'].tolist()
            genes_list.append(hits)
        df_filtered.apply(overlap, axis=1)
        df_filtered['gene'] = genes_list

        def get_vals(r):
            m = plof[plof['gene'].isin(r['gene'])]
            if m.empty:
                return pd.Series([np.nan,np.nan,np.nan])
            return pd.Series([m['lof.oe'].min(), m['lof.pLI'].max(), m['lof.z_score'].max()])
        df_filtered[['lof.oe','lof.pLI','lof.z_score']] = df_filtered.apply(get_vals, axis=1)

    # means of high vs others
    means = df_filtered.apply(process_means, axis=1)
    df_filtered = pd.concat([df_filtered, means], axis=1)

    # fisher + adjust
    df_filtered['p_fisher'] = df_filtered.apply(lambda r: fisher_row(r, args.total_cases, args.total_ctrls), axis=1)
    df_filtered['p_fisher_adj'] = multipletests(df_filtered['p_fisher'], method='fdr_bh')[1]

    # final sort
    if args.locus:
        df_filtered = df_filtered.sort_values('p_fisher_adj')
    else:
        df_filtered = df_filtered.sort_values('top_case_zscore', ascending=False)

    df_filtered.to_csv(args.output_tsv, sep='\t', index=False)
    print(f"Wrote filtered results to {args.output_tsv}")

if __name__=="__main__":
    main()
