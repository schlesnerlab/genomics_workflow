#!/usr/bin/env python3
import argparse
import os
import glob
import pandas as pd
import numpy as np
import sys

def get_base_name(file_path):
    base = os.path.basename(file_path)
    while '.' in base:
        base = os.path.splitext(base)[0]
    return base

def calculate_mean(row, sample_list):
    pairs = row['counts'].split(',')
    vals = [float(p.split(':')[1]) for p in pairs if p.split(':')[0] in sample_list]
    return sum(vals) / len(vals) if vals else np.nan

def process_row_genes(row, genes_df):
    hits = genes_df[
        (genes_df['chr'] == row['contig']) &
        (
            ((genes_df['start'] >= row['start']) & (genes_df['end'] <= row['end'])) |
            ((genes_df['start'] <= row['start']) & (genes_df['end'] >= row['start'])) |
            ((genes_df['start'] <= row['end'])   & (genes_df['end']   >= row['end']))
        )
    ]['gene'].tolist()
    return hits

def get_values_from_plof(row, plof_df):
    glist = row['gene']
    m = plof_df[plof_df['gene'].isin(glist)]
    if m.empty:
        return pd.Series([np.nan, np.nan, np.nan])
    return pd.Series([m['lof.oe'].min(),
                      m['lof.pLI'].max(),
                      m['lof.z_score'].max()])

def mean_family_max(row, fam_map):
    txt = row['counts']
    if pd.isna(txt) or not txt:
        return np.nan
    fam_max = {}
    for kv in txt.split(','):
        if ':' not in kv:
            continue
        sid, val = kv.split(':',1)
        try:
            v = float(val)
        except ValueError:
            continue
        if sid.startswith(('NA','HG')):
            continue
        fid = fam_map.get(sid, sid)
        fam_max[fid] = max(v, fam_max.get(fid, -np.inf))
    return np.nan if not fam_max else sum(fam_max.values()) / len(fam_max)

def main():
    p = argparse.ArgumentParser(
        description="Process STR case/control data and annotate with gene and constraint metrics."
    )
    p.add_argument("--locus",          action="store_true", help="Set to use locus mode; else motif")
    p.add_argument("--input_tsv",      required=True, help="Path to case_control.tsv")
    p.add_argument("--case_dir",       required=True, help="Directory with case .json files")
    p.add_argument("--control_dir",    required=True, help="Directory with control .json files")
    p.add_argument("--exclude_samples",        required=True, help="Path to exclude_samples.txt")
    p.add_argument("--plof_file",      required=True, help="Path to gnomad constraint metrics TSV")
    p.add_argument("--genes_bed",      required=True, help="Path to genes.bed file")
    p.add_argument("--fam_file",       required=True, help="Path to family_ids_fALS.txt")
    p.add_argument("--output_tsv",     required=True, help="Where to write the annotated TSV")
    args = p.parse_args()

    # read input
    df = pd.read_csv(args.input_tsv, sep='\t')
    plof = pd.read_csv(args.plof_file, sep='\t',
                       usecols=['gene','lof.z_score','lof.pLI','lof.oe'])
    genes = pd.read_csv(args.genes_bed, sep='\t',
                        names=['chr','start','end','gene'])
    fam_df = pd.read_csv(args.fam_file, sep='\t', header=None,
                         names=['SampleID','FamilyID'])
    fam_map = fam_df.set_index('SampleID')['FamilyID'].to_dict()

    # samples
    with open(args.exclude_samples) as f:
        gc_crit = {l.strip() for l in f}
    case_samples = [get_base_name(f) for f in glob.glob(os.path.join(args.case_dir,  '*.json'))]
    case_samples = [s for s in case_samples if s not in gc_crit]
    ctrl_samples = [get_base_name(f) for f in glob.glob(os.path.join(args.control_dir, '*.json'))]
    ctrl_samples = [s for s in ctrl_samples if s not in gc_crit]

    # filter & sort
    df = df[df['bonf_pvalue'] < 0.05].sort_values('bonf_pvalue')

    # means
    df['mean_case']    = df.apply(lambda r: calculate_mean(r, case_samples),    axis=1)
    df['mean_control'] = df.apply(lambda r: calculate_mean(r, ctrl_samples),    axis=1)
    df['mean_family_max'] = df.apply(lambda r: mean_family_max(r, fam_map), axis=1)

    # gene overlap
    df['gene'] = df.apply(lambda r: process_row_genes(r, genes), axis=1)

    # add constraint metrics
    df[['lof.oe','lof.pLI','lof.z_score']] = df.apply(
        get_values_from_plof, axis=1, ref_df=plof
    )

    # final sorting & delta/ratio
    if args.locus:
        df['mean_dif'] = df['mean_case'] - df['mean_control']
        df = df.sort_values('mean_dif', ascending=False)
    else:
        df['mean_case/mean_ctl'] = df['mean_case'] / df['mean_control']
        df = df.sort_values('bonf_pvalue')

    # write out
    df.to_csv(args.output_tsv, sep='\t', index=False)
    print(f"Wrote annotated results to {args.output_tsv}")

if __name__ == "__main__":
    main()
